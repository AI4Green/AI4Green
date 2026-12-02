"""
Reaction methods: how a reaction is set up and run, and the order and means of
addition of its reaction table components.

A method follows the Open Reaction Database (ORD) schema: its setup and conditions
are ORD ReactionSetup and ReactionConditions fields, and each addition is an ORD
ReactionInput (see models/reaction_method). Amounts aren't stored: additions point
at reaction table components, and their amounts are read from the table (see
services.reaction_method_components) whenever the method is shown.

Values arrive already checked and keyed by column name: the API loads them with the
schemas in dto/requests/method.py. This module checks what needs the reaction, such
as components being in the reaction table.

A reaction's method row is created the first time something is saved to it. Every
change is sent to the audit log through services.reaction_editing_history.
"""

from decimal import Decimal
from enum import Enum
from typing import Any, Dict, List, Optional, Type

from sources import models, services
from sources.dto.requests.base import load_or_raise
from sources.dto.requests.method import (
    MAX_ADDITIONS,
    AdditionSchema,
    ConditionsSchema,
    SetupSchema,
)
from sources.extensions import db
from sources.models import (
    AdditionDevice,
    AdditionForm,
    AdditionSpeed,
    Atmosphere,
    EnvironmentType,
    MethodComponentRole,
    PressureControl,
    StirringMethod,
    StirringRate,
    TemperatureControl,
    VesselAttachment,
    VesselMaterial,
    VesselPreparation,
    VesselType,
)
from sources.services.reaction_method_components import find_component, list_components


class MethodValidationError(Exception):
    """Raised when a submitted method value is invalid. The message is safe to show."""


class MethodNotFoundError(Exception):
    """Raised when an addition or template doesn't belong to the reaction or workbook."""


# --- Labels for the front end ---------------------------------------------------

# Labels that aren't just the value in sentence case
LABEL_OVERRIDES = {
    "ROUND_BOTTOM_FLASK": "Round-bottom flask",
    "NMR_TUBE": "NMR tube",
    "CONTINUOUS_STIRRED_TANK_REACTOR": "Continuous stirred-tank reactor",
    "EVACUATED_BACKFILLED": "Evacuated and backfilled",
    "DEAN_STARK": "Dean–Stark trap",
    "ALUMINUM_FOIL": "Aluminium foil",
    "DRY_ALUMINUM_PLATE": "Dry aluminium plate",
    "SLIGHT_POSITIVE": "Slight positive pressure",
    "CARBON_MONOXIDE": "Carbon monoxide",
    "CARBON_DIOXIDE": "Carbon dioxide",
    "ALL_AT_ONCE": "All at once",
    "POSITIVE_DISPLACEMENT_PIPETTE": "Positive displacement pipette",
    "STIR_BAR": "Stirrer bar",
    "CUSTOM": "Other",
}

OPTION_ENUMS: Dict[str, Type[Enum]] = {
    "vesselType": VesselType,
    "vesselMaterial": VesselMaterial,
    "vesselPreparation": VesselPreparation,
    "vesselAttachment": VesselAttachment,
    "environment": EnvironmentType,
    "temperatureControl": TemperatureControl,
    "pressureControl": PressureControl,
    "atmosphere": Atmosphere,
    "stirringMethod": StirringMethod,
    "stirringRate": StirringRate,
    "additionForm": AdditionForm,
    "additionSpeed": AdditionSpeed,
    "additionDevice": AdditionDevice,
}


def option_label(value: str) -> str:
    """
    The label shown for an enum value.

    Args:
        value: The enum value, e.g. "OIL_BATH".

    Returns:
        The label, e.g. "Oil bath".
    """
    return LABEL_OVERRIDES.get(value, value.replace("_", " ").capitalize())


def options() -> Dict[str, List[Dict[str, str]]]:
    """
    The choices for each of the method's dropdowns, in ORD order.

    Returns:
        Dropdown name -> list of {"value", "label"}.
    """
    return {
        name: [
            {"value": member.value, "label": option_label(member.value)}
            for member in enum_class
        ]
        for name, enum_class in OPTION_ENUMS.items()
    }


# --- Audit ---------------------------------------------------------------------


def _record(
    reaction: models.Reaction, field_name: str, change_details: Dict[str, Any]
) -> None:
    """
    Sends an audit message for a method change made by the current user.

    Args:
        reaction: The reaction whose method changed.
        field_name: What happened.
        change_details: The details to record.
    """
    services.reaction_editing_history.method_changed(
        services.person.from_current_user_email(),
        reaction,
        field_name,
        change_details,
    )


def _method_values(method: models.ReactionMethod) -> Dict[str, Any]:
    """
    A method's setup and conditions as one flat dict, for get_differences (which
    doesn't compare nested dicts correctly).

    Args:
        method: The method.

    Returns:
        Flat key -> JSON-safe value.
    """
    return {**method.setup_dict(), **method.conditions_dict()}


def _addition_values(addition: models.ReactionAddition) -> Dict[str, Any]:
    """
    An addition's values as one flat dict, for get_differences and the audit log.

    Args:
        addition: The addition.

    Returns:
        Flat key -> JSON-safe value, with components as "ROLE: name".
    """
    values = addition.to_dict()
    values.pop("id")
    values["components"] = [
        f"{component.role.value}: {component.name}" for component in addition.components
    ]
    return values


# --- Method --------------------------------------------------------------------


def _blank_method() -> models.ReactionMethod:
    """
    A new, unsaved method with its defaults filled in.

    Returns:
        The method.
    """
    return models.ReactionMethod(
        vessel_preparations=[], vessel_attachments=[], reflux=False, details=""
    )


def get_method(reaction: models.Reaction) -> Optional[models.ReactionMethod]:
    """
    Gets a reaction's method.

    Args:
        reaction: The reaction.

    Returns:
        The method, or None if nothing has been saved yet.
    """
    return models.ReactionMethod.query.filter_by(reaction_id=reaction.id).first()


def _get_or_create_method(reaction: models.Reaction) -> models.ReactionMethod:
    """
    Gets a reaction's method, adding an empty one to the session if there isn't
    one. The caller commits.

    Args:
        reaction: The reaction.

    Returns:
        The method.
    """
    method = get_method(reaction)
    if method is None:
        method = _blank_method()
        method.reaction_id = reaction.id
        db.session.add(method)
        db.session.flush()
    return method


def update_setup_conditions(
    reaction: models.Reaction,
    setup: Optional[Dict[str, Any]],
    conditions: Optional[Dict[str, Any]],
) -> Optional[models.ReactionMethod]:
    """
    Saves the method's setup and conditions. Only the keys sent are changed. Sends
    an audit message only if something changed.

    Args:
        reaction: The reaction.
        setup: Setup values loaded with SetupSchema (column -> value), or None.
        conditions: Condition values loaded with ConditionsSchema, or None.

    Returns:
        The method, or None if there was none and nothing was set.
    """
    cleaned = {**(setup or {}), **(conditions or {})}
    existing = get_method(reaction)
    method = existing if existing is not None else _blank_method()

    old = _method_values(method)
    for column, value in cleaned.items():
        setattr(method, column, value)
    differences = services.reaction_editing_history.get_differences(
        old, _method_values(method)
    )
    if not differences:
        return existing

    if existing is None:
        method.reaction_id = reaction.id
        db.session.add(method)
    db.session.commit()
    _record(reaction, "Method Setup Edited", {"changes": differences})
    return method


# --- Additions -----------------------------------------------------------------


def get_addition(
    reaction: models.Reaction, addition_id: int
) -> models.ReactionAddition:
    """
    Gets one of a reaction's additions.

    Args:
        reaction: The reaction.
        addition_id: The addition id.

    Returns:
        The addition.

    Raises:
        MethodNotFoundError: If it doesn't exist or belongs to another reaction.
    """
    addition = db.session.get(models.ReactionAddition, addition_id)
    if addition is None or addition.method.reaction_id != reaction.id:
        raise MethodNotFoundError()
    return addition


def _component_rows(
    references: List[Dict[str, Any]], components: List[Dict[str, Any]]
) -> List[models.ReactionAdditionComponent]:
    """
    Makes an addition's component rows, checking each is in the reaction table.

    Args:
        references: The components, loaded with ComponentReferenceSchema.
        components: The reaction table's components (list_components).

    Returns:
        New component rows, in the order given, with the table's names.

    Raises:
        MethodValidationError: If a component isn't in the reaction table.
    """
    rows: List[models.ReactionAdditionComponent] = []
    for position, reference in enumerate(references, start=1):
        component = find_component(
            components, reference["role"].value, reference["key"]
        )
        if component is None:
            raise MethodValidationError(
                "That component isn't in the reaction table. Reload the page and try again."
            )
        rows.append(
            models.ReactionAdditionComponent(
                sort_order=position,
                role=reference["role"],
                component_key=component["key"],
                name=component["name"],
            )
        )
    return rows


def _apply_addition_values(
    addition: models.ReactionAddition,
    values: Dict[str, Any],
    components: List[Dict[str, Any]],
) -> None:
    """
    Sets an addition's values. Only the keys given are changed. Components and the
    solution solvent must be in the reaction table; without a solvent key, a typed
    solvent name is used.

    Args:
        addition: The addition.
        values: Values loaded with AdditionSchema (column -> value).
        components: The reaction table's components (list_components).

    Raises:
        MethodValidationError: If a component or the solvent isn't in the reaction
            table.
    """
    values = dict(values)
    references = values.pop("components", None)
    has_solvent_key = "solution_solvent_key" in values
    solvent_key = values.pop("solution_solvent_key", None)
    if "solution_solvent_name" in values:
        values["solution_solvent_name"] = values["solution_solvent_name"] or None

    for column, value in values.items():
        setattr(addition, column, value)
    if references is not None:
        addition.components = _component_rows(references, components)
    if has_solvent_key:
        _apply_solution_solvent(addition, solvent_key, components)


def _apply_solution_solvent(
    addition: models.ReactionAddition,
    key: Optional[str],
    components: List[Dict[str, Any]],
) -> None:
    """
    Sets the reaction table solvent a solution is made up in.

    Args:
        addition: The addition.
        key: The solvent's key, or None or blank for no table solvent.
        components: The reaction table's components (list_components).

    Raises:
        MethodValidationError: If the key isn't a solvent in the reaction table.
    """
    if not key or not key.strip():
        addition.solution_solvent_key = None
        return
    solvent = find_component(components, MethodComponentRole.SOLVENT.value, key)
    if solvent is None:
        raise MethodValidationError("That solvent isn't in the reaction table.")
    addition.solution_solvent_key = solvent["key"]
    addition.solution_solvent_name = solvent["name"]


def _check_addition(addition: models.ReactionAddition) -> None:
    """
    Checks an addition's values make sense together, and clears the solution
    values of an addition that isn't a solution.

    Args:
        addition: The addition, with its new values.

    Raises:
        MethodValidationError: If the first addition is marked "with previous".
    """
    if addition.with_previous and addition.sort_order == 1:
        raise MethodValidationError(
            "The first addition can't be made with a previous one."
        )
    if addition.form != AdditionForm.SOLUTION:
        addition.concentration_m = None
        addition.solution_solvent_key = None
        addition.solution_solvent_name = None


def _renumber(method: models.ReactionMethod) -> None:
    """
    Numbers a method's additions 1, 2, 3... in their current order. The first
    addition can't be "with previous", so that is cleared.

    Args:
        method: The method.
    """
    ordered = sorted(method.additions, key=lambda a: (a.sort_order, a.id or 0))
    for position, addition in enumerate(ordered, start=1):
        addition.sort_order = position
    if ordered:
        ordered[0].with_previous = False


def _check_addition_count(count: int) -> None:
    """
    Checks a method wouldn't have more additions than allowed.

    Args:
        count: The number of additions it would have.

    Raises:
        MethodValidationError: If there would be too many.
    """
    if count > MAX_ADDITIONS:
        raise MethodValidationError(
            f"A method can have at most {MAX_ADDITIONS} additions."
        )


def add_addition(
    reaction: models.Reaction, references: List[Dict[str, Any]]
) -> models.ReactionAddition:
    """
    Adds an addition of one or more reaction table components to the end of the
    method. Its form defaults to what the reaction table suggests for the first
    component, and a solution's concentration to the table's.

    Args:
        reaction: The reaction.
        references: The components, loaded with ComponentReferenceSchema.

    Returns:
        The new addition.

    Raises:
        MethodValidationError: If a component isn't in the reaction table or the
            method already has the most additions allowed.
    """
    table_components = list_components(reaction)
    rows = _component_rows(references, table_components)
    method = _get_or_create_method(reaction)
    _check_addition_count(len(method.additions) + 1)

    first = find_component(table_components, rows[0].role.value, rows[0].component_key)
    form = AdditionForm(first["defaultForm"]) if first["defaultForm"] else None
    concentration = (
        Decimal(str(first["concentration"])).quantize(Decimal("0.0001"))
        if form == AdditionForm.SOLUTION and first["concentration"] is not None
        else None
    )
    addition = models.ReactionAddition(
        sort_order=len(method.additions) + 1,
        with_previous=False,
        form=form,
        concentration_m=concentration,
        notes="",
        components=rows,
    )
    method.additions.append(addition)
    db.session.commit()
    _record(reaction, "Method Addition Added", _addition_values(addition))
    return addition


def update_addition(
    addition: models.ReactionAddition, values: Dict[str, Any]
) -> models.ReactionAddition:
    """
    Saves an addition. Only the keys sent are changed. Sends an audit message only
    if something changed.

    Args:
        addition: The addition.
        values: Values loaded with AdditionSchema (column -> value).

    Returns:
        The addition.

    Raises:
        MethodValidationError: If a component or the solvent isn't in the reaction
            table, or the values don't make sense together.
    """
    reaction = addition.method.reaction
    old = _addition_values(addition)
    _apply_addition_values(addition, values, list_components(reaction))
    _check_addition(addition)

    differences = services.reaction_editing_history.get_differences(
        old, _addition_values(addition)
    )
    if not differences:
        db.session.rollback()
        return addition
    db.session.commit()
    _record(
        reaction,
        "Method Addition Edited",
        {"addition_id": addition.id, "changes": differences},
    )
    return addition


def reorder_additions(reaction: models.Reaction, addition_ids: List[int]) -> None:
    """
    Puts the method's additions in the given order.

    Args:
        reaction: The reaction.
        addition_ids: Every addition id, in the new order.

    Raises:
        MethodValidationError: If the ids aren't exactly the method's additions.
    """
    method = get_method(reaction)
    by_id = {addition.id: addition for addition in (method.additions if method else [])}
    if len(addition_ids) != len(by_id) or set(addition_ids) != set(by_id):
        raise MethodValidationError("Send every addition, in the new order.")
    if not by_id:
        return

    for position, addition_id in enumerate(addition_ids, start=1):
        by_id[addition_id].sort_order = position
    _renumber(method)
    db.session.commit()
    _record(
        reaction,
        "Method Additions Reordered",
        {
            "order": [
                ", ".join(component.name for component in by_id[i].components)
                for i in addition_ids
            ]
        },
    )


def replace_method(
    reaction: models.Reaction,
    setup: Any,
    conditions: Any,
    additions: List[Dict[str, Any]],
    audit_details: Dict[str, Any],
) -> None:
    """
    Replaces a reaction's whole method in one go, e.g. from a template. The values
    are in the API's camelCase form (as a template stores them), so they're loaded
    with the API's schemas. The first addition is never "with previous", whatever
    it says.

    Args:
        reaction: The reaction.
        setup: Setup values, keyed as in ReactionMethod.setup_dict.
        conditions: Condition values, keyed as in ReactionMethod.conditions_dict.
        additions: Addition values in order, keyed as in ReactionAddition.to_dict,
            each with "components" as a list of {"role", "key"}.
        audit_details: What to record about where the method came from.

    Raises:
        MethodValidationError: If a value is invalid.
    """
    _check_addition_count(len(additions))
    table_components = list_components(reaction)
    existing = get_method(reaction)
    if existing is not None:
        db.session.delete(existing)
        db.session.flush()

    method = _blank_method()
    method.reaction_id = reaction.id
    cleaned = {
        **load_or_raise(SetupSchema(), setup or {}, MethodValidationError),
        **load_or_raise(ConditionsSchema(), conditions or {}, MethodValidationError),
    }
    for column, value in cleaned.items():
        setattr(method, column, value)

    for position, raw_values in enumerate(additions, start=1):
        values = load_or_raise(AdditionSchema(), raw_values, MethodValidationError)
        if not values.get("components"):
            raise MethodValidationError("Choose what is added.")
        addition = models.ReactionAddition(
            sort_order=position, with_previous=False, notes=""
        )
        _apply_addition_values(addition, values, table_components)
        if position == 1:
            addition.with_previous = False
        _check_addition(addition)
        method.additions.append(addition)

    db.session.add(method)
    db.session.commit()
    _record(reaction, "Method Replaced", audit_details)


def delete_addition(addition: models.ReactionAddition) -> None:
    """
    Deletes an addition and closes the gap it leaves in the order.

    Args:
        addition: The addition.
    """
    method = addition.method
    details = _addition_values(addition)
    method.additions.remove(addition)
    db.session.flush()
    _renumber(method)
    db.session.commit()
    _record(method.reaction, "Method Addition Deleted", details)


# --- Responses -----------------------------------------------------------------


def _resolved_component(
    component: models.ReactionAdditionComponent, components: List[Dict[str, Any]]
) -> Dict[str, Any]:
    """
    An addition's component with its amounts from the reaction table.

    Args:
        component: The component reference.
        components: The reaction table's components (list_components).

    Returns:
        The reference, `inTable`, and the table's amounts if it's still there.
    """
    found = find_component(components, component.role.value, component.component_key)
    resolved = component.to_dict()
    resolved["inTable"] = found is not None
    if found is not None:
        resolved.update({key: value for key, value in found.items() if key != "key"})
    return resolved


def serialise(reaction: models.Reaction) -> Dict[str, Any]:
    """
    The reaction's method with its additions' amounts from the reaction table, and
    the table's components, for the method card and the procedure text.

    Args:
        reaction: The reaction.

    Returns:
        {"method": setup and conditions, "additions": [...], "components": [...]}.
    """
    method = get_method(reaction)
    components = list_components(reaction)
    additions = []
    for addition in method.additions if method else []:
        values = addition.to_dict()
        values["components"] = [
            _resolved_component(component, components)
            for component in addition.components
        ]
        additions.append(values)
    return {
        "method": (method or _blank_method()).to_dict(),
        "additions": additions,
        "components": components,
    }

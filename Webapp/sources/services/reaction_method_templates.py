"""
Reaction method templates: a method saved for reuse within a workbook.

A template keeps the method's setup and conditions, and its order of addition as a
pattern. Components are recorded by role and position in the reaction table (e.g.
the first reagent) rather than by compound, so a template saved from one reaction
can be applied to another with different compounds. Applying a template replaces
the reaction's method; positions the reaction table doesn't have are skipped and
reported back.
"""

from typing import Any, Dict, List, Optional

from flask_login import current_user
from sources import models
from sources.extensions import db
from sources.services.reaction_method import (
    MethodNotFoundError,
    MethodValidationError,
    get_method,
    replace_method,
)
from sources.services.reaction_method_components import (
    find_by_position,
    find_component,
    list_components,
)

# addition values copied into a template; components and the solution solvent
# are copied as positions instead
TEMPLATE_ADDITION_KEYS = (
    "withPrevious",
    "form",
    "speed",
    "device",
    "durationMin",
    "temperatureC",
    "holdTimeMin",
    "concentrationM",
    "solutionSolventName",
    "notes",
)


def list_templates(workbook: models.WorkBook) -> List[models.ReactionMethodTemplate]:
    """
    Gets a workbook's method templates, newest first.

    Args:
        workbook: The workbook.

    Returns:
        The templates.
    """
    return (
        models.ReactionMethodTemplate.query.filter_by(workbook_id=workbook.id)
        .order_by(models.ReactionMethodTemplate.time_of_creation.desc())
        .all()
    )


def get_template(
    workbook: models.WorkBook, template_id: int
) -> models.ReactionMethodTemplate:
    """
    Gets one of a workbook's method templates.

    Args:
        workbook: The workbook.
        template_id: The template id.

    Returns:
        The template.

    Raises:
        MethodNotFoundError: If it doesn't exist or belongs to another workbook.
    """
    template = db.session.get(models.ReactionMethodTemplate, template_id)
    if template is None or template.workbook_id != workbook.id:
        raise MethodNotFoundError()
    return template


def _position_reference(
    components: List[Dict[str, Any]], role: str, key: str
) -> Dict[str, Any]:
    """
    Turns a component reference into its role and position in the reaction table.

    Args:
        components: The reaction table's components (list_components).
        role: The component's role.
        key: The component's key.

    Returns:
        {"role", "index", "name"}; index is None if the component has left the table.
    """
    found = find_component(components, role, key)
    return {
        "role": role,
        "index": found["index"] if found is not None else None,
        "name": found["name"] if found is not None else "",
    }


def _addition_pattern(
    addition: models.ReactionAddition, components: List[Dict[str, Any]]
) -> Dict[str, Any]:
    """
    Turns an addition into the pattern a template keeps.

    Args:
        addition: The addition.
        components: The reaction table's components (list_components).

    Returns:
        The addition's values, with components and solvent as positions.
    """
    values = addition.to_dict()
    pattern = {key: values[key] for key in TEMPLATE_ADDITION_KEYS}
    pattern["components"] = [
        _position_reference(components, component.role.value, component.component_key)
        for component in addition.components
    ]
    pattern["solutionSolvent"] = (
        _position_reference(
            components,
            models.MethodComponentRole.SOLVENT.value,
            addition.solution_solvent_key,
        )
        if addition.solution_solvent_key
        else None
    )
    return pattern


def save_as_template(
    reaction: models.Reaction, name: str, description: str
) -> models.ReactionMethodTemplate:
    """
    Saves a reaction's method as a workbook template.

    Args:
        reaction: The reaction.
        name: The template name, already checked (SaveTemplateSchema).
        description: The template description, already checked.

    Returns:
        The new template.

    Raises:
        MethodValidationError: If there's no method yet.
    """
    method = get_method(reaction)
    if method is None:
        raise MethodValidationError("Fill in the method before saving a template.")

    components = list_components(reaction)
    template = models.ReactionMethodTemplate(
        name=name,
        description=description,
        workbook_id=reaction.workbook.id,
        creator_id=current_user.id,
        setup_conditions={
            "setup": method.setup_dict(),
            "conditions": method.conditions_dict(),
        },
        additions=[
            _addition_pattern(addition, components) for addition in method.additions
        ],
    )
    db.session.add(template)
    db.session.commit()
    return template


def _template_addition(
    pattern: Dict[str, Any], components: List[Dict[str, Any]], skipped: List[str]
) -> Optional[Dict[str, Any]]:
    """
    Matches a template addition to this reaction's table, by role and position.

    Args:
        pattern: The template's addition pattern.
        components: The reaction table's components (list_components).
        skipped: Names of template components the table doesn't have; this
            function adds to it.

    Returns:
        Values for reaction_method.replace_method, or None if none of the
        addition's components are in the table.
    """
    references = []
    for reference in pattern.get("components") or []:
        index = reference.get("index")
        found = (
            find_by_position(components, reference.get("role"), index)
            if index is not None
            else None
        )
        if found is None:
            skipped.append(reference.get("name") or str(reference.get("role")).lower())
        else:
            references.append({"role": found["role"], "key": found["key"]})
    if not references:
        return None

    values = {key: pattern.get(key) for key in TEMPLATE_ADDITION_KEYS}
    values["components"] = references
    solvent = pattern.get("solutionSolvent")
    if solvent and solvent.get("index") is not None:
        found = find_by_position(
            components, models.MethodComponentRole.SOLVENT.value, solvent["index"]
        )
        if found is not None:
            values["solutionSolventKey"] = found["key"]
    return values


def apply_template(
    reaction: models.Reaction, template: models.ReactionMethodTemplate
) -> Dict[str, Any]:
    """
    Replaces a reaction's method with a template's. Template components are
    matched to the reaction table by role and position; an addition whose
    components are all missing is skipped.

    Args:
        reaction: The reaction.
        template: The template.

    Returns:
        {"skipped": names of the template components that the reaction table
        doesn't have}.
    """
    components = list_components(reaction)
    skipped: List[str] = []
    additions = []
    for pattern in template.additions or []:
        values = _template_addition(pattern, components, skipped)
        if values is not None:
            additions.append(values)

    saved = template.setup_conditions or {}
    replace_method(
        reaction,
        saved.get("setup"),
        saved.get("conditions"),
        additions,
        {"template_id": template.id, "template_name": template.name},
    )
    return {"skipped": skipped}


def can_delete_template(template: models.ReactionMethodTemplate) -> bool:
    """
    Whether the current user may delete a template (its creator).

    Args:
        template: The template.

    Returns:
        True for the template's creator.
    """
    return template.creator_id is not None and template.creator_id == current_user.id


def delete_template(template: models.ReactionMethodTemplate) -> None:
    """
    Deletes a template. Reactions that used it keep their methods.

    Args:
        template: The template.
    """
    db.session.delete(template)
    db.session.commit()

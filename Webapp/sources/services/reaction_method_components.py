"""
Reads the components of a reaction's reaction table for its method.

A reaction method doesn't store amounts. Its additions point at reaction table
components by role and key, and the masses, moles, volumes and concentrations shown
with them are read from the reaction table here, so they always match the table.

The reaction table is saved as parallel lists per role (reactant_names,
reactant_masses, ...), all as strings, with units saved once per table. Some lists
have a trailing "" and some don't, so every read is by index with a blank default.
"""

import json
from typing import Any, Dict, List, Optional

from sources import models
from sources.models import AdditionForm, MethodComponentRole

# role -> the prefix of its keys in the reaction table
ROLE_PREFIXES = {
    MethodComponentRole.REACTANT: "reactant",
    MethodComponentRole.REAGENT: "reagent",
    MethodComponentRole.SOLVENT: "solvent",
}


def reaction_table_dict(reaction: models.Reaction) -> Dict[str, Any]:
    """
    The reaction table data as a dict. It's saved with json.dumps into a JSON
    column, so it usually comes back as a string.

    Args:
        reaction: The reaction.

    Returns:
        The data, or an empty dict if there is none or it can't be read.
    """
    data = reaction.reaction_table_data
    if isinstance(data, str):
        try:
            data = json.loads(data)
        except ValueError:
            return {}
    return data if isinstance(data, dict) else {}


def _item(table: Dict[str, Any], key: str, index: int) -> str:
    """
    Reads one entry of a reaction table list.

    Args:
        table: The reaction table data.
        key: The list's key, e.g. "reactant_masses".
        index: The component's position in its role.

    Returns:
        The entry as trimmed text, or "" if it's missing.
    """
    values = table.get(key)
    if not isinstance(values, list) or index >= len(values):
        return ""
    value = values[index]
    return str(value).strip() if value is not None else ""


def _number(text: str) -> Optional[float]:
    """
    Reads a positive number from a reaction table entry.

    Args:
        text: The entry.

    Returns:
        The number, or None if the entry is blank, not a number, or not positive.
    """
    try:
        number = float(text)
    except ValueError:
        return None
    return number if number > 0 else None


def default_form(physical_form: str, concentration: Optional[float]) -> Optional[str]:
    """
    Guesses how a component is added from the reaction table. The table's physical
    forms are COSHH categories ("Dense solid", "Volatile liquid", ...), so they are
    matched on the words solid, liquid, gas and solution. A concentration means the
    table worked out the volume from it, so the component is added as a solution.

    Args:
        physical_form: The physical form's text from the reaction table.
        concentration: The component's concentration in the table, if any.

    Returns:
        An AdditionForm value, or None if it can't be told.
    """
    if concentration is not None:
        return AdditionForm.SOLUTION.value
    text = physical_form.lower()
    for word, form in (
        ("solution", AdditionForm.SOLUTION),
        ("solid", AdditionForm.SOLID),
        ("liquid", AdditionForm.LIQUID),
        ("gas", AdditionForm.GAS),
    ):
        if word in text:
            return form.value
    return None


def _compound_component(
    table: Dict[str, Any], role: MethodComponentRole, index: int
) -> Dict[str, Any]:
    """
    Builds a reactant or reagent from the reaction table.

    Args:
        table: The reaction table data.
        role: REACTANT or REAGENT.
        index: The component's position in its role.

    Returns:
        The component, with its amounts as the table shows them.
    """
    prefix = ROLE_PREFIXES[role]
    name = _item(table, f"{prefix}_names", index)
    smiles = _item(table, f"{prefix}_smiles", index)
    concentration = _number(_item(table, f"{prefix}_concentrations", index))
    physical_form = _item(table, f"{prefix}_physical_forms_text", index)
    return {
        "role": role.value,
        # reagents added by name have no SMILES, so fall back to the name
        "key": smiles or name,
        "index": index,
        "name": name,
        "mass": _item(table, f"{prefix}_masses", index),
        "massUnit": table.get("mass_units") or "",
        "amount": _item(table, f"{prefix}_amounts", index),
        "amountUnit": table.get("amount_units") or "",
        "volume": _item(table, f"{prefix}_volumes", index),
        "volumeUnit": table.get("volume_units") or "",
        "equivalents": _item(table, f"{prefix}_equivalents", index),
        "concentration": concentration,
        "physicalForm": physical_form,
        "defaultForm": default_form(physical_form, concentration),
    }


def _solvent_component(table: Dict[str, Any], index: int) -> Dict[str, Any]:
    """
    Builds a solvent from the reaction table. Solvents only have a volume.

    Args:
        table: The reaction table data.
        index: The solvent's position in the table.

    Returns:
        The solvent.
    """
    name = _item(table, "solvent_names", index)
    return {
        "role": MethodComponentRole.SOLVENT.value,
        "key": _item(table, "solvent_ids", index) or name,
        "index": index,
        "name": name,
        "mass": "",
        "massUnit": "",
        "amount": "",
        "amountUnit": "",
        "volume": _item(table, "solvent_volumes", index),
        "volumeUnit": table.get("solvent_volume_units") or "",
        "equivalents": "",
        "concentration": None,
        "physicalForm": _item(table, "solvent_physical_forms_text", index),
        "defaultForm": AdditionForm.LIQUID.value,
    }


def list_components(reaction: models.Reaction) -> List[Dict[str, Any]]:
    """
    Lists the reaction table's reactants, reagents and solvents, in table order.
    Products aren't listed: they aren't added.

    Args:
        reaction: The reaction.

    Returns:
        One dict per component, with its role, key, position in its role, name,
        amounts and units as the table shows them, and a suggested AdditionForm.
    """
    table = reaction_table_dict(reaction)
    components: List[Dict[str, Any]] = []
    for role in (MethodComponentRole.REACTANT, MethodComponentRole.REAGENT):
        names = table.get(f"{ROLE_PREFIXES[role]}_names")
        for index, name in enumerate(names if isinstance(names, list) else []):
            if str(name or "").strip():
                components.append(_compound_component(table, role, index))
    solvent_names = table.get("solvent_names")
    for index, name in enumerate(
        solvent_names if isinstance(solvent_names, list) else []
    ):
        if str(name or "").strip():
            components.append(_solvent_component(table, index))
    return components


def find_component(
    components: List[Dict[str, Any]], role: str, key: str
) -> Optional[Dict[str, Any]]:
    """
    Finds a component by role and key. If the same compound is in the table twice
    with the same role, the first is used.

    Args:
        components: The reaction table's components (list_components).
        role: A MethodComponentRole value.
        key: The component's key.

    Returns:
        The component, or None if it isn't in the table.
    """
    for component in components:
        if component["role"] == role and component["key"] == key:
            return component
    return None


def find_by_position(
    components: List[Dict[str, Any]], role: str, index: int
) -> Optional[Dict[str, Any]]:
    """
    Finds a component by role and position in its role, as method templates record
    them.

    Args:
        components: The reaction table's components (list_components).
        role: A MethodComponentRole value.
        index: The position in its role, from 0.

    Returns:
        The component, or None if the table has no component there.
    """
    for component in components:
        if component["role"] == role and component["index"] == index:
            return component
    return None

"""
Writes a reaction method as experimental procedure text, e.g.

    To an oven-dried 50 mL round-bottom flask fitted with a septum under a nitrogen
    atmosphere was added benzylamine (0.54 g, 5.00 mmol) and THF (10 mL). The
    mixture was cooled to 0 °C, and acetyl chloride (0.43 g, 5.50 mmol) as a 1 M
    solution in THF (5.5 mL) was added dropwise over 10 min, and the mixture was
    stirred for 30 min. The reaction mixture was stirred at room temperature for 16 h.

The input is the output of services.reaction_method.serialise, so this module only
deals with plain dicts and has no database access.
"""

from typing import Any, Dict, List, Optional

from .formatting import (
    format_duration,
    format_number,
    format_temperature,
    join_list,
    quantity,
    sentence,
    with_article,
)

VESSELS = {
    "ROUND_BOTTOM_FLASK": "round-bottom flask",
    "VIAL": "vial",
    "WELL_PLATE": "well plate",
    "MICROWAVE_VIAL": "microwave vial",
    "TUBE": "tube",
    "CONTINUOUS_STIRRED_TANK_REACTOR": "continuous stirred-tank reactor",
    "PACKED_BED_REACTOR": "packed-bed reactor",
    "NMR_TUBE": "NMR tube",
    "PRESSURE_FLASK": "pressure flask",
    "PRESSURE_REACTOR": "pressure reactor",
    "ELECTROCHEMICAL_CELL": "electrochemical cell",
}
# glass is what's expected, so only other materials are mentioned
MATERIALS = {
    "POLYPROPYLENE": "polypropylene",
    "PLASTIC": "plastic",
    "METAL": "metal",
    "QUARTZ": "quartz",
}
PREPARATIONS = {
    "OVEN_DRIED": "oven-dried",
    "FLAME_DRIED": "flame-dried",
    "EVACUATED_BACKFILLED": "evacuated and backfilled",
    "PURGED": "purged",
}
ATTACHMENTS = {
    "SEPTUM": "a septum",
    "CAP": "a cap",
    "MAT": "a sealing mat",
    "REFLUX_CONDENSER": "a reflux condenser",
    "VENT_NEEDLE": "a vent needle",
    "DEAN_STARK": "a Dean–Stark trap",
    "VACUUM_TUBE": "a vacuum line",
    "ADDITION_FUNNEL": "an addition funnel",
    "DRYING_TUBE": "a drying tube",
    "ALUMINUM_FOIL": "an aluminium foil cover",
    "THERMOCOUPLE": "a thermocouple",
    "BALLOON": "a balloon",
    "GAS_ADAPTER": "a gas adapter",
    "PRESSURE_REGULATOR": "a pressure regulator",
    "RELEASE_VALVE": "a release valve",
}
ENVIRONMENTS = {"GLOVE_BOX": "in a glovebox", "GLOVE_BAG": "in a glove bag"}
GASES = {
    "NITROGEN": "nitrogen",
    "ARGON": "argon",
    "OXYGEN": "oxygen",
    "HYDROGEN": "hydrogen",
    "CARBON_MONOXIDE": "carbon monoxide",
    "CARBON_DIOXIDE": "carbon dioxide",
    "METHANE": "methane",
    "AMMONIA": "ammonia",
    "OZONE": "ozone",
    "ETHYLENE": "ethylene",
    "ACETYLENE": "acetylene",
}
TEMPERATURE_CONTROLS = {
    "OIL_BATH": "oil bath",
    "WATER_BATH": "water bath",
    "SAND_BATH": "sand bath",
    "ICE_BATH": "ice bath",
    "DRY_ALUMINUM_PLATE": "aluminium block",
    "MICROWAVE": "microwave",
    "DRY_ICE_BATH": "dry ice bath",
    "AIR_FAN": "air fan",
    "LIQUID_NITROGEN": "liquid nitrogen bath",
}
# the verb for how the mixture is kept moving
STIRRING_VERBS = {
    "NONE": "left",
    "AGITATION": "shaken",
    "BALL_MILLING": "milled",
    "SONICATION": "sonicated",
}
SPEEDS = {
    "ALL_AT_ONCE": "in one portion",
    "FAST": "quickly",
    "SLOW": "slowly",
    "DROPWISE": "dropwise",
    "CONTINUOUS": "continuously",
    "PORTIONWISE": "portionwise",
}
DEVICES = {
    "SYRINGE": "via syringe",
    "CANNULA": "via cannula",
    "ADDITION_FUNNEL": "via an addition funnel",
    "PIPETTE": "via pipette",
    "POSITIVE_DISPLACEMENT_PIPETTE": "via a positive displacement pipette",
    "PISTON_PUMP": "using a piston pump",
    "SYRINGE_PUMP": "using a syringe pump",
    "PERISTALTIC_PUMP": "using a peristaltic pump",
}
# below this, a change of temperature is "cooled"; above it, "heated"
WARM_FROM_C = 25.0


def _component_text(component: Dict[str, Any], form: Optional[str]) -> str:
    """
    Writes a component with its amounts from the reaction table: a solvent's
    volume, a liquid's volume and moles, or anything else's mass and moles.

    Args:
        component: A resolved addition component (see reaction_method.serialise).
        form: The addition's form.

    Returns:
        e.g. "benzylamine (0.54 g, 5.00 mmol)" or "THF (10 mL)".
    """
    name = component.get("name") or "an unnamed component"
    if not component.get("inTable", True):
        return name
    if component.get("role") == "SOLVENT":
        amounts = [quantity(component.get("volume"), component.get("volumeUnit"))]
    elif form == "LIQUID" and component.get("volume"):
        amounts = [
            quantity(component.get("volume"), component.get("volumeUnit")),
            quantity(component.get("amount"), component.get("amountUnit")),
        ]
    else:
        amounts = [
            quantity(component.get("mass"), component.get("massUnit")),
            quantity(component.get("amount"), component.get("amountUnit")),
        ]
    amounts = [amount for amount in amounts if amount]
    return f"{name} ({', '.join(amounts)})" if amounts else name


def _solution_volume(components: List[Dict[str, Any]]) -> str:
    """
    The volume of a solution, which the reaction table works out from the solute's
    concentration. Only known for a single solute.

    Args:
        components: The resolved components of the addition.

    Returns:
        e.g. "5.5 mL", or "" if not known.
    """
    if len(components) != 1:
        return ""
    return quantity(components[0].get("volume"), components[0].get("volumeUnit"))


def _addition_materials(addition: Dict[str, Any]) -> str:
    """
    Writes what is added in one addition, including the solution it's added as.

    Args:
        addition: A serialised addition.

    Returns:
        e.g. "acetyl chloride (0.43 g, 5.50 mmol) as a 1 M solution in THF (5.5 mL)".
    """
    form = addition.get("form")
    components = addition.get("components") or []
    materials = join_list(_component_text(component, form) for component in components)
    if form != "SOLUTION":
        return materials

    solvent = addition.get("solutionSolventName") or ""
    volume = _solution_volume(components)
    solvent_text = f"{solvent} ({volume})" if solvent and volume else solvent
    concentration = addition.get("concentrationM")
    if concentration and len(components) == 1:
        text = f"{materials} as a {format_number(concentration)} M solution"
        return f"{text} in {solvent_text}" if solvent_text else text
    if solvent_text:
        return f"a solution of {materials} in {solvent_text}"
    return f"{materials} in solution"


def _how_added(addition: Dict[str, Any]) -> str:
    """
    Writes how an addition was made: speed, device and duration.

    Args:
        addition: A serialised addition.

    Returns:
        e.g. "dropwise via syringe over 10 min", or "".
    """
    parts = [
        SPEEDS.get(addition.get("speed") or "", ""),
        DEVICES.get(addition.get("device") or "", ""),
    ]
    if addition.get("durationMin"):
        parts.append(f"over {format_duration(addition['durationMin'])}")
    return " ".join(part for part in parts if part)


def _group_additions(additions: List[Dict[str, Any]]) -> List[List[Dict[str, Any]]]:
    """
    Groups additions made at the same time: an addition marked "with previous"
    joins the group before it.

    Args:
        additions: The serialised additions, in order.

    Returns:
        The groups, in order.
    """
    groups: List[List[Dict[str, Any]]] = []
    for addition in additions:
        if addition.get("withPrevious") and groups:
            groups[-1].append(addition)
        else:
            groups.append([addition])
    return groups


def _group_materials(group: List[Dict[str, Any]]) -> str:
    """
    Writes what is added in a group of simultaneous additions.

    Args:
        group: The additions.

    Returns:
        The materials of every addition, as one list.
    """
    return join_list(_addition_materials(addition) for addition in group)


def _verb(group: List[Dict[str, Any]]) -> str:
    """
    "was" or "were", for the number of things added.

    Args:
        group: The additions.

    Returns:
        "were" if more than one component is added, otherwise "was".
    """
    count = sum(len(addition.get("components") or []) for addition in group)
    return "were" if count > 1 else "was"


def _vessel_phrase(setup: Dict[str, Any], conditions: Dict[str, Any]) -> str:
    """
    Describes the vessel, how it was prepared and fitted, and the atmosphere.

    Args:
        setup: The method's setup.
        conditions: The method's conditions.

    Returns:
        e.g. "an oven-dried 50 mL round-bottom flask fitted with a septum under a
        nitrogen atmosphere".
    """
    words = [
        PREPARATIONS[p]
        for p in setup.get("vesselPreparations") or []
        if p in PREPARATIONS
    ]
    if setup.get("vesselVolumeMl"):
        words.append(f"{format_number(setup['vesselVolumeMl'])} mL")
    words.append(MATERIALS.get(setup.get("vesselMaterial") or "", ""))
    words.append(VESSELS.get(setup.get("vesselType") or "", "reaction vessel"))
    phrase = with_article(" ".join(word for word in words if word))

    attachments = [
        ATTACHMENTS[a] for a in setup.get("vesselAttachments") or [] if a in ATTACHMENTS
    ]
    if attachments:
        phrase += f" fitted with {join_list(attachments)}"
    atmosphere = _atmosphere_phrase(conditions)
    if atmosphere:
        phrase += f" {atmosphere}"
    return phrase


def _atmosphere_phrase(conditions: Dict[str, Any]) -> str:
    """
    Describes the gas above the reaction.

    Args:
        conditions: The method's conditions.

    Returns:
        e.g. "under a nitrogen atmosphere", "under air", or "".
    """
    atmosphere = conditions.get("atmosphere")
    if atmosphere == "AIR":
        return "under air"
    if atmosphere in GASES:
        return f"under {with_article(GASES[atmosphere])} atmosphere"
    return ""


def _temperature_change(current_c: Optional[float], new_c: Optional[float]) -> str:
    """
    Describes a change of temperature before an addition.

    Args:
        current_c: The temperature so far, or None for room temperature.
        new_c: The addition's temperature, or None if not given.

    Returns:
        e.g. "the mixture was cooled to 0 °C", or "" if it didn't change.
    """
    if new_c is None or new_c == current_c:
        return ""
    target = format_temperature(new_c)
    if target == "room temperature":
        if current_c is None:
            # the mixture was at room temperature already
            return ""
        if current_c < new_c:
            return "the mixture was allowed to warm to room temperature"
        return "the mixture was cooled to room temperature"
    baseline = current_c if current_c is not None else WARM_FROM_C
    verb = "cooled" if new_c < baseline else "heated"
    return f"the mixture was {verb} to {target}"


def _stirring_verb(conditions: Dict[str, Any]) -> str:
    """
    The verb for how the mixture is kept moving.

    Args:
        conditions: The method's conditions.

    Returns:
        e.g. "stirred", "shaken", "sonicated".
    """
    return STIRRING_VERBS.get(conditions.get("stirringMethod") or "", "stirred")


def _opening_sentence(
    group: List[Dict[str, Any]], setup: Dict[str, Any], conditions: Dict[str, Any]
) -> str:
    """
    The first sentence: what was put in the vessel first.

    Args:
        group: The first group of additions.
        setup: The method's setup.
        conditions: The method's conditions.

    Returns:
        e.g. "To an oven-dried round-bottom flask was added THF (10 mL)."
    """
    text = f"to {_vessel_phrase(setup, conditions)} {_verb(group)} added {_group_materials(group)}"
    how = _how_added(group[0])
    if how:
        text += f" {how}"
    temperature = group[0].get("temperatureC")
    if temperature is not None:
        text += f" at {format_temperature(temperature)}"
    environment = ENVIRONMENTS.get(setup.get("environment") or "")
    if environment:
        text = f"{environment}, {text}"
    return sentence(text)


def _addition_sentence(group: List[Dict[str, Any]], current_c: Optional[float]) -> str:
    """
    A sentence for a later group of additions, with any change of temperature
    before it.

    Args:
        group: The additions.
        current_c: The temperature before them, or None for room temperature.

    Returns:
        e.g. "The mixture was cooled to 0 °C, and AcCl (...) was added dropwise."
    """
    text = f"{_group_materials(group)} {_verb(group)} added"
    how = _how_added(group[0])
    if how:
        text += f" {how}"
    change = _temperature_change(current_c, group[0].get("temperatureC"))
    if change:
        text = f"{change}, and {text}"
    return sentence(text)


def _with_hold(text: str, group: List[Dict[str, Any]], stir_verb: str) -> str:
    """
    Adds "The mixture was then stirred for 30 min." when the mixture was left
    before the next addition.

    Args:
        text: The group's sentence.
        group: The additions.
        stir_verb: The verb for how the mixture is kept moving.

    Returns:
        The sentence, followed by the wait if there was one.
    """
    hold = group[-1].get("holdTimeMin")
    if not hold or not text:
        return text
    return f"{text} The mixture was then {stir_verb} for {format_duration(hold)}."


def _conditions_sentence(conditions: Dict[str, Any]) -> str:
    """
    The last sentence: the conditions the reaction was run at, and for how long.

    Args:
        conditions: The method's conditions.

    Returns:
        e.g. "The reaction mixture was heated at reflux (oil bath) for 16 h.", or ""
        if no conditions were given.
    """
    temperature = conditions.get("temperatureC")
    control = conditions.get("temperatureControl")
    time = conditions.get("reactionTimeMin")
    if not any(
        [
            temperature is not None,
            control,
            time,
            conditions.get("reflux"),
            conditions.get("stirringRpm"),
            conditions.get("pressureControl"),
        ]
    ):
        return ""

    if conditions.get("reflux"):
        text = "the reaction mixture was heated at reflux"
    else:
        text = f"the reaction mixture was {_stirring_verb(conditions)}"
        if temperature is not None:
            text += f" at {format_temperature(temperature)}"
        elif control == "AMBIENT":
            text += " at room temperature"

    details = []
    if control in TEMPERATURE_CONTROLS:
        details.append(TEMPERATURE_CONTROLS[control])
    if conditions.get("stirringRpm"):
        details.append(f"{conditions['stirringRpm']} rpm")
    if details:
        text += f" ({', '.join(details)})"

    if conditions.get("pressureControl") == "SEALED":
        text += " in the sealed vessel"
    elif conditions.get("pressureControl") == "PRESSURIZED" and conditions.get(
        "pressureBar"
    ):
        text += f" at {format_number(conditions['pressureBar'])} bar"
    if time:
        text += f" for {format_duration(time)}"
    return sentence(text)


def method_text(method: Dict[str, Any]) -> str:
    """
    Writes a reaction method as experimental procedure text.

    Args:
        method: The method, as returned by services.reaction_method.serialise.

    Returns:
        The procedure, or "" if nothing has been entered.
    """
    setup = method.get("method", {}).get("setup", {})
    conditions = method.get("method", {}).get("conditions", {})
    groups = _group_additions(method.get("additions") or [])
    stir_verb = _stirring_verb(conditions)

    sentences: List[str] = []
    current_c: Optional[float] = None
    for position, group in enumerate(groups):
        if position == 0:
            text = _opening_sentence(group, setup, conditions)
        else:
            text = _addition_sentence(group, current_c)
        sentences.append(_with_hold(text, group, stir_verb))
        if group[0].get("temperatureC") is not None:
            current_c = group[0]["temperatureC"]

    sentences.append(_conditions_sentence(conditions))
    details = (conditions.get("details") or "").strip()
    if details:
        sentences.append(sentence(details))
    return " ".join(text for text in sentences if text)

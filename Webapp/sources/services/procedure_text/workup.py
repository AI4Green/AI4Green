"""
Writes a reaction's workup or purification steps as experimental procedure text,
e.g.

    The mixture was extracted with EtOAc (3 × 20 mL). The organic phase was washed
    with brine (2 × 10 mL). The organic phase was dried over MgSO4, filtered and
    concentrated under reduced pressure. The crude product was purified by flash
    column chromatography (silica, EtOAc/hexane 20:80).

Each step type has its own sentence. Drying, filtering and concentrating in a row
are joined into one sentence, as they usually are in papers. The input is
WorkupStep.to_dict output, so this module has no database access.
"""

from typing import Any, Callable, Dict, List, Optional

from .formatting import format_number, format_temperature, join_list, sentence

# step types whose sentences are joined when they come one after another
CHAINED_STEPS = ("DRY_WITH_MATERIAL", "FILTRATION", "CONCENTRATION")

CONCENTRATION_METHODS = {
    "Rotary evaporator": "under reduced pressure",
    "Nitrogen stream": "under a stream of nitrogen",
    "Vacuum": "in vacuo",
}
FILTER_MEDIA = {
    "Filter paper": "through filter paper",
    "Sintered funnel": "through a sintered funnel",
    "Cotton wool": "through cotton wool",
    "Glass wool": "through glass wool",
    "Celite pad": "through a pad of Celite",
    "Silica plug": "through a plug of silica",
}


def _materials(step: Dict[str, Any], slot: str) -> List[Dict[str, Any]]:
    """
    The materials in one of a step's slots.

    Args:
        step: The serialised step.
        slot: The slot key, e.g. "solvent".

    Returns:
        The slot's materials, in order.
    """
    return [m for m in step.get("materials") or [] if m.get("slot") == slot]


def _material_text(material: Dict[str, Any], repeats: Optional[int] = None) -> str:
    """
    Writes a material with its amount.

    Args:
        material: A serialised material.
        repeats: How many times it was used (washes, extractions), if more than once.

    Returns:
        e.g. "EtOAc (3 × 20 mL)" or "MgSO4".
    """
    name = material.get("name") or "an unnamed material"
    amount = material.get("quantity")
    if amount is None:
        return name
    text = f"{format_number(amount)} {material.get('unit') or ''}".strip()
    if repeats and repeats > 1:
        text = f"{repeats} × {text}"
    return f"{name} ({text})"


def _slot_text(step: Dict[str, Any], slot: str, repeated: bool = False) -> str:
    """
    Writes the materials in one of a step's slots as a list.

    Args:
        step: The serialised step.
        slot: The slot key.
        repeated: Whether the amounts are per repeat (washes, extractions).

    Returns:
        The materials, e.g. "brine (2 × 10 mL)", or "".
    """
    repeats = _repeats(step) if repeated else None
    return join_list(_material_text(m, repeats) for m in _materials(step, slot))


def _repeats(step: Dict[str, Any]) -> Optional[int]:
    """
    How many times a step was repeated.

    Args:
        step: The serialised step.

    Returns:
        The number of repeats, or None.
    """
    value = (step.get("data") or {}).get("repeats")
    return int(value) if isinstance(value, (int, float)) else None


def _data(step: Dict[str, Any], key: str) -> Any:
    """
    One of a step's settings.

    Args:
        step: The serialised step.
        key: The setting's key.

    Returns:
        The value, or None if not set.
    """
    return (step.get("data") or {}).get(key)


def _at_temperature(step: Dict[str, Any]) -> str:
    """
    " at 40 °C" for a step with a temperature.

    Args:
        step: The serialised step.

    Returns:
        The phrase, or "".
    """
    temperature = step.get("temperature")
    return f" at {format_temperature(temperature)}" if temperature is not None else ""


def _for_duration(step: Dict[str, Any]) -> str:
    """
    " for 30 min" for a step with a duration (typed as text).

    Args:
        step: The serialised step.

    Returns:
        The phrase, or "".
    """
    duration = _data(step, "duration")
    return f" for {duration}" if duration else ""


def _conditions_in_brackets(step: Dict[str, Any]) -> str:
    """
    " (40 mbar, 40 °C)" for a step with a pressure and/or temperature.

    Args:
        step: The serialised step.

    Returns:
        The phrase, or "".
    """
    parts = []
    if _data(step, "pressure") is not None:
        parts.append(f"{format_number(_data(step, 'pressure'))} mbar")
    if step.get("temperature") is not None:
        parts.append(format_temperature(step["temperature"]))
    return f" ({', '.join(parts)})" if parts else ""


# --- Predicates for the steps that can be chained -------------------------------


def _dry_predicate(step: Dict[str, Any]) -> str:
    """
    "dried over MgSO4".

    Args:
        step: A DRY_WITH_MATERIAL step.

    Returns:
        The predicate.
    """
    agent = join_list(m.get("name") or "" for m in _materials(step, "drying_agent"))
    return f"dried over {agent}" if agent else "dried"


def _filter_predicate(step: Dict[str, Any]) -> str:
    """
    "filtered through a pad of Celite, rinsing with EtOAc (10 mL)".

    Args:
        step: A FILTRATION step.

    Returns:
        The predicate.
    """
    text = "filtered"
    medium = FILTER_MEDIA.get(_data(step, "filter_medium") or "")
    if medium:
        text += f" {medium}"
    rinse = _slot_text(step, "rinse_solvent")
    if rinse:
        text += f", rinsing with {rinse}"
    if _data(step, "phase_kept") == "Solid":
        text += ", and the solid was collected"
    return text


def _concentrate_predicate(step: Dict[str, Any]) -> str:
    """
    "concentrated under reduced pressure (40 mbar, 40 °C)".

    Args:
        step: A CONCENTRATION step.

    Returns:
        The predicate.
    """
    method = CONCENTRATION_METHODS.get(_data(step, "method") or "", "")
    text = f"concentrated {method}".strip()
    return text + _conditions_in_brackets(step)


PREDICATES: Dict[str, Callable[[Dict[str, Any]], str]] = {
    "DRY_WITH_MATERIAL": _dry_predicate,
    "FILTRATION": _filter_predicate,
    "CONCENTRATION": _concentrate_predicate,
}


def _chain_sentence(steps: List[Dict[str, Any]]) -> str:
    """
    Joins drying, filtering and concentrating into one sentence.

    Args:
        steps: Consecutive steps of the CHAINED_STEPS types.

    Returns:
        e.g. "The organic phase was dried over MgSO4, filtered and concentrated
        under reduced pressure."
    """
    subject = (
        "the organic phase"
        if steps[0]["stepType"] == "DRY_WITH_MATERIAL"
        else "the mixture"
    )
    predicates = [PREDICATES[step["stepType"]](step) for step in steps]
    return sentence(f"{subject} was {join_list(predicates)}")


# --- Sentences for the other steps ---------------------------------------------


def _custom(step: Dict[str, Any]) -> str:
    """
    Writes a custom step from its name, materials and notes.

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    title = _data(step, "title") or ""
    materials = _slot_text(step, "materials")
    text = f"{title} ({materials})" if title and materials else title or materials
    return sentence(text or step.get("notes") or "")


def _addition(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "Water (10 mL) was added dropwise at 0 °C."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    material = _slot_text(step, "material") or "a reagent"
    rate = _data(step, "rate")
    text = f"{material} was added"
    if rate:
        text += f" {rate}"
    return sentence(text + _at_temperature(step))


def _aliquot(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "An aliquot (0.1 mL) was taken for NMR analysis."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    text = "an aliquot"
    amount = _data(step, "amount")
    if amount is not None:
        measure = f"{format_number(amount)} {_data(step, 'amount_unit') or ''}"
        text += f" ({measure.strip()})"
    text += " was taken"
    if _data(step, "purpose"):
        text += f" for {_data(step, 'purpose')}"
    return sentence(text)


def _temperature(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "The mixture was brought to 0 °C for 10 min."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    if step.get("temperature") is None:
        return sentence(f"the mixture was left{_for_duration(step)}")
    return sentence(
        f"the mixture was brought to {format_temperature(step['temperature'])}"
        f"{_for_duration(step)}"
    )


def _extraction(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "The mixture was extracted with EtOAc (3 × 20 mL)."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    solvent = _slot_text(step, "solvent", repeated=True)
    text = "the mixture was extracted"
    if solvent:
        text += f" with {solvent}"
    if _data(step, "phase_kept") == "Aqueous":
        text += ", and the aqueous phase was kept"
    return sentence(text)


def _wash(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "The organic phase was washed with brine (2 × 10 mL)."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    organic = _slot_text(step, "organic_phase")
    aqueous = _slot_text(step, "aqueous_phase", repeated=True)
    subject = f"the organic phase ({organic})" if organic else "the organic phase"
    text = f"{subject} was washed"
    if aqueous:
        text += f" with {aqueous}"
    return sentence(text)


def _dry_in_vacuum(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "The product was dried in vacuo (0.1 mbar, 40 °C) for 16 h."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    return sentence(
        f"the product was dried in vacuo{_conditions_in_brackets(step)}"
        f"{_for_duration(step)}"
    )


def _scavenging(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "QuadraSil (100 mg) was added and the mixture was stirred for 1 h."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    scavenger = _slot_text(step, "scavenger") or "a scavenger"
    return sentence(
        f"{scavenger} was added and the mixture was stirred{_for_duration(step)}"
    )


def _wait(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "The mixture was left for 1 h."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    return sentence(f"the mixture was left{_for_duration(step)}")


def _stirring(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "The mixture was stirred (500 rpm) for 30 min."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    rate = _data(step, "rate")
    rpm = f" ({format_number(rate)} rpm)" if rate is not None else ""
    return sentence(f"the mixture was stirred{rpm}{_for_duration(step)}")


def _ph_adjust(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "The pH was adjusted to 7 with 1 M HCl (5 mL)."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    target = _data(step, "target_ph")
    reagent = _slot_text(step, "reagent")
    text = "the pH was adjusted"
    if target is not None:
        text += f" to {format_number(target)}"
    if reagent:
        text += f" with {reagent}"
    return sentence(text)


def _dissolution(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "The residue was dissolved in DCM (5 mL)."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    solvent = _slot_text(step, "solvent")
    return sentence(
        f"the residue was dissolved in {solvent}"
        if solvent
        else "the residue was dissolved"
    )


def _eluent_text(step: Dict[str, Any]) -> str:
    """
    Writes an eluent mixture, e.g. "EtOAc/hexane 20:80".

    Args:
        step: A chromatography step.

    Returns:
        The eluent, or "".
    """
    eluents = _materials(step, "eluent")
    names = "/".join(m.get("name") or "" for m in eluents)
    proportions = [m.get("proportion") for m in eluents]
    if len(eluents) > 1 and all(p is not None for p in proportions):
        return f"{names} {':'.join(format_number(p) for p in proportions)}"
    return names


def _chromatography(step: Dict[str, Any], technique: str) -> str:
    """
    "The crude product was purified by flash column chromatography (silica,
    EtOAc/hexane 20:80, gradient 0-20%)."

    Args:
        step: A chromatography step.
        technique: How it was run, e.g. "flash column chromatography".

    Returns:
        The sentence.
    """
    details = [
        join_list(m.get("name") or "" for m in _materials(step, "stationary_phase")),
        _eluent_text(step),
        _data(step, "gradient") or "",
    ]
    details = [detail for detail in details if detail]
    text = f"the crude product was purified by {technique}"
    if details:
        text += f" ({', '.join(details)})"
    return sentence(text)


def _flash_chromatography(step: Dict[str, Any]) -> str:
    """
    Flash column chromatography.

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    return _chromatography(step, "flash column chromatography")


def _other_chromatography(step: Dict[str, Any]) -> str:
    """
    Preparative TLC, HPLC or another column.

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    method = (_data(step, "method") or "").strip()
    technique = {
        "Preparative TLC": "preparative TLC",
        "Preparative HPLC": "preparative HPLC",
        "Column": "column chromatography",
    }.get(method, "chromatography")
    return _chromatography(step, technique)


def _distillation(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "The product was purified by vacuum distillation (10 mbar, 120 °C)."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    method = (_data(step, "method") or "").lower()
    technique = (
        "Kugelrohr distillation"
        if method == "kugelrohr"
        else f"{method} distillation".strip()
    )
    return sentence(
        f"the product was purified by {technique}{_conditions_in_brackets(step)}"
    )


def _crystallisation(step: Dict[str, Any]) -> str:
    """
    Writes the step, e.g. "The product was recrystallised from EtOH (10 mL) at 4 °C over 16 h."

    Args:
        step: The serialised step.

    Returns:
        The sentence.
    """
    solvent = _slot_text(step, "solvent")
    text = "the product was recrystallised"
    if solvent:
        text += f" from {solvent}"
    text += _at_temperature(step)
    duration = _data(step, "duration")
    if duration:
        text += f" over {duration}"
    return sentence(text)


SENTENCES: Dict[str, Callable[[Dict[str, Any]], str]] = {
    "CUSTOM": _custom,
    "ADDITION": _addition,
    "ALIQUOT": _aliquot,
    "TEMPERATURE": _temperature,
    "EXTRACTION": _extraction,
    "WASH": _wash,
    "DRY_IN_VACUUM": _dry_in_vacuum,
    "SCAVENGING": _scavenging,
    "WAIT": _wait,
    "STIRRING": _stirring,
    "PH_ADJUST": _ph_adjust,
    "DISSOLUTION": _dissolution,
    "FLASH_CHROMATOGRAPHY": _flash_chromatography,
    "OTHER_CHROMATOGRAPHY": _other_chromatography,
    "DISTILLATION": _distillation,
    "CRYSTALLISATION": _crystallisation,
}


def workup_text(steps: List[Dict[str, Any]], category: str) -> str:
    """
    Writes a reaction's workup or purification steps as procedure text.

    Args:
        steps: The steps in order, as WorkupStep.to_dict returns them.
        category: "WORKUP" or "PURIFICATION". Both are written the same way; it's
            accepted so callers don't need to know that.

    Returns:
        The procedure, or "" if there are no steps.
    """
    sentences: List[str] = []
    chain: List[Dict[str, Any]] = []
    for step in steps:
        if step.get("stepType") in CHAINED_STEPS:
            chain.append(step)
            continue
        if chain:
            sentences.append(_chain_sentence(chain))
            chain = []
        writer = SENTENCES.get(step.get("stepType") or "")
        if writer is not None:
            sentences.append(writer(step))
    if chain:
        sentences.append(_chain_sentence(chain))
    return " ".join(text for text in sentences if text)

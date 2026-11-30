"""Small helpers for writing numbers, lists and sentences in procedure text."""

from typing import Iterable, Optional

# Temperatures in this range are written as "room temperature"
ROOM_TEMPERATURE_RANGE = (20.0, 25.0)


def format_number(value: float) -> str:
    """
    Writes a number without trailing zeros.

    Args:
        value: The number.

    Returns:
        The number as text, e.g. 1.5 -> "1.5", 2.0 -> "2".
    """
    return f"{value:g}"


def format_temperature(temperature_c: float) -> str:
    """
    Writes a temperature in °C.

    Args:
        temperature_c: The temperature in °C.

    Returns:
        The temperature, e.g. "0 °C", or "room temperature" between 20 and 25 °C.
    """
    low, high = ROOM_TEMPERATURE_RANGE
    if low <= temperature_c <= high:
        return "room temperature"
    return f"{format_number(temperature_c)} °C"


def format_duration(minutes: float) -> str:
    """
    Writes a duration given in minutes, in hours from an hour up.

    Args:
        minutes: The duration in minutes.

    Returns:
        The duration, e.g. "30 min", "1.5 h", "16 h".
    """
    if minutes >= 60:
        return f"{format_number(round(minutes / 60, 2))} h"
    return f"{format_number(minutes)} min"


def join_list(items: Iterable[str]) -> str:
    """
    Joins phrases as a list in a sentence.

    Args:
        items: The phrases. Blank ones are skipped.

    Returns:
        "A", "A and B", or "A, B and C".
    """
    phrases = [item for item in items if item]
    if len(phrases) <= 1:
        return "".join(phrases)
    return f"{', '.join(phrases[:-1])} and {phrases[-1]}"


def with_article(phrase: str) -> str:
    """
    Puts "a" or "an" before a phrase, by its first letter.

    Args:
        phrase: The phrase, e.g. "oven-dried flask".

    Returns:
        The phrase with its article, e.g. "an oven-dried flask".
    """
    article = "an" if phrase[:1].lower() in "aeiou" else "a"
    return f"{article} {phrase}"


def sentence(text: str) -> str:
    """
    Makes a sentence: a capital first letter and a full stop.

    Args:
        text: The sentence's text.

    Returns:
        The sentence, or "" if the text is blank.
    """
    text = text.strip()
    if not text:
        return ""
    text = text[0].upper() + text[1:]
    return text if text.endswith((".", "!", "?")) else f"{text}."


def quantity(value: Optional[str], unit: Optional[str]) -> str:
    """
    Writes an amount from the reaction table with its unit.

    Args:
        value: The amount as the table shows it, e.g. "1.00".
        unit: Its unit, e.g. "g".

    Returns:
        The amount with its unit, e.g. "1.00 g", or "" if there's no amount.
    """
    if not value:
        return ""
    return f"{value} {unit}".strip()

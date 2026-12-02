"""
Tests for the JSON API's request schemas (dto/requests) and how their errors reach
the front end (blueprints/api/errors.py).

The field helpers are tested on small schemas made here; each API's own rules are
tested with its routes (e.g. test_reaction_method.py).
"""

from decimal import Decimal
from enum import Enum
from typing import Any, Dict

import pytest
from flask.testing import FlaskClient
from marshmallow import ValidationError
from sources.dto.requests.base import (
    ChoiceList,
    Flag,
    RequestSchema,
    first_error_message,
    load_or_raise,
    number,
    record_id,
    text,
)
from tests.utils import login

SEARCH_URL = "/api/search/reactions"


class Colour(Enum):
    """An enum for the choice fields."""

    RED = "RED"
    BLUE = "BLUE"


class ExampleSchema(RequestSchema):
    """One field of each kind."""

    amount = number("Amount", 0, 10, unit="g", data_key="amountG")
    strict_amount = number("Strict amount", 0, 10, allow_text=False, data_key="strict")
    notes = text("Notes", 5)
    label = text("Label", 20, blank_as_none=True)
    colours = ChoiceList(Colour, "Colours")
    done = Flag("Done")
    location_id = record_id("Location", data_key="locationId")


class ExampleError(Exception):
    """A service's own validation error."""


def _load(data: Dict[str, Any]) -> Dict[str, Any]:
    """Loads data with ExampleSchema."""
    return ExampleSchema().load(data)


def test_values_load_under_column_names() -> None:
    """camelCase keys load under the schema's attribute names, converted."""
    loaded = _load(
        {
            "amountG": "2.345",
            "strict": 3,
            "notes": "  hi  ",
            "colours": ["RED", "BLUE", "RED"],
            "done": True,
            "locationId": 4,
        }
    )

    assert loaded == {
        "amount": Decimal("2.34"),
        "strict_amount": Decimal("3.00"),
        "notes": "hi",
        "colours": ["RED", "BLUE"],
        "done": True,
        "location_id": 4,
    }


def test_keys_not_sent_are_left_out() -> None:
    """Partial updates rely on missing keys staying missing."""
    assert _load({"notes": "x"}) == {"notes": "x"}


def test_unknown_keys_are_dropped() -> None:
    """Clients can send back objects with extra keys, e.g. from a GET."""
    assert _load({"notes": "x", "id": 3, "canEdit": True}) == {"notes": "x"}


def test_blanks_and_none() -> None:
    """Blank strings mean "not set"; text and lists load blanks as empty values."""
    loaded = _load(
        {
            "amountG": " ",
            "notes": None,
            "label": "   ",
            "colours": None,
            "done": None,
            "locationId": None,
        }
    )

    assert loaded == {
        "amount": None,
        "notes": "",
        "label": None,
        "colours": [],
        "done": False,
        "location_id": None,
    }


@pytest.mark.parametrize(
    "data, message",
    [
        ({"amountG": 11}, "Amount must be between 0 and 10 g."),
        ({"amountG": "lots"}, "Amount must be a number."),
        ({"amountG": True}, "Amount must be a number."),
        ({"amountG": float("nan")}, "Amount must be a number."),
        ({"strict": "3"}, "Strict amount must be a number."),
        ({"notes": "too long"}, "Notes must be at most 5 characters."),
        ({"notes": 5}, "Notes must be text."),
        ({"colours": "RED"}, "Colours must be a list."),
        ({"colours": ["GREEN"]}, "Unknown colours."),
        ({"done": "yes"}, "Done must be true or false."),
        ({"done": 1.5}, "Done must be true or false."),
        ({"locationId": "4"}, "Choose a valid location."),
        ({"locationId": 0}, "Choose a valid location."),
    ],
)
def test_invalid_values_have_messages_naming_the_field(
    data: Dict[str, Any], message: str
) -> None:
    """Every message names its field, as it's shown to the user on its own."""
    with pytest.raises(ValidationError) as error:
        _load(data)

    assert first_error_message(error.value.messages) == message


def test_first_error_message_finds_nested_messages() -> None:
    """Messages in nested schemas and list items are found."""
    messages = {"components": {0: {"role": ["Unknown component role."]}}}

    assert first_error_message(messages) == "Unknown component role."
    assert first_error_message({}) == "Check the values and try again."


def test_load_or_raise_uses_the_services_error() -> None:
    """Values loaded outside a request raise the service's own error."""
    with pytest.raises(ExampleError, match="Notes must be text."):
        load_or_raise(ExampleSchema(), {"notes": 1}, ExampleError)

    assert load_or_raise(ExampleSchema(), {"notes": "ok"}, ExampleError) == {
        "notes": "ok"
    }


def test_validation_errors_are_400s_with_a_message(client: FlaskClient) -> None:
    """The front end shows `message`, so it's the first field's message."""
    login(client)

    response = client.post(SEARCH_URL, json={"dateFrom": "yesterday"})

    assert response.status_code == 400
    assert response.json["message"] == "The start date must be a date (YYYY-MM-DD)."
    assert response.json["detail"]["json"]["dateFrom"]


def test_bodies_that_are_not_objects_are_refused(client: FlaskClient) -> None:
    """A JSON list or string where an object is expected is a 400 with a message."""
    login(client)

    for body in (["keyword"], "keyword"):
        response = client.post(SEARCH_URL, json=body)

        assert response.status_code == 400
        assert response.json["message"] == "Send the values as a JSON object."


def test_api_writes_must_be_json(client: FlaskClient) -> None:
    """Form posts are refused before the route runs (the API's CSRF protection)."""
    login(client)

    response = client.post(SEARCH_URL, data={"keyword": "x"})

    assert response.status_code == 415
    assert response.json["message"] == "Send the request as JSON."


def test_dates_load_as_dates(client: FlaskClient) -> None:
    """A valid search gets past the schema (and finds nothing in 1990)."""
    login(client)

    response = client.post(
        SEARCH_URL, json={"dateFrom": "1990-01-01", "dateTo": "1990-01-02"}
    )

    assert response.status_code == 200
    assert response.json["results"] == []

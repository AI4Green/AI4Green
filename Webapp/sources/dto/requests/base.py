"""
Shared pieces for the JSON API's request schemas.

A request schema describes what a route accepts. APIFlask loads the body with it
(`@bp.input(...)`) before the view runs, so the view only sees values of the right
type and in range, keyed by the model's column names. Rules that need the database
or the reaction (e.g. "this component is in the reaction table") stay in the services.

The first error message is shown to the user as it is (see blueprints/api/errors.py),
so every field is built with messages that name it.
"""

from decimal import Decimal
from enum import Enum
from typing import Any, Callable, Dict, List, Optional, Type

from apiflask import Schema, fields, validators
from marshmallow import EXCLUDE, ValidationError, pre_load

MAX_LIST_ITEMS = 20
# shown if a message can't be found in a ValidationError, which shouldn't happen
FALLBACK_MESSAGE = "Check the values and try again."


class RequestSchema(Schema):
    """
    Base for request schemas.

    Unknown keys are dropped rather than refused, so a client can send back an
    object it was given. Blank strings mean "not set" in every field but text.
    Fields have no defaults: a key that isn't sent is left out of the loaded data,
    which is how partial updates ("only the keys sent are changed") work.
    """

    class Meta:
        unknown = EXCLUDE

    error_messages = {"type": "Send the values as a JSON object."}

    @pre_load
    def blank_strings_to_none(self, data: Any, **kwargs: Any) -> Any:
        """
        Turns blank strings into None, except in text fields.

        Args:
            data: The submitted values.

        Returns:
            The values, with blanks as None.
        """
        if not isinstance(data, dict):
            return data
        text_keys = {
            field.data_key or name
            for name, field in self.load_fields.items()
            if isinstance(field, fields.String)
        }
        return {
            key: (
                None
                if key not in text_keys and isinstance(value, str) and not value.strip()
                else value
            )
            for key, value in data.items()
        }


class ApplyTemplateSchema(RequestSchema):
    """
    POST .../apply-template, for methods and workups. The id isn't type-checked
    here: anything that isn't one of the workbook's templates is a 404, as for an
    unknown id.
    """

    template_id = fields.Raw(allow_none=True, data_key="templateId")


class Text(fields.String):
    """
    Text, trimmed. None loads as "", or as None (with blank text) if the field is
    made with blank_as_none=True.
    """

    def __init__(self, blank_as_none: bool = False, **kwargs: Any) -> None:
        super().__init__(**kwargs)
        self.blank_as_none = blank_as_none

    def deserialize(self, value: Any, *args: Any, **kwargs: Any) -> Any:
        """
        Loads None as "" before the usual string checks, or skips the checks and
        loads None for blank text if blank_as_none.
        """
        is_blank = value is None or (isinstance(value, str) and not value.strip())
        if is_blank and self.blank_as_none:
            return None
        return super().deserialize("" if value is None else value, *args, **kwargs)

    def _deserialize(self, value: Any, attr: Any, data: Any, **kwargs: Any) -> str:
        """Trims the text."""
        return super()._deserialize(value, attr, data, **kwargs).strip()


class StrictDecimal(fields.Decimal):
    """A Decimal field that only takes JSON numbers, not numbers written as text."""

    def _validated(self, value: Any) -> Any:
        """Refuses strings before the usual number checks."""
        if isinstance(value, str):
            raise self.make_error("invalid", input=value)
        return super()._validated(value)


class Flag(fields.Boolean):
    """A strict true/false value: only JSON true and false. None loads as False."""

    def __init__(self, label: str, **kwargs: Any) -> None:
        message = f"{label} must be true or false."
        super().__init__(
            truthy={True},
            falsy={False},
            error_messages={"invalid": message, "required": message},
            **kwargs,
        )

    def deserialize(self, value: Any, *args: Any, **kwargs: Any) -> Any:
        """Loads None as False."""
        return super().deserialize(False if value is None else value, *args, **kwargs)


class ChoiceList(fields.List):
    """
    A list of an enum's values, without repeats, loaded as the values (strings) in
    the order given. None loads as an empty list.
    """

    def __init__(self, enum_class: Type[Enum], label: str, **kwargs: Any) -> None:
        super().__init__(
            choice(enum_class, label),
            validate=validators.Length(
                max=MAX_LIST_ITEMS,
                error=f"{label} can have at most {MAX_LIST_ITEMS} items.",
            ),
            error_messages={"invalid": f"{label} must be a list."},
            **kwargs,
        )

    def deserialize(self, value: Any, *args: Any, **kwargs: Any) -> Any:
        """Loads None as an empty list."""
        return super().deserialize([] if value is None else value, *args, **kwargs)

    def _deserialize(
        self, value: Any, attr: Any, data: Any, **kwargs: Any
    ) -> List[str]:
        """Drops blanks and repeats, and returns the members' values."""
        members = super()._deserialize(value, attr, data, **kwargs)
        return list(dict.fromkeys(member.value for member in members if member))


def choice(enum_class: Type[Enum], label: str, **kwargs: Any) -> fields.Enum:
    """
    An optional enum value, sent as the member's value (e.g. "OIL_BATH").

    Args:
        enum_class: The enum.
        label: The field's name in messages, e.g. "Vessel type".
        **kwargs: Passed to the field, e.g. data_key.

    Returns:
        The field. It loads the enum member, or None.
    """
    return fields.Enum(
        enum_class,
        by_value=True,
        allow_none=True,
        error_messages={
            "unknown": f"Unknown {label.lower()}.",
            "required": f"Choose a {label.lower()}.",
        },
        **kwargs,
    )


def number(
    label: str,
    minimum: float,
    maximum: float,
    places: int = 2,
    unit: str = "",
    above_minimum: bool = False,
    allow_text: bool = True,
    **kwargs: Any,
) -> fields.Decimal:
    """
    An optional number within a range, rounded to a number of decimal places.

    Args:
        label: The field's name in messages, e.g. "Temperature".
        minimum: The smallest value allowed.
        maximum: The largest value allowed.
        places: Decimal places to keep.
        unit: The unit, for the range message.
        above_minimum: Whether the value must be more than the minimum, rather
            than at least the minimum (e.g. a volume can't be 0).
        allow_text: Whether a number written as text (e.g. "12.5") is accepted,
            as a form input might send it.
        **kwargs: Passed to the field, e.g. data_key or required.

    Returns:
        The field. It loads a Decimal, or None.
    """
    suffix = f" {unit}" if unit else ""
    range_message = (
        f"{label} must be more than {minimum:g} and at most {maximum:g}{suffix}."
        if above_minimum
        else f"{label} must be between {minimum:g} and {maximum:g}{suffix}."
    )
    field_class = fields.Decimal if allow_text else StrictDecimal
    return field_class(
        places=places,
        allow_nan=False,
        allow_none=True,
        validate=validators.Range(
            min=Decimal(str(minimum)),
            max=Decimal(str(maximum)),
            min_inclusive=not above_minimum,
            error=range_message,
        ),
        error_messages={
            "invalid": f"{label} must be a number.",
            "special": f"{label} must be a number.",
            "required": f"Enter a {label.lower()}.",
        },
        **kwargs,
    )


def whole_number(
    label: str, maximum: int, minimum: int = 0, **kwargs: Any
) -> fields.Integer:
    """
    An optional whole number within a range.

    Args:
        label: The field's name in messages, e.g. "Stirring speed".
        maximum: The largest value allowed.
        minimum: The smallest value allowed.
        **kwargs: Passed to the field, e.g. data_key or required.

    Returns:
        The field. It loads an int, or None.
    """
    return fields.Integer(
        allow_none=True,
        validate=validators.Range(
            min=minimum,
            max=maximum,
            error=f"{label} must be between {minimum} and {maximum}.",
        ),
        error_messages={
            "invalid": f"{label} must be a whole number.",
            "required": f"{label} is required.",
        },
        **kwargs,
    )


def text(
    label: str,
    max_length: int,
    required_message: Optional[str] = None,
    blank_as_none: bool = False,
    validate: Optional[List[Callable[[Any], Any]]] = None,
    **kwargs: Any,
) -> Text:
    """
    Text, trimmed, up to a length.

    Args:
        label: The field's name in messages, e.g. "Notes".
        max_length: The most characters allowed.
        required_message: If given, the text must be sent and not blank, and this
            is the message when it isn't.
        blank_as_none: Load blank text and None as None rather than "".
        validate: More checks on the text, e.g. a format.
        **kwargs: Passed to the field, e.g. data_key.

    Returns:
        The field. It loads a string ("" or None when blank).
    """
    checks = [
        validators.Length(
            max=max_length, error=f"{label} must be at most {max_length} characters."
        )
    ]
    if required_message is not None:
        checks.append(validators.Length(min=1, error=required_message))
    checks.extend(validate or [])
    return Text(
        blank_as_none=blank_as_none,
        required=required_message is not None,
        validate=checks,
        error_messages={
            "invalid": f"{label} must be text.",
            "required": required_message or f"{label} is required.",
        },
        **kwargs,
    )


def date(label: str, **kwargs: Any) -> fields.Date:
    """
    An optional YYYY-MM-DD date.

    Args:
        label: The field's name in messages, e.g. "Expiry date".
        **kwargs: Passed to the field, e.g. data_key.

    Returns:
        The field. It loads a date, or None.
    """
    message = f"{label} must be a date (YYYY-MM-DD)."
    return fields.Date(
        allow_none=True,
        error_messages={"invalid": message, "format": message},
        **kwargs,
    )


def record_id(label: str, **kwargs: Any) -> fields.Integer:
    """
    The id of a record, e.g. a location, sent as a JSON number.

    Args:
        label: What the id is for, in messages, e.g. "Location".
        **kwargs: Passed to the field, e.g. data_key or required.

    Returns:
        The field. It loads a positive int, or None.
    """
    message = f"Choose a valid {label.lower()}."
    return fields.Integer(
        strict=True,
        allow_none=True,
        validate=validators.Range(min=1, error=message),
        error_messages={"invalid": message, "required": message, "null": message},
        **kwargs,
    )


def ids(label: str, max_items: int, **kwargs: Any) -> fields.List:
    """
    A list of record ids, e.g. every step of a workup in a new order.

    Args:
        label: The field's name in messages, e.g. "Addition ids".
        max_items: The most ids allowed.
        **kwargs: Passed to the field, e.g. data_key.

    Returns:
        The field. It loads a list of ints.
    """
    return fields.List(
        fields.Integer(
            strict=True, error_messages={"invalid": f"{label} must be whole numbers."}
        ),
        required=True,
        validate=validators.Length(
            max=max_items, error=f"Send at most {max_items} {label.lower()}."
        ),
        error_messages={
            "invalid": f"{label} must be a list.",
            "required": f"Send the {label.lower()}.",
        },
        **kwargs,
    )


def first_error_message(messages: Any) -> str:
    """
    The first message in a marshmallow error structure, for showing to the user.

    Marshmallow keys messages by field, with lists of messages for a field and
    nested dicts for nested schemas and list items (keyed by index).

    Args:
        messages: ValidationError.messages, or part of it.

    Returns:
        The first message found, or a general one if there are none.
    """
    if isinstance(messages, str):
        return messages
    if isinstance(messages, dict):
        values = list(messages.values())
    elif isinstance(messages, (list, tuple)):
        values = list(messages)
    else:
        return FALLBACK_MESSAGE
    for value in values:
        message = first_error_message(value)
        if message != FALLBACK_MESSAGE:
            return message
    return FALLBACK_MESSAGE


def load_or_raise(
    schema: Schema, data: Any, error_class: Type[Exception]
) -> Dict[str, Any]:
    """
    Loads data with a schema outside a request, e.g. values stored in a template,
    raising a service's own validation error instead of marshmallow's.

    Args:
        schema: The schema instance.
        data: The values to load.
        error_class: The exception to raise, with the first message.

    Returns:
        The loaded values.

    Raises:
        error_class: If the values are invalid.
    """
    try:
        return schema.load(data)
    except ValidationError as error:
        raise error_class(first_error_message(error.messages)) from error

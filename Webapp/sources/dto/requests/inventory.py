"""
Request schemas for the inventory API (/api/inventory, see services.inventory and
services.cheminventory). The CSV import loads each row with the same schemas.

Numbers must be JSON numbers here, not text. Optional text loads as None when it's
blank, as the inventory's columns store it.
"""

import re
from decimal import Decimal
from typing import Any, Dict

from apiflask import fields, validators
from marshmallow import ValidationError, validates_schema

from .base import Flag, RequestSchema, date, number, record_id, text

ALLOWED_UNITS = ("mg", "g", "kg", "µL", "mL", "L")
# the largest value a Numeric(12, 4) column holds
MAX_QUANTITY = Decimal("99999999.9999")
QUANTITY_PLACES = 4
NOTES_MAX_LENGTH = 500
LOCATION_NAME_MAX_LENGTH = 100
LOCATION_DESCRIPTION_MAX_LENGTH = 255
# CAS registry numbers: 2-7 digits (no leading zero), 2 digits, 1 check digit, as
# the reaction table and the client's CAS_PATTERN (components/inventory/utils.jsx)
CAS_PATTERN = re.compile(r"[1-9]\d{1,6}-\d{2}-\d", re.ASCII)
CAS_MESSAGE = "Enter a CAS number like 67-64-1."
COMPOUND_SOURCES = ("compound", "novel")
# ChemInventory searches and tokens
CHEMINVENTORY_SEARCH_TYPES = ("cas", "name")
MIN_NAME_LENGTH = 2
MAX_NAME_QUERY_LENGTH = 100
MAX_TOKEN_LENGTH = 512


def cas_number() -> validators.Regexp:
    """
    Checks text is a whole CAS number (Regexp only anchors the start, so \\Z
    makes it a full match).

    Returns:
        The validator.
    """
    return validators.Regexp(
        rf"{CAS_PATTERN.pattern}\Z", flags=re.ASCII, error=CAS_MESSAGE
    )


def quantity(above_zero: bool, **kwargs: Any) -> fields.Decimal:
    """
    A container's quantity, as the database stores it (4 decimal places).

    Args:
        above_zero: Whether 0 is refused (a new container) or allowed (a
            measured quantity).
        **kwargs: Passed to the field.

    Returns:
        The field. It loads a Decimal.
    """
    return number(
        "Quantity",
        0,
        float(MAX_QUANTITY),
        places=QUANTITY_PLACES,
        above_minimum=above_zero,
        allow_text=False,
        required=True,
        **kwargs,
    )


def optional_positive(label: str, maximum: float, **kwargs: Any) -> fields.Decimal:
    """
    An optional number above zero, e.g. a novel compound's density.

    Args:
        label: The field's name in messages.
        maximum: The largest value allowed.
        **kwargs: Passed to the field, e.g. data_key.

    Returns:
        The field. It loads a Decimal, or None.
    """
    return number(
        label, 0, maximum, places=4, above_minimum=True, allow_text=False, **kwargs
    )


class StructureSearchSchema(RequestSchema):
    """
    POST .../structure-search. The SMILES and mode are read by
    services.structure_search, which the reaction search shares.
    """

    smiles = fields.Raw(allow_none=True)
    mode = fields.Raw(allow_none=True)


class CompoundReferenceSchema(RequestSchema):
    """A compound from the lookup: `source` is "compound" or "novel"."""

    source = fields.String(
        required=True,
        validate=validators.OneOf(COMPOUND_SOURCES, error="Choose a compound."),
        error_messages={
            "required": "Choose a compound.",
            "invalid": "Choose a compound.",
        },
    )
    id = record_id("Compound", required=True)


class NewItemSchema(RequestSchema):
    """
    POST .../items: a new container of a compound, given either as
    `workgroupCompoundId` or as `compound` from the lookup.
    """

    workgroup_compound_id = record_id("Compound", data_key="workgroupCompoundId")
    compound = fields.Nested(
        CompoundReferenceSchema,
        allow_none=True,
        error_messages={"type": "Choose a compound."},
    )
    location_id = record_id("Location", required=True, data_key="locationId")
    quantity = quantity(above_zero=True)
    unit = fields.String(
        required=True,
        validate=validators.OneOf(
            ALLOWED_UNITS, error=f"Unit must be one of {', '.join(ALLOWED_UNITS)}."
        ),
        error_messages={
            "required": "Choose a unit.",
            "null": "Choose a unit.",
            "invalid": "Choose a unit.",
        },
    )
    supplier = text("Supplier", 255, blank_as_none=True)
    lot_number = text("Lot number", 100, blank_as_none=True, data_key="lotNumber")
    purity = text("Purity", 50, blank_as_none=True)
    barcode = text("Barcode", 100, blank_as_none=True)
    date_received = date("Date received", data_key="dateReceived")
    expiry_date = date("Expiry date", data_key="expiryDate")

    @validates_schema
    def check_one_compound(self, data: Dict[str, Any], **kwargs: Any) -> None:
        """
        Checks exactly one of `workgroupCompoundId` and `compound` is given.

        Args:
            data: The loaded values.

        Raises:
            ValidationError: If neither or both are given.
        """
        has_workgroup_compound = data.get("workgroup_compound_id") is not None
        has_compound = data.get("compound") is not None
        if has_workgroup_compound == has_compound:
            raise ValidationError("Choose a compound.")


class AdjustItemSchema(RequestSchema):
    """POST .../items/<id>/adjust: the measured quantity."""

    quantity = quantity(above_zero=False)
    notes = text("Notes", NOTES_MAX_LENGTH, blank_as_none=True)


class MoveItemSchema(RequestSchema):
    """POST .../items/<id>/move."""

    location_id = record_id("Location", required=True, data_key="locationId")


class DisposeItemSchema(RequestSchema):
    """POST .../items/<id>/dispose, with an optional reason."""

    notes = text("Reason", NOTES_MAX_LENGTH, blank_as_none=True)


class LocationSchema(RequestSchema):
    """POST .../locations and PUT .../locations/<id>."""

    name = text("Name", LOCATION_NAME_MAX_LENGTH, required_message="Enter a name.")
    description = text(
        "Description", LOCATION_DESCRIPTION_MAX_LENGTH, blank_as_none=True
    )


class LocationArchivedSchema(RequestSchema):
    """PATCH .../locations/<id>: archive or restore."""

    is_archived = Flag("isArchived", required=True, data_key="isArchived")


class NovelCompoundSchema(RequestSchema):
    """
    POST .../novel-compounds. The values are checked again, with the database, by
    the reaction table's novel compound code (services.novel_compound).
    """

    workbook_id = record_id("Workbook", required=True, data_key="workbookId")
    name = text("Name", 200, required_message="Enter a name.")
    cas = text(
        "CAS number",
        20,
        blank_as_none=True,
        validate=[cas_number()],
    )
    smiles = text("SMILES", 1000, blank_as_none=True)
    mol_weight = optional_positive("Molecular weight", 100000, data_key="molWeight")
    density = optional_positive("Density", 100)
    concentration = optional_positive("Concentration", 1000)
    hazard_codes = text("Hazard codes", 500, blank_as_none=True, data_key="hazardCodes")


class ChemInventorySearchSchema(RequestSchema):
    """POST .../cheminventory/search: by CAS number or name."""

    type = fields.String(
        required=True,
        validate=validators.OneOf(
            CHEMINVENTORY_SEARCH_TYPES, error="Choose to search by CAS number or name."
        ),
        error_messages={
            "required": "Choose to search by CAS number or name.",
            "null": "Choose to search by CAS number or name.",
            "invalid": "Choose to search by CAS number or name.",
        },
    )
    query = text("The search", MAX_NAME_QUERY_LENGTH)

    @validates_schema
    def check_query(self, data: Dict[str, Any], **kwargs: Any) -> None:
        """
        Checks the query suits the search type: a CAS number, or a name of a
        sensible length.

        Args:
            data: The loaded values.

        Raises:
            ValidationError: If the query doesn't suit the type.
        """
        query = data.get("query", "")
        if data.get("type") == "cas":
            cas_number()(query)
        elif len(query) < MIN_NAME_LENGTH:
            raise ValidationError(
                f"Enter a name of {MIN_NAME_LENGTH} to {MAX_NAME_QUERY_LENGTH} characters."
            )


class ChemInventoryTokenSchema(RequestSchema):
    """PUT .../cheminventory/connection: an API token, checked with ChemInventory."""

    token = text(
        "The API token",
        MAX_TOKEN_LENGTH,
        required_message="Enter an API token.",
        validate=[
            validators.Regexp(r"\S+\Z", error="That doesn't look like an API token.")
        ],
    )

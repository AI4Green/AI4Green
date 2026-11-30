"""
Request schemas for the reaction search API (/api/search, see
services.reaction_search). The drawn structure's SMILES and mode are read by
services.structure_search, which also needs RDKit.
"""

from typing import Any, Dict

from apiflask import fields, validators
from marshmallow import ValidationError, validates_schema

from .base import RequestSchema, date, text

# The parts of a reaction a structure can be matched against
ROLES = ("reactant", "reagent", "solvent", "product")
MAX_TEXT_FILTER_LENGTH = 200
ROLES_MESSAGE = (
    "Choose where to match the structure: reactants, reagents, solvents or products."
)


class StructureSchema(RequestSchema):
    """A drawn structure: `{smiles, mode: "exact" | "substructure", roles}`."""

    smiles = fields.Raw(allow_none=True)
    mode = fields.Raw(allow_none=True)
    roles = fields.List(
        fields.String(
            validate=validators.OneOf(ROLES, error=ROLES_MESSAGE),
            error_messages={"invalid": ROLES_MESSAGE},
        ),
        allow_none=True,
        validate=validators.Length(
            min=1, error="Choose at least one place to match the structure."
        ),
        error_messages={"invalid": ROLES_MESSAGE},
    )


class ReactionSearchSchema(RequestSchema):
    """
    POST /api/search/reactions. Every field is optional, but at least one search
    term (keyword, reagent, date or structure) is needed.
    """

    workgroup = text("Workgroup", MAX_TEXT_FILTER_LENGTH, blank_as_none=True)
    workbook = text("Workbook", MAX_TEXT_FILTER_LENGTH, blank_as_none=True)
    keyword = text("The keyword", MAX_TEXT_FILTER_LENGTH, blank_as_none=True)
    reagent = text("The reagent name", MAX_TEXT_FILTER_LENGTH, blank_as_none=True)
    date_from = date("The start date", data_key="dateFrom")
    date_to = date("The end date", data_key="dateTo")
    structure = fields.Nested(
        StructureSchema,
        allow_none=True,
        error_messages={"type": "The structure is invalid."},
    )

    @validates_schema
    def check_search(self, data: Dict[str, Any], **kwargs: Any) -> None:
        """
        Checks the filters make sense together and something is searched for.

        Args:
            data: The loaded values.

        Raises:
            ValidationError: If a workbook is chosen without its workgroup, the
                dates are the wrong way round, or there's no search term.
        """
        if data.get("workbook") and not data.get("workgroup"):
            raise ValidationError("Choose a workgroup to pick a workbook.")
        date_from, date_to = data.get("date_from"), data.get("date_to")
        if date_from and date_to and date_from > date_to:
            raise ValidationError("The start date must be on or before the end date.")
        search_terms = ("keyword", "reagent", "date_from", "date_to")
        has_structure = data.get("structure") is not None
        if not has_structure and not any(data.get(term) for term in search_terms):
            raise ValidationError(
                "Enter a keyword, reagent, date or structure to search for."
            )

"""
Request schemas for the workups API (/api/workups, see services.workup).

These check the shape of each request. A step's settings, temperature and materials
depend on its step type, so services.workup_steps checks those against the step
definitions.
"""

from apiflask import fields, validators
from sources.models import WorkupCategory, WorkupStepType

from .base import RequestSchema, choice, ids, text

NAME_MAX_LENGTH = 200
DESCRIPTION_MAX_LENGTH = 2000
NOTES_MAX_LENGTH = 5000
MAX_MATERIALS_PER_STEP = 30
MAX_STEPS = 100


def category() -> fields.Enum:
    """
    The workup category a request is about.

    Returns:
        The field. It loads the WorkupCategory member.
    """
    return choice(WorkupCategory, "Workup category", required=True)


class CategoryQuerySchema(RequestSchema):
    """`?category=WORKUP|PURIFICATION`, required."""

    category = category()


class OptionalCategoryQuerySchema(RequestSchema):
    """`?category=WORKUP|PURIFICATION`, to filter by."""

    category = choice(WorkupCategory, "Workup category")


class NewStepSchema(RequestSchema):
    """POST .../steps: an empty step of a type."""

    category = category()
    step_type = choice(WorkupStepType, "Step type", required=True, data_key="stepType")


class StepOrderSchema(RequestSchema):
    """PUT .../steps/order: every step id of a category, in the new order."""

    category = category()
    step_ids = ids("Step ids", MAX_STEPS, data_key="stepIds")


class StepSchema(RequestSchema):
    """
    PUT .../steps/<id>: a step's values, replacing what was there. `data`,
    `temperature` and each material are checked against the step type by
    services.workup_steps.
    """

    data = fields.Dict(
        allow_none=True,
        error_messages={"invalid": "Step values must be a JSON object."},
    )
    notes = text("Notes", NOTES_MAX_LENGTH)
    temperature = fields.Raw(allow_none=True)
    materials = fields.List(
        fields.Dict(error_messages={"invalid": "Each material must be a JSON object."}),
        allow_none=True,
        validate=validators.Length(
            max=MAX_MATERIALS_PER_STEP,
            error=f"A step can have at most {MAX_MATERIALS_PER_STEP} materials.",
        ),
        error_messages={"invalid": "Materials must be a list."},
    )


class SaveTemplateSchema(RequestSchema):
    """POST .../templates: save a category's steps as a workbook template."""

    category = category()
    name = text(
        "Template names", NAME_MAX_LENGTH, required_message="A template needs a name."
    )
    description = text("Descriptions", DESCRIPTION_MAX_LENGTH)

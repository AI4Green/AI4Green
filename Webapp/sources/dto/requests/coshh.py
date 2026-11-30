"""
Request schemas for the COSHH template builder and forms: /api/templates,
/api/sections and /api/template-instances.

Saving a form's field values is a multipart upload (with files), so it isn't
loaded with a schema.
"""

from typing import Any

from apiflask import fields, validators

from .base import Flag, RequestSchema, record_id, text, whole_number

TEMPLATE_TYPES = ("COSHH",)
NAME_MAX_LENGTH = 200
DESCRIPTION_MAX_LENGTH = 2000
MAX_SORT_ORDER = 10_000
MAX_SECTIONS = 100


def template_type(label: str = "template type", **kwargs: Any) -> fields.String:
    """
    A template type; only COSHH templates can be made through the API.

    Args:
        label: What the type is, in the message, e.g. "instance type".
        **kwargs: Passed to the field, e.g. data_key.

    Returns:
        The field. It loads the type's name.
    """
    message = f"Unknown {label}."
    return fields.String(
        required=True,
        validate=validators.OneOf(TEMPLATE_TYPES, error=message),
        error_messages={"required": message, "null": message, "invalid": message},
        **kwargs,
    )


def sort_order() -> fields.Integer:
    """
    A position in a list of sections or fields.

    Returns:
        The field. It loads an int, or None.
    """
    return whole_number("Sort order", MAX_SORT_ORDER, data_key="sortOrder")


class TemplateTypeQuerySchema(RequestSchema):
    """GET /api/templates/?template_type=COSHH."""

    template_type = template_type()


class InstanceTypeQuerySchema(RequestSchema):
    """GET /api/template-instances/?instance_type=COSHH."""

    instance_type = template_type(label="instance type")


class TemplateSchema(RequestSchema):
    """PUT /api/templates/<id>: rename a template or change its description."""

    name = text(
        "Template names", NAME_MAX_LENGTH, required_message="A template needs a name."
    )
    description = text("Descriptions", DESCRIPTION_MAX_LENGTH)


class NewTemplateSchema(TemplateSchema):
    """POST /api/templates/: an empty template of a type."""

    template_type = template_type(data_key="templateType")


class NewSectionSchema(RequestSchema):
    """POST /api/sections/: add a section to a template."""

    template_id = record_id("Template", required=True, data_key="templateId")
    name = text("Section names", NAME_MAX_LENGTH)
    sort_order = sort_order()


class SectionSchema(RequestSchema):
    """A section in PUT /api/sections/; without an id, a new section."""

    id = record_id("Section")
    name = text(
        "Section names", NAME_MAX_LENGTH, required_message="Give each section a name."
    )
    sort_order = sort_order()


class SectionsSchema(RequestSchema):
    """PUT /api/sections/: rename and reorder a template's sections."""

    template_id = record_id("Template", required=True, data_key="templateId")
    sections = fields.List(
        fields.Nested(SectionSchema),
        validate=validators.Length(
            max=MAX_SECTIONS,
            error=f"A template can have at most {MAX_SECTIONS} sections.",
        ),
        error_messages={"invalid": "Send the sections as a list."},
    )


class FieldSchema(RequestSchema):
    """
    A field in POST /api/sections/<id>/fields, which takes a list of them (load
    with many=True); without an id, a new field.
    """

    id = record_id("Field")
    name = text(
        "Field names", NAME_MAX_LENGTH, required_message="Give each field a name."
    )
    sort_order = sort_order()
    input_type_id = record_id("Input type", required=True, data_key="inputType")
    mandatory = Flag("Mandatory")


class NewInstanceSchema(RequestSchema):
    """
    POST /api/template-instances/: a COSHH form from a template, for a reaction
    (origin "reactionConstructor", with its names) or standalone.
    """

    template_type = template_type(data_key="templateType")
    template_id = record_id("Template", required=True, data_key="templateId")
    origin = fields.String(allow_none=True)
    workgroup_name = text("Workgroup", NAME_MAX_LENGTH, data_key="workgroupName")
    workbook_name = text("Workbook", NAME_MAX_LENGTH, data_key="workbookName")
    reaction_id = text("Reaction ID", NAME_MAX_LENGTH, data_key="reactionId")

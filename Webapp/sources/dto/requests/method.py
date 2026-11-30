"""
Request schemas for the reaction methods API (/api/methods, see
services.reaction_method). Keys are the camelCase names the front end uses; values
load under the model's column names.
"""

from apiflask import fields, validators
from sources.models import (
    AdditionDevice,
    AdditionForm,
    AdditionSpeed,
    Atmosphere,
    EnvironmentType,
    MethodComponentRole,
    PressureControl,
    StirringMethod,
    StirringRate,
    TemperatureControl,
    VesselAttachment,
    VesselMaterial,
    VesselPreparation,
    VesselType,
)

from .base import (
    ChoiceList,
    Flag,
    RequestSchema,
    choice,
    ids,
    number,
    text,
    whole_number,
)

NOTES_MAX_LENGTH = 5000
NAME_MAX_LENGTH = 200
TEMPLATE_DESCRIPTION_MAX_LENGTH = 2000
MAX_ADDITIONS = 50
MAX_COMPONENTS_PER_ADDITION = 10
LOWEST_TEMPERATURE = -273.15
HIGHEST_TEMPERATURE = 1000
# a year, in minutes: far longer than any reaction step
MAX_MINUTES = 525600


class SetupSchema(RequestSchema):
    """The vessel and environment (ORD ReactionSetup)."""

    vessel_type = choice(VesselType, "Vessel type", data_key="vesselType")
    vessel_material = choice(
        VesselMaterial, "Vessel material", data_key="vesselMaterial"
    )
    vessel_volume_ml = number(
        "Vessel volume",
        0,
        1_000_000,
        unit="mL",
        above_minimum=True,
        data_key="vesselVolumeMl",
    )
    vessel_preparations = ChoiceList(
        VesselPreparation, "Vessel preparations", data_key="vesselPreparations"
    )
    vessel_attachments = ChoiceList(
        VesselAttachment, "Vessel attachments", data_key="vesselAttachments"
    )
    environment = choice(EnvironmentType, "Environment")


class ConditionsSchema(RequestSchema):
    """Temperature, pressure, stirring and time (ORD ReactionConditions)."""

    temperature_control = choice(
        TemperatureControl, "Temperature control", data_key="temperatureControl"
    )
    temperature_c = number(
        "Temperature",
        LOWEST_TEMPERATURE,
        HIGHEST_TEMPERATURE,
        unit="°C",
        data_key="temperatureC",
    )
    pressure_control = choice(
        PressureControl, "Pressure control", data_key="pressureControl"
    )
    atmosphere = choice(Atmosphere, "Atmosphere")
    pressure_bar = number(
        "Pressure", 0, 10_000, places=3, unit="bar", data_key="pressureBar"
    )
    stirring_method = choice(
        StirringMethod, "Stirring method", data_key="stirringMethod"
    )
    stirring_rate = choice(StirringRate, "Stirring rate", data_key="stirringRate")
    stirring_rpm = whole_number("Stirring speed", 100_000, data_key="stirringRpm")
    reflux = Flag("Reflux")
    reaction_time_min = number(
        "Reaction time", 0, MAX_MINUTES, unit="min", data_key="reactionTimeMin"
    )
    details = text("Details", NOTES_MAX_LENGTH)


class SetupConditionsSchema(RequestSchema):
    """PUT .../setup: either part may be left out; only the keys sent are changed."""

    setup = fields.Nested(SetupSchema, allow_none=True)
    conditions = fields.Nested(ConditionsSchema, allow_none=True)


class ComponentReferenceSchema(RequestSchema):
    """A reaction table component, by role and key (see reaction_method_components)."""

    role = choice(MethodComponentRole, "Component role", required=True)
    key = fields.String(
        required=True,
        validate=validators.Length(min=1, max=NAME_MAX_LENGTH),
        error_messages={"required": "Choose what is added."},
    )


def component_references(required: bool) -> fields.List:
    """
    The components of an addition: at least one, all from the reaction table.

    Args:
        required: Whether the list must be sent.

    Returns:
        The field. It loads a list of {"role", "key"}.
    """
    return fields.List(
        fields.Nested(ComponentReferenceSchema),
        required=required,
        validate=validators.Length(
            min=1,
            max=MAX_COMPONENTS_PER_ADDITION,
            error=f"Choose between 1 and {MAX_COMPONENTS_PER_ADDITION} components.",
        ),
        error_messages={
            "invalid": "Choose what is added.",
            "required": "Choose what is added.",
            "null": "Choose what is added.",
        },
    )


class NewAdditionSchema(RequestSchema):
    """POST .../additions."""

    components = component_references(required=True)


class AdditionSchema(RequestSchema):
    """
    An addition's values (ORD ReactionInput). Used for PUT .../additions/<id>, where
    only the keys sent are changed, and for the additions of a template being applied.
    `components` and `solution_solvent_key` are checked against the reaction table
    by the service.
    """

    with_previous = Flag("With previous", data_key="withPrevious")
    form = choice(AdditionForm, "Form")
    speed = choice(AdditionSpeed, "Addition speed")
    device = choice(AdditionDevice, "Addition device")
    duration_min = number(
        "Addition time", 0, MAX_MINUTES, unit="min", data_key="durationMin"
    )
    temperature_c = number(
        "Addition temperature",
        LOWEST_TEMPERATURE,
        HIGHEST_TEMPERATURE,
        unit="°C",
        data_key="temperatureC",
    )
    hold_time_min = number(
        "Stirring time", 0, MAX_MINUTES, unit="min", data_key="holdTimeMin"
    )
    concentration_m = number(
        "Concentration",
        0,
        1000,
        places=4,
        unit="M",
        above_minimum=True,
        data_key="concentrationM",
    )
    solution_solvent_name = text(
        "Solvent name", NAME_MAX_LENGTH, data_key="solutionSolventName"
    )
    solution_solvent_key = fields.String(
        allow_none=True,
        validate=validators.Length(max=NAME_MAX_LENGTH),
        data_key="solutionSolventKey",
        error_messages={"invalid": "Choose a solvent from the reaction table."},
    )
    notes = text("Notes", NOTES_MAX_LENGTH)
    components = component_references(required=False)


class AdditionOrderSchema(RequestSchema):
    """PUT .../additions/order: every addition id, in the new order."""

    addition_ids = ids("Addition ids", MAX_ADDITIONS, data_key="additionIds")


class SaveTemplateSchema(RequestSchema):
    """POST .../templates: save the reaction's method as a workbook template."""

    name = text(
        "Template names", NAME_MAX_LENGTH, required_message="A template needs a name."
    )
    description = text("Descriptions", TEMPLATE_DESCRIPTION_MAX_LENGTH)

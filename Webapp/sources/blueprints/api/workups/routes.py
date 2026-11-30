"""
Workups API (/api/workups) for the workup and purification cards on the reaction page.

Reactions are identified by the names the page uses:
/api/workups/<workgroup>/<workbook>/<reaction code>.

Access:
- Workbook members can read a reaction's steps and the workbook's templates. Anyone
  else gets a 404, so the routes don't reveal which workbooks or reactions exist.
- Only the reaction's creator can change its steps, and only until the reaction is
  locked (403 otherwise).
- Only a template's creator can delete it (403 otherwise).
- Writes only accept JSON bodies (see blueprints/api/utils.py).

Errors are JSON (APIFlask) with a `message` the front end can show.
"""

from typing import Any, Dict, Tuple

from apiflask import abort
from flask import Response, jsonify, request
from flask_login import login_required
from sources import models, services
from sources.dto.requests.base import ApplyTemplateSchema
from sources.dto.requests.workup import (
    CategoryQuerySchema,
    NewStepSchema,
    OptionalCategoryQuerySchema,
    SaveTemplateSchema,
    StepOrderSchema,
    StepSchema,
)
from sources.extensions import db
from sources.services.inventory import InventoryValidationError
from sources.services.workup import WorkupNotFoundError
from sources.services.workup_steps import WorkupValidationError

from ..reaction_access import (
    can_edit,
    editable_reaction,
    member_reaction,
    member_workbook,
)
from . import workups_api_bp

LOCKED_MESSAGE = (
    "Only the reaction's creator can change its workup, "
    "and only before the reaction is locked."
)
REACTION_URL = "/<workgroup_name>/<workbook_name>/<reaction_id>"
TEMPLATES_URL = "/<workgroup_name>/<workbook_name>/templates"


@workups_api_bp.errorhandler(WorkupValidationError)
def _handle_validation_error(error: WorkupValidationError) -> Tuple[Response, int]:
    """
    Bad input from the client: discards any half-made changes and returns a 400
    with the service's message.

    Args:
        error: The validation error raised by a workup service.

    Returns:
        The JSON error response and its status code.
    """
    db.session.rollback()
    return jsonify({"message": str(error)}), 400


@workups_api_bp.errorhandler(WorkupNotFoundError)
def _handle_not_found(error: WorkupNotFoundError) -> Tuple[Response, int]:
    """
    An unknown step or template, or one in another reaction or workbook: discards
    any half-made changes and returns a 404.

    Args:
        error: The not-found error raised by a workup service.

    Returns:
        The JSON error response and its status code.
    """
    db.session.rollback()
    return jsonify({"message": "Not found."}), 404


def _editable_reaction(
    workgroup_name: str, workbook_name: str, reaction_id: str
) -> models.Reaction:
    """
    Gets a reaction whose workup the current user may change.

    Args:
        workgroup_name: The workgroup name from the URL.
        workbook_name: The workbook name from the URL.
        reaction_id: The reaction code from the URL.

    Returns:
        The reaction.
    """
    return editable_reaction(workgroup_name, workbook_name, reaction_id, LOCKED_MESSAGE)


def _steps_response(reaction: models.Reaction, category: models.WorkupCategory) -> Dict:
    """
    Builds the response for a category's steps.

    Args:
        reaction: The reaction.
        category: Workup or purification.

    Returns:
        The steps and whether the user may change them.
    """
    return {
        "category": category.value,
        "canEdit": can_edit(reaction),
        "steps": [
            step.to_dict() for step in services.workup.list_steps(reaction, category)
        ],
    }


# --- Steps --------------------------------------------------------------------


@workups_api_bp.route("/step-definitions", methods=["GET"])
@login_required
def get_step_definitions() -> Response:
    """Gets the fields each step type records, keyed by step type."""
    return jsonify(services.workup_steps.definitions_as_dict())


@workups_api_bp.route(REACTION_URL, methods=["GET"])
@login_required
@workups_api_bp.input(CategoryQuerySchema, location="query")
def get_steps(
    workgroup_name: str,
    workbook_name: str,
    reaction_id: str,
    query_data: Dict[str, Any],
) -> Response:
    """Gets a reaction's steps for one category (`?category=WORKUP|PURIFICATION`)."""
    reaction = member_reaction(workgroup_name, workbook_name, reaction_id)
    return jsonify(_steps_response(reaction, query_data["category"]))


@workups_api_bp.route(f"{REACTION_URL}/procedure-text", methods=["GET"])
@login_required
@workups_api_bp.input(CategoryQuerySchema, location="query")
def get_procedure_text(
    workgroup_name: str,
    workbook_name: str,
    reaction_id: str,
    query_data: Dict[str, Any],
) -> Response:
    """
    Gets a category's steps written out as experimental procedure text
    (`?category=WORKUP|PURIFICATION`).
    """
    reaction = member_reaction(workgroup_name, workbook_name, reaction_id)
    category = query_data["category"]
    steps = [step.to_dict() for step in services.workup.list_steps(reaction, category)]
    return jsonify({"text": services.procedure_text.workup_text(steps, category.value)})


@workups_api_bp.route(f"{REACTION_URL}/steps", methods=["POST"])
@login_required
@workups_api_bp.input(NewStepSchema)
def add_step(
    workgroup_name: str, workbook_name: str, reaction_id: str, json_data: Dict[str, Any]
) -> Response:
    """Adds an empty step (`{"category": ..., "stepType": ...}`) to the end."""
    reaction = _editable_reaction(workgroup_name, workbook_name, reaction_id)
    step = services.workup.add_step(
        reaction, json_data["category"], json_data["step_type"]
    )
    return jsonify(step.to_dict()), 201


@workups_api_bp.route(f"{REACTION_URL}/steps/order", methods=["PUT"])
@login_required
@workups_api_bp.input(StepOrderSchema)
def reorder_steps(
    workgroup_name: str, workbook_name: str, reaction_id: str, json_data: Dict[str, Any]
) -> Response:
    """Reorders a category's steps (`{"category": ..., "stepIds": [...]}`)."""
    reaction = _editable_reaction(workgroup_name, workbook_name, reaction_id)
    category = json_data["category"]
    services.workup.reorder_steps(reaction, category, json_data["step_ids"])
    return jsonify(_steps_response(reaction, category))


@workups_api_bp.route(f"{REACTION_URL}/steps/<int:step_id>", methods=["PUT"])
@login_required
@workups_api_bp.input(StepSchema)
def update_step(
    workgroup_name: str,
    workbook_name: str,
    reaction_id: str,
    step_id: int,
    json_data: Dict[str, Any],
) -> Response:
    """
    Saves a step, replacing its values:
    `{"data": {...}, "notes": ..., "temperature": ..., "materials": [...]}`.
    """
    reaction = _editable_reaction(workgroup_name, workbook_name, reaction_id)
    step = services.workup.get_step(reaction, step_id)
    step = services.workup.update_step(
        step,
        json_data.get("data"),
        json_data.get("notes", ""),
        json_data.get("temperature"),
        json_data.get("materials"),
    )
    return jsonify(step.to_dict())


@workups_api_bp.route(f"{REACTION_URL}/steps/<int:step_id>", methods=["DELETE"])
@login_required
def delete_step(
    workgroup_name: str, workbook_name: str, reaction_id: str, step_id: int
) -> Response:
    """
    Deletes a step. Takes no body: a cross-site DELETE needs a CORS preflight, which
    this app never allows, so another site can't send it.
    """
    reaction = _editable_reaction(workgroup_name, workbook_name, reaction_id)
    step = services.workup.get_step(reaction, step_id)
    services.workup.delete_step(step)
    return jsonify({"message": "Step deleted."})


@workups_api_bp.route(f"{REACTION_URL}/apply-template", methods=["POST"])
@login_required
@workups_api_bp.input(ApplyTemplateSchema)
def apply_template(
    workgroup_name: str, workbook_name: str, reaction_id: str, json_data: Dict[str, Any]
) -> Response:
    """Appends empty copies of a workbook template's steps (`{"templateId": ...}`)."""
    reaction = _editable_reaction(workgroup_name, workbook_name, reaction_id)
    try:
        template_id = int(json_data.get("template_id"))
    except (TypeError, ValueError):
        raise WorkupNotFoundError()
    template = services.workup.get_template(reaction.workbook, template_id)
    services.workup.apply_template(reaction, template)
    return jsonify(_steps_response(reaction, template.category))


@workups_api_bp.route(f"{REACTION_URL}/templates", methods=["POST"])
@login_required
@workups_api_bp.input(SaveTemplateSchema)
def save_as_template(
    workgroup_name: str, workbook_name: str, reaction_id: str, json_data: Dict[str, Any]
) -> Response:
    """
    Saves a category's step types and order as a workbook template
    (`{"category": ..., "name": ..., "description": ...}`). Any workbook member can
    save another member's workup as a template, since it copies no values.
    """
    reaction = member_reaction(workgroup_name, workbook_name, reaction_id)
    template = services.workup.save_as_template(
        reaction,
        json_data["category"],
        json_data["name"],
        json_data.get("description", ""),
    )
    return jsonify(template.to_dict()), 201


# --- Material lookups -----------------------------------------------------------


@workups_api_bp.route("/<workgroup_name>/<workbook_name>/solvents", methods=["GET"])
@login_required
def list_solvents(workgroup_name: str, workbook_name: str) -> Response:
    """
    Gets the workbook's solvent list with CHEM21 flags, and the user's CHEM21
    colours, for the coloured solvent picker.
    """
    workbook = member_workbook(workgroup_name, workbook_name)
    return jsonify(
        {
            "solvents": services.workup_steps.solvent_options(workbook),
            "colours": services.workup_steps.hazard_colours(),
        }
    )


@workups_api_bp.route("/<workgroup_name>/<workbook_name>/compounds", methods=["GET"])
@login_required
def lookup_compound(workgroup_name: str, workbook_name: str) -> Response:
    """
    Looks a compound up by name or CAS number (`?q=`), in the compound database and
    the user's novel compounds in this workgroup. The same lookup as the inventory.
    """
    workbook = member_workbook(workgroup_name, workbook_name)
    try:
        result = services.inventory.lookup_compound(
            workbook.WorkGroup, request.args.get("q")
        )
    except InventoryValidationError as error:
        abort(400, str(error))
    return jsonify(result)


# --- Templates ----------------------------------------------------------------


@workups_api_bp.route(TEMPLATES_URL, methods=["GET"])
@login_required
@workups_api_bp.input(OptionalCategoryQuerySchema, location="query")
def list_templates(
    workgroup_name: str, workbook_name: str, query_data: Dict[str, Any]
) -> Response:
    """Lists the workbook's workup templates (`?category=` to filter)."""
    workbook = member_workbook(workgroup_name, workbook_name)
    templates = services.workup.list_templates(workbook, query_data.get("category"))
    return jsonify(
        [
            {
                **template.to_dict(),
                "canDelete": services.workup.can_delete_template(template),
            }
            for template in templates
        ]
    )


@workups_api_bp.route(f"{TEMPLATES_URL}/<int:template_id>", methods=["DELETE"])
@login_required
def delete_template(
    workgroup_name: str, workbook_name: str, template_id: int
) -> Response:
    """Deletes a template. Only its creator can; reactions that used it keep their steps."""
    workbook = member_workbook(workgroup_name, workbook_name)
    template = services.workup.get_template(workbook, template_id)
    if not services.workup.can_delete_template(template):
        abort(403, "Only the person who saved this template can delete it.")
    services.workup.delete_template(template)
    return jsonify({"message": "Template deleted."})

"""
Templates API (/api/templates) for COSHH templates. Workup templates have their own
routes under /api/workups.

Access:
- COSHH templates are managed by H&S admins (403 for anyone else). Any logged-in
  user can list them, to pick one for a COSHH form.
- Writes only accept JSON bodies (see blueprints/api/utils.py), loaded with the
  schemas in dto/requests/coshh.py.
"""

from typing import Any, Dict

from apiflask import abort
from flask import Response, jsonify
from flask_login import login_required
from sources import models, services
from sources.dto.requests.coshh import (
    NewTemplateSchema,
    TemplateSchema,
    TemplateTypeQuerySchema,
)
from sources.extensions import db

from . import templates_api_bp


def _get_template(template_id: int) -> models.Template:
    """
    Gets a template the current user may see.

    Args:
        template_id: The template id.

    Returns:
        The template.
    """
    template = db.session.get(models.Template, template_id)
    if template is None:
        abort(404)
    if not services.templates.can_view(template):
        abort(403)
    return template


@templates_api_bp.route("/", methods=["GET"])
@login_required
@templates_api_bp.input(TemplateTypeQuerySchema, location="query")
def get_templates(query_data: Dict[str, Any]) -> Response:
    """Lists templates of one type (?template_type=COSHH, the only type so far)."""
    return jsonify(services.templates.list_coshh_templates_as_dict())


@templates_api_bp.route("/<int:template_id>", methods=["GET"])
@login_required
def get_template(template_id: int) -> Response:
    """Gets one template."""
    return jsonify(_get_template(template_id).to_dict())


@templates_api_bp.route("/", methods=["POST"])
@login_required
@templates_api_bp.input(NewTemplateSchema)
def create_new_template(json_data: Dict[str, Any]) -> Response:
    """Creates an empty template of the given type (only COSHH so far)."""
    if not services.templates.is_hs_admin():
        abort(403, "Only H&S admins can create COSHH templates.")
    return jsonify(
        services.templates.create_new_coshh_template(
            json_data["name"], json_data.get("description", "")
        )
    )


@templates_api_bp.route("/<int:template_id>", methods=["PUT"])
@login_required
@templates_api_bp.input(TemplateSchema)
def edit_template(template_id: int, json_data: Dict[str, Any]) -> Response:
    """Renames a template or changes its description."""
    template = _get_template(template_id)
    if not services.templates.can_manage(template):
        abort(403)
    template.name = json_data["name"]
    template.description = json_data.get("description", "")
    db.session.commit()
    return jsonify(template.to_dict())


@templates_api_bp.route("/<int:template_id>", methods=["DELETE"])
@login_required
def delete_template(template_id: int) -> Response:
    """Deletes a template that hasn't been used yet."""
    template = _get_template(template_id)
    if not services.templates.can_manage(template):
        abort(403)
    if template.template_instances:
        abort(409, "This template is in use, so it can't be deleted.")
    db.session.delete(template)
    db.session.commit()
    return jsonify({"message": "Template deleted."})


@templates_api_bp.route("/<int:template_id>/sections", methods=["GET"])
@login_required
def get_template_sections(template_id: int) -> Response:
    """Lists a template's sections in order."""
    template = _get_template(template_id)
    sections = sorted(template.sections, key=lambda x: (x.sort_order or 0, x.id))
    return jsonify([x.to_dict() for x in sections])

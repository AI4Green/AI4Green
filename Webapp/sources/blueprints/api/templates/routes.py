"""
Templates API (/api/templates) for COSHH templates. Workup templates have their own
routes under /api/workups.

Access (services.templates):
- Stock templates (no institution) can be used by anyone logged in and are
  managed by Site Admins.
- An institution's templates can be used by its members and are managed by its
  H&S Admins and Admins.
- A template in use can be renamed, but its sections and fields are locked.
- Writes only accept JSON bodies (see blueprints/api/utils.py).
"""

from typing import Any, Dict, Optional

from apiflask import abort
from flask import Response, jsonify, request
from flask_login import current_user, login_required

from sources import models, services
from sources.extensions import db
from sources.services.templates import TemplateActionError

from ..utils import json_body
from . import templates_api_bp


def _run(action, *args, **kwargs) -> Any:
    """Calls a service action, turning its refusals into HTTP errors."""
    try:
        return action(*args, **kwargs)
    except TemplateActionError as error:
        abort(error.status_code, error.message)


def _optional_id(data: Dict[str, Any], key: str) -> Optional[int]:
    """An optional integer id from the body; 400 if it isn't one."""
    value = data.get(key)
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int):
        abort(400, f"{key} must be a number.")
    return value


def _institution_for_listing() -> Optional[models.Institution]:
    """
    The institution named by ?institutionId= or ?workgroupId= (a workgroup the
    user belongs to), whose usable templates to list; None if neither is given.
    """
    institution_id = request.args.get("institutionId", type=int)
    if institution_id is not None:
        institution = services.institutions.get_institution(institution_id)
        if institution is None:
            abort(404)
        return institution
    workgroup_id = request.args.get("workgroupId", type=int)
    if workgroup_id is not None:
        workgroup = services.workgroup.from_id(workgroup_id)
        if workgroup is None or current_user.Person not in (
            services.workgroup.list_all_members(workgroup)
        ):
            abort(404)
        return workgroup.Institution
    return None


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
def get_templates() -> Response:
    """
    Lists the COSHH templates the user may use (?template_type=COSHH): stock
    templates and their institutions'. With ?institutionId= or ?workgroupId=,
    only those a form there may use, with the institution's default marked.
    """
    if request.args.get("template_type") == "COSHH":
        return jsonify(
            services.templates.list_coshh_templates_as_dict(_institution_for_listing())
        )
    abort(400, "Unknown template type.")


@templates_api_bp.route("/scopes", methods=["GET"])
@login_required
def get_template_scopes() -> Response:
    """Where the user may create COSHH templates: stock and/or institutions."""
    return jsonify(services.templates.manageable_scopes())


@templates_api_bp.route("/<int:template_id>", methods=["GET"])
@login_required
def get_template(template_id: int) -> Response:
    """Gets one template."""
    return jsonify(services.templates.template_dict(_get_template(template_id)))


@templates_api_bp.route("/", methods=["POST"])
@login_required
def create_new_template() -> Response:
    """
    Creates a COSHH template in an explicit scope: {"institutionId": id} for an
    institution's, or {"institutionId": null} for a stock template (Site
    Admins). "sourceId" copies another template's sections and fields.
    """
    data: Dict[str, Any] = json_body()
    name = (data.get("name") or "").strip()
    description = data.get("description") or ""
    template_type = data.get("templateType")

    if not name:
        abort(400, "A template needs a name.")
    if template_type != "COSHH":
        abort(400, "Unknown template type.")
    if "institutionId" not in data:
        abort(400, "Choose an institution, or stock, for the template.")

    institution = None
    institution_id = _optional_id(data, "institutionId")
    if institution_id is not None:
        institution = services.institutions.get_institution(institution_id)
        if institution is None:
            abort(404)
    source = None
    source_id = _optional_id(data, "sourceId")
    if source_id is not None:
        source = services.templates.get_coshh_template_by_id(source_id)
        if source is None:
            abort(404, "The template to import wasn't found.")
    return jsonify(
        _run(
            services.templates.create_new_coshh_template,
            name,
            description,
            institution,
            source,
        )
    )


@templates_api_bp.route("/<int:template_id>", methods=["PUT"])
@login_required
def edit_template(template_id: int) -> Response:
    """Renames a template or changes its description."""
    template = _get_template(template_id)
    if not services.templates.can_manage(template):
        abort(403)
    data: Dict[str, Any] = json_body()

    name = (data.get("name") or "").strip()
    if not name:
        abort(400, "A template needs a name.")
    template.name = name
    template.description = data.get("description") or ""
    db.session.commit()
    return jsonify(services.templates.template_dict(template))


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

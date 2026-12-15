"""
Institutions, their memberships and their workgroup requests
(docs/institutions-plan.md §3.1, §3.2).

Anyone logged in can list and search Active institutions, request a new one and
ask to join one. Site Admins approve, rename, archive and delete institutions;
an institution's Admins edit its details, manage its members and decide its
workgroup requests; its template managers choose its default COSHH template. The rules live in services.institutions and
services.workgroup_requests; these routes only translate to and from JSON. Writes
only accept JSON bodies.
"""

from typing import Any, Dict, Optional

from apiflask import abort
from flask import Response, jsonify, request
from flask_login import current_user, login_required
from sources import models, services
from sources.blueprints.api.utils import json_body
from sources.decorators import api_institution_role_required, api_site_admin_required
from sources.extensions import db
from sources.services.institutions import InstitutionActionError, InstitutionPermission

from . import institutions_api_bp

# --- helpers ----------------------------------------------------------------


def _person() -> models.Person:
    return current_user.Person


def _run(action, *args, **kwargs) -> Any:
    """Calls a service action, turning its refusals into HTTP errors."""
    try:
        return action(*args, **kwargs)
    except InstitutionActionError as error:
        abort(error.status_code, error.message)


def _visible_institution(institution_id: int) -> models.Institution:
    """The institution, or 404 if it doesn't exist or the user can't see it."""
    institution = services.institutions.get_institution(institution_id)
    if institution is None or not services.institutions.can_view(
        _person(), institution
    ):
        abort(404)
    return institution


def _membership_of(
    institution: models.Institution, membership_id: int
) -> models.InstitutionMembership:
    """A membership of this institution, or 404."""
    membership = db.session.get(models.InstitutionMembership, membership_id)
    if membership is None or membership.institution_id != institution.id:
        abort(404)
    return membership


def _parse_role(value: Any) -> models.InstitutionRole:
    """An InstitutionRole from its name ("HS_ADMIN") or value ("H&S Admin")."""
    for role in models.InstitutionRole:
        if value in (role.name, role.value):
            return role
    abort(400, "Unknown role.")


def _optional_text(data: Dict[str, Any], key: str) -> Optional[str]:
    """A string field from the body, None if absent; 400 if it isn't text."""
    value = data.get(key)
    if value is not None and not isinstance(value, str):
        abort(400, f"{key} must be text.")
    return value


def _membership_dict(
    membership: Optional[models.InstitutionMembership], include_email: bool = False
) -> Optional[Dict[str, Any]]:
    if membership is None:
        return None
    result = {
        "id": membership.id,
        "personId": membership.person_id,
        "fullName": membership.person.user.fullname,
        "role": membership.role.value,
        "status": membership.status.value,
        "createdAt": membership.created_at.isoformat(),
    }
    if include_email:
        result["email"] = membership.person.user.email
    return result


def _institution_dict(institution: models.Institution) -> Dict[str, Any]:
    """An institution as the current user may see it."""
    person = _person()
    return {
        "id": institution.id,
        "name": institution.name,
        "description": institution.description,
        "contactEmail": institution.contact_email,
        "status": institution.status.value,
        "isDefault": institution.is_default,
        "memberCount": services.institutions.member_count(institution),
        "myMembership": _membership_dict(
            services.institutions.get_membership(person, institution)
        ),
        "permissions": services.institutions.permissions_in(person, institution),
        "defaultCoshhTemplate": (
            {
                "id": institution.default_coshh_template.id,
                "name": institution.default_coshh_template.name,
            }
            if institution.default_coshh_template is not None
            else None
        ),
    }


def _site_admin_summary(institution: models.Institution) -> Dict[str, Any]:
    """What Site Admins see of every institution when managing them."""
    creator = institution.creator
    return {
        "workgroupCount": len(institution.WorkGroup),
        "admins": [
            {"fullName": person.user.fullname, "email": person.user.email}
            for person in sorted(
                services.institutions.admins_of(institution)
                if not institution.is_default
                else [],
                key=lambda p: p.user.fullname.lower(),
            )
        ],
        "requestedBy": (
            {"fullName": creator.user.fullname, "email": creator.user.email}
            if creator is not None
            else None
        ),
        "createdAt": (
            institution.time_of_creation.isoformat()
            if institution.time_of_creation
            else None
        ),
    }


def _institution_detail(institution: models.Institution) -> Dict[str, Any]:
    """
    An institution with its members and workgroups, for those who may see them.
    Everyone belongs to the Default Institution, so its member list would be
    every user: only those who manage it (Site Admins) see that one.
    """
    result = _institution_dict(institution)
    person = _person()
    if not services.institutions.can(
        person, institution, InstitutionPermission.VIEW_MEMBERS
    ):
        return result
    manager = services.institutions.can_manage_institution(person, institution)
    if manager or not institution.is_default:
        result["members"] = [
            _membership_dict(membership, include_email=manager)
            for membership in sorted(
                institution.memberships, key=lambda m: m.person.user.fullname.lower()
            )
            if membership.status == models.MembershipStatus.ACTIVE
        ]
    result["workgroups"] = [
        {"id": workgroup.id, "name": workgroup.name, "approved": workgroup.approved}
        for workgroup in sorted(institution.WorkGroup, key=lambda w: w.name.lower())
    ]
    return result


# --- institutions -----------------------------------------------------------


@institutions_api_bp.route("/", methods=["GET"])
@login_required
def list_institutions() -> Response:
    """
    Lists institutions whose name contains ?q=. Everyone sees the Active ones
    and their own Pending requests. Site Admins may pass ?status=PENDING,
    ARCHIVED or ALL, and also see each one's workgroup count, Admins and
    requester.
    """
    query = (request.args.get("q") or "").strip()
    status_arg = (request.args.get("status") or "ACTIVE").upper()
    if status_arg != "ACTIVE" and not services.institutions.is_site_admin(current_user):
        abort(403, "Only Site Admins can list institutions by status.")
    if status_arg == "ALL":
        status = None
    else:
        try:
            status = models.InstitutionStatus[status_arg]
        except KeyError:
            abort(400, "Unknown status.")
    institutions = services.institutions.search(query, status)
    if status_arg == "ACTIVE":
        own_requests = [
            institution
            for institution in services.institutions.search(
                query, models.InstitutionStatus.PENDING
            )
            if institution.created_by == _person().id
        ]
        institutions = own_requests + institutions
    site_admin = services.institutions.is_site_admin(current_user)
    return jsonify(
        [
            {
                **_institution_dict(institution),
                **(_site_admin_summary(institution) if site_admin else {}),
            }
            for institution in institutions
        ]
    )


@institutions_api_bp.route("/", methods=["POST"])
@login_required
def request_institution() -> Response:
    """Requests a new institution, which stays Pending until a Site Admin decides."""
    data = json_body()
    name = _optional_text(data, "name")
    if not name:
        abort(400, "An institution needs a name.")
    institution = _run(
        services.institutions.request_institution,
        _person(),
        name,
        _optional_text(data, "description") or "",
        _optional_text(data, "contactEmail") or "",
    )
    return jsonify(_institution_dict(institution)), 201


@institutions_api_bp.route("/<int:institution_id>", methods=["GET"])
@login_required
def get_institution(institution_id: int) -> Response:
    """Gets an institution; its members and workgroups are shown to members."""
    return jsonify(_institution_detail(_visible_institution(institution_id)))


@institutions_api_bp.route("/<int:institution_id>", methods=["PATCH"])
@login_required
def update_institution(institution_id: int) -> Response:
    """
    Changes an institution's description or contact email (its Admins), or its
    name (Site Admins).
    """
    institution = _visible_institution(institution_id)
    data = json_body()
    _run(
        services.institutions.update_institution,
        institution,
        _person(),
        name=_optional_text(data, "name"),
        description=_optional_text(data, "description"),
        contact_email=_optional_text(data, "contactEmail"),
    )
    return jsonify(_institution_detail(institution))


@institutions_api_bp.route("/<int:institution_id>/approve", methods=["POST"])
@api_site_admin_required
def approve_institution(institution_id: int) -> Response:
    """Approves a Pending institution; its requester becomes its Admin."""
    json_body()
    institution = _visible_institution(institution_id)
    _run(services.institutions.decide_institution, institution, True, _person())
    return jsonify(_institution_dict(institution))


@institutions_api_bp.route("/<int:institution_id>/deny", methods=["POST"])
@api_site_admin_required
def deny_institution(institution_id: int) -> Response:
    """Denies a Pending institution, which is deleted."""
    json_body()
    institution = _visible_institution(institution_id)
    _run(services.institutions.decide_institution, institution, False, _person())
    return jsonify({"message": "The request has been denied."})


@institutions_api_bp.route("/<int:institution_id>/archive", methods=["POST"])
@api_site_admin_required
def archive_institution(institution_id: int) -> Response:
    """Archives an institution, which makes it read-only."""
    json_body()
    institution = _visible_institution(institution_id)
    _run(services.institutions.archive_institution, institution, _person())
    return jsonify(_institution_dict(institution))


@institutions_api_bp.route("/<int:institution_id>", methods=["DELETE"])
@api_site_admin_required
def delete_institution(institution_id: int) -> Response:
    """Deletes an institution that holds no workgroups, templates or members."""
    institution = _visible_institution(institution_id)
    _run(services.institutions.delete_institution, institution, _person())
    return jsonify({"message": "Institution deleted."})


# --- memberships ------------------------------------------------------------


@institutions_api_bp.route("/<int:institution_id>/memberships", methods=["POST"])
@login_required
def request_membership(institution_id: int) -> Response:
    """Asks to join an institution; its Admins decide."""
    json_body()
    institution = _visible_institution(institution_id)
    membership = _run(services.institutions.request_membership, _person(), institution)
    return jsonify(_membership_dict(membership)), 201


@institutions_api_bp.route("/<int:institution_id>/memberships", methods=["GET"])
@api_institution_role_required(models.InstitutionRole.ADMIN)
def list_memberships(institution_id: int) -> Response:
    """
    Lists an institution's memberships for its Admins, with emails;
    ?status=PENDING lists the requests waiting for a decision.
    """
    institution = services.institutions.get_institution(institution_id)
    status_arg = request.args.get("status")
    memberships = institution.memberships
    if status_arg:
        try:
            status = models.MembershipStatus[status_arg.upper()]
        except KeyError:
            abort(400, "Unknown status.")
        memberships = [m for m in memberships if m.status == status]
    return jsonify(
        [
            _membership_dict(membership, include_email=True)
            for membership in sorted(memberships, key=lambda m: m.created_at)
        ]
    )


@institutions_api_bp.route(
    "/<int:institution_id>/memberships/<int:membership_id>/approve",
    methods=["POST"],
)
@login_required
def approve_membership(institution_id: int, membership_id: int) -> Response:
    """Approves a request to join."""
    json_body()
    institution = _visible_institution(institution_id)
    membership = _membership_of(institution, membership_id)
    _run(services.institutions.decide_membership, membership, True, _person())
    return jsonify(_membership_dict(membership, include_email=True))


@institutions_api_bp.route(
    "/<int:institution_id>/memberships/<int:membership_id>/deny",
    methods=["POST"],
)
@login_required
def deny_membership(institution_id: int, membership_id: int) -> Response:
    """Denies a request to join, which is deleted."""
    json_body()
    institution = _visible_institution(institution_id)
    membership = _membership_of(institution, membership_id)
    _run(services.institutions.decide_membership, membership, False, _person())
    return jsonify({"message": "The request has been denied."})


@institutions_api_bp.route(
    "/<int:institution_id>/memberships/<int:membership_id>", methods=["PATCH"]
)
@login_required
def set_member_role(institution_id: int, membership_id: int) -> Response:
    """Changes a member's role: {"role": "H&S Admin"}."""
    data = json_body()
    institution = _visible_institution(institution_id)
    membership = _membership_of(institution, membership_id)
    role = _parse_role(data.get("role"))
    _run(services.institutions.set_member_role, membership, role, _person())
    return jsonify(_membership_dict(membership, include_email=True))


@institutions_api_bp.route(
    "/<int:institution_id>/memberships/<int:membership_id>", methods=["DELETE"]
)
@login_required
def remove_member(institution_id: int, membership_id: int) -> Response:
    """Removes a member (Admins), or leaves the institution (the member)."""
    institution = _visible_institution(institution_id)
    membership = _membership_of(institution, membership_id)
    _run(services.institutions.remove_member, membership, _person())
    return jsonify({"message": "Membership ended."})


@institutions_api_bp.route("/<int:institution_id>/admins", methods=["POST"])
@api_site_admin_required
def assign_admin(institution_id: int) -> Response:
    """
    A Site Admin makes someone an Admin: {"email": ...}. They are added to the
    institution if they aren't a member.
    """
    data = json_body()
    institution = _visible_institution(institution_id)
    email = _optional_text(data, "email")
    if not email:
        abort(400, "Give the new Admin's email address.")
    membership = _run(services.institutions.assign_admin, institution, email, _person())
    return jsonify(_membership_dict(membership, include_email=True))


# --- the default COSHH template ---------------------------------------------


@institutions_api_bp.route(
    "/<int:institution_id>/default-coshh-template", methods=["PUT"]
)
@login_required
def set_default_coshh_template(institution_id: int) -> Response:
    """
    Sets the COSHH template the institution's forms start from:
    {"templateId": id}, or {"templateId": null} to clear it. Its H&S Admins
    and Admins choose a stock template or one of its own.
    """
    data = json_body()
    institution = _visible_institution(institution_id)
    template_id = data.get("templateId")
    template = None
    if template_id is not None:
        if isinstance(template_id, bool) or not isinstance(template_id, int):
            abort(400, "templateId must be a number.")
        template = db.session.get(models.Template, template_id)
        if template is None:
            abort(404)
    try:
        services.templates.set_institution_default(institution, template)
    except services.templates.TemplateActionError as error:
        abort(error.status_code, error.message)
    return jsonify(_institution_detail(institution))


# --- workgroup requests -----------------------------------------------------


def _workgroup_request_dict(
    workgroup_request: models.WorkGroupRequest,
) -> Dict[str, Any]:
    return {
        "id": workgroup_request.id,
        "name": workgroup_request.name,
        "info": workgroup_request.info,
        "requestedAt": workgroup_request.time.isoformat(),
        "principalInvestigator": workgroup_request.pi.user.fullname,
        "email": workgroup_request.pi.user.email,
    }


def _workgroup_approver_institution(institution_id: int) -> models.Institution:
    """The institution, or 404; 403 unless the user approves its workgroups."""
    institution = _visible_institution(institution_id)
    if not services.institutions.can(
        _person(), institution, InstitutionPermission.APPROVE_WORKGROUPS
    ):
        abort(403)
    return institution


def _workgroup_request_of(
    institution: models.Institution, request_id: int
) -> models.WorkGroupRequest:
    """A workgroup request in this institution, or 404."""
    workgroup_request = services.workgroup_requests.get_request(institution, request_id)
    if workgroup_request is None:
        abort(404)
    return workgroup_request


@institutions_api_bp.route("/<int:institution_id>/workgroup-requests", methods=["GET"])
@login_required
def list_workgroup_requests(institution_id: int) -> Response:
    """Lists the workgroup requests waiting for the institution's Admins."""
    institution = _workgroup_approver_institution(institution_id)
    return jsonify(
        [
            _workgroup_request_dict(workgroup_request)
            for workgroup_request in services.workgroup_requests.pending_requests(
                institution
            )
        ]
    )


@institutions_api_bp.route(
    "/<int:institution_id>/workgroup-requests/<int:request_id>/approve",
    methods=["POST"],
)
@login_required
def approve_workgroup_request(institution_id: int, request_id: int) -> Response:
    """Approves a workgroup request, so the workgroup can be used."""
    json_body()
    institution = _workgroup_approver_institution(institution_id)
    workgroup_request = _workgroup_request_of(institution, request_id)
    _run(
        services.workgroup_requests.decide_request,
        workgroup_request,
        True,
        _person(),
    )
    return jsonify({"message": "The workgroup has been approved."})


@institutions_api_bp.route(
    "/<int:institution_id>/workgroup-requests/<int:request_id>/deny",
    methods=["POST"],
)
@login_required
def deny_workgroup_request(institution_id: int, request_id: int) -> Response:
    """Denies a workgroup request; the workgroup is deleted."""
    json_body()
    institution = _workgroup_approver_institution(institution_id)
    workgroup_request = _workgroup_request_of(institution, request_id)
    _run(
        services.workgroup_requests.decide_request,
        workgroup_request,
        False,
        _person(),
    )
    return jsonify({"message": "The request has been denied."})

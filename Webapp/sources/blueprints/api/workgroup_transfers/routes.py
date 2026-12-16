"""
Moving workgroups between institutions (docs/institutions-plan.md §3.3).

A workgroup's PIs and the Admins of its institution see its transfers and start
new ones; the parties to a transfer approve or deny it; an institution's Admins
list the transfers into and out of it. The rules live in
services.workgroup_transfers; these routes only translate to and from JSON.
Writes only accept JSON bodies.
"""

from typing import Any, Dict, Optional

from apiflask import abort
from flask import Response, jsonify, request
from flask_login import current_user, login_required

from sources import models, services
from sources.blueprints.api.utils import json_body
from sources.extensions import db
from sources.services.institutions import InstitutionActionError
from sources.services.workgroup_transfers import Party

from . import workgroup_transfers_api_bp


def _person() -> models.Person:
    return current_user.Person


def _run(action, *args, **kwargs) -> Any:
    """Calls a service action, turning its refusals into HTTP errors."""
    try:
        return action(*args, **kwargs)
    except InstitutionActionError as error:
        db.session.rollback()
        abort(error.status_code, error.message)


def _positive_int(value: Any, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
        abort(400, f"{name} must be a number.")
    return value


def _institution_summary(institution: models.Institution) -> Dict[str, Any]:
    return {
        "id": institution.id,
        "name": institution.name,
        "isDefault": institution.is_default,
    }


def _person_name(person: Optional[models.Person]) -> Optional[str]:
    return person.user.fullname if person is not None else None


def _transfer_dict(transfer: models.WorkGroupTransferRequest) -> Dict[str, Any]:
    """A transfer as the current user sees it, with what they may do."""
    person = _person()
    workflow = services.workgroup_transfers
    parties = workflow.parties_of(person, transfer)
    pending = transfer.status == models.TransferStatus.PENDING
    return {
        "id": transfer.id,
        "workgroup": {"id": transfer.workgroup.id, "name": transfer.workgroup.name},
        "from": _institution_summary(transfer.from_institution),
        "to": _institution_summary(transfer.to_institution),
        "status": transfer.status.value,
        "requestedBy": _person_name(transfer.requester),
        "createdAt": transfer.created_at.isoformat(),
        "approvals": [
            {
                "party": party.value,
                "label": workflow.PARTY_LABELS[party],
                "approvedBy": _person_name(workflow.approver_of(transfer, party)),
                "approvedAt": (
                    workflow.approved_at(transfer, party).isoformat()
                    if workflow.is_approved_by(transfer, party)
                    else None
                ),
            }
            for party in Party
        ],
        "decidedBy": _person_name(transfer.decider),
        "decidedAt": (transfer.decided_at.isoformat() if transfer.decided_at else None),
        "myParties": [party.value for party in Party if party in parties],
        "canApprove": pending
        and any(not workflow.is_approved_by(transfer, party) for party in parties),
        "canDeny": pending and workflow.can_deny(person, transfer),
    }


def _transfer(transfer_id: int) -> models.WorkGroupTransferRequest:
    """The transfer, or 404 unless the user may see its workgroup's transfers."""
    transfer = services.workgroup_transfers.get_transfer(transfer_id)
    if transfer is None or not services.workgroup_transfers.can_deny(
        _person(), transfer
    ):
        abort(404)
    return transfer


@workgroup_transfers_api_bp.route("/workgroups/<int:workgroup_id>", methods=["GET"])
@login_required
def workgroup_transfers(workgroup_id: int) -> Response:
    """
    A workgroup, the institution it belongs to, whether the user can start a
    transfer, and its transfers, newest first.
    """
    workgroup = db.session.get(models.WorkGroup, workgroup_id)
    person = _person()
    if (
        workgroup is None
        or not services.workgroup_transfers.can_view_workgroup_transfers(
            person, workgroup
        )
    ):
        abort(404)
    return jsonify(
        {
            "workgroup": {
                "id": workgroup.id,
                "name": workgroup.name,
                "approved": workgroup.approved,
                "institution": _institution_summary(workgroup.Institution),
            },
            "canStart": services.workgroup_transfers.can_start(person, workgroup),
            "transfers": [
                _transfer_dict(transfer)
                for transfer in services.workgroup_transfers.transfers_of(workgroup)
            ],
        }
    )


@workgroup_transfers_api_bp.route("/", methods=["GET"])
@login_required
def institution_transfers() -> Response:
    """
    The pending transfers into or out of ?institutionId=, for its Admins (Site
    Admins for the Default Institution) and Site Admins.
    """
    try:
        institution_id = int(request.args.get("institutionId", ""))
    except ValueError:
        abort(400, "institutionId must be a number.")
    institution = services.institutions.get_institution(institution_id)
    if institution is None:
        abort(404)
    person = _person()
    if not (
        services.workgroup_transfers.is_institution_admin(person, institution)
        or services.institutions.is_site_admin(current_user)
    ):
        abort(403)
    return jsonify(
        [
            _transfer_dict(transfer)
            for transfer in services.workgroup_transfers.pending_for_institution(
                institution
            )
        ]
    )


@workgroup_transfers_api_bp.route("/", methods=["POST"])
@login_required
def start_transfer() -> Response:
    """
    Starts moving a workgroup: {"workgroupId": id, "toInstitutionId": id}. The
    user's approval is given for every party they belong to.
    """
    data = json_body()
    workgroup = db.session.get(
        models.WorkGroup, _positive_int(data.get("workgroupId"), "workgroupId")
    )
    target = services.institutions.get_institution(
        _positive_int(data.get("toInstitutionId"), "toInstitutionId")
    )
    if workgroup is None or target is None:
        abort(404)
    transfer = _run(
        services.workgroup_transfers.start_transfer, workgroup, target, _person()
    )
    return jsonify(_transfer_dict(transfer)), 201


@workgroup_transfers_api_bp.route("/<int:transfer_id>/approve", methods=["POST"])
@login_required
def approve_transfer(transfer_id: int) -> Response:
    """Approves a transfer; the last approval moves the workgroup."""
    json_body()
    transfer = _transfer(transfer_id)
    _run(services.workgroup_transfers.approve_transfer, transfer, _person())
    return jsonify(_transfer_dict(transfer))


@workgroup_transfers_api_bp.route("/<int:transfer_id>/deny", methods=["POST"])
@login_required
def deny_transfer(transfer_id: int) -> Response:
    """Denies a transfer, which ends it."""
    json_body()
    transfer = _transfer(transfer_id)
    _run(services.workgroup_transfers.deny_transfer, transfer, _person())
    return jsonify(_transfer_dict(transfer))

"""
Moving a workgroup from one institution to another (docs/institutions-plan.md
§3.3), mainly to move established workgroups out of the Default Institution.

A transfer needs three approvals, one for each party:

- a PI of the workgroup,
- an Admin of the institution it leaves (the source),
- an Admin of the institution it joins (the target).

For the Default Institution the Site Admins are its Admins. Unlike most
institution checks, being a Site Admin does not make someone an Admin of every
institution here: each institution's own Admins must agree to the move.

A PI or an Admin of either institution starts a transfer, which counts as
their approval for every party they belong to. Approving does the same, and
the last approval completes the transfer. Any party, the person who started
it or a Site Admin can deny it, which ends it.

On completion the workgroup, with its workbooks, reactions and inventory,
belongs to the target institution. Its members who don't belong to the target
institution become Members of it. Pending data export and reaction approval
requests are cancelled, and the people who made them are told. COSHH forms
keep the templates they were made from.
"""

from datetime import datetime
from enum import Enum
from typing import Dict, List, Optional, Set

from markupsafe import escape
from sqlalchemy import delete, func

from sources import models, services
from sources.extensions import db
from sources.models.data_export_request import ApprovalStatus
from sources.models.reaction_approval_request import ReactionApprovalStatus
from sources.services.institutions import InstitutionActionError


class Party(Enum):
    """Someone whose approval a transfer needs."""

    PI = "pi"
    SOURCE = "source"
    TARGET = "target"


PARTY_LABELS = {
    Party.PI: "Principal Investigator",
    Party.SOURCE: "Admin of the source institution",
    Party.TARGET: "Admin of the target institution",
}

# the approval attributes for each party: (who, a relationship; when)
_APPROVAL_COLUMNS = {
    Party.PI: ("pi_approver", "pi_approved_at"),
    Party.SOURCE: ("source_approver", "source_approved_at"),
    Party.TARGET: ("target_approver", "target_approved_at"),
}


# --- who is who -------------------------------------------------------------


def is_institution_admin(
    person: Optional[models.Person], institution: models.Institution
) -> bool:
    """
    Whether a person is an Admin of an institution for transfers: an Active
    Admin of it, or a Site Admin for the Default Institution.

    Args:
        person: The person.
        institution: The institution.

    Returns:
        True if they may approve transfers in and out of it.
    """
    if person is None:
        return False
    return any(
        admin.id == person.id for admin in services.institutions.admins_of(institution)
    )


def _parties(
    person: Optional[models.Person],
    workgroup: models.WorkGroup,
    source: models.Institution,
    target: models.Institution,
) -> Set[Party]:
    if person is None:
        return set()
    parties = set()
    if person in workgroup.principal_investigator:
        parties.add(Party.PI)
    if is_institution_admin(person, source):
        parties.add(Party.SOURCE)
    if is_institution_admin(person, target):
        parties.add(Party.TARGET)
    return parties


def parties_of(
    person: Optional[models.Person], transfer: models.WorkGroupTransferRequest
) -> Set[Party]:
    """
    The parties a person belongs to in a transfer.

    Args:
        person: The person.
        transfer: The transfer.

    Returns:
        Their parties, which may be empty.
    """
    return _parties(
        person,
        transfer.workgroup,
        transfer.from_institution,
        transfer.to_institution,
    )


def is_approved_by(transfer: models.WorkGroupTransferRequest, party: Party) -> bool:
    """Whether a party has approved the transfer."""
    return getattr(transfer, _APPROVAL_COLUMNS[party][1]) is not None


def approver_of(
    transfer: models.WorkGroupTransferRequest, party: Party
) -> Optional[models.Person]:
    """Who approved for a party, or None (not yet, or since deleted)."""
    return getattr(transfer, _APPROVAL_COLUMNS[party][0])


def approved_at(
    transfer: models.WorkGroupTransferRequest, party: Party
) -> Optional[datetime]:
    """When a party approved, or None."""
    return getattr(transfer, _APPROVAL_COLUMNS[party][1])


def can_start(person: Optional[models.Person], workgroup: models.WorkGroup) -> bool:
    """
    Whether a person can start a transfer from the workgroup's page: they are
    one of its PIs or an Admin of its institution. An Admin of the target
    institution may also start one, which start_transfer checks.
    """
    if person is None:
        return False
    return person in workgroup.principal_investigator or is_institution_admin(
        person, workgroup.Institution
    )


def can_view_workgroup_transfers(
    person: Optional[models.Person], workgroup: models.WorkGroup
) -> bool:
    """
    Whether a person may see a workgroup's transfers: its PIs, Admins of its
    institution, Site Admins, and anyone who is or was a party to one of them.
    """
    if person is None:
        return False
    if can_start(person, workgroup) or services.institutions.is_site_admin(person.user):
        return True
    return any(
        transfer.requested_by == person.id or parties_of(person, transfer)
        for transfer in workgroup.transfer_requests
    )


def can_deny(
    person: Optional[models.Person], transfer: models.WorkGroupTransferRequest
) -> bool:
    """Whether a person may deny a transfer (it need not still be pending)."""
    if person is None:
        return False
    return bool(
        parties_of(person, transfer)
        or transfer.requested_by == person.id
        or services.institutions.is_site_admin(person.user)
    )


def waiting_for(transfer: models.WorkGroupTransferRequest) -> List[Party]:
    """The parties that haven't approved yet."""
    return [party for party in Party if not is_approved_by(transfer, party)]


# --- lookups ----------------------------------------------------------------


def get_transfer(transfer_id: int) -> Optional[models.WorkGroupTransferRequest]:
    """The transfer with this id, or None."""
    return db.session.get(models.WorkGroupTransferRequest, transfer_id)


def pending_transfer(
    workgroup: models.WorkGroup,
) -> Optional[models.WorkGroupTransferRequest]:
    """The workgroup's pending transfer, or None."""
    return (
        db.session.query(models.WorkGroupTransferRequest)
        .filter_by(workgroup_id=workgroup.id, status=models.TransferStatus.PENDING)
        .first()
    )


def transfers_of(
    workgroup: models.WorkGroup,
) -> List[models.WorkGroupTransferRequest]:
    """Every transfer of a workgroup, newest first."""
    return (
        db.session.query(models.WorkGroupTransferRequest)
        .filter_by(workgroup_id=workgroup.id)
        .order_by(
            models.WorkGroupTransferRequest.created_at.desc(),
            models.WorkGroupTransferRequest.id.desc(),
        )
        .all()
    )


def pending_for_institution(
    institution: models.Institution,
) -> List[models.WorkGroupTransferRequest]:
    """The pending transfers into or out of an institution, oldest first."""
    return (
        db.session.query(models.WorkGroupTransferRequest)
        .filter(
            models.WorkGroupTransferRequest.status == models.TransferStatus.PENDING,
            (models.WorkGroupTransferRequest.from_institution_id == institution.id)
            | (models.WorkGroupTransferRequest.to_institution_id == institution.id),
        )
        .order_by(models.WorkGroupTransferRequest.created_at)
        .all()
    )


def name_clash(
    workgroup: models.WorkGroup, institution: models.Institution
) -> Optional[models.WorkGroup]:
    """
    A workgroup in the institution whose name matches this one's, ignoring
    case, spaces and dashes, or None.

    Args:
        workgroup: The workgroup that would move.
        institution: Where it would move to.

    Returns:
        The clashing workgroup, or None.
    """
    normalised = services.utils.remove_spaces_and_dashes(workgroup.name).lower()
    stored = func.lower(
        func.replace(func.replace(models.WorkGroup.name, " ", ""), "-", "")
    )
    return (
        db.session.query(models.WorkGroup)
        .filter(
            models.WorkGroup.institution == institution.id,
            models.WorkGroup.id != workgroup.id,
            stored == normalised,
        )
        .first()
    )


# --- actions ----------------------------------------------------------------


def start_transfer(
    workgroup: models.WorkGroup,
    target: models.Institution,
    actor: models.Person,
) -> models.WorkGroupTransferRequest:
    """
    Starts moving a workgroup to another institution. The actor's approval is
    given for every party they belong to; the other parties are notified. If
    the actor belongs to all three, the transfer completes at once.

    Args:
        workgroup: An approved workgroup.
        target: The Active institution to move it to.
        actor: A PI of the workgroup or an Admin of either institution.

    Returns:
        The transfer.

    Raises:
        InstitutionActionError: if the transfer isn't allowed.
    """
    source = workgroup.Institution
    parties = _parties(actor, workgroup, source, target)
    if not parties:
        raise InstitutionActionError(
            "Only a PI of the workgroup or an Admin of either institution can "
            "move it.",
            403,
        )
    if services.workgroup_requests.is_pending(workgroup):
        raise InstitutionActionError(
            "This workgroup is awaiting approval. It can be moved once it has "
            "been approved.",
            409,
        )
    if target.id == source.id:
        raise InstitutionActionError(
            f"{workgroup.name} already belongs to {target.name}."
        )
    if pending_transfer(workgroup) is not None:
        raise InstitutionActionError(
            f"{workgroup.name} is already waiting to move. Deny that transfer "
            "before starting another.",
            409,
        )
    _check_target(workgroup, target)

    transfer = models.WorkGroupTransferRequest(
        workgroup=workgroup,
        from_institution=source,
        to_institution=target,
        requester=actor,
        created_at=datetime.now(),
        status=models.TransferStatus.PENDING,
    )
    db.session.add(transfer)
    _approve_as(transfer, parties, actor)
    db.session.flush()
    if not waiting_for(transfer):
        added = _complete(transfer, actor)
        db.session.commit()
        _record_completion(transfer, actor, added)
        return transfer

    _notify_waiting(transfer, actor)
    db.session.commit()
    for institution in (source, target):
        services.institution_history.record(
            actor,
            institution,
            f"Workgroup Transfer Requested from {source.name} to {target.name}",
            workgroup=workgroup,
        )
    return transfer


def approve_transfer(
    transfer: models.WorkGroupTransferRequest, actor: models.Person
) -> None:
    """
    Approves a transfer for every party the actor belongs to that hasn't
    approved yet. The last approval completes the transfer.

    Args:
        transfer: A pending transfer.
        actor: A party to it.

    Raises:
        InstitutionActionError: if they can't approve it.
    """
    parties = parties_of(actor, transfer)
    if not parties:
        raise InstitutionActionError("You do not have permission to do this.", 403)
    if transfer.status != models.TransferStatus.PENDING:
        raise InstitutionActionError("This transfer has already been decided.", 409)
    parties = {party for party in parties if not is_approved_by(transfer, party)}
    if not parties:
        raise InstitutionActionError("You have already approved this transfer.", 409)
    _check_target(transfer.workgroup, transfer.to_institution)

    _approve_as(transfer, parties, actor)
    complete = not waiting_for(transfer)
    added = _complete(transfer, actor) if complete else []
    db.session.commit()

    workgroup = transfer.workgroup
    as_parties = ", ".join(PARTY_LABELS[party] for party in Party if party in parties)
    for institution in (transfer.from_institution, transfer.to_institution):
        services.institution_history.record(
            actor,
            institution,
            f"Workgroup Transfer Approved as {as_parties}",
            workgroup=workgroup,
        )
    if complete:
        _record_completion(transfer, actor, added)


def deny_transfer(
    transfer: models.WorkGroupTransferRequest, actor: models.Person
) -> None:
    """
    Denies a transfer, which ends it. Everyone involved is told.

    Args:
        transfer: A pending transfer.
        actor: A party to it, the person who started it, or a Site Admin.

    Raises:
        InstitutionActionError: if they can't deny it.
    """
    if not can_deny(actor, transfer):
        raise InstitutionActionError("You do not have permission to do this.", 403)
    if transfer.status != models.TransferStatus.PENDING:
        raise InstitutionActionError("This transfer has already been decided.", 409)
    transfer.status = models.TransferStatus.DENIED
    transfer.decider = actor
    transfer.decided_at = datetime.now()
    workgroup = transfer.workgroup
    _notify(
        _involved(transfer, exclude=actor),
        "Workgroup Transfer Denied",
        f"{escape(actor.user.fullname)} has denied moving the Workgroup "
        f"{escape(workgroup.name)} from {escape(transfer.from_institution.name)} "
        f"to {escape(transfer.to_institution.name)}. It stays in "
        f"{escape(transfer.from_institution.name)}.",
    )
    db.session.commit()
    for institution in (transfer.from_institution, transfer.to_institution):
        services.institution_history.record(
            actor, institution, "Workgroup Transfer Denied", workgroup=workgroup
        )


# --- helpers ----------------------------------------------------------------


def _check_target(workgroup: models.WorkGroup, target: models.Institution) -> None:
    """Refuses a target that isn't Active or already has a workgroup's name."""
    if target.status != models.InstitutionStatus.ACTIVE:
        raise InstitutionActionError(f"{target.name} isn't taking workgroups.", 409)
    clash = name_clash(workgroup, target)
    if clash is not None:
        raise InstitutionActionError(
            f"{target.name} already has a workgroup called {clash.name}. Rename "
            f"{workgroup.name} before moving it.",
            409,
        )


def _approve_as(
    transfer: models.WorkGroupTransferRequest,
    parties: Set[Party],
    actor: models.Person,
) -> None:
    now = datetime.now()
    for party in parties:
        approver, at_column = _APPROVAL_COLUMNS[party]
        setattr(transfer, approver, actor)
        setattr(transfer, at_column, now)


def _complete(
    transfer: models.WorkGroupTransferRequest, actor: models.Person
) -> List[models.Person]:
    """
    Moves the workgroup and does everything that goes with it, without
    committing.

    Returns:
        The workgroup's members who became members of the target institution.
    """
    workgroup = transfer.workgroup
    source = transfer.from_institution
    target = transfer.to_institution

    workgroup.Institution = target
    # the request that created the workgroup goes with it
    for workgroup_request in workgroup.request:
        workgroup_request.institution = target.id

    added = _add_members_to(workgroup, target, transfer.target_approver)
    _cancel_pending_requests(workgroup, source, target)

    transfer.status = models.TransferStatus.COMPLETED
    transfer.decider = actor
    transfer.decided_at = datetime.now()
    _notify(
        _involved(transfer),
        "Workgroup Transfer Completed",
        f"The Workgroup {escape(workgroup.name)} has moved from "
        f"{escape(source.name)} to {escape(target.name)}.",
    )
    _notify(
        added,
        "Added to an Institution",
        f"The Workgroup {escape(workgroup.name)} has moved to "
        f"{escape(target.name)}, so you are now a member of "
        f"{escape(target.name)}.",
    )
    return added


def _add_members_to(
    workgroup: models.WorkGroup,
    institution: models.Institution,
    approver: Optional[models.Person],
) -> List[models.Person]:
    """
    Makes the workgroup's members Active Members of the institution, unless
    they already are; a pending request to join is approved. The target
    Admin's approval of the transfer covers this.

    Args:
        workgroup: The workgroup.
        institution: The target institution.
        approver: Who approved for the target institution.

    Returns:
        The people who became members.
    """
    added = []
    members = (
        workgroup.principal_investigator
        + workgroup.senior_researcher
        + workgroup.standard_member
    )
    seen = set()
    for person in members:
        if person.id in seen:
            continue
        seen.add(person.id)
        membership = services.institutions.get_membership(person, institution)
        if membership is None:
            services.institutions.add_membership(
                person, institution, approved_by=approver, commit=False
            )
        elif membership.status == models.MembershipStatus.PENDING:
            membership.status = models.MembershipStatus.ACTIVE
            membership.approver = approver
        else:
            continue
        added.append(person)
    return added


def _cancel_pending_requests(
    workgroup: models.WorkGroup,
    source: models.Institution,
    target: models.Institution,
) -> None:
    """
    Cancels the workgroup's pending data export and reaction approval requests
    and tells the people who made them. Export requests are marked expired, as
    they would be after seven days. Reaction approval requests are deleted, so
    the reaction can be submitted for approval again.
    """
    moved = (
        f"the Workgroup {escape(workgroup.name)} moved from {escape(source.name)} "
        f"to {escape(target.name)}"
    )
    exports = (
        db.session.query(models.DataExportRequest)
        .filter(
            models.DataExportRequest.workgroup == workgroup.id,
            models.DataExportRequest.status == ApprovalStatus.PENDING,
        )
        .all()
    )
    for export in exports:
        export.status = ApprovalStatus.EXPIRED
        _notify(
            [export.requestor_person],
            "Data Export Request Cancelled",
            f"Your request to export data from {escape(workgroup.name)} was "
            f"cancelled because {moved}. Please make it again if you still need "
            "it.",
        )

    approvals = (
        db.session.query(models.ReactionApprovalRequest)
        .filter(
            models.ReactionApprovalRequest.workgroup == workgroup.id,
            models.ReactionApprovalRequest.status == ReactionApprovalStatus.PENDING,
        )
        .all()
    )
    for approval in approvals:
        reaction = approval.Reaction
        _notify(
            [approval.requestor_person],
            "Reaction Approval Request Cancelled",
            f"Your request for approval of reaction {escape(reaction.reaction_id)} "
            f"was cancelled because {moved}. Please submit it again.",
        )
    # SQL deletes, not session.delete: the request's many-to-one WorkGroup
    # relationship cascades deletes, so the ORM would delete the workgroup too
    ids = [approval.id for approval in approvals]
    if ids:
        db.session.execute(
            delete(models.reaction_approval_request_approvers).where(
                models.reaction_approval_request_approvers.c.reaction_approval_request_id.in_(
                    ids
                )
            )
        )
        db.session.execute(
            delete(models.ReactionApprovalRequest)
            .where(models.ReactionApprovalRequest.id.in_(ids))
            .execution_options(synchronize_session="fetch")
        )


def _record_completion(
    transfer: models.WorkGroupTransferRequest,
    actor: models.Person,
    added: List[models.Person],
) -> None:
    workgroup = transfer.workgroup
    source = transfer.from_institution
    target = transfer.to_institution
    for institution in (source, target):
        services.institution_history.record(
            actor,
            institution,
            f"Workgroup Transfer Completed from {source.name} to {target.name}",
            workgroup=workgroup,
        )
    for person in added:
        services.institution_history.record(
            actor,
            target,
            "Member Added by Workgroup Transfer",
            member=person,
            new_role=models.InstitutionRole.MEMBER.value,
            workgroup=workgroup,
        )


def _people_for(
    transfer: models.WorkGroupTransferRequest, party: Party
) -> List[models.Person]:
    """Everyone who can approve for a party."""
    if party is Party.PI:
        return list(transfer.workgroup.principal_investigator)
    institution = (
        transfer.from_institution if party is Party.SOURCE else transfer.to_institution
    )
    return services.institutions.admins_of(institution)


def _involved(
    transfer: models.WorkGroupTransferRequest,
    exclude: Optional[models.Person] = None,
) -> List[models.Person]:
    """The requester and everyone who can approve, once each."""
    people: Dict[int, models.Person] = {}
    candidates = [transfer.requester] + [
        person for party in Party for person in _people_for(transfer, party)
    ]
    for person in candidates:
        if person is not None and (exclude is None or person.id != exclude.id):
            people.setdefault(person.id, person)
    return list(people.values())


def _notify_waiting(
    transfer: models.WorkGroupTransferRequest, actor: models.Person
) -> None:
    """Asks the parties that haven't approved yet to decide."""
    workgroup = transfer.workgroup
    people: Dict[int, models.Person] = {}
    for party in waiting_for(transfer):
        for person in _people_for(transfer, party):
            if person.id != actor.id:
                people.setdefault(person.id, person)
    _notify(
        list(people.values()),
        "Workgroup Transfer Request",
        f"{escape(actor.user.fullname)} has asked to move the Workgroup "
        f"{escape(workgroup.name)} from {escape(transfer.from_institution.name)} "
        f"to {escape(transfer.to_institution.name)}. Go to the "
        f'<a href="/spa/workgroups/{workgroup.id}/transfer" '
        'id="workgroup_transfer_page">transfer page</a> to approve or deny it.',
    )


def _notify(people: List[models.Person], notification_type: str, info: str) -> None:
    """Adds a notification for each person and emails them that they have one."""
    for person in people:
        models.Notification.create(
            commit=False,
            person=person.id,
            type=notification_type,
            info=info,
            time=datetime.now(),
            status="active",
        )
        services.email_services.send_notification(person)

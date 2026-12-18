"""
Requests for new workgroups (docs/institutions-plan.md §3.2).

A member of an institution requests a workgroup in it and becomes its PI. The
workgroup exists from the start but stays unapproved, which stops workbooks
and reactions being made in it, until one of the institution's Admins decides
(Site Admins for the Default Institution). A denied workgroup is deleted.

Only members of a workgroup's institution can join the workgroup.

Workgroup names stay unique across the whole site, not just per institution:
much of the app still finds workgroups by name.
"""

from datetime import datetime
from typing import List, Optional

import pytz
from markupsafe import escape
from sources import models, services
from sources.auxiliary import sanitise_user_input
from sources.extensions import db
from sources.services.institutions import InstitutionActionError, InstitutionPermission
from sqlalchemy import func

NAME_MIN_LENGTH = 4
NAME_MAX_LENGTH = 320

ACTIVE = "active"
INACTIVE = "inactive"


def institutions_to_request_in(
    person: models.Person,
) -> List[models.Institution]:
    """
    The Active institutions a person may request a workgroup in: those they are
    an Active member of. Default Institution first.

    Args:
        person: The person.

    Returns:
        The institutions.
    """
    return [
        membership.institution
        for membership in services.institutions.institutions_for(person)
        if membership.status == models.MembershipStatus.ACTIVE
        and membership.institution.status == models.InstitutionStatus.ACTIVE
        and services.institutions.can(
            person, membership.institution, InstitutionPermission.REQUEST_WORKGROUP
        )
    ]


def is_pending(workgroup: models.WorkGroup) -> bool:
    """
    Whether a workgroup is waiting for approval. Older workgroups have no
    approval recorded (NULL), and count as approved.

    Args:
        workgroup: The workgroup.

    Returns:
        True if it is awaiting approval.
    """
    return workgroup.approved is False


def pending_message(workgroup: models.WorkGroup) -> str:
    """What to tell someone trying to work in a workgroup that isn't approved."""
    return (
        f"The Workgroup {workgroup.name} is awaiting approval. Workbooks and "
        "reactions can be created once it has been approved."
    )


def creation_refusal(
    person: Optional[models.Person], workgroup: models.WorkGroup
) -> Optional[str]:
    """
    Why a person can't create a workbook or reaction in a workgroup, or None if
    they can. The workgroup must be approved, and they must be a member of its
    institution when that is required (services.institutions.membership_required).
    The usual workgroup and workbook role checks still apply on top.

    Args:
        person: Who is creating something.
        workgroup: The workgroup it would belong to.

    Returns:
        A message to show, or None.
    """
    if is_pending(workgroup):
        return pending_message(workgroup)
    return services.institutions.membership_refusal(
        person, workgroup.Institution, f"the Workgroup {workgroup.name}"
    )


def join_refusal(
    person: models.Person, workgroup: models.WorkGroup, inviting: bool = False
) -> Optional[str]:
    """
    Why a person can't join a workgroup, or None if they can. Joining needs
    Active membership of the workgroup's institution (§3.4).

    Args:
        person: Who would join.
        workgroup: The workgroup.
        inviting: True when someone else is adding them, to word it for them.

    Returns:
        A message to show, or None.
    """
    institution = workgroup.Institution
    if services.institutions.has_institution_role(
        person, institution, models.InstitutionRole.MEMBER
    ):
        return None
    if inviting:
        return (
            f"{person.user.fullname} is not a member of {institution.name}, which "
            f"{workgroup.name} belongs to. They need to join it first."
        )
    return (
        f"{workgroup.name} belongs to {institution.name}. Join {institution.name} "
        "before asking to join the Workgroup."
    )


def orphan_recipients(
    workgroup: models.WorkGroup, leaving: models.Person
) -> List[models.Person]:
    """
    Who to tell when a workgroup loses its last PI: its institution's Admins,
    or the Site Admins if it has no others (and for the Default Institution).

    Args:
        workgroup: The orphaned workgroup.
        leaving: The PI who left, who is never told.

    Returns:
        The people to notify.
    """
    default = services.institutions.get_default_institution()
    for institution in (workgroup.Institution, default):
        admins = [
            admin
            for admin in services.institutions.admins_of(institution)
            if admin.id != leaving.id
        ]
        if admins:
            return admins
    return []


def name_taken(name: str, institution: models.Institution) -> bool:
    """
    Whether a workgroup, or a request for one, already uses this name in the
    institution, ignoring case, spaces and dashes. Other institutions may use it.

    Args:
        name: A workgroup name.
        institution: The institution the workgroup would belong to.

    Returns:
        True if it is taken.
    """
    normalised = services.utils.remove_spaces_and_dashes(name).lower()
    for model in (models.WorkGroup, models.WorkGroupRequest):
        stored = func.lower(func.replace(func.replace(model.name, " ", ""), "-", ""))
        if (
            db.session.query(model)
            .filter(model.institution == institution.id, stored == normalised)
            .first()
        ):
            return True
    return False


def request_workgroup(
    person: models.Person,
    institution: models.Institution,
    name: str,
    info: str,
) -> models.WorkGroup:
    """
    Requests a new workgroup in an institution, with the requester as its PI.
    The institution's Admins (Site Admins for the Default Institution) are
    notified.

    Args:
        person: The requester, who must be an Active member of the institution.
        institution: The Active institution the workgroup will belong to.
        name: The workgroup's name, unique across the site.
        info: Why they need the workgroup.

    Returns:
        The new, unapproved workgroup.

    Raises:
        InstitutionActionError: if the request isn't allowed or isn't valid.
    """
    if not (
        institution.status == models.InstitutionStatus.ACTIVE
        and services.institutions.can(
            person, institution, InstitutionPermission.REQUEST_WORKGROUP
        )
    ):
        raise InstitutionActionError(
            "You can only request a Workgroup in an institution you are a member "
            "of.",
            403,
        )
    name = sanitise_user_input(name or "")
    info = (info or "").strip()
    _validate(person, institution, name, info)

    now = datetime.now(pytz.timezone("Europe/London")).replace(tzinfo=None)
    workgroup = models.WorkGroup(
        name=name,
        institution=institution.id,
        principal_investigator=[person],
        approved=False,
        time_of_creation=now,
    )
    db.session.add(workgroup)
    db.session.flush()
    db.session.add(
        models.WorkGroupRequest(
            name=name,
            institution=institution.id,
            principal_investigator=person.id,
            info=info,
            time=now,
            status=ACTIVE,
            workgroup=workgroup.id,
        )
    )
    _notify(
        services.institutions.admins_of(institution),
        "New Workgroup Request",
        f"{escape(person.user.fullname)} has requested a new Workgroup, "
        f"{escape(name)}, in {escape(institution.name)}. "
        f"{_where_to_decide(institution)}",
        wg_request="yes",
    )
    db.session.commit()

    services.data_access_history.send_message(
        services.data_access_history.DataAccessMessage(
            person.user.fullname,
            person.user.email,
            workgroup.id,
            old_role="No Access",
            new_role="Principal Investigator",
            date=datetime.now().strftime("%Y-%m-%d"),
        )
    )
    return workgroup


def _validate(
    person: models.Person, institution: models.Institution, name: str, info: str
) -> None:
    if not name:
        raise InstitutionActionError("Please choose a name for your Workgroup.")
    if not NAME_MIN_LENGTH <= len(name) <= NAME_MAX_LENGTH:
        raise InstitutionActionError(
            f"Workgroup names must be {NAME_MIN_LENGTH} to {NAME_MAX_LENGTH} "
            "characters long."
        )
    if not services.utils.remove_spaces_and_dashes(name).isalnum():
        raise InstitutionActionError(
            "Workgroup names cannot contain special characters!"
        )
    if not info:
        raise InstitutionActionError(
            "Please indicate why you need to set up a Workgroup."
        )
    waiting = (
        db.session.query(models.WorkGroup)
        .filter(models.WorkGroup.approved.is_(False))
        .filter(
            models.WorkGroup.principal_investigator.any(models.Person.id == person.id)
        )
        .first()
    )
    if waiting:
        raise InstitutionActionError(
            "You cannot create another workgroup until your first workgroup has "
            "been approved.",
            409,
        )
    if name_taken(name, institution):
        raise InstitutionActionError(
            "A Workgroup of this name already exists in this institution. Please "
            "choose a different name.",
            409,
        )


def _where_to_decide(institution: models.Institution) -> str:
    """A link, for the notification, to where the request can be decided."""
    if institution.is_default:
        return (
            'Go to the <a href="/admin_dashboard" id="admin_dashboard">admin '
            "dashboard</a> to see this request."
        )
    return (
        f'Go to the <a href="/spa/institutions/{institution.id}" '
        'id="institution_page">institution page</a> to see this request.'
    )


# --- deciding ---------------------------------------------------------------


def pending_requests(
    institution: models.Institution,
) -> List[models.WorkGroupRequest]:
    """
    The requests waiting for a decision in an institution, oldest first.

    Args:
        institution: The institution.

    Returns:
        Its active workgroup requests.
    """
    return (
        db.session.query(models.WorkGroupRequest)
        .filter_by(institution=institution.id, status=ACTIVE)
        .order_by(models.WorkGroupRequest.time)
        .all()
    )


def get_request(
    institution: models.Institution, request_id: int
) -> Optional[models.WorkGroupRequest]:
    """A workgroup request in this institution, or None."""
    workgroup_request = db.session.get(models.WorkGroupRequest, request_id)
    if workgroup_request is None or workgroup_request.institution != institution.id:
        return None
    return workgroup_request


def decide_request(
    workgroup_request: models.WorkGroupRequest,
    approve: bool,
    actor: models.Person,
) -> None:
    """
    An Admin of the workgroup's institution (a Site Admin for the Default
    Institution) approves or denies a workgroup request. Approving lets the
    workgroup be used; denying deletes it. The PI is notified either way.

    Args:
        workgroup_request: The active request.
        approve: True to approve, False to deny.
        actor: Who is deciding.

    Raises:
        InstitutionActionError: if they may not decide it, or it has already
            been decided.
    """
    institution = workgroup_request.Institution
    if not services.institutions.can(
        actor, institution, InstitutionPermission.APPROVE_WORKGROUPS
    ):
        raise InstitutionActionError("You do not have permission to do this.", 403)
    workgroup = workgroup_request.WorkGroup
    if workgroup_request.status != ACTIVE or not is_pending(workgroup):
        raise InstitutionActionError("This request has already been decided.", 409)

    name = workgroup_request.name
    pi = workgroup_request.pi
    _notify(
        [pi],
        "Your Request to Create a Workgroup",
        f"Your Workgroup request for {escape(name)} at {escape(institution.name)} "
        "has been "
        f"{'approved' if approve else 'denied'}.",
    )
    if approve:
        workgroup_request.status = INACTIVE
        workgroup.approved = True
    else:
        # deleting the workgroup deletes its request too
        db.session.delete(workgroup)
    db.session.commit()


def _notify(
    people: List[models.Person],
    notification_type: str,
    info: str,
    wg_request: str = "",
) -> None:
    for person in people:
        models.Notification.create(
            commit=False,
            person=person.id,
            type=notification_type,
            info=info,
            time=datetime.now(),
            status=ACTIVE,
            wb="",
            wg_request=wg_request,
        )
        services.email_services.send_notification(person)

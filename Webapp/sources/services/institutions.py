"""
Institutions and people's membership of them: who may do what, and the
institution and membership lifecycles (docs/institutions-plan.md §2.4, §3.1).

Every check passes for Site Admins, who also act as the admins of the Default
Institution. The actions raise InstitutionActionError, which the API turns into
an HTTP error, and send notifications and audit events.
"""

from datetime import datetime
from enum import Enum
from typing import Dict, FrozenSet, List, Optional

from flask import current_app
from markupsafe import escape
from sources import models, services
from sources.extensions import db
from sqlalchemy import func
from sqlalchemy.exc import NoResultFound

NAME_MIN_LENGTH = 3
NAME_MAX_LENGTH = 200
DESCRIPTION_MAX_LENGTH = 2000
EMAIL_MAX_LENGTH = 320


class InstitutionPermission(Enum):
    """Something a role in an institution allows."""

    VIEW_MEMBERS = "ViewMembers"
    REQUEST_WORKGROUP = "RequestWorkgroup"
    MANAGE_TEMPLATES = "ManageTemplates"
    EDIT_DETAILS = "EditDetails"
    MANAGE_MEMBERS = "ManageMembers"
    APPROVE_WORKGROUPS = "ApproveWorkgroups"


# What each role adds; a role also has every permission of the roles below it
# (see InstitutionRole). New roles or permissions need no schema change.
_ROLE_GRANTS: Dict[models.InstitutionRole, FrozenSet[InstitutionPermission]] = {
    models.InstitutionRole.MEMBER: frozenset(
        {InstitutionPermission.VIEW_MEMBERS, InstitutionPermission.REQUEST_WORKGROUP}
    ),
    models.InstitutionRole.HS_ADMIN: frozenset(
        {InstitutionPermission.MANAGE_TEMPLATES}
    ),
    models.InstitutionRole.ADMIN: frozenset(
        {
            InstitutionPermission.EDIT_DETAILS,
            InstitutionPermission.MANAGE_MEMBERS,
            InstitutionPermission.APPROVE_WORKGROUPS,
        }
    ),
}


def permissions_of(role: models.InstitutionRole) -> FrozenSet[InstitutionPermission]:
    """
    Everything a role allows, including what the roles below it allow.

    Args:
        role: The institution role.

    Returns:
        Its permissions.
    """
    return frozenset().union(
        *(grants for granted, grants in _ROLE_GRANTS.items() if role.includes(granted))
    )


class InstitutionActionError(Exception):
    """An institution action that can't be done, with the HTTP status to report."""

    def __init__(self, message: str, status_code: int = 400):
        super().__init__(message)
        self.message = message
        self.status_code = status_code


# --- lookups ----------------------------------------------------------------


def get_default_institution() -> models.Institution:
    """
    Returns the Default Institution, which every user belongs to and new
    workgroups are created in. Everything else should take its institution from
    the workgroup it belongs to.

    Returns:
        The default institution.

    Raises:
        sqlalchemy.exc.NoResultFound: if the database has no default institution
            (run `flask seed-db`).
    """
    return (
        db.session.query(models.Institution)
        .filter(models.Institution.is_default.is_(True))
        .one()
    )


def get_institution(institution_id: int) -> Optional[models.Institution]:
    """The institution with this id, or None."""
    return db.session.get(models.Institution, institution_id)


def get_membership(
    person: Optional[models.Person], institution: models.Institution
) -> Optional[models.InstitutionMembership]:
    """
    A person's membership of an institution, Active or Pending.

    Args:
        person: The person, or None for an anonymous user.
        institution: The institution.

    Returns:
        The membership, or None.
    """
    if person is None:
        return None
    return (
        db.session.query(models.InstitutionMembership)
        .filter_by(person_id=person.id, institution_id=institution.id)
        .first()
    )


def institutions_for(person: models.Person) -> List[models.InstitutionMembership]:
    """
    A person's memberships, Active and Pending, Default Institution first.

    Args:
        person: The person.

    Returns:
        Their memberships.
    """
    return (
        db.session.query(models.InstitutionMembership)
        .join(models.Institution)
        .filter(models.InstitutionMembership.person_id == person.id)
        .order_by(models.Institution.is_default.desc(), models.Institution.name)
        .all()
    )


def admins_of(institution: models.Institution) -> List[models.Person]:
    """
    Who decides requests for an institution: its Active Admins, or the Site
    Admins for the Default Institution.

    Args:
        institution: The institution.

    Returns:
        The people to notify.
    """
    if institution.is_default:
        return [
            user.Person
            for user in db.session.query(models.User)
            .join(models.Role)
            .filter(models.Role.name == models.SiteRole.SITE_ADMIN.value)
            .all()
        ]
    return [membership.person for membership in _active_admin_memberships(institution)]


def _active_admin_memberships(
    institution: models.Institution,
) -> List[models.InstitutionMembership]:
    return (
        db.session.query(models.InstitutionMembership)
        .filter_by(
            institution_id=institution.id,
            role=models.InstitutionRole.ADMIN,
            status=models.MembershipStatus.ACTIVE,
        )
        .all()
    )


def normalise_name(name: str) -> str:
    """
    The form in which institution names must be unique: spaces and dashes
    removed, lower-cased (as models.institution.normalised_name_expression).

    Args:
        name: An institution name.

    Returns:
        The normalised name.
    """
    return services.utils.remove_spaces_and_dashes(name).lower()


def find_by_name(name: str) -> Optional[models.Institution]:
    """The institution whose name matches once normalised, or None."""
    return (
        db.session.query(models.Institution)
        .filter(
            models.institution.normalised_name_expression(models.Institution.name)
            == normalise_name(name)
        )
        .first()
    )


def search(
    query: str = "",
    status: Optional[models.InstitutionStatus] = models.InstitutionStatus.ACTIVE,
) -> List[models.Institution]:
    """
    Institutions whose name contains the query (case-insensitive), by name.

    Args:
        query: Text to look for; empty matches everything.
        status: Only institutions with this status, or None for all.

    Returns:
        The matching institutions.
    """
    institutions = db.session.query(models.Institution)
    if status is not None:
        institutions = institutions.filter(models.Institution.status == status)
    if query:
        pattern = (
            "%"
            + query.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_")
            + "%"
        )
        institutions = institutions.filter(
            models.Institution.name.ilike(pattern, escape="\\")
        )
    return institutions.order_by(func.lower(models.Institution.name)).all()


def member_count(institution: models.Institution) -> int:
    """The number of Active members."""
    return (
        db.session.query(models.InstitutionMembership)
        .filter_by(institution_id=institution.id, status=models.MembershipStatus.ACTIVE)
        .count()
    )


# --- permissions ------------------------------------------------------------


def is_site_admin(user: Optional[models.User]) -> bool:
    """
    Whether a user is a Site Admin.

    Args:
        user: The user, e.g. flask_login.current_user, which may be anonymous.

    Returns:
        True for a logged-in Site Admin.
    """
    return (
        user is not None
        and getattr(user, "is_authenticated", False)
        and user.Role is not None
        and user.Role.name == models.SiteRole.SITE_ADMIN.value
    )


def _person_is_site_admin(person: Optional[models.Person]) -> bool:
    return person is not None and is_site_admin(person.user)


def has_institution_role(
    person: Optional[models.Person],
    institution: models.Institution,
    min_role: models.InstitutionRole,
) -> bool:
    """
    Whether a person holds at least a role, actively, in an institution. Site
    Admins pass every check.

    Args:
        person: The person, or None for an anonymous user.
        institution: The institution.
        min_role: The lowest acceptable role.

    Returns:
        True if they do.
    """
    if _person_is_site_admin(person):
        return True
    membership = get_membership(person, institution)
    return (
        membership is not None
        and membership.status == models.MembershipStatus.ACTIVE
        and membership.role.includes(min_role)
    )


def can(
    person: Optional[models.Person],
    institution: models.Institution,
    permission: InstitutionPermission,
) -> bool:
    """
    Whether a person has a permission in an institution. Site Admins have every
    permission everywhere; nobody but them can change an archived institution.

    Args:
        person: The person, or None for an anonymous user.
        institution: The institution.
        permission: The permission.

    Returns:
        True if they have it.
    """
    if _person_is_site_admin(person):
        return True
    membership = get_membership(person, institution)
    if membership is None or membership.status != models.MembershipStatus.ACTIVE:
        return False
    if (
        institution.status == models.InstitutionStatus.ARCHIVED
        and permission != InstitutionPermission.VIEW_MEMBERS
    ):
        return False
    return permission in permissions_of(membership.role)


def permissions_in(person: models.Person, institution: models.Institution) -> List[str]:
    """The names of a person's permissions in an institution, for the client."""
    return sorted(
        permission.value
        for permission in InstitutionPermission
        if can(person, institution, permission)
    )


def can_manage_institution(
    person: Optional[models.Person], institution: models.Institution
) -> bool:
    """Whether a person may manage an institution's members and details."""
    return can(person, institution, InstitutionPermission.MANAGE_MEMBERS)


def can_manage_institution_templates(
    person: Optional[models.Person], institution: models.Institution
) -> bool:
    """Whether a person may manage an institution's COSHH templates."""
    return can(person, institution, InstitutionPermission.MANAGE_TEMPLATES)


def can_view(person: Optional[models.Person], institution: models.Institution) -> bool:
    """
    Whether a person may see an institution at all: anyone can see an Active
    one; a Pending one only its requester; an Archived one only its members.
    Site Admins see everything.

    Args:
        person: The person.
        institution: The institution.

    Returns:
        True if they may see it.
    """
    if _person_is_site_admin(person):
        return True
    if institution.status == models.InstitutionStatus.ACTIVE:
        return True
    if institution.status == models.InstitutionStatus.PENDING:
        return person is not None and institution.created_by == person.id
    membership = get_membership(person, institution)
    return (
        membership is not None and membership.status == models.MembershipStatus.ACTIVE
    )


def has_role_in_any_institution(
    person: Optional[models.Person], min_role: models.InstitutionRole
) -> bool:
    """
    Whether a person holds at least the given role, actively, in any institution.

    Args:
        person: The person, or None for an anonymous user.
        min_role: The lowest acceptable role.

    Returns:
        True if they do.
    """
    if person is None:
        return False
    return db.session.query(
        db.session.query(models.InstitutionMembership)
        .filter(
            models.InstitutionMembership.person_id == person.id,
            models.InstitutionMembership.status == models.MembershipStatus.ACTIVE,
            models.InstitutionMembership.role.in_(
                models.InstitutionRole.at_least(min_role)
            ),
        )
        .exists()
    ).scalar()


def membership_required() -> bool:
    """
    Whether creating workbooks, reactions and COSHH forms needs membership of
    their institution: the INSTITUTION_MEMBERSHIP_REQUIRED setting, off until
    the membership backfill has been verified in production.
    """
    return bool(current_app.config.get("INSTITUTION_MEMBERSHIP_REQUIRED", False))


def membership_refusal(
    person: Optional[models.Person], institution: models.Institution, place: str
) -> Optional[str]:
    """
    Why a person can't create workbooks, reactions or COSHH forms in an
    institution, or None if they can: they must be an Active member of it,
    when membership_required(). Site Admins always can.

    Args:
        person: Who is creating something.
        institution: The institution it would belong to.
        place: Where they are working, for the message, e.g. "the Workgroup X".

    Returns:
        A message to show, or None.
    """
    if not membership_required() or has_institution_role(
        person, institution, models.InstitutionRole.MEMBER
    ):
        return None
    return (
        f"{place[0].upper()}{place[1:]} belongs to {institution.name}. Only its "
        "members can create workbooks, reactions or COSHH forms there. Ask to "
        "join it from the Institutions page."
    )


# --- membership -------------------------------------------------------------


def add_membership(
    person: models.Person,
    institution: models.Institution,
    role: models.InstitutionRole = models.InstitutionRole.MEMBER,
    status: models.MembershipStatus = models.MembershipStatus.ACTIVE,
    approved_by: Optional[models.Person] = None,
    commit: bool = True,
) -> models.InstitutionMembership:
    """
    Makes a person a member of an institution.

    Args:
        person: The new member.
        institution: The institution.
        role: Their role in it.
        status: Active, or pending approval.
        approved_by: Who approved the membership, if anyone.
        commit: Whether to commit the session.

    Returns:
        The membership.
    """
    return models.InstitutionMembership.create(
        commit=commit,
        person=person,
        institution=institution,
        role=role,
        status=status,
        approver=approved_by,
        created_at=datetime.now(),
    )


def join_default_institution(person: models.Person, commit: bool = True) -> None:
    """
    Makes a new user an Active Member of the Default Institution, if the
    database has one and they aren't already.

    Args:
        person: The new user's person.
        commit: Whether to commit the session.
    """
    try:
        institution = get_default_institution()
    except NoResultFound:
        current_app.logger.warning(
            "No default institution: run `flask seed-db`. %s was not added to one.",
            person.id,
        )
        return
    if get_membership(person, institution) is None:
        add_membership(person, institution, commit=commit)


def request_membership(
    person: models.Person, institution: models.Institution
) -> models.InstitutionMembership:
    """
    Asks to join an institution. Its admins are notified and decide.

    Args:
        person: Who wants to join.
        institution: The institution.

    Returns:
        The Pending membership.
    """
    if institution.status != models.InstitutionStatus.ACTIVE:
        raise InstitutionActionError("This institution isn't taking members.", 409)
    if institution.is_default:
        raise InstitutionActionError(
            "Everyone is already a member of the Default Institution.", 409
        )
    existing = get_membership(person, institution)
    if existing is not None:
        if existing.status == models.MembershipStatus.PENDING:
            raise InstitutionActionError(
                "You have already asked to join this institution.", 409
            )
        raise InstitutionActionError(
            "You are already a member of this institution.", 409
        )
    membership = add_membership(
        person, institution, status=models.MembershipStatus.PENDING, commit=False
    )
    _notify(
        admins_of(institution),
        "Institution Membership Request",
        f"{escape(person.user.fullname)} has asked to join {escape(institution.name)}.",
    )
    db.session.commit()
    services.institution_history.record(
        person, institution, "Membership Requested", member=person
    )
    return membership


def decide_membership(
    membership: models.InstitutionMembership, approve: bool, actor: models.Person
) -> None:
    """
    Approves or denies a request to join. A denied request is deleted.

    Args:
        membership: The Pending membership.
        approve: True to approve, False to deny.
        actor: The admin deciding.
    """
    institution = membership.institution
    _require(can_manage_institution(actor, institution))
    if membership.status != models.MembershipStatus.PENDING:
        raise InstitutionActionError("This request has already been decided.", 409)
    person = membership.person
    if approve:
        membership.status = models.MembershipStatus.ACTIVE
        membership.approver = actor
        action, outcome = "Membership Approved", "approved"
    else:
        db.session.delete(membership)
        action, outcome = "Membership Denied", "denied"
    _notify(
        [person],
        "Institution Membership Decision",
        f"Your request to join {escape(institution.name)} has been {outcome}.",
    )
    db.session.commit()
    services.institution_history.record(
        actor,
        institution,
        action,
        member=person,
        new_role=models.InstitutionRole.MEMBER.value if approve else None,
    )


def remove_member(
    membership: models.InstitutionMembership, actor: models.Person
) -> None:
    """
    Removes someone from an institution, or lets them leave it. Nobody leaves
    the Default Institution, and the last Admin can't be removed.

    Args:
        membership: The membership to end (Active or Pending).
        actor: An admin of the institution, or the member themselves.
    """
    institution = membership.institution
    person = membership.person
    leaving = actor.id == person.id
    _require(leaving or can_manage_institution(actor, institution))
    if institution.is_default:
        raise InstitutionActionError("Nobody can leave the Default Institution.", 409)
    _protect_last_admin(membership)
    old_role = membership.role.value
    db.session.delete(membership)
    if not leaving:
        _notify(
            [person],
            "Institution Membership Removed",
            f"You have been removed from {escape(institution.name)}.",
        )
    db.session.commit()
    services.institution_history.record(
        actor,
        institution,
        "Member Left" if leaving else "Member Removed",
        member=person,
        old_role=old_role,
    )


def set_member_role(
    membership: models.InstitutionMembership,
    role: models.InstitutionRole,
    actor: models.Person,
) -> None:
    """
    Changes an Active member's role. The last Admin can't be demoted; a Site
    Admin can always make someone else Admin first.

    Args:
        membership: The Active membership.
        role: The new role.
        actor: An admin of the institution.
    """
    institution = membership.institution
    _require(can_manage_institution(actor, institution))
    if membership.status != models.MembershipStatus.ACTIVE:
        raise InstitutionActionError(
            "Approve this person's request before changing their role.", 409
        )
    if membership.role == role:
        return
    if not role.includes(models.InstitutionRole.ADMIN):
        _protect_last_admin(membership)
    old_role = membership.role.value
    membership.role = role
    _notify(
        [membership.person],
        "Institution Role Change",
        f"Your role in {escape(institution.name)} is now {escape(role.value)}.",
    )
    db.session.commit()
    services.institution_history.record(
        actor,
        institution,
        "Role Changed",
        member=membership.person,
        old_role=old_role,
        new_role=role.value,
    )


def assign_admin(
    institution: models.Institution, email: str, actor: models.Person
) -> models.InstitutionMembership:
    """
    A Site Admin makes someone an Admin of an institution: promoting a member,
    approving a pending request, or adding someone who isn't a member yet. With
    set_member_role this transfers an institution to a new Admin.

    Args:
        institution: An Active institution other than the Default Institution.
        email: The new Admin's email address.
        actor: The Site Admin.

    Returns:
        Their Active Admin membership.
    """
    _require(_person_is_site_admin(actor))
    if institution.is_default:
        raise InstitutionActionError(
            "Site Admins act as the Default Institution's Admins.", 409
        )
    if institution.status != models.InstitutionStatus.ACTIVE:
        raise InstitutionActionError(
            "Only an Active institution can be given an Admin.", 409
        )
    user = services.user.from_email((email or "").strip())
    if user is None:
        raise InstitutionActionError("No user has that email address.", 404)
    person = user.Person
    membership = get_membership(person, institution)
    old_role = None
    if membership is None:
        membership = add_membership(
            person,
            institution,
            role=models.InstitutionRole.ADMIN,
            approved_by=actor,
            commit=False,
        )
    else:
        if membership.status == models.MembershipStatus.ACTIVE:
            if membership.role == models.InstitutionRole.ADMIN:
                raise InstitutionActionError(
                    f"{user.fullname} is already an Admin.", 409
                )
            old_role = membership.role.value
        membership.role = models.InstitutionRole.ADMIN
        membership.status = models.MembershipStatus.ACTIVE
        membership.approved_by = actor.id
    _notify(
        [person],
        "Institution Role Change",
        f"You are now an Admin of {escape(institution.name)}.",
    )
    db.session.commit()
    services.institution_history.record(
        actor,
        institution,
        "Admin Assigned",
        member=person,
        old_role=old_role,
        new_role=models.InstitutionRole.ADMIN.value,
    )
    return membership


def _protect_last_admin(membership: models.InstitutionMembership) -> None:
    """Refuses to remove or demote the only Active Admin of an institution."""
    if (
        membership.role == models.InstitutionRole.ADMIN
        and membership.status == models.MembershipStatus.ACTIVE
        and not membership.institution.is_default
        and len(_active_admin_memberships(membership.institution)) == 1
    ):
        raise InstitutionActionError(
            "This is the institution's only Admin. Make someone else Admin first.",
            409,
        )


# --- institution lifecycle --------------------------------------------------


def _clean_details(
    name: Optional[str] = None,
    description: Optional[str] = None,
    contact_email: Optional[str] = None,
    institution: Optional[models.Institution] = None,
) -> Dict[str, Optional[str]]:
    """
    Validates and tidies institution details; only the ones given are returned.

    Args:
        name: A new name, checked for normalised uniqueness.
        description: A new description.
        contact_email: A new contact email; empty clears it.
        institution: The institution being edited, if any (it may keep its name).

    Returns:
        The cleaned details, by column name.
    """
    details: Dict[str, Optional[str]] = {}
    if name is not None:
        name = " ".join(name.split())  # as auxiliary.sanitise_user_input
        if not NAME_MIN_LENGTH <= len(name) <= NAME_MAX_LENGTH:
            raise InstitutionActionError(
                f"Institution names must be {NAME_MIN_LENGTH} to {NAME_MAX_LENGTH} "
                "characters long."
            )
        existing = find_by_name(name)
        if existing is not None and existing is not institution:
            raise InstitutionActionError(
                "An institution with this name already exists.", 409
            )
        details["name"] = name
    if description is not None:
        description = description.strip()
        if len(description) > DESCRIPTION_MAX_LENGTH:
            raise InstitutionActionError(
                f"Descriptions can be at most {DESCRIPTION_MAX_LENGTH} characters."
            )
        details["description"] = description
    if contact_email is not None:
        contact_email = contact_email.strip()
        if contact_email and (
            "@" not in contact_email or len(contact_email) > EMAIL_MAX_LENGTH
        ):
            raise InstitutionActionError("The contact email isn't valid.")
        details["contact_email"] = contact_email or None
    return details


def request_institution(
    person: models.Person,
    name: str,
    description: str = "",
    contact_email: str = "",
) -> models.Institution:
    """
    Asks for a new institution. It is Pending until a Site Admin decides, and
    only the requester and Site Admins can see it until then.

    Args:
        person: The requester, who becomes its Admin if it is approved.
        name: Its name, unique once normalised.
        description: What it is.
        contact_email: Who to contact about it.

    Returns:
        The Pending institution.
    """
    details = _clean_details(name, description, contact_email)
    institution = models.Institution.create(
        commit=False,
        time_of_creation=datetime.now(),
        created_by=person.id,
        status=models.InstitutionStatus.PENDING,
        **details,
    )
    db.session.flush()
    _notify(
        admins_of(get_default_institution()),
        "New Institution Request",
        f"{escape(person.user.fullname)} has requested a new institution, "
        f"{escape(institution.name)}. Go to "
        '<a href="/spa/institutions/manage" id="manage_institutions">Manage '
        "institutions</a> to decide.",
    )
    db.session.commit()
    services.institution_history.record(person, institution, "Institution Requested")
    return institution


def decide_institution(
    institution: models.Institution, approve: bool, actor: models.Person
) -> None:
    """
    A Site Admin approves or denies an institution request. On approval it
    becomes Active and its requester its Admin; a denied request is deleted.

    Args:
        institution: The Pending institution.
        approve: True to approve, False to deny.
        actor: The Site Admin deciding.
    """
    _require(_person_is_site_admin(actor))
    if institution.status != models.InstitutionStatus.PENDING:
        raise InstitutionActionError("This request has already been decided.", 409)
    requester = institution.creator
    name = institution.name
    if approve:
        institution.status = models.InstitutionStatus.ACTIVE
        institution.updated_at = datetime.now()
        if requester is not None:
            add_membership(
                requester,
                institution,
                role=models.InstitutionRole.ADMIN,
                approved_by=actor,
                commit=False,
            )
    if requester is not None:
        _notify(
            [requester],
            "Institution Request Decision",
            f"Your request for the institution {escape(name)} has been "
            f"{'approved. You are its Admin' if approve else 'denied'}.",
        )
    # record before a denied institution is deleted, while it has an id
    services.institution_history.record(
        actor,
        institution,
        "Institution Approved" if approve else "Institution Denied",
        member=requester,
        new_role=models.InstitutionRole.ADMIN.value if approve else None,
    )
    if not approve:
        db.session.delete(institution)
    db.session.commit()


def update_institution(
    institution: models.Institution,
    actor: models.Person,
    name: Optional[str] = None,
    description: Optional[str] = None,
    contact_email: Optional[str] = None,
) -> None:
    """
    Edits an institution's details. Its Admins can change the description and
    contact email; only Site Admins can rename it.

    Args:
        institution: The institution.
        actor: Who is editing.
        name: A new name (Site Admins only).
        description: A new description.
        contact_email: A new contact email; empty clears it.
    """
    _require(can(actor, institution, InstitutionPermission.EDIT_DETAILS))
    renaming = name is not None and name.strip() != institution.name
    if renaming and not _person_is_site_admin(actor):
        raise InstitutionActionError("Only Site Admins can rename an institution.", 403)
    details = _clean_details(
        name if renaming else None, description, contact_email, institution
    )
    old_name = institution.name
    for column, value in details.items():
        setattr(institution, column, value)
    institution.updated_at = datetime.now()
    db.session.commit()
    services.institution_history.record(
        actor,
        institution,
        f"Institution Renamed from {old_name}" if renaming else "Institution Updated",
    )


def archive_institution(institution: models.Institution, actor: models.Person) -> None:
    """
    A Site Admin archives an institution, which makes it read-only.

    Args:
        institution: The institution; not the Default Institution.
        actor: The Site Admin.
    """
    _require(_person_is_site_admin(actor))
    if institution.is_default:
        raise InstitutionActionError("The Default Institution can't be archived.", 409)
    if institution.status != models.InstitutionStatus.ACTIVE:
        raise InstitutionActionError("Only an Active institution can be archived.", 409)
    institution.status = models.InstitutionStatus.ARCHIVED
    institution.updated_at = datetime.now()
    db.session.commit()
    services.institution_history.record(actor, institution, "Institution Archived")


def delete_institution(institution: models.Institution, actor: models.Person) -> None:
    """
    A Site Admin deletes an institution that holds nothing: no workgroups, no
    templates, no COSHH forms, no export, approval or transfer records and no
    members besides its creator. Anything else must be archived instead.

    Args:
        institution: The institution; not the Default Institution.
        actor: The Site Admin.
    """
    _require(_person_is_site_admin(actor))
    if institution.is_default:
        raise InstitutionActionError("The Default Institution can't be deleted.", 409)
    holds_data = any(
        db.session.query(model).filter(column == institution.id).first()
        for model, column in (
            (models.WorkGroup, models.WorkGroup.institution),
            (models.WorkGroupRequest, models.WorkGroupRequest.institution),
            (models.Template, models.Template.institution_id),
            (models.TemplateInstance, models.TemplateInstance.institution_id),
            # records that keep the institution they were made in
            (models.DataExportRequest, models.DataExportRequest.institution),
            (
                models.ReactionApprovalRequest,
                models.ReactionApprovalRequest.institution,
            ),
            (
                models.WorkGroupTransferRequest,
                models.WorkGroupTransferRequest.from_institution_id,
            ),
            (
                models.WorkGroupTransferRequest,
                models.WorkGroupTransferRequest.to_institution_id,
            ),
        )
    )
    other_members = [
        membership
        for membership in institution.memberships
        if membership.person_id != institution.created_by
    ]
    if holds_data or other_members:
        raise InstitutionActionError(
            "This institution has workgroups, templates or members. Archive it "
            "instead.",
            409,
        )
    services.institution_history.record(actor, institution, "Institution Deleted")
    db.session.delete(institution)
    db.session.commit()


# --- helpers ----------------------------------------------------------------


def _require(allowed: bool) -> None:
    if not allowed:
        raise InstitutionActionError("You do not have permission to do this.", 403)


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

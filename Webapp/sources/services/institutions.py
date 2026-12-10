"""Institutions and people's membership of them."""

from datetime import datetime
from typing import Optional

from sources import models
from sources.extensions import db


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

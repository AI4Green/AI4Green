from datetime import datetime
from enum import Enum

from sources.extensions import db

from .base import Model


class InstitutionRole(Enum):
    """
    A person's role in one institution. The roles are ordered: each includes the
    privileges of those before it, so an Admin is also an H&S Admin and a Member.
    """

    MEMBER = "Member"
    HS_ADMIN = "H&S Admin"
    ADMIN = "Admin"

    @property
    def rank(self) -> int:
        """The role's position in the ordering; higher includes lower."""
        return list(InstitutionRole).index(self)

    def includes(self, other: "InstitutionRole") -> bool:
        """
        Whether this role has at least the privileges of another.

        Args:
            other: The role to compare with.

        Returns:
            True if this role is the same as, or above, other.
        """
        return self.rank >= other.rank

    @classmethod
    def at_least(cls, minimum: "InstitutionRole") -> list:
        """
        Every role that includes the given one, e.g. for an SQL IN filter.

        Args:
            minimum: The lowest acceptable role.

        Returns:
            The roles from minimum upwards.
        """
        return [role for role in cls if role.includes(minimum)]


class MembershipStatus(Enum):
    PENDING = "PENDING"
    ACTIVE = "ACTIVE"


class InstitutionMembership(Model):
    """A person's membership of an institution, and their role in it."""

    __tablename__ = "InstitutionMembership"
    __table_args__ = (
        db.UniqueConstraint(
            "person_id", "institution_id", name="uq_InstitutionMembership_person_id"
        ),
    )

    id = db.Column(db.Integer, primary_key=True)
    person_id = db.Column(
        db.Integer,
        db.ForeignKey("Person.id", ondelete="CASCADE"),
        nullable=False,
        index=True,
    )
    institution_id = db.Column(
        db.Integer,
        db.ForeignKey("Institution.id", ondelete="CASCADE"),
        nullable=False,
        index=True,
    )
    role = db.Column(
        db.Enum(InstitutionRole), nullable=False, default=InstitutionRole.MEMBER
    )
    status = db.Column(
        db.Enum(MembershipStatus), nullable=False, default=MembershipStatus.PENDING
    )
    created_at = db.Column(db.DateTime, nullable=False, default=datetime.now)
    approved_by = db.Column(
        db.Integer, db.ForeignKey("Person.id", ondelete="SET NULL"), nullable=True
    )

    person = db.relationship(
        "Person",
        foreign_keys=[person_id],
        backref=db.backref(
            "institution_memberships",
            cascade="all, delete-orphan",
            passive_deletes=True,
        ),
    )
    institution = db.relationship("Institution", back_populates="memberships")
    approver = db.relationship("Person", foreign_keys=[approved_by])

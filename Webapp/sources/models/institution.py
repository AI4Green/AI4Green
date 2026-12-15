from enum import Enum

import sqlalchemy as sa
from sources.extensions import db

from .base import Model

# The institution every user belongs to, and the one new workgroups are created
# in. It is found by its is_default flag; the name is only used when seeding it.
DEFAULT_INSTITUTION_NAME = "Default Institution"


class InstitutionStatus(Enum):
    PENDING = "PENDING"
    ACTIVE = "ACTIVE"
    ARCHIVED = "ARCHIVED"


class Institution(Model):
    __tablename__ = "Institution"

    id = db.Column(db.Integer, primary_key=True)
    name = db.Column(db.Text, nullable=False, unique=True)
    description = db.Column(db.Text, nullable=False, default="", server_default="")
    contact_email = db.Column(db.Text, nullable=True)
    time_of_creation = db.Column(db.DateTime)
    updated_at = db.Column(db.DateTime)
    created_by = db.Column(
        db.Integer, db.ForeignKey("Person.id", ondelete="SET NULL"), nullable=True
    )
    status = db.Column(
        db.Enum(InstitutionStatus),
        nullable=False,
        default=InstitutionStatus.ACTIVE,
        server_default=InstitutionStatus.ACTIVE.name,
    )
    # only one institution may have this set (see uq_Institution_is_default)
    is_default = db.Column(
        db.Boolean, nullable=False, default=False, server_default=sa.false()
    )

    # the COSHH template its forms start from: a stock template or its own.
    # use_alter: Template.institution_id points back here, so the tables
    # depend on each other.
    default_coshh_template_id = db.Column(
        db.Integer,
        db.ForeignKey(
            "Template.id",
            ondelete="SET NULL",
            use_alter=True,
            name="fk_Institution_default_coshh_template_id_Template",
        ),
        nullable=True,
    )

    creator = db.relationship("Person", foreign_keys=[created_by])
    default_coshh_template = db.relationship(
        "Template", foreign_keys=[default_coshh_template_id], post_update=True
    )
    memberships = db.relationship(
        "InstitutionMembership",
        back_populates="institution",
        cascade="all, delete-orphan",
        passive_deletes=True,
    )


def normalised_name_expression(name_column):
    """
    The SQL form of the name normalisation also used for workgroup names
    (services.utils.remove_spaces_and_dashes, compared case-insensitively):
    spaces and dashes removed, lower-cased.

    Args:
        name_column: The name column or expression to normalise.

    Returns:
        A SQL expression.
    """
    return sa.func.lower(
        sa.func.replace(sa.func.replace(name_column, " ", ""), "-", "")
    )


# Two institutions may not have the same name once normalised, e.g.
# "University of X" and "university-of-x".
db.Index(
    "uq_Institution_normalised_name",
    normalised_name_expression(Institution.name),
    unique=True,
)
# At most one default institution.
db.Index(
    "uq_Institution_is_default",
    Institution.is_default,
    unique=True,
    postgresql_where=Institution.is_default,
)

from enum import Enum

from sources.extensions import db

from .base import Model


class SiteRole(Enum):
    """
    The site-wide roles, stored by name in the Role table. Institution-scoped
    roles are InstitutionRole.
    """

    STANDARD = "Standard"
    SITE_ADMIN = "Site Admin"


class Role(Model):
    __tablename__ = "Role"

    id = db.Column(db.Integer, primary_key=True)
    name = db.Column(db.Text, nullable=False)
    role_description = db.Column(db.Text, nullable=False)

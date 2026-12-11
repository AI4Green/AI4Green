"""
Tests for the institution membership schema (AB#258347): roles, the default
institution, membership, the institution constraints and the add-user CLI.
"""

from datetime import datetime

import pytest
from flask import Flask
from flask.testing import FlaskClient, FlaskCliRunner
from sources import models, services
from sources.commands.commands import add_user
from sources.extensions import db
from sqlalchemy.exc import IntegrityError
from tests.populate_database import add_test_user
from tests.utils import login

PASSWORD = "membership_pw"


def _person(username: str) -> models.Person:
    """
    Adds a verified user and returns their Person, who (like every new user) is an
    Active Member of the Default Institution.
    """
    return add_test_user(
        username=username,
        email=f"{username}@test.com",
        fullname=username,
        password=PASSWORD,
        verified=True,
    )


def _default_membership(person: models.Person) -> models.InstitutionMembership:
    """A person's membership of the Default Institution."""
    return services.institutions.get_membership(
        person, services.institutions.get_default_institution()
    )


# --- InstitutionRole ordering -----------------------------------------------


@pytest.mark.parametrize(
    "role, other, expected",
    [
        (models.InstitutionRole.ADMIN, models.InstitutionRole.HS_ADMIN, True),
        (models.InstitutionRole.ADMIN, models.InstitutionRole.MEMBER, True),
        (models.InstitutionRole.HS_ADMIN, models.InstitutionRole.MEMBER, True),
        (models.InstitutionRole.HS_ADMIN, models.InstitutionRole.HS_ADMIN, True),
        (models.InstitutionRole.HS_ADMIN, models.InstitutionRole.ADMIN, False),
        (models.InstitutionRole.MEMBER, models.InstitutionRole.HS_ADMIN, False),
    ],
)
def test_institution_role_includes(role, other, expected):
    assert role.includes(other) is expected


def test_institution_role_at_least():
    assert models.InstitutionRole.at_least(models.InstitutionRole.HS_ADMIN) == [
        models.InstitutionRole.HS_ADMIN,
        models.InstitutionRole.ADMIN,
    ]


# --- default institution and membership -------------------------------------


def test_default_institution_is_flagged_and_active(app: Flask):
    with app.app_context():
        institution = services.institutions.get_default_institution()
        assert institution.is_default is True
        assert institution.status == models.InstitutionStatus.ACTIVE
        assert institution.name == models.DEFAULT_INSTITUTION_NAME


@pytest.mark.parametrize(
    "role, status, min_role, expected",
    [
        (
            models.InstitutionRole.HS_ADMIN,
            models.MembershipStatus.ACTIVE,
            models.InstitutionRole.HS_ADMIN,
            True,
        ),
        (
            models.InstitutionRole.ADMIN,
            models.MembershipStatus.ACTIVE,
            models.InstitutionRole.HS_ADMIN,
            True,
        ),
        (
            models.InstitutionRole.MEMBER,
            models.MembershipStatus.ACTIVE,
            models.InstitutionRole.HS_ADMIN,
            False,
        ),
        # a pending membership grants nothing
        (
            models.InstitutionRole.HS_ADMIN,
            models.MembershipStatus.PENDING,
            models.InstitutionRole.HS_ADMIN,
            False,
        ),
    ],
)
def test_has_role_in_any_institution(app: Flask, role, status, min_role, expected):
    with app.app_context():
        person = _person(f"membership_{role.name}_{status.name}".lower())
        membership = _default_membership(person)
        membership.role, membership.status = role, status
        db.session.commit()
        assert (
            services.institutions.has_role_in_any_institution(person, min_role)
            is expected
        )


def test_has_role_in_any_institution_anonymous():
    assert (
        services.institutions.has_role_in_any_institution(
            None, models.InstitutionRole.MEMBER
        )
        is False
    )


def test_membership_is_unique_per_person_and_institution(app: Flask):
    with app.app_context():
        person = _person("membership_duplicate")
        institution = services.institutions.get_default_institution()
        with pytest.raises(IntegrityError):
            with db.session.begin_nested():
                services.institutions.add_membership(person, institution, commit=False)
        db.session.rollback()


def test_deleting_a_person_deletes_their_memberships(app: Flask):
    """The admin dashboard deletes users this way; memberships must not block it."""
    with app.app_context():
        person = _person("membership_deleted")
        assert _default_membership(person) is not None
        person_id = person.id
        db.session.delete(person.user)
        db.session.delete(person)
        db.session.commit()
        assert (
            db.session.query(models.InstitutionMembership)
            .filter_by(person_id=person_id)
            .count()
            == 0
        )


# --- Institution constraints ------------------------------------------------


@pytest.mark.parametrize(
    "duplicate_name",
    [
        models.DEFAULT_INSTITUTION_NAME.upper(),
        "default-institution",
        " Default  Institution ",
    ],
)
def test_institution_names_are_unique_once_normalised(app: Flask, duplicate_name):
    with app.app_context():
        with pytest.raises(IntegrityError):
            with db.session.begin_nested():
                models.Institution.create(commit=False, name=duplicate_name)
                db.session.flush()
        db.session.rollback()


def test_only_one_institution_can_be_default(app: Flask):
    with app.app_context():
        with pytest.raises(IntegrityError):
            with db.session.begin_nested():
                models.Institution.create(
                    commit=False, name="Second Default", is_default=True
                )
                db.session.flush()
        db.session.rollback()


def test_institution_with_workgroups_cannot_be_deleted(app: Flask):
    with app.app_context():
        institution = models.Institution.create(name="Restricted University")
        models.WorkGroup.create(
            name="Restricted WG",
            institution=institution.id,
            principal_investigator=[],
        )
        with pytest.raises(IntegrityError):
            with db.session.begin_nested():
                db.session.execute(
                    models.Institution.__table__.delete().where(
                        models.Institution.id == institution.id
                    )
                )
        db.session.rollback()
        assert db.session.get(models.Institution, institution.id) is not None


def test_new_institution_defaults(app: Flask):
    with app.app_context():
        institution = models.Institution.create(
            name="Defaults University", time_of_creation=datetime.now()
        )
        assert institution.status == models.InstitutionStatus.ACTIVE
        assert institution.is_default is False


# --- site roles -------------------------------------------------------------


def test_new_user_defaults_to_standard_role(app: Flask):
    with app.app_context():
        person = _person("membership_default_role")
        assert person.user.Role.name == models.SiteRole.STANDARD.value


@pytest.mark.parametrize(
    "cli_role, site_role, institution_role",
    [
        ("site admin", models.SiteRole.SITE_ADMIN, models.InstitutionRole.MEMBER),
        ("standard", models.SiteRole.STANDARD, models.InstitutionRole.MEMBER),
        ("H&S admin", models.SiteRole.STANDARD, models.InstitutionRole.HS_ADMIN),
    ],
)
def test_add_user_cli(
    app: Flask, runner: FlaskCliRunner, cli_role, site_role, institution_role
):
    username = "cli_" + cli_role.replace(" ", "_").replace("&", "")
    result = runner.invoke(
        add_user,
        [
            "--username",
            username,
            "--email",
            f"{username}@test.com",
            "--fullname",
            username,
            "--password",
            PASSWORD,
            "--role",
            cli_role,
        ],
    )
    assert result.exit_code == 0, result.output
    with app.app_context():
        user = services.user.from_email(f"{username}@test.com")
        assert user.Role.name == site_role.value
        (membership,) = user.Person.institution_memberships
        assert membership.institution.is_default
        assert membership.role == institution_role
        assert membership.status == models.MembershipStatus.ACTIVE


# --- Jinja navbar -----------------------------------------------------------


def test_home_shows_admin_dashboard_link_to_site_admins(
    app: Flask, client: FlaskClient
):
    with app.app_context():
        person = _person("membership_site_admin")
        person.user.role = (
            db.session.query(models.Role)
            .filter_by(name=models.SiteRole.SITE_ADMIN.value)
            .one()
            .id
        )
        db.session.commit()
    login(client, "membership_site_admin", PASSWORD)
    response = client.get("/home")
    assert b'id="admin_dashboard"' in response.data


def test_home_shows_template_management_to_hs_admins(app: Flask, client: FlaskClient):
    with app.app_context():
        person = _person("membership_nav_hs_admin")
        _default_membership(person).role = models.InstitutionRole.HS_ADMIN
        db.session.commit()
    login(client, "membership_nav_hs_admin", PASSWORD)
    response = client.get("/home")
    assert b"Manage COSHH Templates" in response.data
    assert b'id="admin_dashboard"' not in response.data

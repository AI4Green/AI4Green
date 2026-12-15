"""
Tests for the institutions groundwork (AB#258340): records take their institution
from their workgroup, role-gated routes behave for anonymous and non-admin users,
and /api/users/me reports the site role.
"""

from datetime import datetime
from typing import Optional

import pytest
from apiflask.exceptions import HTTPError
from flask import Flask, jsonify
from flask.testing import FlaskClient
from flask_login import login_user
from pytest_mock import MockFixture
from sources import models, services
from sources.blueprints.admin_dashboard.routes import handle_new_workgroup_request
from sources.decorators import (
    api_hs_admin_required,
    api_site_admin_required,
    site_admin_required,
)
from sources.extensions import db
from sources.services.data_export.requests import NewRequest
from sources.services.reaction import ReactionApprovalRequestSubmission
from tests.populate_database import add_test_user
from tests.utils import login, main_test_person

PASSWORD = "groundwork_pw"
STANDARD = models.SiteRole.STANDARD
SITE_ADMIN = models.SiteRole.SITE_ADMIN
HS_ADMIN = models.InstitutionRole.HS_ADMIN
INST_ADMIN = models.InstitutionRole.ADMIN


def _add_user_with_role(
    app: Flask,
    username: str,
    site_role: models.SiteRole = models.SiteRole.STANDARD,
    institution_role: Optional[models.InstitutionRole] = None,
) -> models.Person:
    """
    Adds a verified user, unless one already exists, with the given site role and,
    optionally, a role in the Default Institution.
    """
    with app.app_context():
        user = services.user.from_email(f"{username}@test.com")
        if user is None:
            add_test_user(
                username=username,
                email=f"{username}@test.com",
                fullname=username,
                password=PASSWORD,
                verified=True,
            )
            user = services.user.from_email(f"{username}@test.com")
        user.role = (
            db.session.query(models.Role)
            .filter(models.Role.name == site_role.value)
            .one()
            .id
        )
        if institution_role is not None:
            # signing up made them a Member of the Default Institution
            services.institutions.get_membership(
                user.Person, services.institutions.get_default_institution()
            ).role = institution_role
        db.session.commit()
        return user.Person


def _other_institution_workgroup(name: str) -> models.WorkGroup:
    """A workgroup in an institution that is not the default one."""
    institution = (
        db.session.query(models.Institution)
        .filter(models.Institution.name == "Groundwork University")
        .first()
    ) or models.Institution.create(
        name="Groundwork University", time_of_creation=datetime.now()
    )
    workgroup = models.WorkGroup.create(
        name=name,
        institution=institution.id,
        principal_investigator=[main_test_person()],
    )
    db.session.commit()
    return workgroup


# --- institution comes from the workgroup -----------------------------------


def test_default_institution_is_seeded(app: Flask):
    with app.app_context():
        assert services.institutions.get_default_institution().name == (
            models.DEFAULT_INSTITUTION_NAME
        )


def test_reaction_approval_request_uses_workgroup_institution(app: Flask):
    with app.app_context():
        workgroup = _other_institution_workgroup("Groundwork-Approval-WG")
        workbook = models.WorkBook.create(
            name="Groundwork-Approval-WB",
            group=workgroup.id,
            users=[main_test_person()],
            abbreviation="GAW",
        )
        reaction = models.Reaction.create(
            name="groundwork reaction",
            reaction_id="GAW-001",
            creator=main_test_person().id,
            workbooks=workbook.id,
            time_of_creation=datetime.now(),
            reaction_table_data={},
            summary_table_data={},
            complete="not complete",
            status="active",
        )

        submission = ReactionApprovalRequestSubmission.__new__(
            ReactionApprovalRequestSubmission
        )
        submission.requestor = main_test_person()
        submission.workgroup = workgroup
        submission.workbook = workbook
        submission.reaction = reaction
        submission._save_to_database()

        assert submission.reaction_approval_request.institution == (
            workgroup.institution
        )
        assert (
            workgroup.institution != services.institutions.get_default_institution().id
        )


def test_data_export_request_uses_workgroup_institution(app: Flask):
    with app.app_context():
        workgroup = _other_institution_workgroup("Groundwork-Export-WG")

        export_request = NewRequest.__new__(NewRequest)
        export_request.requestor = main_test_person()
        export_request.data_format = "CSV"
        export_request.workgroup = workgroup
        export_request.reaction_list = []
        export_request.workbooks = set()
        export_request._save_to_database()

        assert export_request.data_export_request.institution == workgroup.institution


# --- create_workgroup -------------------------------------------------------


@pytest.fixture
def no_side_effects(mocker: MockFixture):
    """Stops workgroup creation sending emails or queue messages."""
    mocker.patch("sources.services.email_services.send_notification")
    mocker.patch("sources.services.data_access_history.send_message")


def test_create_workgroup_uses_default_institution_and_blocks_second_pending(
    app: Flask, client: FlaskClient, no_side_effects
):
    _add_user_with_role(app, "groundwork_pi")
    login(client, "groundwork_pi", PASSWORD)

    form = {"workgroup": "Groundwork First", "info": "Research", "submit": True}
    client.post("/create_workgroup", data=form)

    with app.app_context():
        workgroup = services.workgroup.from_name("Groundwork First")
        assert (
            workgroup.institution == services.institutions.get_default_institution().id
        )
        assert workgroup.approved is False

    # the first workgroup is still pending, so a second one is refused
    form = {"workgroup": "Groundwork Second", "info": "Research", "submit": True}
    response = client.post("/create_workgroup", data=form)
    assert b"cannot create another workgroup" in response.data
    with app.app_context():
        assert services.workgroup.from_name("Groundwork Second") is None


# --- admin dashboard --------------------------------------------------------


def test_admin_delete_user_redirects_anonymous_to_login(client: FlaskClient):
    response = client.get("/admin_delete_user/1")
    assert response.status_code == 302
    assert "login" in response.location


def test_handle_workgroup_request_approve_then_reports_already_considered(
    app: Flask, no_side_effects
):
    _add_user_with_role(app, "groundwork_site_admin", SITE_ADMIN)
    with app.test_request_context():
        site_admin = services.user.from_email("groundwork_site_admin@test.com").Person
        institution = services.institutions.get_default_institution()
        workgroup = models.WorkGroup.create(
            name="Groundwork Request WG",
            institution=institution.id,
            principal_investigator=[main_test_person()],
            approved=False,
        )
        models.WorkGroupRequest.create(
            name="Groundwork Request WG",
            institution=institution.id,
            principal_investigator=main_test_person().id,
            info="Research",
            time=datetime.now(),
            status="active",
            workgroup=workgroup.id,
        )

        message = handle_new_workgroup_request(
            institution.name, "Groundwork Request WG", "approve", site_admin
        )
        assert message == "This request has been approved"
        assert workgroup.approved is True

        message = handle_new_workgroup_request(
            institution.name, "Groundwork Request WG", "approve", site_admin
        )
        assert message == "This request has already been considered"


def test_handle_workgroup_request_unknown(app: Flask):
    with app.test_request_context():
        assert (
            handle_new_workgroup_request(
                models.DEFAULT_INSTITUTION_NAME, "No Such WG", "deny", None
            )
            == "This request could not be found"
        )


# --- role decorators --------------------------------------------------------


def _granted():
    return jsonify("Access Granted")


def test_site_admin_required_redirects_anonymous_instead_of_erroring(app: Flask):
    with app.test_request_context():
        response = site_admin_required(_granted)()
    assert response.status_code == 302


@pytest.mark.parametrize("decorator", [api_site_admin_required, api_hs_admin_required])
def test_api_role_decorators_return_401_when_anonymous(app: Flask, decorator):
    with app.test_request_context(), pytest.raises(HTTPError) as error:
        decorator(_granted)()
    assert error.value.status_code == 401


@pytest.mark.parametrize(
    "username, site_role, institution_role, decorator, expected_status",
    [
        ("groundwork_standard", STANDARD, None, api_site_admin_required, 403),
        ("groundwork_standard", STANDARD, None, api_hs_admin_required, 403),
        ("groundwork_admin", SITE_ADMIN, None, api_site_admin_required, 200),
        # Site Admins manage stock COSHH templates (AB#258389)
        ("groundwork_admin", SITE_ADMIN, None, api_hs_admin_required, 200),
        ("groundwork_hs_admin", STANDARD, HS_ADMIN, api_hs_admin_required, 200),
        ("groundwork_hs_admin", STANDARD, HS_ADMIN, api_site_admin_required, 403),
        ("groundwork_inst_admin", STANDARD, INST_ADMIN, api_hs_admin_required, 200),
    ],
)
def test_api_role_decorators_by_role(
    app: Flask,
    username: str,
    site_role: models.SiteRole,
    institution_role: Optional[models.InstitutionRole],
    decorator,
    expected_status: int,
):
    _add_user_with_role(app, username, site_role, institution_role)
    with app.test_request_context():
        login_user(services.user.from_email(f"{username}@test.com"))
        try:
            status = decorator(_granted)().status_code
        except HTTPError as error:
            status = error.status_code
    assert status == expected_status


# --- /api/users/me ----------------------------------------------------------


@pytest.mark.parametrize(
    "username, site_role",
    [("groundwork_me_admin", SITE_ADMIN), ("groundwork_me_standard", STANDARD)],
)
def test_me_returns_site_role(
    app: Flask, client: FlaskClient, username: str, site_role: models.SiteRole
):
    _add_user_with_role(app, username, site_role)
    login(client, username, PASSWORD)
    response = client.get("/api/users/me")
    assert response.status_code == 200
    assert response.json["siteRole"] == site_role.value

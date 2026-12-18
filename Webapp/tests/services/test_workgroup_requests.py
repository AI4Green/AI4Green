"""
Tests for workgroups belonging to institutions (AB#258373): requesting a
workgroup in a chosen institution, its Admins deciding the request, pending
workgroups blocking workbooks and reactions, joining a workgroup needing
membership of its institution, and orphaned-workgroup notifications.
"""

from datetime import datetime
from typing import Any, Dict

import pytest
from flask import Flask
from flask.testing import FlaskClient
from pytest_mock import MockFixture
from sources import models, services
from sources.extensions import db
from sources.services.institutions import InstitutionActionError
from tests.services.test_institutions_api import (  # noqa: F401 (autouse fixture)
    BASE,
    _client,
    _institution,
    _notification_types,
    _person,
    _unique,
    _user,
    audit_messages,
)


@pytest.fixture(autouse=True)
def no_role_change_messages(mocker: MockFixture) -> None:
    """Stops the workgroup audit messages going to the queue."""
    mocker.patch.object(services.data_access_history, "send_message")


def _name(prefix: str = "Lab") -> str:
    return f"{prefix} {_unique()}"


def _request_page(client: FlaskClient, institution_id: int, name: str):
    return client.post(
        "/create_workgroup",
        data={
            "institution": institution_id,
            "workgroup": name,
            "info": "Research",
            "submit": True,
        },
        follow_redirects=True,
    )


def _workgroup(name: str) -> models.WorkGroup:
    return services.workgroup.from_name(name)


def _member_with_pending_workgroup(app: Flask) -> Dict[str, Any]:
    """An institution whose Member has requested a workgroup."""
    institution = _institution(app)
    name = _name()
    response = _request_page(institution["member"], institution["id"], name)
    assert response.status_code == 200
    with app.app_context():
        request_id = (
            db.session.query(models.WorkGroupRequest).filter_by(name=name).one().id
        )
    return {**institution, "workgroup": name, "request_id": request_id}


# --- requesting ---------------------------------------------------------------


def test_members_request_workgroups_in_their_institution(app: Flask):
    institution = _institution(app)
    name = _name()
    response = _request_page(institution["member"], institution["id"], name)
    assert b"approved by an Admin of" in response.data

    with app.app_context():
        workgroup = _workgroup(name)
        assert workgroup.institution == institution["id"]
        assert workgroup.approved is False
        assert "New Workgroup Request" in _notification_types(institution["admin_name"])


def test_the_page_lists_and_preselects_the_users_institutions(app: Flask):
    institution = _institution(app)
    page = institution["member"].get(
        f"/create_workgroup?institution={institution['id']}"
    )
    assert institution["name"].encode() in page.data
    assert f'selected value="{institution["id"]}"'.encode() in page.data

    # an outsider isn't offered it
    page = institution["outsider"].get(
        f"/create_workgroup?institution={institution['id']}"
    )
    assert institution["name"].encode() not in page.data


def test_workgroups_default_to_the_default_institution(app: Flask):
    client = _client(app, _user(app, "pi"))
    name = _name()
    client.post(
        "/create_workgroup",
        data={"workgroup": name, "info": "Research", "submit": True},
    )
    with app.app_context():
        default = services.institutions.get_default_institution()
        assert _workgroup(name).institution == default.id


def test_outsiders_cannot_request_workgroups_in_an_institution(app: Flask):
    institution = _institution(app)
    outsider = _user(app, "outsider")
    name = _name()
    _request_page(_client(app, outsider), institution["id"], name)
    with app.app_context():
        assert _workgroup(name) is None
        with pytest.raises(InstitutionActionError) as error:
            services.workgroup_requests.request_workgroup(
                _person(outsider),
                services.institutions.get_institution(institution["id"]),
                name,
                "Research",
            )
        assert error.value.status_code == 403


def test_workgroup_names_are_unique_within_an_institution(app: Flask):
    institution = _institution(app)
    name = _name("Shared Lab")
    _request_page(institution["member"], institution["id"], name)
    response = _request_page(
        institution["admin"], institution["id"], name.replace(" ", "-").upper()
    )
    assert b"A Workgroup of this name already exists" in response.data
    with app.app_context():
        assert (
            db.session.query(models.WorkGroup)
            .filter(models.WorkGroup.institution == institution["id"])
            .count()
            == 1
        )


def test_other_institutions_can_use_the_same_workgroup_name(app: Flask):
    first = _institution(app)
    second = _institution(app)
    name = _name("Shared Lab")
    _request_page(first["member"], first["id"], name)
    response = _request_page(second["member"], second["id"], name)
    assert b"A Workgroup of this name already exists" not in response.data
    with app.app_context():
        named = db.session.query(models.WorkGroup).filter_by(name=name).all()
        assert sorted(workgroup.institution for workgroup in named) == sorted(
            [first["id"], second["id"]]
        )


# --- deciding -----------------------------------------------------------------


def test_institution_admins_approve_workgroup_requests(app: Flask):
    data = _member_with_pending_workgroup(app)
    url = f"{BASE}/{data['id']}/workgroup-requests"

    listed = data["admin"].get(url)
    assert listed.status_code == 200
    assert [r["name"] for r in listed.json] == [data["workgroup"]]

    approve = f"{url}/{data['request_id']}/approve"
    assert data["admin"].post(approve, json={}).status_code == 200
    with app.app_context():
        assert _workgroup(data["workgroup"]).approved is True
    assert data["admin"].get(url).json == []
    assert data["admin"].post(approve, json={}).status_code == 409


def test_denied_workgroups_are_deleted_and_the_pi_told(app: Flask):
    data = _member_with_pending_workgroup(app)
    deny = f"{BASE}/{data['id']}/workgroup-requests/{data['request_id']}/deny"
    assert data["admin"].post(deny, json={}).status_code == 200
    with app.app_context():
        assert _workgroup(data["workgroup"]) is None
        pi = (
            db.session.query(models.Notification)
            .filter(models.Notification.info.contains(data["workgroup"]))
            .filter(models.Notification.info.contains("denied"))
            .first()
        )
        assert pi is not None


@pytest.mark.parametrize("who", ["member", "hs_admin", "outsider"])
def test_only_admins_decide_workgroup_requests(app: Flask, who: str):
    data = _member_with_pending_workgroup(app)
    url = f"{BASE}/{data['id']}/workgroup-requests"
    client = data[who]
    # anyone can see an Active institution, so outsiders are refused, not hidden
    assert client.get(url).status_code == 403
    approve = f"{url}/{data['request_id']}/approve"
    assert client.post(approve, json={}).status_code == 403
    with app.app_context():
        assert _workgroup(data["workgroup"]).approved is False


def test_admins_of_one_institution_cannot_decide_anothers_requests(app: Flask):
    data = _member_with_pending_workgroup(app)
    other = _institution(app)
    # through their own institution the request isn't found
    url = f"{BASE}/{other['id']}/workgroup-requests/{data['request_id']}/approve"
    assert other["admin"].post(url, json={}).status_code == 404
    # and through its own institution they aren't allowed
    url = f"{BASE}/{data['id']}/workgroup-requests/{data['request_id']}/approve"
    assert other["admin"].post(url, json={}).status_code == 403


def test_site_admins_decide_any_workgroup_request(app: Flask):
    data = _member_with_pending_workgroup(app)
    url = f"{BASE}/{data['id']}/workgroup-requests/{data['request_id']}/approve"
    assert data["site_admin"].post(url, json={}).status_code == 200


def test_default_institution_requests_go_to_site_admins(app: Flask):
    site_admin_name = _user(app, "site_admin", site_admin=True)
    client = _client(app, _user(app, "pi"))
    name = _name()
    client.post(
        "/create_workgroup",
        data={"workgroup": name, "info": "Research", "submit": True},
    )
    with app.app_context():
        assert "New Workgroup Request" in _notification_types(site_admin_name)
        default_id = services.institutions.get_default_institution().id
        request_id = (
            db.session.query(models.WorkGroupRequest).filter_by(name=name).one().id
        )
    # Default Institution members can't decide its requests
    url = f"{BASE}/{default_id}/workgroup-requests/{request_id}/approve"
    assert client.post(url, json={}).status_code == 403
    site_admin = _client(app, site_admin_name)
    assert site_admin.post(url, json={}).status_code == 200


# --- pending workgroups -------------------------------------------------------


def _pending_workgroup_with_workbook(app: Flask) -> Dict[str, Any]:
    username = _user(app, "pi")
    with app.app_context():
        person = _person(username)
        workgroup = models.WorkGroup.create(
            name=_name(),
            institution=services.institutions.get_default_institution().id,
            principal_investigator=[person],
            approved=False,
        )
        workbook = models.WorkBook.create(
            name=_name("Book"),
            group=workgroup.id,
            users=[person],
            abbreviation="PWB",
        )
        return {
            "client": _client(app, username),
            "workgroup": workgroup.name,
            "workgroup_id": workgroup.id,
            "workbook": workbook.name,
        }


def test_pending_workgroups_block_new_workbooks(app: Flask):
    data = _pending_workgroup_with_workbook(app)
    with app.app_context():
        workgroup_id = services.workgroup.from_name(data["workgroup"]).id
    response = data["client"].post(
        f"/create_workbook/{workgroup_id}",
        data={"workbook": "Blocked Book", "abbreviation": "BLK", "submit": True},
    )
    assert response.status_code == 302
    with app.app_context():
        workgroup_id = services.workgroup.from_name(data["workgroup"]).id
    assert response.location.endswith(f"/workgroup/{workgroup_id}")
    with app.app_context():
        assert (
            db.session.query(models.WorkBook).filter_by(name="Blocked Book").first()
            is None
        )


def test_pending_workgroups_block_new_reactions(app: Flask):
    data = _pending_workgroup_with_workbook(app)
    response = data["client"].post(
        "/new_reaction",
        data={
            "workgroup_id": data["workgroup_id"],
            "workbook": data["workbook"],
            "reactionName": "Blocked reaction",
            "reactionID": "PWB-001",
        },
    )
    assert "awaiting approval" in response.json["feedback"]
    with app.app_context():
        assert (
            db.session.query(models.Reaction).filter_by(name="Blocked reaction").first()
            is None
        )


def test_older_workgroups_without_an_approval_record_are_not_pending(app: Flask):
    with app.app_context():
        assert not services.workgroup_requests.is_pending(
            models.WorkGroup(name="Old", approved=None)
        )
        assert services.workgroup_requests.is_pending(
            models.WorkGroup(name="New", approved=False)
        )


# --- joining ------------------------------------------------------------------


def _approved_workgroup(app: Flask, institution: Dict[str, Any]) -> str:
    name = _name()
    with app.app_context():
        models.WorkGroup.create(
            name=name,
            institution=institution["id"],
            principal_investigator=[_person(institution["admin_name"])],
            approved=True,
            time_of_creation=datetime.now(),
        )
    return name


def _join_requests(name: str) -> int:
    return (
        db.session.query(models.WGStatusRequest)
        .join(models.WorkGroup)
        .filter(models.WorkGroup.name == name)
        .count()
    )


def test_joining_a_workgroup_needs_membership_of_its_institution(app: Flask):
    institution = _institution(app)
    name = _approved_workgroup(app, institution)

    with app.app_context():
        workgroup_id = services.workgroup.from_name(name).id
    response = institution["outsider"].get(
        f"/join_workgroup/{workgroup_id}", follow_redirects=True
    )
    assert b"before asking to join the Workgroup" in response.data
    with app.app_context():
        assert _join_requests(name) == 0

    institution["member"].get(f"/join_workgroup/{workgroup_id}")
    with app.app_context():
        assert _join_requests(name) == 1


def test_invitations_name_the_missing_institution(app: Flask):
    institution = _institution(app)
    name = _approved_workgroup(app, institution)
    outsider = _user(app, "invitee")
    with app.app_context():
        refusal = services.workgroup_requests.join_refusal(
            _person(outsider), _workgroup(name), inviting=True
        )
        assert refusal.startswith(outsider)
        assert institution["name"] in refusal


# --- orphaned workgroups ------------------------------------------------------


def test_orphaned_workgroups_are_reported_to_institution_admins(app: Flask):
    institution = _institution(app)
    name = _approved_workgroup(app, institution)
    with app.app_context():
        workgroup = _workgroup(name)
        admin = _person(institution["admin_name"])
        leaving = db.session.query(models.Person).first()
        assert services.workgroup_requests.orphan_recipients(workgroup, leaving) == [
            admin
        ]
        # the only Admin leaving falls back to the Site Admins
        recipients = services.workgroup_requests.orphan_recipients(workgroup, admin)
        assert recipients
        assert all(services.institutions.is_site_admin(p.user) for p in recipients)

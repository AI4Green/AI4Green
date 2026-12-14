"""
Tests for the institution service and API (AB#258356): the institution and
membership lifecycles, notifications and audit events, /api/users/me, and that
members of one institution can't see or manage another.
"""

from typing import Any, Dict, List
from uuid import uuid4

import pytest
from flask import Flask
from flask.testing import FlaskClient
from pytest_mock import MockFixture
from sources import models, services
from sources.extensions import db
from sources.services.institutions import InstitutionPermission
from tests.populate_database import add_test_user
from tests.utils import login

PASSWORD = "institutions_pw"
BASE = "/api/institutions"


def _unique() -> str:
    """A suffix for names that must be unique across the whole test session."""
    return uuid4().hex[:8]


# --- fixtures and helpers ---------------------------------------------------


@pytest.fixture(autouse=True)
def audit_messages(mocker: MockFixture) -> List[Any]:
    """Captures institution audit messages and stops notification emails."""
    sent: List[Any] = []
    mocker.patch.object(services.institution_history, "send_message", sent.append)
    mocker.patch.object(services.email_services, "send_notification")
    return sent


def _user(app: Flask, prefix: str, site_admin: bool = False) -> str:
    """Adds a verified user (a Default Institution member) and returns the username."""
    username = f"inst_{prefix}_{_unique()}"
    with app.app_context():
        person = add_test_user(
            username=username,
            email=f"{username}@test.com",
            fullname=username,
            password=PASSWORD,
            verified=True,
        )
        if site_admin:
            person.user.role = (
                db.session.query(models.Role)
                .filter_by(name=models.SiteRole.SITE_ADMIN.value)
                .one()
                .id
            )
            db.session.commit()
    return username


def _client(app: Flask, username: str) -> FlaskClient:
    """A test client logged in as the user."""
    client = app.test_client()
    login(client, username, PASSWORD)
    return client


def _person(username: str) -> models.Person:
    return services.user.from_email(f"{username}@test.com").Person


def _institution(app: Flask, name_prefix: str = "University") -> Dict[str, Any]:
    """
    An approved institution: returns its id and logged-in clients for a Site
    Admin, its Admin (who requested it), an H&S Admin, a Member and an outsider
    who belongs only to the Default Institution.
    """
    site_admin = _client(app, _user(app, "site_admin", site_admin=True))
    admin_name = _user(app, "admin")
    admin = _client(app, admin_name)
    name = f"{name_prefix} {_unique()}"
    response = admin.post(BASE + "/", json={"name": name})
    assert response.status_code == 201, response.json
    institution_id = response.json["id"]
    assert (
        site_admin.post(f"{BASE}/{institution_id}/approve", json={}).status_code == 200
    )

    def join(role: models.InstitutionRole) -> FlaskClient:
        username = _user(app, role.name.lower())
        client = _client(app, username)
        membership = client.post(f"{BASE}/{institution_id}/memberships", json={})
        assert membership.status_code == 201, membership.json
        membership_id = membership.json["id"]
        url = f"{BASE}/{institution_id}/memberships/{membership_id}"
        assert admin.post(url + "/approve", json={}).status_code == 200
        if role != models.InstitutionRole.MEMBER:
            assert admin.patch(url, json={"role": role.value}).status_code == 200
        return client

    return {
        "id": institution_id,
        "name": name,
        "admin_name": admin_name,
        "site_admin": site_admin,
        "admin": admin,
        "hs_admin": join(models.InstitutionRole.HS_ADMIN),
        "member": join(models.InstitutionRole.MEMBER),
        "outsider": _client(app, _user(app, "outsider")),
    }


def _notification_types(username: str) -> List[str]:
    return [
        notification.type
        for notification in db.session.query(models.Notification)
        .filter_by(person=_person(username).id)
        .all()
    ]


# --- permission map ---------------------------------------------------------


def test_roles_include_the_permissions_of_the_roles_below():
    member = services.institutions.permissions_of(models.InstitutionRole.MEMBER)
    hs_admin = services.institutions.permissions_of(models.InstitutionRole.HS_ADMIN)
    admin = services.institutions.permissions_of(models.InstitutionRole.ADMIN)
    assert member < hs_admin < admin
    assert InstitutionPermission.MANAGE_TEMPLATES in hs_admin
    assert InstitutionPermission.MANAGE_TEMPLATES not in member
    assert InstitutionPermission.MANAGE_MEMBERS in admin
    assert InstitutionPermission.MANAGE_MEMBERS not in hs_admin


# --- requesting and deciding institutions -----------------------------------


def test_requested_institution_is_pending_and_hidden(app: Flask):
    requester_name = _user(app, "requester")
    site_admin_name = _user(app, "site_admin", site_admin=True)
    requester = _client(app, requester_name)
    outsider = _client(app, _user(app, "outsider"))
    name = f"Pending College {_unique()}"

    response = requester.post(
        BASE + "/",
        json={"name": name, "description": "A college", "contactEmail": "a@b.ac"},
    )
    assert response.status_code == 201
    assert response.json["status"] == "PENDING"
    institution_id = response.json["id"]

    # only the requester (and Site Admins) can see it
    assert name in [i["name"] for i in requester.get(BASE + "/").json]
    assert name not in [i["name"] for i in outsider.get(BASE + "/").json]
    assert outsider.get(f"{BASE}/{institution_id}").status_code == 404
    assert (
        outsider.post(f"{BASE}/{institution_id}/memberships", json={}).status_code
        == 404
    )
    site_admin = _client(app, site_admin_name)
    pending = site_admin.get(BASE + "/?status=PENDING").json
    assert name in [i["name"] for i in pending]
    with app.app_context():
        assert "New Institution Request" in _notification_types(site_admin_name)


@pytest.mark.parametrize(
    "variant",
    [
        lambda name: name,
        lambda name: f"  {name} ",
        str.upper,
        lambda name: name.replace(" ", "-"),
        lambda name: name.replace(" ", ""),
    ],
    ids=["same", "padded", "upper", "dashes", "no-spaces"],
)
def test_institution_names_must_be_unique_once_normalised(app: Flask, variant):
    client = _client(app, _user(app, "dup"))
    name = f"Unique Name {_unique()}"
    assert client.post(BASE + "/", json={"name": name}).status_code == 201
    response = client.post(BASE + "/", json={"name": variant(name)})
    assert response.status_code == 409


@pytest.mark.parametrize(
    "body", [{}, {"name": ""}, {"name": "ab"}, {"name": "Valid", "contactEmail": "x"}]
)
def test_invalid_institution_requests_are_refused(app: Flask, body: Dict):
    client = _client(app, _user(app, "invalid"))
    assert client.post(BASE + "/", json=body).status_code == 400


def test_only_site_admins_decide_institution_requests(app: Flask, audit_messages):
    requester_name = _user(app, "requester")
    requester = _client(app, requester_name)
    institution_id = requester.post(
        BASE + "/", json={"name": f"Decided {_unique()}"}
    ).json["id"]

    assert (
        requester.post(f"{BASE}/{institution_id}/approve", json={}).status_code == 403
    )
    site_admin = _client(app, _user(app, "site_admin", site_admin=True))
    response = site_admin.post(f"{BASE}/{institution_id}/approve", json={})
    assert response.status_code == 200
    assert response.json["status"] == "ACTIVE"
    assert (
        site_admin.post(f"{BASE}/{institution_id}/approve", json={}).status_code == 409
    )

    # the requester is now its Admin, and was told
    detail = requester.get(f"{BASE}/{institution_id}").json
    assert detail["myMembership"]["role"] == "Admin"
    assert "ManageMembers" in detail["permissions"]
    with app.app_context():
        assert "Institution Request Decision" in _notification_types(requester_name)
    assert [m.action for m in audit_messages] == [
        "Institution Requested",
        "Institution Approved",
    ]


def test_denied_institution_is_deleted(app: Flask):
    requester_name = _user(app, "requester")
    requester = _client(app, requester_name)
    institution_id = requester.post(
        BASE + "/", json={"name": f"Denied {_unique()}"}
    ).json["id"]
    site_admin = _client(app, _user(app, "site_admin", site_admin=True))
    assert site_admin.post(f"{BASE}/{institution_id}/deny", json={}).status_code == 200
    assert site_admin.get(f"{BASE}/{institution_id}").status_code == 404
    with app.app_context():
        assert "Institution Request Decision" in _notification_types(requester_name)


def test_writes_must_be_json(app: Flask):
    """Form posts are refused, which protects the API from cross-site requests."""
    client = _client(app, _user(app, "form"))
    assert client.post(BASE + "/", data={"name": "Form University"}).status_code == 415


def test_anonymous_users_are_refused(client: FlaskClient):
    assert client.get(BASE + "/").status_code in (302, 401)


# --- joining ----------------------------------------------------------------


def test_join_request_flow(app: Flask, audit_messages):
    inst = _institution(app)
    url = f"{BASE}/{inst['id']}/memberships"
    joiner_name = _user(app, "joiner")
    joiner = _client(app, joiner_name)

    membership = joiner.post(url, json={})
    assert membership.status_code == 201
    assert membership.json["status"] == "PENDING"
    assert joiner.post(url, json={}).status_code == 409
    with app.app_context():
        assert "Institution Membership Request" in _notification_types(
            inst["admin_name"]
        )

    # a pending member isn't a member yet
    assert "members" not in joiner.get(f"{BASE}/{inst['id']}").json
    pending = inst["admin"].get(url + "?status=PENDING").json
    assert [m["fullName"] for m in pending] == [joiner_name]
    assert pending[0]["email"] == f"{joiner_name}@test.com"

    approve = f"{url}/{membership.json['id']}/approve"
    assert inst["member"].post(approve, json={}).status_code == 403
    assert inst["admin"].post(approve, json={}).status_code == 200
    assert inst["admin"].post(approve, json={}).status_code == 409
    assert joiner.get(f"{BASE}/{inst['id']}").json["myMembership"]["status"] == "ACTIVE"
    with app.app_context():
        assert "Institution Membership Decision" in _notification_types(joiner_name)
    assert "Membership Approved" in [m.action for m in audit_messages]


def test_denied_join_request_is_deleted(app: Flask):
    inst = _institution(app)
    url = f"{BASE}/{inst['id']}/memberships"
    joiner = _client(app, _user(app, "joiner"))
    membership_id = joiner.post(url, json={}).json["id"]
    assert inst["admin"].post(f"{url}/{membership_id}/deny", json={}).status_code == 200
    assert joiner.get(f"{BASE}/{inst['id']}").json["myMembership"] is None
    # they may ask again
    assert joiner.post(url, json={}).status_code == 201


def test_nobody_joins_or_leaves_the_default_institution(app: Flask):
    username = _user(app, "default")
    client = _client(app, username)
    with app.app_context():
        default = services.institutions.get_default_institution()
        default_id = default.id
        membership_id = services.institutions.get_membership(
            _person(username), default
        ).id
    assert client.post(f"{BASE}/{default_id}/memberships", json={}).status_code == 409
    site_admin = _client(app, _user(app, "site_admin", site_admin=True))
    url = f"{BASE}/{default_id}/memberships/{membership_id}"
    assert client.delete(url).status_code == 409
    assert site_admin.delete(url).status_code == 409


# --- roles and removal ------------------------------------------------------


def test_admins_set_roles_and_the_last_admin_is_protected(app: Flask, audit_messages):
    inst = _institution(app)
    detail = inst["admin"].get(f"{BASE}/{inst['id']}").json
    admin_membership = detail["myMembership"]["id"]
    member_membership = (
        inst["member"].get(f"{BASE}/{inst['id']}").json["myMembership"]["id"]
    )
    url = f"{BASE}/{inst['id']}/memberships"

    # a member can't change roles
    response = inst["member"].patch(
        f"{url}/{admin_membership}", json={"role": "Member"}
    )
    assert response.status_code == 403
    assert (
        inst["admin"]
        .patch(f"{url}/{member_membership}", json={"role": "Owner"})
        .status_code
        == 400
    )

    # the only Admin can't be demoted, nor leave
    assert (
        inst["admin"]
        .patch(f"{url}/{admin_membership}", json={"role": "Member"})
        .status_code
        == 409
    )
    assert inst["admin"].delete(f"{url}/{admin_membership}").status_code == 409

    # once there's another Admin, they can
    assert (
        inst["admin"]
        .patch(f"{url}/{member_membership}", json={"role": "ADMIN"})
        .status_code
        == 200
    )
    assert (
        inst["admin"]
        .patch(f"{url}/{admin_membership}", json={"role": "Member"})
        .status_code
        == 200
    )
    assert "Role Changed" in [m.action for m in audit_messages]


def test_members_leave_and_admins_remove(app: Flask, audit_messages):
    inst = _institution(app)
    url = f"{BASE}/{inst['id']}/memberships"
    member = inst["member"].get(f"{BASE}/{inst['id']}").json["myMembership"]["id"]
    hs_admin = inst["hs_admin"].get(f"{BASE}/{inst['id']}").json["myMembership"]["id"]

    # members can't remove each other
    assert inst["member"].delete(f"{url}/{hs_admin}").status_code == 403
    assert inst["member"].delete(f"{url}/{member}").status_code == 200
    assert inst["admin"].delete(f"{url}/{hs_admin}").status_code == 200
    assert [
        m.action
        for m in audit_messages
        if m.action in ("Member Left", "Member Removed")
    ] == ["Member Left", "Member Removed"]


# --- editing, archiving and deleting ----------------------------------------


def test_admins_edit_details_but_only_site_admins_rename(app: Flask):
    inst = _institution(app)
    url = f"{BASE}/{inst['id']}"
    response = inst["admin"].patch(
        url, json={"description": "Chemistry", "contactEmail": "chem@uni.ac"}
    )
    assert response.status_code == 200
    assert response.json["description"] == "Chemistry"
    assert response.json["contactEmail"] == "chem@uni.ac"

    assert inst["member"].patch(url, json={"description": "x"}).status_code == 403
    assert inst["hs_admin"].patch(url, json={"description": "x"}).status_code == 403
    assert inst["admin"].patch(url, json={"name": "Renamed"}).status_code == 403
    # sending the current name back isn't a rename
    assert inst["admin"].patch(url, json={"name": inst["name"]}).status_code == 200
    new_name = f"Renamed University {_unique()}"
    response = inst["site_admin"].patch(url, json={"name": new_name})
    assert response.status_code == 200
    assert response.json["name"] == new_name


def test_archived_institutions_are_read_only(app: Flask):
    inst = _institution(app)
    url = f"{BASE}/{inst['id']}"
    assert inst["admin"].post(url + "/archive", json={}).status_code == 403
    assert inst["site_admin"].post(url + "/archive", json={}).status_code == 200

    assert inst["admin"].patch(url, json={"description": "x"}).status_code == 403
    assert inst["outsider"].post(url + "/memberships", json={}).status_code == 404
    # members can still see it, outsiders can't
    assert inst["member"].get(url).json["status"] == "ARCHIVED"
    assert inst["outsider"].get(url).status_code == 404
    assert inst["name"] not in [
        i["name"] for i in inst["outsider"].get(BASE + "/").json
    ]


def test_only_empty_institutions_can_be_deleted(app: Flask):
    inst = _institution(app)
    assert inst["site_admin"].delete(f"{BASE}/{inst['id']}").status_code == 409

    requester = _client(app, _user(app, "empty"))
    empty_id = requester.post(BASE + "/", json={"name": f"Empty {_unique()}"}).json[
        "id"
    ]
    assert (
        inst["site_admin"].post(f"{BASE}/{empty_id}/approve", json={}).status_code
        == 200
    )
    assert requester.delete(f"{BASE}/{empty_id}").status_code == 403
    assert inst["site_admin"].delete(f"{BASE}/{empty_id}").status_code == 200
    assert inst["site_admin"].get(f"{BASE}/{empty_id}").status_code == 404


def test_the_default_institution_is_protected(app: Flask):
    site_admin = _client(app, _user(app, "site_admin", site_admin=True))
    with app.app_context():
        default_id = services.institutions.get_default_institution().id
    assert site_admin.post(f"{BASE}/{default_id}/archive", json={}).status_code == 409
    assert site_admin.delete(f"{BASE}/{default_id}").status_code == 409


# --- isolation --------------------------------------------------------------


def test_members_of_one_institution_cannot_see_or_manage_another(app: Flask):
    alpha = _institution(app, "Alpha")
    beta = _institution(app, "Beta")
    alpha_url = f"{BASE}/{alpha['id']}"
    joiner = _client(app, _user(app, "joiner"))
    pending_id = joiner.post(alpha_url + "/memberships", json={}).json["id"]
    alpha_member_id = alpha["member"].get(alpha_url).json["myMembership"]["id"]

    for outsider in (beta["admin"], beta["hs_admin"], beta["member"]):
        # they can see that Alpha exists, but not who is in it
        detail = outsider.get(alpha_url).json
        assert "members" not in detail and "workgroups" not in detail
        assert detail["permissions"] == []
        assert outsider.get(alpha_url + "/memberships").status_code == 403
        assert (
            outsider.post(
                f"{alpha_url}/memberships/{pending_id}/approve", json={}
            ).status_code
            == 403
        )
        assert (
            outsider.patch(
                f"{alpha_url}/memberships/{alpha_member_id}", json={"role": "Admin"}
            ).status_code
            == 403
        )
        assert (
            outsider.delete(f"{alpha_url}/memberships/{alpha_member_id}").status_code
            == 403
        )
        assert outsider.patch(alpha_url, json={"description": "x"}).status_code == 403

    # a membership id from another institution isn't found under this one
    beta_member_id = (
        beta["member"].get(f"{BASE}/{beta['id']}").json["myMembership"]["id"]
    )
    assert (
        alpha["admin"].delete(f"{alpha_url}/memberships/{beta_member_id}").status_code
        == 404
    )

    # members see each other; only Admins see emails
    member_view = alpha["member"].get(alpha_url).json
    assert len(member_view["members"]) == 3
    assert all("email" not in m for m in member_view["members"])
    assert all("email" in m for m in alpha["admin"].get(alpha_url).json["members"])


def test_site_admins_pass_every_check(app: Flask):
    inst = _institution(app)
    url = f"{BASE}/{inst['id']}"
    joiner = _client(app, _user(app, "joiner"))
    pending_id = joiner.post(url + "/memberships", json={}).json["id"]
    site_admin = inst["site_admin"]
    assert "members" in site_admin.get(url).json
    assert site_admin.get(url + "/memberships").status_code == 200
    assert (
        site_admin.post(f"{url}/memberships/{pending_id}/approve", json={}).status_code
        == 200
    )
    assert (
        site_admin.patch(url, json={"description": "By a Site Admin"}).status_code
        == 200
    )


# --- /me and signup ---------------------------------------------------------


def test_me_lists_institutions_and_permissions(app: Flask):
    inst = _institution(app)
    me = inst["hs_admin"].get("/api/users/me").json
    assert me["siteRole"] == "Standard"
    assert "RequestInstitution" in me["permissions"]
    assert "ManageInstitutions" not in me["permissions"]
    by_name = {i["name"]: i for i in me["institutions"]}
    assert me["institutions"][0]["isDefault"] is True
    assert by_name[inst["name"]]["role"] == "H&S Admin"
    assert by_name[inst["name"]]["status"] == "ACTIVE"
    assert "ManageTemplates" in by_name[inst["name"]]["permissions"]
    assert "ManageMembers" not in by_name[inst["name"]]["permissions"]
    # H&S Admin of any institution can manage COSHH templates, until PBI 7 scopes them
    assert "CreateCoshhTemplates" in me["permissions"]

    site_admin_me = inst["site_admin"].get("/api/users/me").json
    assert site_admin_me["siteRole"] == "Site Admin"
    assert "ManageInstitutions" in site_admin_me["permissions"]


def test_signup_joins_the_default_institution(app: Flask):
    username = _user(app, "signup")
    with app.app_context():
        (membership,) = services.institutions.institutions_for(_person(username))
        assert membership.institution.is_default
        assert membership.role == models.InstitutionRole.MEMBER
        assert membership.status == models.MembershipStatus.ACTIVE


# --- decorators -------------------------------------------------------------


def test_institution_role_required_redirects_without_the_role(app: Flask):
    from flask import jsonify
    from flask_login import login_user
    from sources.decorators import institution_role_required

    inst = _institution(app)
    view = institution_role_required(models.InstitutionRole.ADMIN)(
        lambda institution_id: jsonify("granted")
    )
    with app.app_context():
        member = services.user.from_email(f"{inst['admin_name']}@test.com")  # the admin
        outsider = (
            db.session.query(models.User)
            .filter(models.User.username.like("inst_outsider_%"))
            .first()
        )
        with app.test_request_context():
            login_user(member)
            assert view(institution_id=inst["id"]).status_code == 200
        with app.test_request_context():
            login_user(outsider)
            assert view(institution_id=inst["id"]).status_code == 302
        with app.test_request_context():
            login_user(member)
            assert view(institution_id=999999).status_code == 302


def test_only_site_admins_see_the_default_institution_member_list(app: Flask):
    """Everyone is a member of it, so the list would show every user to everyone."""
    member = _client(app, _user(app, "default_member"))
    site_admin = _client(app, _user(app, "site_admin", site_admin=True))
    with app.app_context():
        default_id = services.institutions.get_default_institution().id
    url = f"{BASE}/{default_id}"

    detail = member.get(url).json
    assert "members" not in detail
    assert "workgroups" in detail
    assert detail["memberCount"] > 1
    assert "members" in site_admin.get(url).json

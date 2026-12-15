"""
Tests for Site Admin institution management (AB#258398): the details Site
Admins see when listing institutions, assigning an institution's Admin, and the
admin dashboard's institution and workgroup requests.
"""

from flask import Flask
from sources import models, services
from sources.extensions import db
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


def _listed(client, institution_id: int, status: str = "ALL"):
    (row,) = [
        i
        for i in client.get(f"{BASE}/?status={status}").json
        if i["id"] == institution_id
    ]
    return row


# --- listing ------------------------------------------------------------------


def test_site_admins_see_counts_admins_and_requesters(app: Flask):
    institution = _institution(app)
    row = _listed(institution["site_admin"], institution["id"])
    assert row["workgroupCount"] == 0
    assert [admin["email"] for admin in row["admins"]] == [
        f"{institution['admin_name']}@test.com"
    ]
    assert row["requestedBy"]["email"] == f"{institution['admin_name']}@test.com"
    assert row["memberCount"] == 3  # its Admin, H&S Admin and Member


def test_others_dont_see_site_admin_details(app: Flask):
    institution = _institution(app)
    (row,) = [
        i
        for i in institution["member"].get(f"{BASE}/").json
        if i["id"] == institution["id"]
    ]
    assert "admins" not in row and "workgroupCount" not in row


def test_pending_requests_show_who_asked(app: Flask):
    site_admin = _client(app, _user(app, "site_admin", site_admin=True))
    requester_name = _user(app, "requester")
    name = f"Pending Place {_unique()}"
    created = _client(app, requester_name).post(BASE + "/", json={"name": name})
    row = _listed(site_admin, created.json["id"], status="PENDING")
    assert row["requestedBy"]["email"] == f"{requester_name}@test.com"
    assert row["admins"] == []


def test_institution_requests_link_to_the_management_page(app: Flask):
    site_admin_name = _user(app, "site_admin", site_admin=True)
    _client(app, _user(app, "requester")).post(
        BASE + "/", json={"name": f"Linked Place {_unique()}"}
    )
    with app.app_context():
        notification = (
            db.session.query(models.Notification)
            .filter_by(
                person=_person(site_admin_name).id, type="New Institution Request"
            )
            .first()
        )
        assert 'href="/spa/institutions/manage"' in notification.info


# --- assigning an Admin -------------------------------------------------------


def _assign(client, institution_id: int, email: str):
    return client.post(f"{BASE}/{institution_id}/admins", json={"email": email})


def _membership(app: Flask, username: str, institution_id: int):
    with app.app_context():
        membership = services.institutions.get_membership(
            _person(username), services.institutions.get_institution(institution_id)
        )
        return membership and (membership.role, membership.status)


def test_site_admins_assign_an_admin_who_isnt_a_member(
    app: Flask, audit_messages
):  # noqa: F811
    institution = _institution(app)
    newcomer = _user(app, "newcomer")
    response = _assign(
        institution["site_admin"], institution["id"], f"{newcomer}@test.com"
    )
    assert response.status_code == 200, response.json
    assert _membership(app, newcomer, institution["id"]) == (
        models.InstitutionRole.ADMIN,
        models.MembershipStatus.ACTIVE,
    )
    with app.app_context():
        assert "Institution Role Change" in _notification_types(newcomer)
    assert audit_messages[-1].action == "Admin Assigned"


def test_assigning_promotes_members_and_approves_requests(app: Flask):
    institution = _institution(app)
    # a Member
    member = [
        m
        for m in institution["admin"]
        .get(f"{BASE}/{institution['id']}/memberships")
        .json
        if m["role"] == models.InstitutionRole.MEMBER.value
    ][0]
    assert (
        _assign(
            institution["site_admin"], institution["id"], member["email"]
        ).status_code
        == 200
    )
    # someone who has asked to join
    asker = _user(app, "asker")
    _client(app, asker).post(f"{BASE}/{institution['id']}/memberships", json={})
    assert (
        _assign(
            institution["site_admin"], institution["id"], f"{asker}@test.com"
        ).status_code
        == 200
    )
    assert _membership(app, asker, institution["id"]) == (
        models.InstitutionRole.ADMIN,
        models.MembershipStatus.ACTIVE,
    )
    # and again is refused
    again = _assign(institution["site_admin"], institution["id"], f"{asker}@test.com")
    assert again.status_code == 409


def test_assigning_an_admin_is_for_site_admins_only(app: Flask):
    institution = _institution(app)
    email = f"{_user(app, 'someone')}@test.com"
    assert _assign(institution["admin"], institution["id"], email).status_code == 403
    assert (
        _assign(institution["site_admin"], institution["id"], "nobody@x.y").status_code
        == 404
    )
    assert _assign(institution["site_admin"], institution["id"], "").status_code == 400
    with app.app_context():
        default_id = services.institutions.get_default_institution().id
    assert _assign(institution["site_admin"], default_id, email).status_code == 409
    institution["site_admin"].post(f"{BASE}/{institution['id']}/archive", json={})
    assert (
        _assign(institution["site_admin"], institution["id"], email).status_code == 409
    )


def test_a_site_admin_can_hand_an_institution_to_a_new_admin(app: Flask):
    """Assign the new Admin, then demote the old one, who was the last."""
    institution = _institution(app)
    newcomer = _user(app, "successor")
    _assign(institution["site_admin"], institution["id"], f"{newcomer}@test.com")
    old = [
        m
        for m in institution["site_admin"]
        .get(f"{BASE}/{institution['id']}/memberships")
        .json
        if m["email"] == f"{institution['admin_name']}@test.com"
    ][0]
    demoted = institution["site_admin"].patch(
        f"{BASE}/{institution['id']}/memberships/{old['id']}",
        json={"role": models.InstitutionRole.MEMBER.value},
    )
    assert demoted.status_code == 200
    row = _listed(institution["site_admin"], institution["id"])
    assert [a["email"] for a in row["admins"]] == [f"{newcomer}@test.com"]


# --- the admin dashboard ------------------------------------------------------


def test_dashboard_lists_default_institution_workgroup_requests_only(
    app: Flask, mocker
):
    mocker.patch.object(services.data_access_history, "send_message")
    institution = _institution(app)
    elsewhere = f"Elsewhere Lab {_unique()}"
    institution["member"].post(
        "/create_workgroup",
        data={
            "institution": institution["id"],
            "workgroup": elsewhere,
            "info": "Research",
            "submit": True,
        },
    )
    default_lab = f"Default Lab {_unique()}"
    _client(app, _user(app, "pi")).post(
        "/create_workgroup",
        data={"workgroup": default_lab, "info": "Research", "submit": True},
    )
    page = institution["site_admin"].get("/admin_dashboard").data.decode()
    # the Workgroups tab lists every workgroup; look only at the requests
    requests = page[page.index('id="pi_request_table"') :]
    requests = requests[: requests.index("</table>")]
    assert default_lab in requests
    assert elsewhere not in requests
    assert 'id="manage-institutions"' in page

"""
Notifications hold the workgroup's id (Task 258668): their links, invitations
and the duplicate request check find the workgroup by id.
"""

from datetime import datetime

from flask import Flask
from flask.testing import FlaskClient
from sources import models, services
from sources.extensions import db
from tests.populate_database import add_test_user
from tests.utils import add_workgroup, login, main_test_person

PASSWORD = "nt_pw"


def _setup(app: Flask, suffix: str) -> dict:
    """A workgroup led by the main test user, and two other users."""
    with app.app_context():
        workgroup = add_workgroup(
            f"Notify Lab {suffix}", principal_investigator=[main_test_person()]
        )
        for name in ("invitee", "other"):
            add_test_user(
                f"nt_{name}_{suffix}",
                f"nt_{name}_{suffix}@test.com",
                f"Notify {name}",
                PASSWORD,
                True,
            )
        return {"workgroup_id": workgroup.id, "workgroup": workgroup.name}


def _invite(client: FlaskClient, data: dict, suffix: str) -> models.Notification:
    login(client)
    client.get(
        "/add_user_by_email",
        query_string={
            "workgroup_id": data["workgroup_id"],
            "email": f"nt_invitee_{suffix}@test.com",
            "user_type": "standard_member",
        },
    )
    person = services.person.from_email(f"nt_invitee_{suffix}@test.com")
    return (
        db.session.query(models.Notification)
        .filter(models.Notification.person == person.id)
        .one()
    )


def test_an_invitation_holds_the_workgroup_id(app: Flask, client: FlaskClient):
    data = _setup(app, "a")
    with app.app_context():
        notification = _invite(client, data, "a")
        assert notification.workgroup_id == data["workgroup_id"]
        notification_id = notification.id

    login(client, "nt_invitee_a", PASSWORD)
    page = client.get("/notifications").data.decode()
    assert f"/join_workgroup_response/{notification_id}/accept" in page

    client.get(f"/join_workgroup_response/{notification_id}/accept")
    with app.app_context():
        workgroup = db.session.get(models.WorkGroup, data["workgroup_id"])
        invitee = services.person.from_email("nt_invitee_a@test.com")
        assert invitee in workgroup.standard_member


def test_only_the_invitee_can_answer_an_invitation(app: Flask, client: FlaskClient):
    data = _setup(app, "b")
    with app.app_context():
        notification_id = _invite(client, data, "b").id

    login(client, "nt_other_b", PASSWORD)
    response = client.get(
        f"/join_workgroup_response/{notification_id}/accept", follow_redirects=True
    )
    assert "This invitation is no longer valid." in response.data.decode()
    with app.app_context():
        notification = db.session.get(models.Notification, notification_id)
        assert notification.status == "active"
        other = services.person.from_email("nt_other_b@test.com")
        workgroup = db.session.get(models.WorkGroup, data["workgroup_id"])
        assert other not in workgroup.standard_member


def test_request_links_use_the_workgroup_id(app: Flask, client: FlaskClient):
    data = _setup(app, "c")
    with app.app_context():
        person = main_test_person()
        for wb in ("", "Some-Workbook"):
            models.Notification.create(
                person=person.id,
                type="New Workgroup Membership Request",
                info="A request",
                time=datetime.now(),
                status="active",
                workgroup_id=data["workgroup_id"],
                wb=wb,
            )

    login(client)
    page = client.get("/notifications").data.decode()
    workgroup_id = data["workgroup_id"]
    assert f"/manage_workgroup/go_to_workgroup/{workgroup_id}" in page
    assert f"/manage_workbook/go_to_workbook/{workgroup_id}/Some-Workbook" in page


def test_duplicate_requests_are_found_by_workgroup_id(app: Flask):
    data = _setup(app, "d")
    with app.app_context():
        workgroup = db.session.get(models.WorkGroup, data["workgroup_id"])
        pi = main_test_person()
        person = services.person.from_email("nt_other_d@test.com")
        request_type = "New Workgroup Role Reassignment Request"

        def is_duplicate() -> bool:
            return services.notifications.duplicate_notification_check(
                [person], request_type, "active", workgroup
            )

        assert not is_duplicate()
        notification = models.Notification.create(
            person=pi.id,
            type=request_type,
            info="A request",
            time=datetime.now(),
            status="active",
            workgroup_id=workgroup.id,
        )
        models.WGStatusRequest.create(
            principal_investigator=pi.id,
            person=person.id,
            wg=workgroup.id,
            current_role="Standard Member",
            new_role="Senior Researcher",
            time=datetime.now(),
            status="active",
            notification=notification.id,
        )
        assert is_duplicate()

"""
The workgroup page is found by the workgroup's id (AB#258665): members see it,
others are sent home, and unknown ids and old name URLs are not found.
"""

from flask import Flask
from flask.testing import FlaskClient
from sources import models, services
from sources.extensions import db
from tests.utils import add_workgroup, login


def _test_workgroup_id(app: Flask) -> int:
    with app.app_context():
        return services.workgroup.from_name("Test-Workgroup").id


def test_members_see_the_workgroup_page(app: Flask, client: FlaskClient):
    workgroup_id = _test_workgroup_id(app)
    login(client)
    response = client.get(f"/workgroup/{workgroup_id}")
    assert response.status_code == 200
    assert b"<h2>Test-Workgroup</h2>" in response.data
    # with a workbook selected
    response = client.get(f"/workgroup/{workgroup_id}/Test-Workbook")
    assert response.status_code == 200


def test_the_navbar_links_to_workgroups_by_id(app: Flask, client: FlaskClient):
    workgroup_id = _test_workgroup_id(app)
    login(client)
    page = client.get("/home").data.decode()
    assert f'href="/workgroup/{workgroup_id}"' in page
    me = client.get("/api/users/me").json
    assert {"id": workgroup_id, "name": "Test-Workgroup"} in me["workgroups"]


def test_non_members_are_sent_home(app: Flask, client: FlaskClient):
    with app.app_context():
        other_pi = (
            db.session.query(models.Person)
            .join(models.User)
            .filter(models.User.username == "not_verified")
            .one()
        )
        workgroup_id = add_workgroup(
            "Someone Elses Group", principal_investigator=[other_pi]
        ).id
    login(client)
    response = client.get(f"/workgroup/{workgroup_id}")
    assert response.status_code == 302
    assert response.location == "/home"


def test_unknown_ids_and_names_are_not_found(client: FlaskClient):
    login(client)
    assert client.get("/workgroup/999999").status_code == 404
    # old URLs that named the workgroup no longer exist
    assert client.get("/workgroup/Test-Workgroup").status_code == 404
    assert client.get("/workgroup/Test-Workgroup/Test-Workbook").status_code == 404


# --- managing and joining workgroups (AB#258665) ------------------------------


def test_pis_manage_the_workgroup_by_id(app: Flask, client: FlaskClient):
    workgroup_id = _test_workgroup_id(app)
    login(client)
    page = client.get(f"/manage_workgroup/{workgroup_id}")
    assert page.status_code == 200
    html = page.data.decode()
    assert f'id="current_workgroup_id" value="{workgroup_id}"' in html
    assert f"/audit_log/{workgroup_id}/download" in html
    assert client.get(f"/manage_workgroup/{workgroup_id}/yes").status_code == 200
    # the old URL that named the workgroup no longer exists
    assert client.get("/manage_workgroup/Test-Workgroup").status_code == 404
    # notifications link by id too
    response = client.get(f"/manage_workgroup/go_to_workgroup/{workgroup_id}")
    assert response.location == f"/manage_workgroup/{workgroup_id}/yes"
    old_url = "/manage_workgroup/go_to_workgroup/Test-Workgroup"
    assert client.get(old_url).status_code == 404


def _qr_token(app: Flask, claims: dict) -> str:
    with app.test_request_context():
        return services.email_services.get_encoded_token(600, claims)


def test_qr_codes_hold_the_workgroup_id(app: Flask, client: FlaskClient):
    workgroup_id = _test_workgroup_id(app)
    with app.test_request_context():
        token = _qr_token(app, {"workgroup_id": workgroup_id})
        assert services.email_services.verify_qr_code_for_add_user_token(
            token
        ).id == (workgroup_id)
    login(client)
    response = client.get(f"/qr_add_user/{token}")
    assert response.location == f"/join_workgroup/{workgroup_id}"


def test_old_qr_codes_work_while_their_name_is_unique(app: Flask):
    """QR codes made before ids hold the workgroup's name, and last a year."""
    workgroup_id = _test_workgroup_id(app)
    with app.test_request_context():
        token = _qr_token(app, {"workgroup": "Test-Workgroup"})
        assert services.email_services.verify_qr_code_for_add_user_token(
            token
        ).id == (workgroup_id)
        unknown = _qr_token(app, {"workgroup": "No Such Group"})
        assert services.email_services.verify_qr_code_for_add_user_token(unknown) is (
            None
        )


def test_join_requests_go_to_the_workgroup_with_the_id(
    app: Flask, client: FlaskClient
):
    with app.app_context():
        other_pi = (
            db.session.query(models.Person)
            .join(models.User)
            .filter(models.User.username == "not_verified")
            .one()
        )
        workgroup_id = add_workgroup(
            "Group To Join", principal_investigator=[other_pi]
        ).id
    login(client)
    client.get(f"/join_workgroup/{workgroup_id}")
    with app.app_context():
        requests = (
            db.session.query(models.WGStatusRequest)
            .filter(models.WGStatusRequest.wg == workgroup_id)
            .all()
        )
        assert len(requests) == 1
    response = client.get("/join_workgroup/999999", follow_redirects=True)
    assert b"This Workgroup does not exist." in response.data
    assert client.get("/join_workgroup/Group To Join").status_code == 404


# --- workbooks (AB#258665) ----------------------------------------------------


def _test_workbook_id(app: Flask) -> int:
    with app.app_context():
        return (
            db.session.query(models.WorkBook).filter_by(name="Test-Workbook").one().id
        )


def test_workbooks_are_managed_and_created_by_workgroup_id(
    app: Flask, client: FlaskClient
):
    workgroup_id = _test_workgroup_id(app)
    workbook_id = _test_workbook_id(app)
    login(client)
    page = client.get(f"/manage_workbook/{workgroup_id}")
    assert page.status_code == 200
    assert f'id="current_workgroup_id" value="{workgroup_id}"' in page.data.decode()
    assert (
        client.get(f"/manage_workbook/{workgroup_id}/no/{workbook_id}").status_code
        == 200
    )
    assert client.get(f"/create_workbook/{workgroup_id}").status_code == 200
    assert client.get(f"/join_workbook/{workgroup_id}").status_code == 200
    for old_url in (
        "/manage_workbook/Test-Workgroup",
        "/create_workbook/Test-Workgroup",
        "/join_workbook/Test-Workgroup",
    ):
        assert client.get(old_url).status_code == 404, old_url
    # notifications link by the workgroup's id and the workbook's name
    response = client.get(
        f"/manage_workbook/go_to_workbook/{workgroup_id}/Test-Workbook"
    )
    assert response.location == f"/manage_workbook/{workgroup_id}/yes/{workbook_id}"
    old_url = "/manage_workbook/go_to_workbook/Test-Workbook/Test-Workgroup"
    assert client.get(old_url).status_code == 404


def test_a_workbook_is_managed_only_through_its_own_workgroup(
    app: Flask, client: FlaskClient
):
    """A PI of one workgroup can't reach another workgroup's workbook by its id."""
    workbook_id = _test_workbook_id(app)
    with app.app_context():
        person = db.session.query(models.Person).first()
        mine_too = add_workgroup("Second Group", principal_investigator=[person]).id
    login(client)
    assert (
        client.get(f"/manage_workbook/{mine_too}/no/{workbook_id}").status_code == 404
    )
    response = client.get(
        f"/manage_workbook/{mine_too}/{workbook_id}/test_user@test.com/remove"
    )
    assert response.status_code == 404
    response = client.get(
        f"/manage_workbook_request/{mine_too}/{workbook_id}/test_user@test.com/deny"
    )
    assert response.status_code == 404

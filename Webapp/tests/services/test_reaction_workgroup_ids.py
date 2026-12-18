"""
The reaction pages send the workgroup's id (AB#258666). The endpoints they call
find the workgroup from workgroup_id, and no longer by its name (AB#258669).
"""

from typing import Dict

import pytest
from flask import Flask
from flask.testing import FlaskClient
from sources import models, services
from sources.extensions import db
from tests.utils import add_workgroup, login


def _ids(app: Flask) -> Dict[str, int]:
    with app.app_context():
        return {"workgroup_id": services.workgroup.from_name("Test-Workgroup").id}


def _workgroup_of_someone_else(app: Flask) -> int:
    with app.app_context():
        other = (
            db.session.query(models.Person)
            .join(models.User)
            .filter(models.User.username == "not_verified")
            .one()
        )
        return add_workgroup("Not Your Group", principal_investigator=[other]).id


def test_from_request(app: Flask):
    with app.app_context():
        workgroup = services.workgroup.from_name("Test-Workgroup")
        from_request = services.workgroup.from_request
        assert from_request({"workgroup_id": str(workgroup.id)}) == workgroup
        assert from_request({"workgroup_id": workgroup.id}) == workgroup
        # the id wins over a name
        assert from_request(
            {"workgroup_id": workgroup.id, "workgroup": "Something Else"}
        ) == (workgroup)
        # names are not accepted
        for data in (
            {"workgroup": "Test-Workgroup"},
            {"workgroup_id": "abc"},
            {"workgroup_id": 999999},
            {},
            None,
        ):
            assert from_request(data) is None


def test_the_reaction_list_by_workgroup_id(app: Flask, client: FlaskClient):
    login(client)
    data = {**_ids(app), "workbook": "Test-Workbook", "sortCriteria": "AZ"}
    response = client.post("/get_reactions", data=data)
    assert response.status_code == 200
    html = response.json["reactionDetails"]
    assert "a test reaction" in html
    # its links and buttons carry the workgroup id
    assert f'data-workgroup="{data["workgroup_id"]}"' in html

    response = client.post(
        "/get_new_reaction_id",
        json={**_ids(app), "workbook": "Test-Workbook"},
    )
    assert response.status_code == 200
    assert response.json.startswith("TW1-")


def test_a_reaction_by_workgroup_id(app: Flask, client: FlaskClient):
    login(client)
    response = client.get(
        "/_get_polymer_mode",
        query_string={
            **_ids(app),
            "workbook": "Test-Workbook",
            "reactionID": "TW1-001",
        },
    )
    assert response.status_code == 200
    # other tests may switch the reaction's mode, so compare with the database
    with app.app_context():
        reaction = services.reaction.get_from_reaction_id_and_workbook_id(
            "TW1-001",
            db.session.query(models.WorkBook).filter_by(name="Test-Workbook").one().id,
        )
        assert response.json is (reaction.reaction_type.value == "POLYMER")

    response = client.post(
        "/_check_reaction",
        data={**_ids(app), "workbook": "Test-Workbook", "reactionName": "a test reaction"},
    )
    assert "already used" in response.json["feedback"]


def test_quick_access_by_workgroup_id(app: Flask, client: FlaskClient):
    login(client)
    response = client.post(
        "/load_icons",
        json={**_ids(app), "input": "Test-Workgroup", "load_type": "workgroup"},
    )
    assert response.status_code == 200
    assert "Test-Workbook" in response.json
    response = client.post(
        "/load_icons",
        json={**_ids(app), "input": "Test-Workbook", "load_type": "workbook"},
    )
    assert response.status_code == 200
    assert "TW1-001" in response.json


def test_quick_access_only_shows_your_own_workgroups(
    app: Flask, client: FlaskClient
):
    """load_icons used to list any workbook's reactions, given the names."""
    others = _workgroup_of_someone_else(app)
    login(client)
    for load_type in ("workgroup", "workbook"):
        response = client.post(
            "/load_icons",
            json={"workgroup_id": others, "input": "x", "load_type": load_type},
        )
        assert response.status_code == 401


def test_exporting_by_workgroup_id(app: Flask, client: FlaskClient):
    login(client)
    response = client.post(
        "/export_permission", json={**_ids(app), "workbook": "Test-Workbook"}
    )
    assert response.json == "permission accepted"
    # a PI may export from a workbook they aren't in
    with app.app_context():
        person = db.session.query(models.Person).first()
        workgroup = add_workgroup("PI Only Group", principal_investigator=[person])
        models.WorkBook.create(
            name="Not My Book", group=workgroup.id, users=[], abbreviation="NMB"
        )
        workgroup_id = workgroup.id
    response = client.post(
        "/export_permission",
        json={"workgroup_id": workgroup_id, "workbook": "Not My Book"},
    )
    assert response.json == "permission accepted"

    response = client.post(
        "/updated_workgroup_dropdown",
        data={**_ids(app), "origin_page": "export_data"},
    )
    assert response.json["workbooks"] == ["Test-Workbook"]


@pytest.mark.parametrize("workbook", ["Test-Workbook"])
def test_the_sketcher_and_deleting_go_by_workgroup_id(
    app: Flask, client: FlaskClient, workbook: str
):
    login(client)
    workgroup_id = _ids(app)["workgroup_id"]
    page = client.get(f"/sketcher/{workgroup_id}/{workbook}/TW1-001/no")
    assert page.status_code == 200
    assert client.get(f"/sketcher/{workgroup_id}/{workbook}/NOPE-001/no").status_code == (
        404
    )
    # the old URL that named the workgroup no longer exists
    assert (
        client.get(f"/delete_reaction/TW1-001/Test-Workgroup/{workbook}").status_code
        == 404
    )

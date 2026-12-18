"""
The React APIs find workgroups by id (Task 258667): the inventory and workup
URLs, the COSHH template list, and new COSHH forms on a reaction.
"""

from flask import Flask
from flask.testing import FlaskClient
from sources import services
from tests.utils import login

WORKGROUP = "Test-Workgroup"
WORKBOOK = "Test-Workbook"
REACTION = "TW1-001"


def _workgroup_id(app: Flask) -> int:
    with app.app_context():
        return services.workgroup.from_name(WORKGROUP).id


def test_the_inventory_by_workgroup_id(app: Flask, client: FlaskClient):
    login(client)
    response = client.get(f"/api/inventory/{_workgroup_id(app)}")
    assert response.status_code == 200
    assert response.json["workgroup"] == WORKGROUP
    assert client.get(f"/api/inventory/{WORKGROUP}").status_code == 404


def test_a_reactions_workup_by_workgroup_id(app: Flask, client: FlaskClient):
    login(client)
    path = f"{WORKBOOK}/{REACTION}?category=WORKUP"
    response = client.get(f"/api/workups/{_workgroup_id(app)}/{path}")
    assert response.status_code == 200
    assert client.get(f"/api/workups/{WORKGROUP}/{path}").status_code == 404
    assert client.get(f"/api/workups/999999/{path}").status_code == 404


def test_coshh_templates_for_a_workgroup_by_id(app: Flask, client: FlaskClient):
    login(client)
    url = f"/api/templates/?template_type=COSHH&workgroupId={_workgroup_id(app)}"
    assert client.get(url).status_code == 200
    unknown = "/api/templates/?template_type=COSHH&workgroupId=999999"
    assert client.get(unknown).status_code == 404


def test_a_reactions_coshh_form_needs_the_workgroup_id(app: Flask, client: FlaskClient):
    login(client)
    body = {
        "templateType": "COSHH",
        "origin": "reactionConstructor",
        "workbookName": WORKBOOK,
        "reactionId": REACTION,
    }
    for workgroup in (
        {"workgroupName": WORKGROUP},
        {"workgroupId": str(_workgroup_id(app))},
        {"workgroupId": 999999},
    ):
        response = client.post("/api/template-instances/", json={**body, **workgroup})
        assert response.status_code == 404

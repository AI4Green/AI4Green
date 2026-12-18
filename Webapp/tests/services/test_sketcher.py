from flask import Flask
from flask.testing import FlaskClient
from sources import services
from tests.utils import login


def test_sketcher(app: Flask, client: FlaskClient):
    """Tests we can load the sketcher page"""
    login(client)
    # make a request and assert it is successful and as expected
    with app.app_context():
        workgroup_id = services.workgroup.from_name("Test-Workgroup").id
    url = make_url(workgroup_id)
    response = client.post(url)
    assert response.status_code == 200
    # assert sketchers are present
    assert b"""<div id="ketcher-sketcher"></div>""" in response.data
    assert (
        b"""<div id="marvin-sketcher" style="width: 1020px; height: 480px"></div>"""
        in response.data
    )
    # the page gives its scripts the workgroup's id
    assert (
        f'value="{workgroup_id}" id="js-active-workgroup-id"'.encode() in response.data
    )
    # the old URL that named the workgroup no longer exists
    assert client.post(make_url("Test-Workgroup")).status_code == 404


def test_demo_sketcher(client: FlaskClient):
    """Tests we can load the sketcher page"""
    login(client)
    # make a request and assert it is successful and as expected
    response = client.post("demo")
    assert response.status_code == 200
    # assert sketchers are present
    assert (
        b"""<div id="ketcher-sketcher"></div>\n        <div id="marvin-sketcher" style="width: 1020px; height: 480px"></div>"""
        in response.data
    )


def make_url(
    workgroup,
    workbook: str = "Test-Workbook",
    reaction_id: str = "TW1-001",
    tutorial: str = "no",
) -> str:
    """
    Constructs a URL for making a GET request based on tutorial, workgroup, workbook, and reaction ID.

    Args:
        workgroup: The id of the workgroup associated with the reaction.
        workbook (str, optional): The workbook associated with the reaction. Defaults to "Test-Workbook".
        reaction_id (str, optional): The ID of the reaction. Defaults to "TW1-001".
        tutorial (str, optional): Whether the reaction is being performed in tutorial mode. Defaults to "no".

    Returns:
        str: The constructed URL for making a GET request.
    """
    # Defining the endpoint
    endpoint = "/sketcher"
    # Constructing the URL with the arguments
    url = f"{endpoint}/{workgroup}/{workbook}/{reaction_id}/{tutorial}"
    return url

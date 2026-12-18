from typing import Dict, List, Optional

from flask import Flask
from flask.testing import FlaskClient
from sources import models, services
from sources.extensions import db


def login_response(client: FlaskClient, username: str, password: str):
    """Function to make login call to test client"""
    return client.post(
        "/home", data={"username": username, "password": password, "submit": True}
    )


def login(
    client: FlaskClient, username: str = "test_username", password: str = "test_pw"
):
    """Frequently used function to log a user in to gain access to test @login_required functions."""

    response = login_response(client, username, password)
    assert response.status_code == 302 and response.location == "/home", "login failed"

    # Ensure that the user is logged in by checking if the session contains user information
    with client.session_transaction() as session:
        assert "_user_id" in session, "user should be logged in"


def main_test_person() -> models.Person:
    """
    Returns the Person for the main test user from tests/populate_database.py.

    Looks the user up by username rather than email, because
    test_auth.py::test_update_email changes this user's email when the
    whole suite runs.

    Returns:
        The main test user's Person.
    """
    return (
        db.session.query(models.Person)
        .join(models.User)
        .filter(models.User.username == "test_username")
        .one()
    )


def main_workgroup_id(app: Flask, name: str = "Test-Workgroup") -> int:
    """
    The id of a workgroup from tests/populate_database.py, where names are
    unique, for request data: the app finds workgroups by id.

    Args:
        app: The Flask application.
        name: The workgroup's name.

    Returns:
        The workgroup's id.
    """
    with app.app_context():
        return services.workgroup.from_name(name).id


def assert_expected_values(actual_data: Dict, expected_data: Dict):
    for key, expected_value in expected_data.items():
        assert (
            actual_data[key] == expected_value
        ), f"{expected_value} missing for key: {key}"


def add_workgroup(
    name: str,
    principal_investigator: Optional[List[models.Person]] = None,
    senior_researcher: Optional[List[models.Person]] = None,
    standard_member: Optional[List[models.Person]] = None,
) -> models.WorkGroup:
    """Adds a workgroup with default parameters to the database.
    Args:
        name: str, the name of the workgroup to be created.
        principal_investigator: the workgroup's PIs, defaulting to the first person in the database.
        senior_researcher: the workgroup's senior researchers, defaulting to none.
        standard_member: the workgroup's standard members, defaulting to none.
    Returns:
        workgroup: WorkGroup object, the created workgroup."""

    if principal_investigator is None:
        principal_investigator = [db.session.query(models.Person).first()]
    workgroup = models.WorkGroup.create(
        name=name,
        institution=services.institutions.get_default_institution().id,
        principal_investigator=principal_investigator,
        senior_researcher=senior_researcher or [],
        standard_member=standard_member or [],
    )
    db.session.commit()
    return workgroup

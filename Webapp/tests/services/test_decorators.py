import flask_login
import pytest
from flask.testing import FlaskClient
from flask import Flask, jsonify, url_for
from flask_login import current_user, login_user
from pytest_mock import MockFixture
from typing import List
from tests.utils import add_workgroup, login
from sources import models, services
from sources.extensions import db
from sources.decorators import (
    principal_investigator_required,
    principal_investigator_or_senior_researcher_required,
    workbook_member_required,
    workgroup_member_required,
    _is_demo,
    _get_from_request
)


@pytest.mark.parametrize("input_value, search_str, request_args, request_form, expected", [
    (None, "workgroup", {"workgroup": "arg_value"}, {}, "arg_value"),
    (None, "workgroup", {}, {"workgroup": "form_value"}, "form_value"),
    ("default_value", "workgroup", {}, {}, "default_value"),
])
def test_get_from_request(input_value, search_str, request_args, request_form, expected, app):
    """Tests _get_from_request from decorators.py. Uses parameters defined above"""
    with app.test_request_context(query_string=request_args, data=request_form):
        assert _get_from_request(input_value, search_str) == expected


@pytest.mark.parametrize(
    "request_args, request_form, expected", [
        ({"demo": "demo"}, {}, True),
        ({"tutorial": "yes"}, {}, True),
        ({}, {"demo": "demo"}, True),
        ({}, {"tutorial": "yes"}, True),
        ({}, {}, False),
    ]
)
def test_is_demo(request_args, request_form, expected, app):
    """Tests _is_demo from decorators.py. Uses parameters defined above"""
    with app.test_request_context(query_string=request_args, data=request_form):
        assert _is_demo() == expected


def mock_function(workgroup, workbook):
    """Mock function used to test security decorators"""
    return jsonify("Access Granted")


def setup_user_type_mocker(mocker: MockFixture, user_type: str):
    """
    Sets up mocker for sources.services.workgroup.get_user_type function
    Args:
        mocker (MockFixture): Fixture for mocking
        user_type (str): return value for function, "principal_investigator", "senior_researcher" or "standard_member"
    """
    mock_get_user_type = mocker.patch("sources.services.workgroup.get_user_type")
    mock_get_user_type.return_value = user_type


def _request_for(app: Flask, workgroup_id=None):
    """A request context giving the workgroup's id, as the app's pages send it"""
    if workgroup_id is None:
        with app.app_context():
            workgroup_id = _workgroup_id()
    return app.test_request_context(query_string={"workgroup_id": workgroup_id})


def check_response_success(app: Flask, decorated_function: mock_function, workgroup_id=None, workbook=None):
    """
    Checks that the decorator applied to the mock function allows user through
    Args:
        app (Flask): Flask application
        decorated_function (mock_function): instance of mock_function() with applied security decorator
        workgroup_id (int): id of workgroup, Test-Workgroup's by default
        workbook (str): name of workbook
    """
    with _request_for(app, workgroup_id):
        response = decorated_function(workbook=workbook)
        assert response.status_code == 200
        assert response.json == "Access Granted"


def check_response_failed(app: Flask, decorated_function: mock_function, workgroup_id=None, workbook=None):
    """
    Checks that the decorator applied to the mock function redirects user to homepage
    Args:
        app (Flask): Flask application
        decorated_function (mock_function): instance of mock_function() with applied security decorator
        workgroup_id (int): id of workgroup, Test-Workgroup's by default
        workbook (str): name of workbook
    """
    with _request_for(app, workgroup_id):
        response = decorated_function(workbook=workbook)
        assert response.status_code == 302
        assert response.location == url_for("main.index")


def test_principal_investigator_required(client: FlaskClient, mocker: MockFixture, app: Flask):
    """Tests principal_investigator_required decorator"""
    decorated_function = principal_investigator_required(mock_function)

    # test user is PI
    setup_user_type_mocker(mocker, user_type="principal_investigator")
    check_response_success(app, decorated_function)

    # test user is not PI
    setup_user_type_mocker(mocker, user_type="not_PI")
    check_response_failed(app, decorated_function)


def test_principal_investigator_or_senior_researcher_required(client: FlaskClient, mocker: MockFixture, app: Flask):
    """Tests principal_investigator_or_senior_researcher_required decorator"""
    decorated_function = principal_investigator_or_senior_researcher_required(mock_function)

    # mock user is PI
    setup_user_type_mocker(mocker, user_type="principal_investigator")
    check_response_success(app, decorated_function)

    # mock user is SR
    setup_user_type_mocker(mocker, user_type="senior_researcher")
    check_response_success(app, decorated_function)

    # mock user is not PI or SR
    setup_user_type_mocker(mocker, user_type="not_PI")
    check_response_failed(app, decorated_function)


def test_workgroup_member_required(client: FlaskClient, app: Flask):
    """Tests workgroup_member_required decorator"""
    with app.app_context():
        login(client)
        decorated_function = workgroup_member_required(mock_function)

        # check default workgroup (user should be a member of the default value)
        check_response_success(app, decorated_function)

        # check a workgroup the user is not a member of
        check_response_failed(app, decorated_function, _other_workgroup_id())


def test_workbook_member_required(client: FlaskClient,app: Flask):
    """Tests workbook_member_required decorator"""
    with app.app_context():
        with client:
            login(client)
            decorated_function = workbook_member_required(mock_function)

            # check a workbook the user is a member of
            check_response_success(app, decorated_function, workbook="Test-Workbook")

            # check a workbook the user is not a member of
            check_response_failed(app, decorated_function, workbook="Other-Workbook")


# --- workgroups given by id (AB#258466) ---------------------------------------


def mock_view_by_id(workgroup_id=None, workbook=None):
    """Mock view, taking the workgroup's id, used to test security decorators"""
    return jsonify("Access Granted")


def _workgroup_id(name: str = "Test-Workgroup") -> int:
    return services.workgroup.from_name(name).id


def _other_workgroup_id() -> int:
    """A workgroup the test user doesn't belong to."""
    existing = services.workgroup.from_name("Other-Workgroup")
    if existing is not None:
        return existing.id
    other = (
        db.session.query(models.Person)
        .join(models.User)
        .filter(models.User.username == "not_verified")
        .one()
    )
    return add_workgroup("Other-Workgroup", principal_investigator=[other]).id


def test_workgroup_member_required_by_id(client: FlaskClient, app: Flask):
    """A workgroup_id URL variable or request value is checked by id"""
    with app.app_context(), client:
        login(client)
        decorated_function = workgroup_member_required(mock_view_by_id)
        member_of = _workgroup_id()
        other = _other_workgroup_id()

        with app.test_request_context():
            assert decorated_function(workgroup_id=member_of).json == "Access Granted"
            denied = decorated_function(workgroup_id=other)
            assert denied.status_code == 302
            assert denied.location == url_for("main.index")
        with app.test_request_context(query_string={"workgroup_id": member_of}):
            assert decorated_function().json == "Access Granted"
        with app.test_request_context(data={"workgroup_id": other}):
            assert decorated_function().status_code == 302


@pytest.mark.parametrize("workgroup_id", [999999, "not-a-number"])
def test_an_unknown_workgroup_id_is_not_found(
    client: FlaskClient, app: Flask, workgroup_id
):
    """An id that isn't a workgroup's gives 404, whichever decorator checks it"""
    from werkzeug.exceptions import NotFound

    with app.app_context(), client:
        login(client)
        for decorator in (
            workgroup_member_required,
            principal_investigator_required,
            principal_investigator_or_senior_researcher_required,
            workbook_member_required,
        ):
            with app.test_request_context(query_string={"workgroup_id": workgroup_id}):
                with pytest.raises(NotFound):
                    decorator(mock_view_by_id)(workbook="Test-Workbook")


def test_role_decorators_check_the_workgroup_by_id(
    client: FlaskClient, mocker: MockFixture, app: Flask
):
    """The role decorators look the user's role up in the workgroup itself"""
    with app.app_context():
        workgroup = services.workgroup.from_name("Test-Workgroup")
        get_user_type = mocker.patch(
            "sources.services.workgroup.get_user_type",
            return_value="principal_investigator",
        )
        with app.test_request_context():
            response = principal_investigator_required(mock_view_by_id)(
                workgroup_id=workgroup.id
            )
            assert response.json == "Access Granted"
            assert get_user_type.call_args.args[0].id == workgroup.id

            get_user_type.return_value = "standard_member"
            response = principal_investigator_or_senior_researcher_required(
                mock_view_by_id
            )(workgroup_id=workgroup.id)
            assert response.status_code == 302


def test_workbook_member_required_by_id(client: FlaskClient, app: Flask):
    """Workbook membership is checked in the workgroup with the given id"""
    with app.app_context(), client:
        login(client)
        decorated_function = workbook_member_required(mock_view_by_id)
        with app.test_request_context():
            assert (
                decorated_function(
                    workgroup_id=_workgroup_id(), workbook="Test-Workbook"
                ).json
                == "Access Granted"
            )
            assert (
                decorated_function(
                    workgroup_id=_workgroup_id(), workbook="Other-Workbook"
                ).status_code
                == 302
            )


def test_a_workgroup_name_is_not_enough(client: FlaskClient, app: Flask):
    """Without a workgroup_id, access is denied, even given a workgroup's name"""
    with app.app_context(), client:
        login(client)
        for decorator in (
            workgroup_member_required,
            principal_investigator_required,
            principal_investigator_or_senior_researcher_required,
            workbook_member_required,
        ):
            with app.test_request_context(
                query_string={
                    "workgroup": "Test-Workgroup",
                    "workbook": "Test-Workbook",
                }
            ):
                response = decorator(mock_view_by_id)()
                assert response.status_code == 302
                assert response.location == url_for("main.index")

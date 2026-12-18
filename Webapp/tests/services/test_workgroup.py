import pytest
import pytest_mock
from flask import Flask
from flask.testing import FlaskClient
from sources import services
from sources.extensions import db
from tests.utils import add_workgroup, login


def test_change_workgroup_name_success(
    app: Flask, client: FlaskClient, mocker: pytest_mock.MockerFixture
):
    """
    Tests the successful change of a workgroup's name when the new name verification matches the user input.
    """
    login(client)
    original_name = "Test-Workgroup"
    new_name = "New-Workgroup"
    mock_pi_access = mocker.patch("sources.decorators.services.workgroup.get_user_type")
    mock_pi_access.return_value = "principal_investigator"
    with app.app_context():
        workgroup_id = services.workgroup.from_name(original_name).id
    response = client.post(f"/change_workgroup_name/{workgroup_id}/{new_name}")
    with app.app_context():
        new_name_wg = services.workgroup.from_name(new_name)
        assert new_name_wg is not None, "Check the workgroup is renamed successfully"
        assert response.status_code == 200
        assert response.json == {
            "message": "Workgroup name successfully changed",
            "new_name": new_name,
            "workgroup_id": workgroup_id,
        }, "The success message should match"
        new_name_wg.name = original_name
        db.session.commit()


def test_change_workgroup_name_failure_invalid_symbols(app: Flask, client: FlaskClient):
    """
    Tests the failure response when the new name verification does not match the user input
    and contains invalid symbols.
    """
    login(client)
    original_name = "Test-Workgroup"
    new_name = "****-Workgroup"
    error_message = "Error: Name contains invalid symbols."
    with app.app_context():
        workgroup_id = services.workgroup.from_name(original_name).id
    response = client.post(f"/change_workgroup_name/{workgroup_id}/{new_name}")
    with app.app_context():
        original_wg_name = services.workgroup.from_name(original_name)
    assert (
        original_wg_name is not None
    ), "Check the name change is unsuccessful due to an invalid symbols"
    assert response.status_code == 400
    assert response.json == {"error": error_message}, "The error message should match"


def test_change_workgroup_name_failure_duplicate(app: Flask, client: FlaskClient):
    """
    Tests the failure response when the new name verification does not match the user input
    and is a duplicate name.
    """
    login(client)
    with app.app_context():
        duplicate_workgroup = add_workgroup("duplicate")
        original_name = "Test-Workgroup"
        new_name = "duplicate"
        error_message = "Workgroup name already exists"
        workgroup_id = services.workgroup.from_name(original_name).id
        response = client.post(f"/change_workgroup_name/{workgroup_id}/{new_name}")
        original_wg_name = services.workgroup.from_name(original_name)
    assert (
        original_wg_name is not None
    ), "Check the new workgroup name change failed due to a duplicate existing"
    assert response.status_code == 400
    assert response.json == {"error": error_message}, "The error message should match"

    with app.app_context():
        db.session.delete(duplicate_workgroup)
        db.session.commit()


# --- finding workgroups by id (AB#258466) -------------------------------------


def test_get_or_404(app):
    from werkzeug.exceptions import NotFound
    from sources import services

    with app.app_context():
        workgroup = services.workgroup.from_name("Test-Workgroup")
        assert services.workgroup.get_or_404(workgroup.id) is workgroup
        with pytest.raises(NotFound):
            services.workgroup.get_or_404(999999)


def test_roles_are_found_by_workgroup(app):
    """The role lookups take the workgroup itself."""
    from sources import models, services
    from sources.extensions import db

    with app.app_context():
        workgroup = services.workgroup.from_name("Test-Workgroup")
        user = db.session.query(models.User).filter_by(username="test_username").one()
        assert [pi.id for pi in services.workgroup.get_workgroup_pi(workgroup)] == [
            user.id
        ]
        assert services.workgroup.get_user_type(workgroup, user) == (
            "principal_investigator"
        )


# --- names unique per institution (AB#258466) ----------------------------------


def _workgroup_in(institution_id: int, name: str):
    from sources import models

    workgroup = models.WorkGroup.create(
        name=name,
        institution=institution_id,
        principal_investigator=[db.session.query(models.Person).first()],
        approved=True,
    )
    db.session.commit()
    return workgroup


def test_a_name_used_in_another_institution_is_free(app: Flask):
    from tests.services.test_institutions_api import _institution

    institution = _institution(app)
    with app.app_context():
        workgroup = services.workgroup.from_name("Test-Workgroup")
        elsewhere = _workgroup_in(institution["id"], "Elsewhere Lab")
        assert (
            services.workgroup.verify_wg_name(workgroup, "Elsewhere Lab")
            == "Elsewhere Lab"
        )
        db.session.delete(elsewhere)
        db.session.commit()


def test_a_name_used_in_the_same_institution_is_taken(app: Flask):
    with app.app_context():
        workgroup = services.workgroup.from_name("Test-Workgroup")
        neighbour = _workgroup_in(workgroup.institution, "Neighbour Lab")
        for name in ("Neighbour Lab", "neighbour-lab", "NEIGHBOURLAB"):
            assert (
                services.workgroup.verify_wg_name(workgroup, name)
                == "Workgroup name already exists"
            )
        # a workgroup keeps its own name, or changes its case
        assert (
            services.workgroup.verify_wg_name(workgroup, "test-workgroup")
            == "test-workgroup"
        )
        db.session.delete(neighbour)
        db.session.commit()


def test_the_users_workgroups_and_membership_by_workgroup(
    app: Flask, client: FlaskClient
):
    """get_user_workgroups lists each of the user's workgroups once, by name, and
    membership can be checked with the workgroup itself."""
    from sources import models
    from sources.auxiliary import (
        get_user_workgroups,
        get_workgroups,
        security_member_workgroup,
    )

    with app.app_context(), client:
        login(client)
        client.get("/home")
        person = db.session.query(models.Person).first()
        other_pi = (
            db.session.query(models.Person)
            .join(models.User)
            .filter(models.User.username == "not_verified")
            .one()
        )
        # the user is both PI and standard member of B, and not in C
        add_workgroup("B-Group", standard_member=[person])
        not_mine = add_workgroup("C-Group", principal_investigator=[other_pi])

        names = [workgroup.name for workgroup in get_user_workgroups()]
        assert names == sorted(names)
        assert names.count("B-Group") == 1
        assert "C-Group" not in names
        assert get_workgroups() == names
        assert security_member_workgroup(services.workgroup.from_name("B-Group"))
        assert not security_member_workgroup(not_mine)

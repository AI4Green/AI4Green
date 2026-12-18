"""
Workgroup names are unique only within an institution (AB#258669). Two
institutions can each have a workgroup of the same name, and each member reaches
only their own, because the app finds workgroups by id.
"""

from typing import Any, Dict, List, Tuple

import pytest
from flask import Flask
from pytest_mock import MockFixture
from sources import models, services
from sources.extensions import db
from tests.services.test_institutions_api import (  # noqa: F401 (autouse fixture)
    BASE,
    _institution,
    _unique,
    audit_messages,
)
from tests.services.test_workgroup_requests import _request_page

WORKBOOK = "Twin Book"


@pytest.fixture(autouse=True)
def no_role_change_messages(mocker: MockFixture) -> None:
    """Stops the workgroup audit messages going to the queue."""
    mocker.patch.object(services.data_access_history, "send_message")


def _twin_workgroups(app: Flask) -> Tuple[str, List[Dict[str, Any]]]:
    """
    Two institutions whose Members each requested a workgroup of the same name,
    approved by the institution's Admin.

    Returns:
        The workgroups' name, and for each institution its details and the id of
        its workgroup.
    """
    name = f"Twin Lab {_unique()}"
    twins = []
    for _ in range(2):
        institution = _institution(app)
        response = _request_page(institution["member"], institution["id"], name)
        assert b"already exists" not in response.data
        with app.app_context():
            request_id = (
                db.session.query(models.WorkGroupRequest)
                .filter_by(name=name, institution=institution["id"])
                .one()
                .id
            )
        approve = f"{BASE}/{institution['id']}/workgroup-requests/{request_id}/approve"
        assert institution["admin"].post(approve, json={}).status_code == 200
        with app.app_context():
            workgroup_id = (
                db.session.query(models.WorkGroup)
                .filter_by(name=name, institution=institution["id"])
                .one()
                .id
            )
        twins.append({**institution, "workgroup_id": workgroup_id})
    return name, twins


def _new_reaction(client, workgroup_id: int, reaction_name: str):
    return client.post(
        "/new_reaction",
        data={
            "workgroup_id": workgroup_id,
            "workbook": WORKBOOK,
            "reactionName": reaction_name,
            "reactionID": "TWB-001",
        },
    )


def test_twin_workgroups_are_kept_apart(app: Flask):
    name, (first, second) = _twin_workgroups(app)

    for mine, theirs in ((first, second), (second, first)):
        client = mine["member"]
        # each member opens their own workgroup, and not the other
        page = client.get(f"/workgroup/{mine['workgroup_id']}")
        assert page.status_code == 200
        assert name.encode() in page.data
        assert client.get(f"/workgroup/{theirs['workgroup_id']}").status_code == 302

        # both workgroups can have a workbook of the same name, too
        created = client.post(
            f"/create_workbook/{mine['workgroup_id']}",
            data={"workbook": WORKBOOK, "abbreviation": "TWB", "submit": True},
        )
        # to the new workbook's page, not back to the workgroup with a refusal
        assert created.status_code == 302
        assert "manage_workbook" in created.location

    for mine, theirs in ((first, second), (second, first)):
        client = mine["member"]
        reaction_name = f"Reaction in {mine['name']}"
        made = _new_reaction(client, mine["workgroup_id"], reaction_name)
        assert made.json["feedback"] == "New reaction made"
        # the other workgroup's workbook of the same name is not theirs
        assert (
            _new_reaction(client, theirs["workgroup_id"], "Trespass").status_code == 401
        )

        icons = client.post(
            "/load_icons",
            json={
                "workgroup_id": mine["workgroup_id"],
                "input": name,
                "load_type": "workgroup",
            },
        )
        assert icons.status_code == 200
        assert WORKBOOK in icons.json

    with app.app_context():
        for institution in (first, second):
            reactions = (
                db.session.query(models.Reaction)
                .join(models.WorkBook)
                .filter(models.WorkBook.group == institution["workgroup_id"])
                .all()
            )
            assert [reaction.name for reaction in reactions] == [
                f"Reaction in {institution['name']}"
            ]
        assert (
            db.session.query(models.Reaction).filter_by(name="Trespass").first() is None
        )

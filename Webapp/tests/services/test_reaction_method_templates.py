"""
Tests for reaction method templates (/api/methods/.../templates).

Sets up its own workgroup so it doesn't affect other test modules:
- Template-Workgroup / Template-Workbook: the main test user ("test_username") and
  "rmt_member" are members.
- RT1-001 (source): two reactants, a reagent and a solvent.
- RT1-002 (target): different compounds, but only one reactant and one solvent,
  so the second reactant and the reagent of a template can't be matched.
- RT1-003: locked.
"""

import json
from datetime import datetime
from typing import Any, Dict, Iterator

import pytest
from flask import Flask
from flask.testing import FlaskClient
from sources import models
from sources.extensions import db
from tests.populate_database import add_test_user
from tests.utils import add_workgroup, login, main_test_person

WORKGROUP = "Template-Workgroup"
WORKBOOK = "Template-Workbook"
PASSWORD = "rmt_pw"
TEMPLATES = f"/api/methods/{WORKGROUP}/{WORKBOOK}/templates"

SOURCE_TABLE = {
    "mass_units": "g",
    "amount_units": "mmol",
    "solvent_volume_units": "mL",
    "reactant_names": ["Benzylamine", "Bromobenzene"],
    "reactant_smiles": ["NCc1ccccc1", "Brc1ccccc1"],
    "reactant_physical_forms_text": ["Dense solid", "Volatile liquid"],
    "reagent_names": ["Acetyl chloride"],
    "reagent_smiles": ["CC(=O)Cl"],
    "reagent_concentrations": ["1.0"],
    "solvent_ids": ["101"],
    "solvent_names": ["THF"],
    "solvent_volumes": ["10"],
}
TARGET_TABLE = {
    "mass_units": "g",
    "amount_units": "mmol",
    "solvent_volume_units": "mL",
    "reactant_names": ["Aniline"],
    "reactant_smiles": ["Nc1ccccc1"],
    "reactant_physical_forms_text": ["Non-volatile liquid"],
    "solvent_ids": ["202"],
    "solvent_names": ["DCM"],
    "solvent_volumes": ["5"],
}


def _add_reaction(
    person: models.Person,
    workbook: models.WorkBook,
    code: str,
    table: Dict[str, Any],
    complete: str = "not complete",
) -> models.Reaction:
    """Adds a reaction with the given reaction table to the workbook."""
    return models.Reaction.create(
        creator=person.id,
        time_of_creation=datetime.now(),
        reaction_id=code,
        name=f"template reaction {code}",
        workbooks=workbook.id,
        reaction_table_data=json.dumps(table),
        summary_table_data={},
        complete=complete,
        status="active",
    )


@pytest.fixture(scope="module")
def template_setup(app: Flask) -> None:
    """Creates the users, workbook and reactions for these tests."""
    with app.app_context():
        owner = main_test_person()
        member = add_test_user(
            "rmt_member", "rmt_member@test.com", "Template Member", PASSWORD, True
        )
        workgroup = add_workgroup(
            WORKGROUP, principal_investigator=[owner], standard_member=[member]
        )
        workbook = models.WorkBook.create(
            name=WORKBOOK, group=workgroup.id, users=[owner, member], abbreviation="RT1"
        )
        _add_reaction(owner, workbook, "RT1-001", SOURCE_TABLE)
        _add_reaction(owner, workbook, "RT1-002", TARGET_TABLE)
        _add_reaction(owner, workbook, "RT1-003", TARGET_TABLE, "complete")
        db.session.commit()


@pytest.fixture(autouse=True)
def clean_templates(
    app: Flask, template_setup: None, monkeypatch: pytest.MonkeyPatch
) -> Iterator[None]:
    """Stops audit messages being sent, and removes methods and templates after each test."""
    monkeypatch.setattr(
        "sources.services.reaction_editing_history.send_message", lambda message: None
    )
    yield
    with app.app_context():
        db.session.query(models.ReactionAdditionComponent).delete()
        db.session.query(models.ReactionAddition).delete()
        db.session.query(models.ReactionMethod).delete()
        db.session.query(models.ReactionMethodTemplate).delete()
        db.session.commit()


def _url(code: str) -> str:
    """The method URL for one reaction."""
    return f"/api/methods/{WORKGROUP}/{WORKBOOK}/{code}"


def _build_source_method(client: FlaskClient) -> None:
    """
    Fills in RT1-001's method: a flask under nitrogen; the first reactant and THF
    together; then the reagent as a solution in THF; then the second reactant.
    """
    client.put(
        f"{_url('RT1-001')}/setup",
        json={
            "setup": {"vesselType": "ROUND_BOTTOM_FLASK"},
            "conditions": {"atmosphere": "NITROGEN", "temperatureC": 0},
        },
    )
    for components in (
        [{"role": "REACTANT", "key": "NCc1ccccc1"}],
        [{"role": "SOLVENT", "key": "101"}],
        [{"role": "REAGENT", "key": "CC(=O)Cl"}],
        [{"role": "REACTANT", "key": "Brc1ccccc1"}],
    ):
        client.post(f"{_url('RT1-001')}/additions", json={"components": components})
    additions = client.get(_url("RT1-001")).json["additions"]
    client.put(
        f"{_url('RT1-001')}/additions/{additions[1]['id']}",
        json={"withPrevious": True},
    )
    client.put(
        f"{_url('RT1-001')}/additions/{additions[2]['id']}",
        json={"speed": "DROPWISE", "solutionSolventKey": "101"},
    )


def _save_template(client: FlaskClient, name: str = "Acylation") -> Dict[str, Any]:
    """Saves RT1-001's method as a template and returns it."""
    response = client.post(
        f"{_url('RT1-001')}/templates", json={"name": name, "description": "N2, 0 °C"}
    )
    assert response.status_code == 201, response.json
    return response.json


def test_save_template_records_positions(client: FlaskClient) -> None:
    """Templates keep the setup and the additions by role and position."""
    login(client)
    _build_source_method(client)

    template = _save_template(client)

    assert template["setupConditions"]["setup"]["vesselType"] == "ROUND_BOTTOM_FLASK"
    assert template["setupConditions"]["conditions"]["atmosphere"] == "NITROGEN"
    patterns = template["additions"]
    assert [
        (p["components"][0]["role"], p["components"][0]["index"]) for p in patterns
    ] == [("REACTANT", 0), ("SOLVENT", 0), ("REAGENT", 0), ("REACTANT", 1)]
    assert patterns[1]["withPrevious"] is True
    assert patterns[2]["speed"] == "DROPWISE"
    assert patterns[2]["solutionSolvent"]["index"] == 0


def test_save_template_needs_a_name_and_a_method(client: FlaskClient) -> None:
    """A template needs a name, and a method to copy."""
    login(client)

    no_method = client.post(f"{_url('RT1-001')}/templates", json={"name": "Empty"})
    _build_source_method(client)
    no_name = client.post(f"{_url('RT1-001')}/templates", json={"name": "  "})

    assert no_method.status_code == 400
    assert no_name.status_code == 400


def test_apply_template_matches_by_position(client: FlaskClient) -> None:
    """
    Template components are matched to the target's table by role and position;
    ones it doesn't have are skipped and reported.
    """
    login(client)
    _build_source_method(client)
    template = _save_template(client)

    response = client.post(
        f"{_url('RT1-002')}/apply-template", json={"templateId": template["id"]}
    )

    assert response.status_code == 200, response.json
    body = response.json
    assert body["method"]["setup"]["vesselType"] == "ROUND_BOTTOM_FLASK"
    assert body["method"]["conditions"]["temperatureC"] == 0
    assert [a["components"][0]["name"] for a in body["additions"]] == [
        "Aniline",
        "DCM",
    ]
    assert body["additions"][1]["withPrevious"] is True
    assert sorted(body["skipped"]) == ["Acetyl chloride", "Bromobenzene"]


def test_apply_template_replaces_the_method(client: FlaskClient) -> None:
    """Applying a template replaces any additions already there."""
    login(client)
    _build_source_method(client)
    template = _save_template(client)
    client.post(
        f"{_url('RT1-002')}/additions",
        json={"components": [{"role": "SOLVENT", "key": "202"}]},
    )
    client.put(f"{_url('RT1-002')}/setup", json={"setup": {"vesselType": "VIAL"}})

    body = client.post(
        f"{_url('RT1-002')}/apply-template", json={"templateId": template["id"]}
    ).json

    assert len(body["additions"]) == 2
    assert body["method"]["setup"]["vesselType"] == "ROUND_BOTTOM_FLASK"


def test_apply_template_needs_an_editable_reaction(client: FlaskClient) -> None:
    """A locked reaction can't have a template applied."""
    login(client)
    _build_source_method(client)
    template = _save_template(client)

    response = client.post(
        f"{_url('RT1-003')}/apply-template", json={"templateId": template["id"]}
    )

    assert response.status_code == 403


def test_unknown_template_is_not_found(client: FlaskClient) -> None:
    """Template ids that don't exist, or aren't numbers, give a 404."""
    login(client)

    missing = client.post(f"{_url('RT1-002')}/apply-template", json={"templateId": 0})
    garbage = client.post(f"{_url('RT1-002')}/apply-template", json={"templateId": "x"})

    assert missing.status_code == 404
    assert garbage.status_code == 404


def test_list_and_delete_templates(client: FlaskClient) -> None:
    """Members see every template; only the person who saved one can delete it."""
    login(client)
    _build_source_method(client)
    template = _save_template(client)

    login(client, "rmt_member", PASSWORD)
    listed = client.get(TEMPLATES).json
    member_delete = client.delete(f"{TEMPLATES}/{template['id']}")
    login(client)
    owner_delete = client.delete(f"{TEMPLATES}/{template['id']}")

    assert [t["name"] for t in listed] == ["Acylation"]
    assert listed[0]["canDelete"] is False
    assert member_delete.status_code == 403
    assert owner_delete.status_code == 200
    assert client.get(TEMPLATES).json == []

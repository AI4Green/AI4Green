"""
Tests for reaction methods (/api/methods): setup, conditions and order of addition.

Sets up its own workgroup so it doesn't affect other test modules:
- Method-Workgroup / Method-Workbook: the main test user ("test_username") and
  "rm_member" are members. The main test user created RM1-001 (editable) and
  RM1-002 (locked). Both have the reaction table in REACTION_TABLE.
- "rm_outsider" is in no workbook here, to check non-members get 404s.
"""

import json
from datetime import datetime
from typing import Any, Dict, Iterator, List

import pytest
from flask import Flask
from flask.testing import FlaskClient
from sources import models, services
from sources.extensions import db
from tests.populate_database import add_test_user
from tests.utils import add_workgroup, login, main_test_person

WORKGROUP = "Method-Workgroup"
WORKBOOK = "Method-Workbook"
PASSWORD = "rm_pw"
AMINE = {"role": "REACTANT", "key": "NCc1ccccc1"}
BROMIDE = {"role": "REACTANT", "key": "Brc1ccccc1"}
ACID_CHLORIDE = {"role": "REAGENT", "key": "CC(=O)Cl"}
THF = {"role": "SOLVENT", "key": "101"}

# Saved as the reaction page saves it: parallel lists of strings, json.dumps'd,
# with a trailing "" on some lists.
REACTION_TABLE: Dict[str, Any] = {
    "mass_units": "g",
    "amount_units": "mmol",
    "volume_units": "mL",
    "solvent_volume_units": "mL",
    "reactant_names": ["Benzylamine", "Bromobenzene"],
    "reactant_smiles": ["NCc1ccccc1", "Brc1ccccc1"],
    "reactant_masses": ["0.54", "0.79"],
    "reactant_amounts": ["5.00", "5.00"],
    "reactant_volumes": ["", "0.53"],
    "reactant_concentrations": ["", ""],
    "reactant_equivalents": ["1", "1"],
    "reactant_physical_forms_text": ["Dense solid", "Volatile liquid"],
    "reagent_names": ["Acetyl chloride", ""],
    "reagent_smiles": ["CC(=O)Cl"],
    "reagent_masses": ["0.43"],
    "reagent_amounts": ["5.50"],
    "reagent_volumes": ["5.50"],
    "reagent_concentrations": ["1.0"],
    "reagent_equivalents": ["1.1"],
    "reagent_physical_forms_text": ["Volatile liquid", ""],
    "solvent_ids": ["101"],
    "solvent_names": ["THF", ""],
    "solvent_volumes": ["10"],
    "solvent_physical_forms_text": ["Volatile liquid", ""],
}


def _add_reaction(
    person: models.Person, workbook: models.WorkBook, code: str, complete: str
) -> models.Reaction:
    """Adds a reaction with REACTION_TABLE to the workbook."""
    return models.Reaction.create(
        creator=person.id,
        time_of_creation=datetime.now(),
        reaction_id=code,
        name=f"method reaction {code}",
        workbooks=workbook.id,
        reaction_table_data=json.dumps(REACTION_TABLE),
        summary_table_data={},
        complete=complete,
        status="active",
    )


@pytest.fixture(scope="module")
def method_setup(app: Flask) -> None:
    """Creates the users, workbook and reactions for these tests."""
    with app.app_context():
        owner = main_test_person()
        member = add_test_user(
            "rm_member", "rm_member@test.com", "Method Member", PASSWORD, True
        )
        add_test_user(
            "rm_outsider", "rm_outsider@test.com", "Method Outsider", PASSWORD, True
        )
        workgroup = add_workgroup(
            WORKGROUP, principal_investigator=[owner], standard_member=[member]
        )
        # no shared helper for workbooks yet; mirrors tests/populate_database.py
        workbook = models.WorkBook.create(
            name=WORKBOOK, group=workgroup.id, users=[owner, member], abbreviation="RM1"
        )
        _add_reaction(owner, workbook, "RM1-001", "not complete")
        _add_reaction(owner, workbook, "RM1-002", "complete")
        db.session.commit()


@pytest.fixture(autouse=True)
def clean_methods(app: Flask, method_setup: None) -> Iterator[None]:
    """Removes every method and restores the reaction tables after each test."""
    yield
    with app.app_context():
        db.session.query(models.ReactionAdditionComponent).delete()
        db.session.query(models.ReactionAddition).delete()
        db.session.query(models.ReactionMethod).delete()
        reaction = models.Reaction.query.filter_by(reaction_id="RM1-001").one()
        reaction.reaction_table_data = json.dumps(REACTION_TABLE)
        db.session.commit()


@pytest.fixture(autouse=True)
def audit_messages(monkeypatch: pytest.MonkeyPatch) -> List[Any]:
    """Captures method audit messages instead of sending them."""
    sent: List[Any] = []
    monkeypatch.setattr(services.reaction_editing_history, "send_message", sent.append)
    return sent


def _url(code: str = "RM1-001") -> str:
    """The method URL for one reaction."""
    return f"/api/methods/{WORKGROUP}/{WORKBOOK}/{code}"


def _method(client: FlaskClient, code: str = "RM1-001") -> Dict[str, Any]:
    """Gets a reaction's method."""
    response = client.get(_url(code))
    assert response.status_code == 200, response.json
    return response.json


def _add(client: FlaskClient, *components: Dict[str, str]) -> Dict[str, Any]:
    """Adds an addition and returns it."""
    response = client.post(f"{_url()}/additions", json={"components": list(components)})
    assert response.status_code == 201, response.json
    return response.json["additions"][-1]


def _update(client: FlaskClient, addition: Dict[str, Any], **body: Any) -> Any:
    """Saves an addition with the given values."""
    return client.put(f"{_url()}/additions/{addition['id']}", json=body)


def _field_names(messages: List[Any]) -> List[str]:
    """The field_name of each captured audit message."""
    return [message.field_name for message in messages]


# --- Reaction table components --------------------------------------------------


def test_empty_method_lists_the_reaction_table(client: FlaskClient) -> None:
    """Before anything is saved, the card gets a blank method and the table's components."""
    login(client)

    view = _method(client)

    assert view["canEdit"] is True
    assert view["additions"] == []
    assert view["method"]["setup"]["vesselType"] is None
    assert view["method"]["conditions"]["reflux"] is False
    assert [(c["role"], c["name"]) for c in view["components"]] == [
        ("REACTANT", "Benzylamine"),
        ("REACTANT", "Bromobenzene"),
        ("REAGENT", "Acetyl chloride"),
        ("SOLVENT", "THF"),
    ]


def test_components_suggest_how_they_are_added(client: FlaskClient) -> None:
    """Physical forms and concentrations from the table suggest solid, liquid or solution."""
    login(client)

    components = {c["name"]: c for c in _method(client)["components"]}

    assert components["Benzylamine"]["defaultForm"] == "SOLID"
    assert components["Bromobenzene"]["defaultForm"] == "LIQUID"
    assert components["Acetyl chloride"]["defaultForm"] == "SOLUTION"
    assert components["Acetyl chloride"]["concentration"] == 1.0
    assert components["THF"]["defaultForm"] == "LIQUID"
    assert components["THF"]["volume"] == "10"
    assert components["Benzylamine"]["mass"] == "0.54"
    assert components["Benzylamine"]["massUnit"] == "g"


# --- Setup and conditions ------------------------------------------------------


def test_save_setup_and_conditions(
    client: FlaskClient, audit_messages: List[Any]
) -> None:
    """Setup and conditions are saved, creating the method, and audited."""
    login(client)

    response = client.put(
        f"{_url()}/setup",
        json={
            "setup": {
                "vesselType": "ROUND_BOTTOM_FLASK",
                "vesselVolumeMl": 50,
                "vesselPreparations": ["OVEN_DRIED", "OVEN_DRIED", "PURGED"],
                "vesselAttachments": ["SEPTUM"],
            },
            "conditions": {
                "atmosphere": "NITROGEN",
                "temperatureC": -78,
                "temperatureControl": "DRY_ICE_BATH",
                "stirringRpm": 500,
                "reflux": False,
                "reactionTimeMin": 120,
            },
        },
    )

    assert response.status_code == 200, response.json
    setup = response.json["method"]["setup"]
    conditions = response.json["method"]["conditions"]
    assert setup["vesselType"] == "ROUND_BOTTOM_FLASK"
    assert setup["vesselVolumeMl"] == 50
    assert setup["vesselPreparations"] == ["OVEN_DRIED", "PURGED"]
    assert conditions["temperatureC"] == -78
    assert conditions["stirringRpm"] == 500
    assert _field_names(audit_messages) == ["Method Setup Edited"]


def test_setup_keys_not_sent_are_kept(client: FlaskClient) -> None:
    """Only the keys sent are changed, so the form can save one field at a time."""
    login(client)
    client.put(f"{_url()}/setup", json={"setup": {"vesselType": "VIAL"}})

    client.put(f"{_url()}/setup", json={"conditions": {"atmosphere": "ARGON"}})

    method = _method(client)["method"]
    assert method["setup"]["vesselType"] == "VIAL"
    assert method["conditions"]["atmosphere"] == "ARGON"


def test_unchanged_setup_is_not_saved_or_audited(
    client: FlaskClient, app: Flask, audit_messages: List[Any]
) -> None:
    """Saving nothing new doesn't create a method or send an audit message."""
    login(client)

    client.put(f"{_url()}/setup", json={"setup": {"vesselType": None}})

    with app.app_context():
        assert models.ReactionMethod.query.count() == 0
    assert audit_messages == []


@pytest.mark.parametrize(
    "body",
    [
        {"setup": {"vesselType": "BUCKET"}},
        {"setup": {"vesselPreparations": "OVEN_DRIED"}},
        {"setup": {"vesselVolumeMl": 0}},
        {"conditions": {"temperatureC": -300}},
        {"conditions": {"temperatureC": "hot"}},
        {"conditions": {"reflux": "yes"}},
        {"conditions": {"stirringRpm": -1}},
        {"setup": "not an object"},
    ],
)
def test_invalid_setup_is_refused(client: FlaskClient, body: Dict[str, Any]) -> None:
    """Values the ORD fields can't hold are refused with a message."""
    login(client)

    response = client.put(f"{_url()}/setup", json=body)

    assert response.status_code == 400
    assert response.json["message"]


# --- Additions -----------------------------------------------------------------


def test_add_addition_uses_the_reaction_table(
    client: FlaskClient, audit_messages: List[Any]
) -> None:
    """An addition's form and concentration default from the table, with its amounts."""
    login(client)

    addition = _add(client, ACID_CHLORIDE)

    assert addition["sortOrder"] == 1
    assert addition["form"] == "SOLUTION"
    assert addition["concentrationM"] == 1.0
    component = addition["components"][0]
    assert component["name"] == "Acetyl chloride"
    assert component["inTable"] is True
    assert component["mass"] == "0.43"
    assert component["amount"] == "5.50"
    assert _field_names(audit_messages) == ["Method Addition Added"]


def test_add_premixed_components(client: FlaskClient) -> None:
    """Several components can be added together, as one ORD ReactionInput."""
    login(client)

    addition = _add(client, AMINE, THF)

    assert [c["name"] for c in addition["components"]] == ["Benzylamine", "THF"]
    assert addition["form"] == "SOLID"


@pytest.mark.parametrize(
    "components",
    [
        [],
        [{"role": "REACTANT", "key": "C"}],
        [{"role": "PRODUCT", "key": "NCc1ccccc1"}],
        [{"role": "SOLVENT", "key": "NCc1ccccc1"}],
        "not a list",
    ],
)
def test_add_needs_reaction_table_components(
    client: FlaskClient, components: Any
) -> None:
    """Only components in the reaction table, under their own role, can be added."""
    login(client)

    response = client.post(f"{_url()}/additions", json={"components": components})

    assert response.status_code == 400


def test_update_addition(client: FlaskClient, audit_messages: List[Any]) -> None:
    """An addition's ORD values are saved, and the solution solvent comes from the table."""
    login(client)
    addition = _add(client, ACID_CHLORIDE)

    response = _update(
        client,
        addition,
        speed="DROPWISE",
        device="SYRINGE",
        durationMin=10,
        temperatureC=0,
        holdTimeMin=30,
        concentrationM=2,
        solutionSolventKey="101",
        notes="Keep cold",
    )

    assert response.status_code == 200, response.json
    saved = response.json["additions"][0]
    assert saved["speed"] == "DROPWISE"
    assert saved["device"] == "SYRINGE"
    assert saved["temperatureC"] == 0
    assert saved["concentrationM"] == 2
    assert saved["solutionSolventName"] == "THF"
    assert saved["notes"] == "Keep cold"
    assert _field_names(audit_messages)[-1] == "Method Addition Edited"


def test_changing_form_clears_solution_values(client: FlaskClient) -> None:
    """A solid or liquid has no concentration or solution solvent."""
    login(client)
    addition = _add(client, ACID_CHLORIDE)
    _update(client, addition, solutionSolventKey="101")

    response = _update(client, addition, form="LIQUID")

    saved = response.json["additions"][0]
    assert saved["concentrationM"] is None
    assert saved["solutionSolventKey"] is None
    assert saved["solutionSolventName"] is None


def test_unchanged_addition_is_not_audited(
    client: FlaskClient, audit_messages: List[Any]
) -> None:
    """Autosaving the same values again doesn't fill the audit log."""
    login(client)
    addition = _add(client, AMINE)

    _update(client, addition, form="SOLID")

    assert _field_names(audit_messages) == ["Method Addition Added"]


def test_solution_solvent_must_be_in_the_table(client: FlaskClient) -> None:
    """The solvent of a solution is picked from the reaction table's solvents."""
    login(client)
    addition = _add(client, ACID_CHLORIDE)

    response = _update(client, addition, solutionSolventKey="999")

    assert response.status_code == 400


def test_first_addition_cannot_be_with_previous(client: FlaskClient) -> None:
    """Only a later addition can be made at the same time as the one before it."""
    login(client)
    first = _add(client, AMINE)
    second = _add(client, THF)

    first_response = _update(client, first, withPrevious=True)
    second_response = _update(client, second, withPrevious=True)

    assert first_response.status_code == 400
    assert second_response.status_code == 200
    assert second_response.json["additions"][1]["withPrevious"] is True


def test_reorder_additions(client: FlaskClient, audit_messages: List[Any]) -> None:
    """Additions are put in the order sent; the new first one isn't 'with previous'."""
    login(client)
    first = _add(client, AMINE)
    second = _add(client, THF)
    _update(client, second, withPrevious=True)

    response = client.put(
        f"{_url()}/additions/order", json={"additionIds": [second["id"], first["id"]]}
    )

    assert response.status_code == 200, response.json
    additions = response.json["additions"]
    assert [a["id"] for a in additions] == [second["id"], first["id"]]
    assert [a["sortOrder"] for a in additions] == [1, 2]
    assert additions[0]["withPrevious"] is False
    assert _field_names(audit_messages)[-1] == "Method Additions Reordered"


def test_reorder_needs_every_addition(client: FlaskClient) -> None:
    """A reorder that leaves an addition out is refused."""
    login(client)
    first = _add(client, AMINE)
    _add(client, THF)

    response = client.put(
        f"{_url()}/additions/order", json={"additionIds": [first["id"]]}
    )

    assert response.status_code == 400


def test_delete_addition_renumbers(client: FlaskClient) -> None:
    """Deleting an addition closes the gap in the order."""
    login(client)
    first = _add(client, AMINE)
    _add(client, THF)
    _add(client, ACID_CHLORIDE)

    response = client.delete(f"{_url()}/additions/{first['id']}")

    assert response.status_code == 200
    additions = response.json["additions"]
    assert [a["sortOrder"] for a in additions] == [1, 2]
    assert [a["components"][0]["name"] for a in additions] == [
        "THF",
        "Acetyl chloride",
    ]


def test_amounts_follow_the_reaction_table(client: FlaskClient, app: Flask) -> None:
    """Amounts are read from the table; a removed component keeps its saved name."""
    login(client)
    _add(client, AMINE)
    _add(client, ACID_CHLORIDE)
    with app.app_context():
        reaction = models.Reaction.query.filter_by(reaction_id="RM1-001").one()
        table = {
            **REACTION_TABLE,
            "reactant_masses": ["1.08", "0.79"],
            "reagent_names": [],
            "reagent_smiles": [],
        }
        reaction.reaction_table_data = json.dumps(table)
        db.session.commit()

    additions = _method(client)["additions"]

    assert additions[0]["components"][0]["mass"] == "1.08"
    removed = additions[1]["components"][0]
    assert removed["inTable"] is False
    assert removed["name"] == "Acetyl chloride"


# --- Access -------------------------------------------------------------------


def test_non_member_gets_404(client: FlaskClient) -> None:
    """Someone outside the workbook can't tell the reaction exists."""
    login(client, "rm_outsider", PASSWORD)

    assert client.get(_url()).status_code == 404
    assert client.get(f"{_url()}/procedure-text").status_code == 404
    assert (
        client.post(f"{_url()}/additions", json={"components": [AMINE]}).status_code
        == 404
    )


def test_member_can_read_but_not_edit(client: FlaskClient) -> None:
    """Workbook members who didn't create the reaction get a read-only view."""
    login(client)
    addition = _add(client, AMINE)
    login(client, "rm_member", PASSWORD)

    view = _method(client)
    setup = client.put(f"{_url()}/setup", json={"setup": {"vesselType": "VIAL"}})
    add = client.post(f"{_url()}/additions", json={"components": [THF]})
    update = _update(client, addition, form="LIQUID")
    delete = client.delete(f"{_url()}/additions/{addition['id']}")

    assert view["canEdit"] is False
    assert len(view["additions"]) == 1
    assert setup.status_code == 403
    assert add.status_code == 403
    assert update.status_code == 403
    assert delete.status_code == 403


def test_locked_reaction_is_read_only(client: FlaskClient) -> None:
    """Once a reaction is locked, even its creator can't change the method."""
    login(client)

    view = _method(client, "RM1-002")
    add = client.post(f"{_url('RM1-002')}/additions", json={"components": [AMINE]})

    assert view["canEdit"] is False
    assert add.status_code == 403


def test_another_reactions_addition_is_not_found(
    client: FlaskClient, app: Flask
) -> None:
    """An addition is only found through the reaction it belongs to."""
    login(client)
    addition = _add(client, AMINE)

    with app.app_context():
        other_reaction = models.Reaction.query.filter_by(reaction_id="RM1-002").one()
        with pytest.raises(services.reaction_method.MethodNotFoundError):
            services.reaction_method.get_addition(other_reaction, addition["id"])


def test_writes_need_json(client: FlaskClient) -> None:
    """Form posts are refused, which protects the routes from cross-site forms."""
    login(client)

    response = client.post(f"{_url()}/additions", data={"components": "x"})

    assert response.status_code == 415


def test_options_have_labels(client: FlaskClient) -> None:
    """Every dropdown's choices come with labels, in ORD order."""
    login(client)

    response = client.get("/api/methods/options")

    assert response.status_code == 200
    vessels = response.json["vesselType"]
    assert {"value": "ROUND_BOTTOM_FLASK", "label": "Round-bottom flask"} in vessels
    assert response.json["additionSpeed"][0] == {
        "value": "ALL_AT_ONCE",
        "label": "All at once",
    }

"""
Tests for writing methods, workups and purifications as procedure text
(services.procedure_text), and the endpoints that return it.

The generators take plain dicts, so most tests need no database. The endpoint tests
set up their own workgroup, "Procedure-Workgroup", with one reaction (PT1-001)
created by the main test user, and "pt_outsider", who isn't a member.
"""

import json
from datetime import datetime
from typing import Any, Dict, List, Optional

import pytest
from flask import Flask
from flask.testing import FlaskClient
from sources import models, services
from sources.extensions import db
from sources.services.procedure_text import method_text, workup_text
from tests.populate_database import add_test_user
from tests.utils import add_workgroup, login, main_test_person

WORKGROUP = "Procedure-Workgroup"
WORKBOOK = "Procedure-Workbook"
PASSWORD = "pt_pw"

AMINE = {
    "role": "REACTANT",
    "name": "benzylamine",
    "inTable": True,
    "mass": "0.54",
    "massUnit": "g",
    "amount": "5.00",
    "amountUnit": "mmol",
    "volume": "0.55",
    "volumeUnit": "mL",
}
TRIETHYLAMINE = {
    "role": "REAGENT",
    "name": "Et3N",
    "inTable": True,
    "mass": "0.51",
    "massUnit": "g",
    "amount": "5.00",
    "amountUnit": "mmol",
    "volume": "0.70",
    "volumeUnit": "mL",
}
ACID_CHLORIDE = {
    "role": "REAGENT",
    "name": "acetyl chloride",
    "inTable": True,
    "mass": "0.43",
    "massUnit": "g",
    "amount": "5.50",
    "amountUnit": "mmol",
    "volume": "5.5",
    "volumeUnit": "mL",
}
THF = {
    "role": "SOLVENT",
    "name": "THF",
    "inTable": True,
    "volume": "10",
    "volumeUnit": "mL",
}


def _method(
    additions: List[Dict[str, Any]],
    setup: Optional[Dict[str, Any]] = None,
    conditions: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """A method shaped like services.reaction_method.serialise output."""
    return {
        "method": {"setup": setup or {}, "conditions": conditions or {}},
        "additions": additions,
        "components": [],
    }


# --- Method text ---------------------------------------------------------------


def test_empty_method_has_no_text() -> None:
    """Nothing entered, nothing written."""
    assert method_text(_method([])) == ""


def test_opening_sentence_describes_the_vessel() -> None:
    """The vessel, its preparation, attachments and atmosphere open the procedure."""
    text = method_text(
        _method(
            [
                {"form": "SOLID", "components": [AMINE]},
                {"form": "LIQUID", "withPrevious": True, "components": [THF]},
            ],
            setup={
                "vesselType": "ROUND_BOTTOM_FLASK",
                "vesselVolumeMl": 50,
                "vesselMaterial": "GLASS",
                "vesselPreparations": ["OVEN_DRIED"],
                "vesselAttachments": ["SEPTUM", "REFLUX_CONDENSER"],
            },
            conditions={"atmosphere": "NITROGEN"},
        )
    )

    assert text == (
        "To an oven-dried 50 mL round-bottom flask fitted with a septum and a"
        " reflux condenser under a nitrogen atmosphere were added benzylamine"
        " (0.54 g, 5.00 mmol) and THF (10 mL)."
    )


def test_amounts_depend_on_the_form() -> None:
    """Solids are weighed, liquids measured by volume and solvents by volume only."""
    text = method_text(
        _method(
            [
                {"form": "LIQUID", "components": [AMINE]},
                {"form": "LIQUID", "components": [THF]},
            ]
        )
    )

    assert "benzylamine (0.55 mL, 5.00 mmol)" in text
    assert "THF (10 mL) was added." in text


def test_later_additions_say_how_and_when() -> None:
    """Speed, device, duration, temperature changes and waits are written out."""
    text = method_text(
        _method(
            [
                {"form": "SOLID", "components": [AMINE]},
                {
                    "form": "LIQUID",
                    "components": [TRIETHYLAMINE],
                    "speed": "ALL_AT_ONCE",
                    "device": "SYRINGE",
                },
                {
                    "form": "SOLUTION",
                    "components": [ACID_CHLORIDE],
                    "concentrationM": 1.0,
                    "solutionSolventName": "THF",
                    "speed": "DROPWISE",
                    "durationMin": 10,
                    "temperatureC": 0,
                    "holdTimeMin": 30,
                },
            ]
        )
    )

    assert "Et3N (0.70 mL, 5.00 mmol) was added in one portion via syringe." in text
    assert (
        "The mixture was cooled to 0 °C, and acetyl chloride (0.43 g, 5.50 mmol)"
        " as a 1 M solution in THF (5.5 mL) was added dropwise over 10 min."
        " The mixture was then stirred for 30 min."
    ) in text


def test_conditions_sentence() -> None:
    """The reaction conditions and time close the procedure."""
    text = method_text(
        _method(
            [{"form": "SOLID", "components": [AMINE]}],
            conditions={
                "temperatureC": 80,
                "temperatureControl": "OIL_BATH",
                "stirringRpm": 500,
                "reactionTimeMin": 960,
                "details": "monitored by TLC",
            },
        )
    )

    assert text.endswith(
        "The reaction mixture was stirred at 80 °C (oil bath, 500 rpm) for 16 h."
        " Monitored by TLC."
    )


def test_reflux_and_room_temperature() -> None:
    """Reflux is written as such; 20–25 °C is room temperature."""
    reflux = method_text(
        _method([], conditions={"reflux": True, "reactionTimeMin": 90})
    )
    room = method_text(_method([], conditions={"temperatureC": 21}))

    assert reflux == "The reaction mixture was heated at reflux for 1.5 h."
    assert room == "The reaction mixture was stirred at room temperature."


def test_component_missing_from_the_table_has_no_amounts() -> None:
    """A component removed from the reaction table is named without amounts."""
    removed = {**AMINE, "inTable": False}

    text = method_text(_method([{"form": "SOLID", "components": [removed]}]))

    assert text == "To a reaction vessel was added benzylamine."


# --- Workup text ---------------------------------------------------------------


def _step(step_type: str, **values: Any) -> Dict[str, Any]:
    """A step shaped like WorkupStep.to_dict output."""
    return {
        "stepType": step_type,
        "temperature": values.pop("temperature", None),
        "data": values.pop("data", {}),
        "materials": values.pop("materials", []),
        "notes": values.pop("notes", ""),
    }


def _material(slot: str, name: str, **values: Any) -> Dict[str, Any]:
    """A material shaped like WorkupStepMaterial.to_dict output."""
    return {
        "slot": slot,
        "name": name,
        "quantity": values.get("quantity"),
        "unit": values.get("unit", "mL"),
        "proportion": values.get("proportion"),
    }


def test_empty_workup_has_no_text() -> None:
    """No steps, no text."""
    assert workup_text([], "WORKUP") == ""


def test_workup_sentences() -> None:
    """Each step type is written as a sentence, with repeats as 3 × 20 mL."""
    text = workup_text(
        [
            _step(
                "ADDITION",
                temperature=0,
                data={"rate": "dropwise"},
                materials=[_material("material", "water", quantity=10)],
            ),
            _step(
                "EXTRACTION",
                data={"repeats": 3},
                materials=[_material("solvent", "EtOAc", quantity=20)],
            ),
            _step(
                "WASH",
                data={"repeats": 2},
                materials=[_material("aqueous_phase", "brine", quantity=10)],
            ),
        ],
        "WORKUP",
    )

    assert text == (
        "Water (10 mL) was added dropwise at 0 °C."
        " The mixture was extracted with EtOAc (3 × 20 mL)."
        " The organic phase was washed with brine (2 × 10 mL)."
    )


def test_dry_filter_concentrate_are_joined() -> None:
    """Drying, filtering and concentrating in a row make one sentence."""
    text = workup_text(
        [
            _step("DRY_WITH_MATERIAL", materials=[_material("drying_agent", "MgSO4")]),
            _step("FILTRATION"),
            _step(
                "CONCENTRATION", temperature=40, data={"method": "Rotary evaporator"}
            ),
        ],
        "WORKUP",
    )

    assert text == (
        "The organic phase was dried over MgSO4, filtered and concentrated"
        " under reduced pressure (40 °C)."
    )


def test_chromatography_with_eluent_ratio() -> None:
    """Flash chromatography lists the stationary phase and eluent ratio."""
    text = workup_text(
        [
            _step(
                "FLASH_CHROMATOGRAPHY",
                materials=[
                    _material("stationary_phase", "silica"),
                    _material("eluent", "EtOAc", proportion=20),
                    _material("eluent", "hexane", proportion=80),
                ],
            )
        ],
        "PURIFICATION",
    )

    assert text == (
        "The crude product was purified by flash column chromatography"
        " (silica, EtOAc/hexane 20:80)."
    )


def test_steps_without_values_still_read() -> None:
    """A step with nothing filled in still gives a sensible sentence."""
    text = workup_text(
        [_step("FILTRATION"), _step("CRYSTALLISATION"), _step("STIRRING")],
        "PURIFICATION",
    )

    assert text == (
        "The mixture was filtered. The product was recrystallised."
        " The mixture was stirred."
    )


# --- Endpoints -----------------------------------------------------------------


@pytest.fixture(scope="module")
def procedure_setup(app: Flask) -> None:
    """Creates a reaction with a method and workup steps."""
    with app.app_context():
        owner = main_test_person()
        add_test_user(
            "pt_outsider", "pt_outsider@test.com", "Procedure Outsider", PASSWORD, True
        )
        workgroup = add_workgroup(WORKGROUP, principal_investigator=[owner])
        workbook = models.WorkBook.create(
            name=WORKBOOK, group=workgroup.id, users=[owner], abbreviation="PT1"
        )
        reaction = models.Reaction.create(
            creator=owner.id,
            time_of_creation=datetime.now(),
            reaction_id="PT1-001",
            name="procedure reaction",
            workbooks=workbook.id,
            reaction_table_data=json.dumps(
                {
                    "solvent_volume_units": "mL",
                    "solvent_ids": ["7"],
                    "solvent_names": ["THF"],
                    "solvent_volumes": ["10"],
                }
            ),
            summary_table_data={},
            complete="not complete",
            status="active",
        )
        method = models.ReactionMethod(
            reaction_id=reaction.id,
            vessel_type=models.VesselType.VIAL,
            vessel_preparations=[],
            vessel_attachments=[],
            reflux=False,
            details="",
        )
        method.additions.append(
            models.ReactionAddition(
                sort_order=1,
                with_previous=False,
                form=models.AdditionForm.LIQUID,
                notes="",
                components=[
                    models.ReactionAdditionComponent(
                        sort_order=1,
                        role=models.MethodComponentRole.SOLVENT,
                        component_key="7",
                        name="THF",
                    )
                ],
            )
        )
        db.session.add(method)
        db.session.add(
            models.WorkupStep(
                reaction_id=reaction.id,
                category=models.WorkupCategory.PURIFICATION,
                step_type=models.WorkupStepType.FILTRATION,
                sort_order=1,
                data={},
                notes="",
            )
        )
        db.session.commit()


def test_method_procedure_text_endpoint(
    client: FlaskClient, procedure_setup: None
) -> None:
    """The method endpoint writes the saved method with amounts from the table."""
    login(client)

    response = client.get(f"/api/methods/{WORKGROUP}/{WORKBOOK}/PT1-001/procedure-text")

    assert response.status_code == 200
    assert response.json["text"] == "To a vial was added THF (10 mL)."


def test_workup_procedure_text_endpoint(
    client: FlaskClient, procedure_setup: None
) -> None:
    """The workup endpoint writes one category's steps."""
    login(client)
    url = f"/api/workups/{WORKGROUP}/{WORKBOOK}/PT1-001/procedure-text"

    purification = client.get(url, query_string={"category": "PURIFICATION"})
    workup = client.get(url, query_string={"category": "WORKUP"})
    unknown = client.get(url, query_string={"category": "OTHER"})

    assert purification.json["text"] == "The mixture was filtered."
    assert workup.json["text"] == ""
    assert unknown.status_code == 400


def test_procedure_text_needs_membership(
    client: FlaskClient, procedure_setup: None
) -> None:
    """Non-members get 404s, so they can't tell the reaction exists."""
    login(client, "pt_outsider", PASSWORD)
    reaction_url = f"{WORKGROUP}/{WORKBOOK}/PT1-001"

    method = client.get(f"/api/methods/{reaction_url}/procedure-text")
    workup = client.get(
        f"/api/workups/{reaction_url}/procedure-text",
        query_string={"category": "WORKUP"},
    )

    assert method.status_code == 404
    assert workup.status_code == 404


def test_audit_is_not_sent_for_reads(
    client: FlaskClient, procedure_setup: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reading the text doesn't write anything to the audit log."""
    sent: List[Any] = []
    monkeypatch.setattr(services.reaction_editing_history, "send_message", sent.append)
    login(client)

    client.get(f"/api/methods/{WORKGROUP}/{WORKBOOK}/PT1-001/procedure-text")

    assert sent == []

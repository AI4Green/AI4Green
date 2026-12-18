"""
Tests for institution membership gating (AB#258382): with the
INSTITUTION_MEMBERSHIP_REQUIRED setting on, only members of a workgroup's
institution create workbooks, reactions and COSHH forms in it; with it off,
nothing changes. COSHH forms record the institution they belong to.
"""

from datetime import datetime
from typing import Any, Dict

import pytest
from flask import Flask
from flask.testing import FlaskClient

from sources import models, services
from sources.extensions import db
from tests.services.test_institutions_api import (  # noqa: F401 (autouse fixture)
    _client,
    _institution,
    _person,
    _unique,
    _user,
    audit_messages,
)

TEMPLATE_URL = "/api/template-instances/"


@pytest.fixture
def membership_required(app: Flask, monkeypatch: pytest.MonkeyPatch) -> None:
    """Turns membership gating on for one test."""
    monkeypatch.setitem(app.config, "INSTITUTION_MEMBERSHIP_REQUIRED", True)


def _template(app: Flask, institution_id: Any = "default") -> int:
    """A COSHH template; by default in the Default Institution."""
    with app.app_context():
        if institution_id == "default":
            institution_id = services.institutions.get_default_institution().id
        template = models.COSHHTemplate(
            name=f"Gating template {_unique()}",
            description="For the gating tests",
            time_of_creation=datetime.now(),
            creator_id=db.session.query(models.User).first().id,
            institution_id=institution_id,
        )
        db.session.add(template)
        db.session.commit()
        return template.id


def _workspace(app: Flask, member: bool) -> Dict[str, Any]:
    """
    A PI with an approved workgroup, workbook and reaction in a new
    institution, who is or isn't a member of that institution. (Only data made
    before the setting is turned on can be in this state.)
    """
    institution = _institution(app)
    username = _user(app, "pi")
    with app.app_context():
        person = _person(username)
        if member:
            services.institutions.add_membership(
                person, services.institutions.get_institution(institution["id"])
            )
        workgroup = models.WorkGroup.create(
            name=f"Gated Lab {_unique()}",
            institution=institution["id"],
            principal_investigator=[person],
            approved=True,
        )
        workbook = models.WorkBook.create(
            name=f"Gated Book {_unique()}",
            group=workgroup.id,
            users=[person],
            abbreviation="GTB",
        )
        services.reaction.add(
            "Gated reaction", "GTB-001", person, workbook.id, "{}", "{}"
        )
        return {
            **institution,
            "client": _client(app, username),
            "workgroup": workgroup.name,
            "workgroup_id": workgroup.id,
            "workbook": workbook.name,
        }


def _create_workbook(client: FlaskClient, workgroup: str, name: str):
    with client.application.app_context():
        workgroup_id = services.workgroup.from_name(workgroup).id
    return client.post(
        f"/create_workbook/{workgroup_id}",
        data={"workbook": name, "abbreviation": "NEW", "submit": True},
    )


def _workbook_exists(name: str) -> bool:
    return db.session.query(models.WorkBook).filter_by(name=name).first() is not None


def _new_reaction(client: FlaskClient, data: Dict[str, Any], name: str):
    return client.post(
        "/new_reaction",
        data={
            "workgroup_id": data["workgroup_id"],
            "workbook": data["workbook"],
            "reactionName": name,
            "reactionID": "GTB-002",
        },
    )


def _reaction_form(data: Dict[str, Any], template_id: int) -> Dict[str, Any]:
    return {
        "templateType": "COSHH",
        "templateId": template_id,
        "origin": "reactionConstructor",
        "workgroupId": data["workgroup_id"],
        "workbookName": data["workbook"],
        "reactionId": "GTB-001",
    }


# --- with the setting off -----------------------------------------------------


def test_the_setting_is_off_by_default(app: Flask):
    with app.app_context():
        assert services.institutions.membership_required() is False


def test_without_the_setting_non_members_still_create(app: Flask):
    data = _workspace(app, member=False)
    name = f"Ungated Book {_unique()}"
    _create_workbook(data["client"], data["workgroup"], name)
    response = _new_reaction(data["client"], data, "Ungated reaction")
    assert response.json["feedback"] == "New reaction made"
    with app.app_context():
        assert _workbook_exists(name)


# --- with the setting on ------------------------------------------------------


def test_non_members_cannot_create_workbooks(app: Flask, membership_required):
    data = _workspace(app, member=False)
    name = f"Refused Book {_unique()}"
    response = _create_workbook(data["client"], data["workgroup"], name)
    assert response.status_code == 302
    with app.app_context():
        workgroup_id = services.workgroup.from_name(data["workgroup"]).id
    assert response.location.endswith(f"/workgroup/{workgroup_id}")
    page = data["client"].get(response.location)
    assert b"Only its members can create" in page.data
    with app.app_context():
        assert not _workbook_exists(name)


def test_non_members_cannot_create_reactions(app: Flask, membership_required):
    data = _workspace(app, member=False)
    response = _new_reaction(data["client"], data, "Refused reaction")
    assert "Only its members can create" in response.json["feedback"]
    assert data["name"] in response.json["feedback"]
    with app.app_context():
        assert (
            db.session.query(models.Reaction).filter_by(name="Refused reaction").first()
            is None
        )


def test_reaction_messages_escape_the_institution_name(app: Flask, membership_required):
    data = _workspace(app, member=False)
    with app.app_context():
        institution = services.institutions.get_institution(data["id"])
        institution.name = f"<b>Bold</b> {_unique()}"
        db.session.commit()
    feedback = _new_reaction(data["client"], data, "Escaped reaction").json["feedback"]
    assert "&lt;b&gt;Bold&lt;/b&gt;" in feedback
    assert "<b>" not in feedback


def test_non_members_cannot_create_coshh_forms_for_reactions(
    app: Flask, membership_required
):
    data = _workspace(app, member=False)
    response = data["client"].post(
        TEMPLATE_URL, json=_reaction_form(data, _template(app, institution_id=None))
    )
    assert response.status_code == 403
    assert "Only its members can create" in response.json["message"]


def test_members_create_workbooks_reactions_and_coshh_forms(
    app: Flask, membership_required
):
    data = _workspace(app, member=True)
    name = f"Allowed Book {_unique()}"
    _create_workbook(data["client"], data["workgroup"], name)
    response = _new_reaction(data["client"], data, "Allowed reaction")
    assert response.json["feedback"] == "New reaction made"
    form = data["client"].post(
        TEMPLATE_URL, json=_reaction_form(data, _template(app, institution_id=None))
    )
    assert form.status_code == 200, form.json
    with app.app_context():
        assert _workbook_exists(name)
        instance = db.session.get(models.TemplateInstance, form.json["id"])
        # a reaction's form belongs to the reaction's workgroup's institution
        assert instance.institution_id == data["id"]


def test_site_admins_are_never_gated(app: Flask, membership_required):
    institution = _institution(app)
    site_admin = _user(app, "site_admin", site_admin=True)
    with app.app_context():
        refusal = services.institutions.membership_refusal(
            _person(site_admin),
            services.institutions.get_institution(institution["id"]),
            "here",
        )
        assert refusal is None


# --- the institution of a standalone COSHH form -------------------------------


def _standalone(client: FlaskClient, template_id: int, **extra: Any):
    return client.post(
        TEMPLATE_URL,
        json={"templateType": "COSHH", "templateId": template_id, **extra},
    )


def test_standalone_forms_belong_to_their_templates_institution(app: Flask):
    client = _client(app, _user(app, "standalone"))
    response = _standalone(client, _template(app))
    assert response.status_code == 200
    with app.app_context():
        instance = db.session.get(models.TemplateInstance, response.json["id"])
        default = services.institutions.get_default_institution()
        assert instance.institution_id == default.id


def test_standalone_forms_from_stock_templates_default_to_the_default_institution(
    app: Flask,
):
    client = _client(app, _user(app, "standalone"))
    response = _standalone(client, _template(app, institution_id=None))
    with app.app_context():
        instance = db.session.get(models.TemplateInstance, response.json["id"])
        default = services.institutions.get_default_institution()
        assert instance.institution_id == default.id


def test_standalone_forms_may_name_an_institution_their_owner_belongs_to(app: Flask):
    institution = _institution(app)
    # a stock template, which a form in any institution may use
    template_id = _template(app, institution_id=None)

    response = _standalone(
        institution["member"], template_id, institutionId=institution["id"]
    )
    assert response.status_code == 200
    with app.app_context():
        instance = db.session.get(models.TemplateInstance, response.json["id"])
        assert instance.institution_id == institution["id"]

    refused = _standalone(
        institution["outsider"], template_id, institutionId=institution["id"]
    )
    assert refused.status_code == 403
    assert (
        _standalone(
            institution["member"], template_id, institutionId=999999
        ).status_code
        == 404
    )
    for bad in ("1", True, 1.5):
        assert (
            _standalone(
                institution["member"], template_id, institutionId=bad
            ).status_code
            == 400
        )

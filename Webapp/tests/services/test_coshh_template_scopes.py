"""
Tests for institution-scoped and stock COSHH templates (AB#258389): who sees,
uses and manages templates in each scope, creating in an explicit scope,
importing (deep-copying) a template, the edit lock on templates in use, which
templates a form may use, and an institution's default template.
"""

from datetime import datetime
from typing import Any, Dict, Optional

import pytest
from flask import Flask
from flask.testing import FlaskClient

from sources import models, services
from sources.extensions import db
from tests.services.test_institutions_api import (  # noqa: F401 (autouse fixture)
    BASE,
    _client,
    _institution,
    _person,
    _unique,
    _user,
    audit_messages,
)

TEMPLATES = "/api/templates/"
INSTANCES = "/api/template-instances/"


def _create(client: FlaskClient, institution_id: Optional[int], **extra: Any) -> Any:
    return client.post(
        TEMPLATES,
        json={
            "name": f"Template {_unique()}",
            "description": "For the scope tests",
            "templateType": "COSHH",
            "institutionId": institution_id,
            **extra,
        },
    )


def _stock_template(app: Flask) -> Dict[str, Any]:
    """A stock template with one section, one field and two select options."""
    site_admin = _client(app, _user(app, "site_admin", site_admin=True))
    response = _create(site_admin, None)
    assert response.status_code == 200, response.json
    with app.app_context():
        template = db.session.get(models.COSHHTemplate, response.json["id"])
        input_type = db.session.query(models.InputType).first() or models.InputType(
            title="radio"
        )
        section = models.Section(name="Hazards", sort_order=1, template=template)
        field = models.Field(
            name="Flammable", sort_order=1, mandatory=True, section=section
        )
        field.input_type = input_type
        db.session.add_all(
            [
                section,
                field,
                models.SelectFieldOptions(name="Yes", field=field),
                models.SelectFieldOptions(name="No", field=field),
            ]
        )
        db.session.commit()
    return {"id": response.json["id"], "site_admin": site_admin}


def _names(response) -> set:
    return {template["id"] for template in response.json}


# --- creating in a scope ------------------------------------------------------


def test_creating_a_template_needs_an_explicit_scope(app: Flask):
    institution = _institution(app)
    response = institution["hs_admin"].post(
        TEMPLATES,
        json={"name": "No scope", "description": "x", "templateType": "COSHH"},
    )
    assert response.status_code == 400


def test_only_site_admins_create_stock_templates(app: Flask):
    institution = _institution(app)
    assert _create(institution["hs_admin"], None).status_code == 403
    assert _create(institution["admin"], None).status_code == 403
    response = _create(institution["site_admin"], None)
    assert response.status_code == 200
    assert response.json["isStock"] is True


@pytest.mark.parametrize(
    "who, status", [("hs_admin", 200), ("admin", 200), ("member", 403)]
)
def test_template_managers_create_in_their_institution(
    app: Flask, who: str, status: int
):
    institution = _institution(app)
    response = _create(institution[who], institution["id"])
    assert response.status_code == status
    if status == 200:
        assert response.json["institutionId"] == institution["id"]
        assert response.json["canManage"] is True


def test_nobody_creates_templates_in_another_institution(app: Flask):
    institution = _institution(app)
    other = _institution(app)
    assert _create(other["hs_admin"], institution["id"]).status_code == 403
    assert _create(institution["hs_admin"], 999999).status_code == 404


def test_scopes_list_where_the_user_may_create(app: Flask):
    institution = _institution(app)
    scopes = institution["hs_admin"].get(TEMPLATES + "scopes").json
    assert {"institutionId": institution["id"], "name": institution["name"]} in scopes
    assert None not in [scope["institutionId"] for scope in scopes]
    site_scopes = institution["site_admin"].get(TEMPLATES + "scopes").json
    assert site_scopes[0]["institutionId"] is None
    assert institution["member"].get(TEMPLATES + "scopes").json == []


# --- who sees and manages -----------------------------------------------------


def test_members_see_stock_and_their_institutions_templates(app: Flask):
    institution = _institution(app)
    stock = _stock_template(app)
    own = _create(institution["hs_admin"], institution["id"]).json["id"]

    listed = institution["member"].get(TEMPLATES + "?template_type=COSHH")
    assert {stock["id"], own} <= _names(listed)
    by_id = {t["id"]: t for t in listed.json}
    assert by_id[own]["canManage"] is False
    assert by_id[stock["id"]]["canManage"] is False

    outsider = institution["outsider"].get(TEMPLATES + "?template_type=COSHH")
    assert stock["id"] in _names(outsider)
    assert own not in _names(outsider)
    assert institution["outsider"].get(f"{TEMPLATES}{own}").status_code == 403
    assert institution["outsider"].get(f"{TEMPLATES}{stock['id']}").status_code == 200


def test_only_their_managers_change_templates(app: Flask):
    institution = _institution(app)
    stock = _stock_template(app)
    own = _create(institution["hs_admin"], institution["id"]).json["id"]
    edit = {"name": "Renamed", "description": "x"}

    assert institution["member"].put(f"{TEMPLATES}{own}", json=edit).status_code == 403
    assert institution["admin"].put(f"{TEMPLATES}{own}", json=edit).status_code == 200
    assert (
        institution["hs_admin"].put(f"{TEMPLATES}{stock['id']}", json=edit).status_code
        == 403
    )
    assert (
        stock["site_admin"].put(f"{TEMPLATES}{stock['id']}", json=edit).status_code
        == 200
    )
    # adding a section needs the same permission
    section = {"templateId": own, "name": "S"}
    assert institution["member"].post("/api/sections/", json=section).status_code == 403
    assert (
        institution["hs_admin"].post("/api/sections/", json=section).status_code == 200
    )


def test_anyone_who_sees_a_template_reads_its_sections(app: Flask):
    institution = _institution(app)
    stock = _stock_template(app)
    with app.app_context():
        section_id = db.session.get(models.COSHHTemplate, stock["id"]).sections[0].id
    # an H&S Admin can't manage a stock template, but can read it
    client = institution["hs_admin"]
    assert client.get(f"/api/sections/{section_id}").status_code == 200
    fields = client.get(f"/api/sections/{section_id}/fields")
    assert fields.status_code == 200
    assert [f["name"] for f in fields.json] == ["Flammable"]
    assert client.post(f"/api/sections/{section_id}/fields", json=[]).status_code == 403

    own = _create(institution["hs_admin"], institution["id"]).json["id"]
    with app.app_context():
        own_section = services.sections.create_section(
            name="Own", sort_order=1, template=db.session.get(models.Template, own)
        ).id
    assert (
        institution["outsider"].get(f"/api/sections/{own_section}").status_code == 404
    )


def test_site_admins_manage_coshh_templates(app: Flask):
    site_admin = _client(app, _user(app, "site_admin", site_admin=True))
    assert "CreateCoshhTemplates" in site_admin.get("/api/users/me").json["permissions"]


# --- importing ----------------------------------------------------------------


def test_importing_deep_copies_the_structure(app: Flask):
    institution = _institution(app)
    stock = _stock_template(app)
    response = _create(institution["hs_admin"], institution["id"], sourceId=stock["id"])
    assert response.status_code == 200, response.json

    with app.app_context():
        source = db.session.get(models.COSHHTemplate, stock["id"])
        copy = db.session.get(models.COSHHTemplate, response.json["id"])
        assert copy.institution_id == institution["id"]
        (section,) = copy.sections
        (field,) = section.fields
        assert section.id != source.sections[0].id
        assert (section.name, field.name, field.mandatory) == (
            "Hazards",
            "Flammable",
            True,
        )
        assert field.input_type_id == source.sections[0].fields[0].input_type_id
        assert sorted(o.name for o in field.select_field_options) == ["No", "Yes"]


def test_templates_the_user_cannot_see_cannot_be_imported(app: Flask):
    institution = _institution(app)
    other = _institution(app)
    hidden = _create(other["hs_admin"], other["id"]).json["id"]
    response = _create(institution["hs_admin"], institution["id"], sourceId=hidden)
    assert response.status_code == 404


# --- the edit lock ------------------------------------------------------------


def test_templates_in_use_keep_their_structure(app: Flask):
    institution = _institution(app)
    template_id = _create(institution["hs_admin"], institution["id"]).json["id"]
    form = institution["member"].post(
        INSTANCES, json={"templateType": "COSHH", "templateId": template_id}
    )
    assert form.status_code == 200, form.json

    template = institution["hs_admin"].get(f"{TEMPLATES}{template_id}").json
    assert template["isLocked"] is True
    locked = institution["hs_admin"].post(
        "/api/sections/", json={"templateId": template_id, "name": "Late section"}
    )
    assert locked.status_code == 409
    assert "Import it into a new template" in locked.json["message"]
    # renaming is still allowed
    rename = institution["hs_admin"].put(
        f"{TEMPLATES}{template_id}", json={"name": "Renamed", "description": "x"}
    )
    assert rename.status_code == 200


# --- which templates a form may use -------------------------------------------


def _instance_institution(app: Flask, instance_id: int) -> int:
    with app.app_context():
        return db.session.get(models.TemplateInstance, instance_id).institution_id


def test_forms_use_stock_templates_directly(app: Flask):
    institution = _institution(app)
    stock = _stock_template(app)
    response = institution["outsider"].post(
        INSTANCES, json={"templateType": "COSHH", "templateId": stock["id"]}
    )
    assert response.status_code == 200
    with app.app_context():
        default = services.institutions.get_default_institution()
        assert _instance_institution(app, response.json["id"]) == default.id

    in_institution = institution["member"].post(
        INSTANCES,
        json={
            "templateType": "COSHH",
            "templateId": stock["id"],
            "institutionId": institution["id"],
        },
    )
    assert _instance_institution(app, in_institution.json["id"]) == institution["id"]


def test_forms_use_their_own_institutions_templates_only(app: Flask):
    institution = _institution(app)
    other = _institution(app)
    own = _create(institution["hs_admin"], institution["id"]).json["id"]

    response = institution["member"].post(
        INSTANCES, json={"templateType": "COSHH", "templateId": own}
    )
    assert _instance_institution(app, response.json["id"]) == institution["id"]

    # an outsider can't use it
    assert (
        institution["outsider"]
        .post(INSTANCES, json={"templateType": "COSHH", "templateId": own})
        .status_code
        == 404
    )
    # nor can a form in another institution, even for someone in both
    with app.app_context():
        services.institutions.add_membership(
            _person(institution["admin_name"]),
            services.institutions.get_institution(other["id"]),
        )
    refused = institution["admin"].post(
        INSTANCES,
        json={"templateType": "COSHH", "templateId": own, "institutionId": other["id"]},
    )
    assert refused.status_code == 400


# --- the institution's default template --------------------------------------


def _set_default(client: FlaskClient, institution_id: int, template_id):
    return client.put(
        f"{BASE}/{institution_id}/default-coshh-template",
        json={"templateId": template_id},
    )


def test_template_managers_choose_the_default(app: Flask):
    institution = _institution(app)
    stock = _stock_template(app)
    other = _institution(app)
    foreign = _create(other["hs_admin"], other["id"]).json["id"]

    assert (
        _set_default(institution["member"], institution["id"], stock["id"]).status_code
        == 403
    )
    assert (
        _set_default(institution["hs_admin"], institution["id"], foreign).status_code
        == 404
    )
    response = _set_default(institution["hs_admin"], institution["id"], stock["id"])
    assert response.status_code == 200
    assert response.json["defaultCoshhTemplate"]["id"] == stock["id"]

    listed = (
        institution["member"]
        .get(f"{TEMPLATES}?template_type=COSHH&institutionId={institution['id']}")
        .json
    )
    assert [t["id"] for t in listed if t["isDefault"]] == [stock["id"]]

    cleared = _set_default(institution["hs_admin"], institution["id"], None)
    assert cleared.json["defaultCoshhTemplate"] is None


def test_another_institutions_template_cannot_be_the_default(app: Flask):
    institution = _institution(app)
    other = _institution(app)
    foreign = _create(other["hs_admin"], other["id"]).json["id"]
    # a Site Admin can see it, but it still doesn't fit
    response = _set_default(institution["site_admin"], institution["id"], foreign)
    assert response.status_code == 400


def test_a_workgroups_templates_follow_its_institution(app: Flask):
    institution = _institution(app)
    own = _create(institution["hs_admin"], institution["id"]).json["id"]
    _set_default(institution["hs_admin"], institution["id"], own)
    with app.app_context():
        workgroup = models.WorkGroup.create(
            name=f"Template Lab {_unique()}",
            institution=institution["id"],
            principal_investigator=[_person(institution["admin_name"])],
            approved=True,
            time_of_creation=datetime.now(),
        )
        workgroup_id = workgroup.id
    url = f"{TEMPLATES}?template_type=COSHH&workgroupId={workgroup_id}"
    listed = institution["admin"].get(url).json
    assert [t["id"] for t in listed if t["isDefault"]] == [own]
    # only the workgroup's members can ask
    assert institution["outsider"].get(url).status_code == 404

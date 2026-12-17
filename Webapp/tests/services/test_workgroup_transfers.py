"""
Tests for moving a workgroup between institutions (AB#258409): who can start,
approve and deny a transfer, what completing one does, and when one is refused.
"""

import logging
from typing import Any, Dict, List, Optional

import pytest
from flask import Flask
from flask.testing import FlaskClient
from pytest_mock import MockFixture

from sources import models, services
from sources.extensions import db
from sources.models.data_export_request import ApprovalStatus
from sources.models.reaction_approval_request import ReactionApprovalStatus
from tests.services.test_institutions_api import (  # noqa: F401 (autouse fixture)
    BASE,
    _client,
    _institution,
    _notification_types,
    _person,
    _unique,
    _user,
    audit_messages,
)

TRANSFERS = "/api/workgroup-transfers"

# the real sender, before the autouse audit_messages fixture replaces it
_SEND_AUDIT_MESSAGE = services.institution_history.send_message


# --- helpers ------------------------------------------------------------------


def _workgroup(
    app: Flask,
    institution_id: Optional[int] = None,
    approved: Optional[bool] = True,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """
    A workgroup with a PI, a senior researcher and a standard member, in the
    given institution (the Default Institution by default). The PI belongs to
    the institution.
    """
    names = {role: _user(app, role) for role in ("pi", "senior", "standard")}
    with app.app_context():
        institution = (
            services.institutions.get_institution(institution_id)
            if institution_id
            else services.institutions.get_default_institution()
        )
        pi = _person(names["pi"])
        if services.institutions.get_membership(pi, institution) is None:
            services.institutions.add_membership(pi, institution)
        workgroup = models.WorkGroup.create(
            name=name or f"Moving Lab {_unique()}",
            institution=institution.id,
            principal_investigator=[pi],
            senior_researcher=[_person(names["senior"])],
            standard_member=[_person(names["standard"])],
            approved=approved,
        )
        workgroup_id = workgroup.id
    return {
        "id": workgroup_id,
        "names": names,
        "pi": _client(app, names["pi"]),
    }


def _start(client: FlaskClient, workgroup_id: int, institution_id: int):
    return client.post(
        f"{TRANSFERS}/",
        json={"workgroupId": workgroup_id, "toInstitutionId": institution_id},
    )


def _approve(client: FlaskClient, transfer_id: int):
    return client.post(f"{TRANSFERS}/{transfer_id}/approve", json={})


def _deny(client: FlaskClient, transfer_id: int):
    return client.post(f"{TRANSFERS}/{transfer_id}/deny", json={})


def _approved(transfer: Dict[str, Any]) -> List[str]:
    return [a["party"] for a in transfer["approvals"] if a["approvedAt"]]


def _institution_of(workgroup_id: int) -> int:
    return db.session.get(models.WorkGroup, workgroup_id).institution


def _membership(username: str, institution_id: int):
    membership = services.institutions.get_membership(
        _person(username), services.institutions.get_institution(institution_id)
    )
    return membership and (membership.role, membership.status)


# --- the whole flow -----------------------------------------------------------


def test_a_pi_moves_a_workgroup_out_of_the_default_institution(
    app: Flask, audit_messages  # noqa: F811
):
    target = _institution(app)
    workgroup = _workgroup(app)
    site_admin = target["site_admin"]

    started = _start(workgroup["pi"], workgroup["id"], target["id"])
    assert started.status_code == 201, started.json
    transfer = started.json
    assert transfer["status"] == "PENDING"
    assert _approved(transfer) == ["pi"]
    assert transfer["from"]["isDefault"] is True
    with app.app_context():
        # the source (Site Admins, for the Default Institution) and the target
        # are asked
        assert "Workgroup Transfer Request" in _notification_types(target["admin_name"])
    assert [m.action for m in audit_messages[-2:]] == [
        f"Workgroup Transfer Requested from {transfer['from']['name']} to "
        f"{target['name']}"
    ] * 2
    assert {m.institution for m in audit_messages[-2:]} == {
        transfer["from"]["id"],
        target["id"],
    }
    assert audit_messages[-1].workgroup == workgroup["id"]

    # the target's Admin approves; the source hasn't yet
    approved = _approve(target["admin"], transfer["id"])
    assert approved.status_code == 200, approved.json
    assert approved.json["status"] == "PENDING"
    assert _approved(approved.json) == ["pi", "target"]

    # a Site Admin approves for the Default Institution, which completes it
    completed = _approve(site_admin, transfer["id"])
    assert completed.status_code == 200, completed.json
    assert completed.json["status"] == "COMPLETED"
    assert completed.json["canApprove"] is False

    with app.app_context():
        assert _institution_of(workgroup["id"]) == target["id"]
        for name in workgroup["names"].values():
            assert _membership(name, target["id"]) == (
                models.InstitutionRole.MEMBER,
                models.MembershipStatus.ACTIVE,
            )
        # their membership records who approved for the target
        added = services.institutions.get_membership(
            _person(workgroup["names"]["standard"]),
            services.institutions.get_institution(target["id"]),
        )
        assert added.approved_by == _person(target["admin_name"]).id
        assert "Workgroup Transfer Completed" in _notification_types(
            workgroup["names"]["pi"]
        )
        assert "Added to an Institution" in _notification_types(
            workgroup["names"]["standard"]
        )
    actions = [m.action for m in audit_messages]
    assert actions.count("Member Added by Workgroup Transfer") == 3
    assert any(a.startswith("Workgroup Transfer Completed") for a in actions)


def test_a_pending_request_to_join_is_approved_by_the_transfer(app: Flask):
    target = _institution(app)
    workgroup = _workgroup(app)
    senior = _client(app, workgroup["names"]["senior"])
    senior.post(f"{BASE}/{target['id']}/memberships", json={})

    transfer = _start(workgroup["pi"], workgroup["id"], target["id"]).json
    _approve(target["admin"], transfer["id"])
    _approve(target["site_admin"], transfer["id"])
    with app.app_context():
        assert _membership(workgroup["names"]["senior"], target["id"]) == (
            models.InstitutionRole.MEMBER,
            models.MembershipStatus.ACTIVE,
        )


def test_existing_members_keep_their_role(app: Flask):
    target = _institution(app)
    workgroup = _workgroup(app)
    with app.app_context():
        services.institutions.add_membership(
            _person(workgroup["names"]["standard"]),
            services.institutions.get_institution(target["id"]),
            role=models.InstitutionRole.HS_ADMIN,
        )
    transfer = _start(workgroup["pi"], workgroup["id"], target["id"]).json
    _approve(target["admin"], transfer["id"])
    _approve(target["site_admin"], transfer["id"])
    with app.app_context():
        assert _membership(workgroup["names"]["standard"], target["id"])[0] == (
            models.InstitutionRole.HS_ADMIN
        )


def test_pending_export_and_approval_requests_are_cancelled(app: Flask):
    target = _institution(app)
    workgroup = _workgroup(app)
    requester_name = workgroup["names"]["standard"]
    with app.app_context():
        group = db.session.get(models.WorkGroup, workgroup["id"])
        requester = _person(requester_name)
        workbook = models.WorkBook.create(
            name=f"Moving Book {_unique()}",
            group=group.id,
            users=[requester],
            abbreviation="MVB",
        )
        reactions = [
            services.reaction.add(
                f"Moving reaction {n}", f"MVB-00{n}", requester, workbook.id, "{}", "{}"
            )
            for n in (1, 2)
        ]

        def approval(reaction, status):
            return models.ReactionApprovalRequest.create(
                requestor=requester.id,
                required_approvers=group.principal_investigator,
                status=status,
                reaction=reaction.id,
                workgroup=group.id,
                workbook=workbook.id,
                institution=group.institution,
            ).id

        pending_approval = approval(reactions[0], "PENDING")
        decided_approval = approval(reactions[1], "APPROVED")
        export = models.DataExportRequest.create(
            data_format="PDF",
            requestor=requester.id,
            required_approvers=group.principal_investigator,
            status="PENDING",
            reactions=reactions,
            workbooks=[workbook],
            workgroup=group.id,
            institution=group.institution,
        ).id

    transfer = _start(workgroup["pi"], workgroup["id"], target["id"]).json
    _approve(target["admin"], transfer["id"])
    assert _approve(target["site_admin"], transfer["id"]).status_code == 200

    with app.app_context():
        assert (
            db.session.get(models.DataExportRequest, export).status
            == ApprovalStatus.EXPIRED
        )
        assert db.session.get(models.ReactionApprovalRequest, pending_approval) is None
        assert (
            db.session.get(models.ReactionApprovalRequest, decided_approval).status
            == ReactionApprovalStatus.APPROVED
        )
        types = _notification_types(requester_name)
        assert "Data Export Request Cancelled" in types
        assert "Reaction Approval Request Cancelled" in types


def test_a_transfer_still_happens_when_the_audit_queue_is_down(
    app: Flask, mocker: MockFixture, caplog: pytest.LogCaptureFixture
):
    """Changes are saved before audit messages are sent, and a failed send is
    logged without failing the request."""
    target = _institution(app)
    workgroup = _workgroup(app)
    mocker.patch.object(
        services.institution_history, "send_message", _SEND_AUDIT_MESSAGE
    )
    service = mocker.MagicMock()
    service.list_queues.side_effect = ConnectionError("queue unreachable")
    mocker.patch(
        "sources.services.message_queue.producers.QueueServiceClient"
    ).from_connection_string.return_value = service
    mocker.patch.dict(
        app.config,
        {
            "MESSAGE_QUEUE_PRODUCER": services.message_queue.producers.AzureQueueProducer(
                "connection string"
            )
        },
    )

    with caplog.at_level(logging.ERROR):
        started = _start(workgroup["pi"], workgroup["id"], target["id"])
        assert started.status_code == 201, started.json
        transfer_id = started.json["id"]
        assert _approve(target["admin"], transfer_id).status_code == 200
        completed = _approve(target["site_admin"], transfer_id)
        assert completed.status_code == 200, completed.json
        assert completed.json["status"] == "COMPLETED"

    with app.app_context():
        assert _institution_of(workgroup["id"]) == target["id"]
    assert "Could not send a message to the 'institution-history' queue" in (
        caplog.text
    )


def test_someone_who_is_every_party_moves_it_at_once(app: Flask):
    target = _institution(app)
    site_admin_name = _user(app, "pi_site_admin", site_admin=True)
    with app.app_context():
        services.institutions.assign_admin(
            services.institutions.get_institution(target["id"]),
            f"{site_admin_name}@test.com",
            _person(site_admin_name),
        )
        pi = _person(site_admin_name)
        workgroup = models.WorkGroup.create(
            name=f"Solo Lab {_unique()}",
            institution=services.institutions.get_default_institution().id,
            principal_investigator=[pi],
            approved=True,
        )
        workgroup_id = workgroup.id
    response = _start(_client(app, site_admin_name), workgroup_id, target["id"])
    assert response.status_code == 201, response.json
    assert response.json["status"] == "COMPLETED"
    with app.app_context():
        assert _institution_of(workgroup_id) == target["id"]


def test_an_institution_admin_starts_and_the_pi_approves(app: Flask):
    source = _institution(app)
    target = _institution(app)
    workgroup = _workgroup(app, source["id"])
    transfer = _start(source["admin"], workgroup["id"], target["id"])
    assert transfer.status_code == 201, transfer.json
    assert _approved(transfer.json) == ["source"]
    with app.app_context():
        assert "Workgroup Transfer Request" in _notification_types(
            workgroup["names"]["pi"]
        )
    view = workgroup["pi"].get(f"{TRANSFERS}/workgroups/{workgroup['id']}").json
    assert view["transfers"][0]["canApprove"] is True
    _approve(workgroup["pi"], transfer.json["id"])
    done = _approve(target["admin"], transfer.json["id"])
    assert done.json["status"] == "COMPLETED"


# --- who may do what ----------------------------------------------------------


def test_site_admins_only_stand_in_for_the_default_institution(app: Flask):
    source = _institution(app)
    target = _institution(app)
    workgroup = _workgroup(app, source["id"])
    site_admin = target["site_admin"]
    # not a party, so can't start
    assert _start(site_admin, workgroup["id"], target["id"]).status_code == 403
    transfer = _start(workgroup["pi"], workgroup["id"], target["id"]).json
    # nor approve for either institution
    assert _approve(site_admin, transfer["id"]).status_code == 403
    # but can deny, to clear stuck requests
    denied = _deny(site_admin, transfer["id"])
    assert denied.status_code == 200
    assert denied.json["status"] == "DENIED"


def test_only_pis_and_admins_start_a_transfer(app: Flask):
    source = _institution(app)
    target = _institution(app)
    workgroup = _workgroup(app, source["id"])
    for who in (
        source["member"],
        source["hs_admin"],
        source["outsider"],
        _client(app, workgroup["names"]["senior"]),
    ):
        assert _start(who, workgroup["id"], target["id"]).status_code == 403
    # an Admin of the target may start one
    started = _start(target["admin"], workgroup["id"], target["id"])
    assert started.status_code == 201, started.json
    assert _approved(started.json) == ["target"]


def test_any_party_or_the_requester_denies(app: Flask, audit_messages):  # noqa: F811
    source = _institution(app)
    target = _institution(app)
    workgroup = _workgroup(app, source["id"])

    transfer = _start(workgroup["pi"], workgroup["id"], target["id"]).json
    assert _deny(source["member"], transfer["id"]).status_code == 404
    denied = _deny(target["admin"], transfer["id"])
    assert denied.status_code == 200
    assert denied.json["decidedBy"]
    assert audit_messages[-1].action == "Workgroup Transfer Denied"
    with app.app_context():
        assert _institution_of(workgroup["id"]) == source["id"]
        assert "Workgroup Transfer Denied" in _notification_types(
            workgroup["names"]["pi"]
        )
    # decided, so it can't be approved or denied again
    assert _approve(source["admin"], transfer["id"]).status_code == 409
    assert _deny(workgroup["pi"], transfer["id"]).status_code == 409

    # the requester withdraws a new one
    again = _start(workgroup["pi"], workgroup["id"], target["id"]).json
    assert _deny(workgroup["pi"], again["id"]).json["status"] == "DENIED"


def test_approving_twice_is_refused(app: Flask):
    source = _institution(app)
    target = _institution(app)
    workgroup = _workgroup(app, source["id"])
    transfer = _start(workgroup["pi"], workgroup["id"], target["id"]).json
    assert _approve(workgroup["pi"], transfer["id"]).status_code == 409


def test_transfers_are_shown_to_those_involved(app: Flask):
    source = _institution(app)
    target = _institution(app)
    workgroup = _workgroup(app, source["id"])
    url = f"{TRANSFERS}/workgroups/{workgroup['id']}"
    assert workgroup["pi"].get(url).json["canStart"] is True
    assert source["admin"].get(url).json["canStart"] is True
    assert source["member"].get(url).status_code == 404
    assert target["admin"].get(url).status_code == 404

    _start(workgroup["pi"], workgroup["id"], target["id"])
    # a party now
    view = target["admin"].get(url)
    assert view.status_code == 200
    assert view.json["canStart"] is False
    assert view.json["transfers"][0]["myParties"] == ["target"]

    for admin, institution in ((source["admin"], source), (target["admin"], target)):
        listed = admin.get(f"{TRANSFERS}/?institutionId={institution['id']}")
        assert [t["workgroup"]["id"] for t in listed.json] == [workgroup["id"]]
    assert (
        source["member"].get(f"{TRANSFERS}/?institutionId={source['id']}").status_code
        == 403
    )
    assert source["admin"].get(f"{TRANSFERS}/?institutionId=x").status_code == 400


# --- refusals -----------------------------------------------------------------


def test_transfers_that_cannot_happen_are_refused(app: Flask):
    source = _institution(app)
    target = _institution(app)
    workgroup = _workgroup(app, source["id"])
    pi = workgroup["pi"]

    assert _start(pi, workgroup["id"], source["id"]).status_code == 400
    assert _start(pi, workgroup["id"], 10**9).status_code == 404
    assert (
        pi.post(f"{TRANSFERS}/", json={"workgroupId": "1", "toInstitutionId": 1})
    ).status_code == 400
    assert pi.post(f"{TRANSFERS}/", data="x").status_code == 415

    assert _start(pi, workgroup["id"], target["id"]).status_code == 201
    assert _start(pi, workgroup["id"], target["id"]).status_code == 409


def test_unapproved_workgroups_cannot_move(app: Flask):
    target = _institution(app)
    workgroup = _workgroup(app, approved=False)
    assert _start(workgroup["pi"], workgroup["id"], target["id"]).status_code == 409


def test_institutions_that_are_not_active_cannot_take_workgroups(app: Flask):
    target = _institution(app)
    workgroup = _workgroup(app)
    transfer = _start(workgroup["pi"], workgroup["id"], target["id"]).json
    target["site_admin"].post(f"{BASE}/{target['id']}/archive", json={})
    # refused at approval too, and nothing is recorded
    response = _approve(target["admin"], transfer["id"])
    assert response.status_code == 409
    with app.app_context():
        assert (
            db.session.get(
                models.WorkGroupTransferRequest, transfer["id"]
            ).target_approved_at
            is None
        )
    other = _workgroup(app)
    assert _start(other["pi"], other["id"], target["id"]).status_code == 409


def test_a_name_clash_in_the_target_blocks_the_transfer(app: Flask):
    target = _institution(app)
    name = f"Clash Lab {_unique()}"
    workgroup = _workgroup(app, name=name)
    with app.app_context():
        # stored directly: the app keeps names unique across the site, but the
        # transfer checks the target anyway
        models.WorkGroup.create(
            name=name.upper().replace(" ", "-"),
            institution=target["id"],
            approved=True,
        )
    response = _start(workgroup["pi"], workgroup["id"], target["id"])
    assert response.status_code == 409
    assert "Rename" in response.json["message"]


def test_institutions_with_transfer_records_cannot_be_deleted(app: Flask):
    source = _institution(app)
    target = _institution(app)
    workgroup = _workgroup(app, source["id"])
    transfer = _start(source["admin"], workgroup["id"], target["id"]).json
    _approve(workgroup["pi"], transfer["id"])
    _approve(target["admin"], transfer["id"])
    with app.app_context():
        assert _institution_of(workgroup["id"]) == target["id"]
        # leave only its creator, so the transfer record is all it holds
        institution = services.institutions.get_institution(source["id"])
        for membership in list(institution.memberships):
            if membership.person_id != institution.created_by:
                db.session.delete(membership)
        db.session.commit()
    response = source["site_admin"].delete(f"{BASE}/{source['id']}")
    assert response.status_code == 409

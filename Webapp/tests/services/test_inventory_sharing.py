"""
Tests for sharing an inventory with guest workgroups (/api/inventory/<wg>/guests
and the access rules in services.inventory_access).

Sets up its own workgroups so it doesn't affect other test modules:
- Share-Owner: owns the inventory. "share_owner_pi" is principal investigator
  and "share_owner_member" a standard member.
- Share-Guest: "share_guest_pi" is principal investigator, "share_guest_senior"
  a senior researcher and "share_guest_member" a standard member.
- Share-Chain: "share_chain_pi" is principal investigator. Used to check
  access isn't passed on from one guest to the next.
- Share-Outsider: "share_outsider" is principal investigator and never a guest.

Every test starts with no shares (see the `no_shares` fixture).
"""

from itertools import count
from typing import Any, Dict, Iterator, List

import pytest
from flask import Flask
from flask.testing import FlaskClient
from sources import models, services
from sources.extensions import db
from tests.populate_database import add_test_user
from tests.utils import add_workgroup, login

OWNER = "Share-Owner"
GUEST = "Share-Guest"
CHAIN = "Share-Chain"
OUTSIDER = "Share-Outsider"
OWNER_BASE = f"/api/inventory/{OWNER}"
GUEST_BASE = f"/api/inventory/{GUEST}"

PASSWORD = "share_pw"
# seeded in tests/populate_database.py
COMPOUND_CAS = "123-45-5"
# numbers the locations _owner_item adds, as location names must be unique
_shelves = count(1)


@pytest.fixture(scope="module")
def sharing_setup(app: Flask) -> Dict[str, int]:
    """
    Creates the users and workgroups for these tests.

    Returns:
        The workgroups' ids, by name.
    """
    with app.app_context():

        def user(username: str, fullname: str) -> models.Person:
            return add_test_user(
                username, f"{username}@test.com", fullname, PASSWORD, True
            )

        owner = add_workgroup(
            OWNER,
            principal_investigator=[user("share_owner_pi", "Owner PI")],
            standard_member=[user("share_owner_member", "Owner Member")],
        )
        guest = add_workgroup(
            GUEST,
            principal_investigator=[user("share_guest_pi", "Guest PI")],
            senior_researcher=[user("share_guest_senior", "Guest Senior")],
            standard_member=[user("share_guest_member", "Guest Member")],
        )
        chain = add_workgroup(
            CHAIN, principal_investigator=[user("share_chain_pi", "Chain PI")]
        )
        outsider = add_workgroup(
            OUTSIDER, principal_investigator=[user("share_outsider", "Outsider PI")]
        )
        return {
            OWNER: owner.id,
            GUEST: guest.id,
            CHAIN: chain.id,
            OUTSIDER: outsider.id,
        }


@pytest.fixture(autouse=True)
def no_shares(app: Flask, sharing_setup) -> Iterator[None]:
    """Removes every share these tests made, so each test starts with none."""
    yield
    with app.app_context():
        db.session.query(models.InventoryShare).filter(
            models.InventoryShare.owner_workgroup_id.in_(sharing_setup.values())
        ).delete(synchronize_session=False)
        db.session.commit()


@pytest.fixture(autouse=True)
def access_messages(monkeypatch: pytest.MonkeyPatch) -> List[Any]:
    """Captures data access history messages instead of sending them."""
    sent: List[Any] = []
    monkeypatch.setattr(services.data_access_history, "send_message", sent.append)
    return sent


def _log_in_as(client: FlaskClient, username: str) -> None:
    """Logs out whoever is logged in, then logs in as one of this module's users."""
    client.get("/auth/logout")
    login(client, username, PASSWORD)


def _share(client: FlaskClient, owner: str = OWNER, guest: str = GUEST) -> None:
    """Shares an inventory as its owner's principal investigator."""
    owner_pi = "share_owner_pi" if owner == OWNER else "share_guest_pi"
    _log_in_as(client, owner_pi)
    response = client.post(f"/api/inventory/{owner}/guests", json={"workgroup": guest})
    assert response.status_code == 201, response.json


def _owner_item(client: FlaskClient) -> int:
    """Adds a container to the owner's inventory, in a new location, and returns its id."""
    _log_in_as(client, "share_owner_pi")
    location = client.post(
        f"{OWNER_BASE}/locations", json={"name": f"Shared shelf {next(_shelves)}"}
    )
    assert location.status_code == 201, location.json
    compound = client.get(
        f"{OWNER_BASE}/compounds/lookup", query_string={"query": COMPOUND_CAS}
    ).json["compound"]
    response = client.post(
        f"{OWNER_BASE}/items",
        json={
            "workgroupCompoundId": compound["workgroupCompoundId"],
            "compound": None
            if compound["workgroupCompoundId"]
            else {"source": compound["source"], "id": compound["id"]},
            "locationId": location.json["id"],
            "quantity": 100,
            "unit": "g",
        },
    )
    assert response.status_code == 201, response.json
    return response.json["id"]


# --- Managing guests ---------------------------------------------------------


def test_owner_adds_lists_and_removes_a_guest(
    client: FlaskClient, sharing_setup, access_messages
):
    """The owner's PI shares the inventory, sees the guest listed and removes it."""
    _share(client)
    guests = client.get(f"{OWNER_BASE}/guests").json
    assert [guest["name"] for guest in guests] == [GUEST]
    assert guests[0]["addedBy"] == "Owner PI"
    assert isinstance(guests[0]["institution"], str)

    response = client.delete(f"{OWNER_BASE}/guests/{sharing_setup[GUEST]}")
    assert response.status_code == 204
    assert client.get(f"{OWNER_BASE}/guests").json == []

    assert [(m.old_role, m.new_role) for m in access_messages] == [
        ("No Access", f"Inventory guest: {GUEST}"),
        (f"Inventory guest: {GUEST}", "No Access"),
    ]
    assert all(m.workgroup == sharing_setup[OWNER] for m in access_messages)


@pytest.mark.parametrize(
    "body, message",
    [
        ({"workgroup": OWNER}, "with itself"),
        ({"workgroup": "No-Such-Workgroup"}, "no workgroup with that name"),
        ({"workgroup": "  "}, "Enter the name"),
        ({}, "Enter the name"),
        ({"workgroup": 7}, "Enter the name"),
    ],
)
def test_add_guest_validation(
    client: FlaskClient, sharing_setup, body: Dict[str, Any], message: str
):
    """Names that can't be shared with are a 400 with a message to show."""
    _log_in_as(client, "share_owner_pi")
    response = client.post(f"{OWNER_BASE}/guests", json=body)
    assert response.status_code == 400
    assert message in response.json["message"]


def test_cannot_add_the_same_guest_twice(client: FlaskClient, sharing_setup):
    """Sharing with a workgroup that's already a guest is a 400."""
    _share(client)
    response = client.post(f"{OWNER_BASE}/guests", json={"workgroup": GUEST})
    assert response.status_code == 400
    assert "already shared" in response.json["message"]


def test_add_guest_rejects_form_posts(client: FlaskClient, sharing_setup):
    """Only JSON bodies are accepted, as the CSRF protection."""
    _log_in_as(client, "share_owner_pi")
    response = client.post(f"{OWNER_BASE}/guests", data={"workgroup": GUEST})
    assert response.status_code == 415


def test_only_owner_managers_can_manage_guests(client: FlaskClient, sharing_setup):
    """Standard members get 403, and guests can't share the inventory onwards."""
    _log_in_as(client, "share_owner_member")
    assert client.get(f"{OWNER_BASE}/guests").status_code == 403
    response = client.post(f"{OWNER_BASE}/guests", json={"workgroup": GUEST})
    assert response.status_code == 403

    _share(client)
    _log_in_as(client, "share_guest_pi")
    response = client.post(f"{OWNER_BASE}/guests", json={"workgroup": CHAIN})
    assert response.status_code == 403
    assert "owns this inventory" in response.json["message"]


def test_guest_pi_can_leave(client: FlaskClient, sharing_setup, access_messages):
    """A guest's PI can remove their own workgroup, which ends their access."""
    _share(client)
    _log_in_as(client, "share_guest_member")
    response = client.delete(f"{OWNER_BASE}/guests/{sharing_setup[GUEST]}")
    assert response.status_code == 403

    _log_in_as(client, "share_guest_pi")
    response = client.delete(f"{OWNER_BASE}/guests/{sharing_setup[GUEST]}")
    assert response.status_code == 204
    assert client.get(OWNER_BASE).status_code == 404
    assert access_messages[-1].new_role == "No Access"


def test_removing_an_unknown_guest_is_not_found(client: FlaskClient, sharing_setup):
    """Removing a workgroup that isn't a guest is a 404."""
    _log_in_as(client, "share_owner_pi")
    response = client.delete(f"{OWNER_BASE}/guests/{sharing_setup[OUTSIDER]}")
    assert response.status_code == 404


# --- What guests can do ------------------------------------------------------


def test_guest_pi_can_use_stock_but_not_manage(client: FlaskClient, sharing_setup):
    """A guest's PI sees the inventory and changes stock, but can't manage it."""
    item_id = _owner_item(client)
    _share(client)

    _log_in_as(client, "share_guest_pi")
    inventory = client.get(OWNER_BASE).json
    assert inventory["permissions"] == {
        "canEdit": True,
        "canManage": False,
        "isGuest": True,
        "viaWorkgroup": GUEST,
    }
    items = {item["id"] for wc in inventory["compounds"] for item in wc["items"]}
    assert item_id in items

    response = client.post(
        f"{OWNER_BASE}/items/{item_id}/adjust", json={"quantity": 60}
    )
    assert response.status_code == 200
    history = client.get(f"{OWNER_BASE}/items/{item_id}/history").json
    assert history[-1]["user"]["name"] == "Guest PI"

    for method, path, kwargs in [
        ("post", "/locations", {"json": {"name": "Guest shelf"}}),
        ("get", "/export", {}),
        ("get", "/guests", {}),
        ("delete", "/cheminventory/connection", {}),
    ]:
        response = getattr(client, method)(f"{OWNER_BASE}{path}", **kwargs)
        assert response.status_code == 403, path


def test_guest_senior_researcher_can_use_stock(client: FlaskClient, sharing_setup):
    """Senior researchers of a guest workgroup can use stock too."""
    item_id = _owner_item(client)
    _share(client)
    _log_in_as(client, "share_guest_senior")
    response = client.post(
        f"{OWNER_BASE}/items/{item_id}/adjust", json={"quantity": 50}
    )
    assert response.status_code == 200


def test_guest_standard_member_can_only_view(client: FlaskClient, sharing_setup):
    """A guest's standard member can read the inventory but not change stock."""
    item_id = _owner_item(client)
    _share(client)
    _log_in_as(client, "share_guest_member")
    inventory = client.get(OWNER_BASE).json
    assert inventory["permissions"]["canEdit"] is False
    assert inventory["permissions"]["isGuest"] is True
    response = client.post(f"{OWNER_BASE}/items/{item_id}/adjust", json={"quantity": 1})
    assert response.status_code == 403


def test_access_ends_when_share_is_removed(client: FlaskClient, sharing_setup):
    """Without a share, guests' members get 404 like anyone else."""
    _log_in_as(client, "share_guest_pi")
    assert client.get(OWNER_BASE).status_code == 404

    _share(client)
    _log_in_as(client, "share_guest_pi")
    assert client.get(OWNER_BASE).status_code == 200

    _log_in_as(client, "share_owner_pi")
    client.delete(f"{OWNER_BASE}/guests/{sharing_setup[GUEST]}")
    _log_in_as(client, "share_guest_pi")
    assert client.get(OWNER_BASE).status_code == 404


def test_access_is_not_passed_on(client: FlaskClient, sharing_setup):
    """A guest of a guest can't see the first owner's inventory."""
    _share(client, OWNER, GUEST)
    _share(client, GUEST, CHAIN)

    _log_in_as(client, "share_chain_pi")
    assert client.get(GUEST_BASE).status_code == 200
    assert client.get(OWNER_BASE).status_code == 404


def test_outsiders_get_404(client: FlaskClient, sharing_setup):
    """Workgroups that aren't guests can't see the inventory or its guests."""
    _share(client)
    _log_in_as(client, "share_outsider")
    assert client.get(OWNER_BASE).status_code == 404
    assert client.get(f"{OWNER_BASE}/guests").status_code == 404


def test_owner_permissions_and_switcher(client: FlaskClient, sharing_setup):
    """Owners see full permissions; guests get a switcher entry for each shared inventory."""
    _share(client)
    inventory = client.get(OWNER_BASE).json
    assert inventory["permissions"] == {
        "canEdit": True,
        "canManage": True,
        "isGuest": False,
    }
    assert {"workgroup": OWNER, "isGuest": False, "via": None} in inventory[
        "inventories"
    ]

    _log_in_as(client, "share_guest_member")
    inventories = client.get(GUEST_BASE).json["inventories"]
    assert inventories == [
        {"workgroup": GUEST, "isGuest": False, "via": None},
        {"workgroup": OWNER, "isGuest": True, "via": GUEST},
    ]

"""
Who can use a workgroup's inventory, including workgroups it is shared with.

A workgroup (the owner) can share its inventory with guest workgroups
(models.InventoryShare). What each user may do:

| User                                        | View | Use stock | Manage |
|---------------------------------------------|------|-----------|--------|
| Owner's principal investigator / senior     | yes  | yes       | yes    |
| Owner's standard member                     | yes  | no        | no     |
| Guest's principal investigator / senior     | yes  | yes       | no     |
| Guest's standard member                     | yes  | no        | no     |

- "Use stock" is adding, adjusting, moving and disposing of containers.
- "Manage" is everything that changes how the inventory is run: locations,
  CSV imports, novel compounds, the ChemInventory connection, the audit
  export and the guest list.
- Access isn't passed on: a guest of A can't see inventories shared with A.

Security notes:
- Anyone without access gets None from get_access, which the API turns into
  a 404, so it doesn't reveal which workgroups exist.
- Adding and removing guests is recorded in the data access history.
"""

from dataclasses import dataclass
from datetime import datetime
from typing import Any, Dict, List, Optional

from flask_login import current_user
from sources import models, services
from sources.auxiliary import get_workgroups
from sources.extensions import db
from sources.services.inventory import (
    EDITOR_ROLES,
    InventoryNotFoundError,
    InventoryValidationError,
)

WORKGROUP_NAME_MAX_LENGTH = 200


@dataclass(frozen=True)
class InventoryAccess:
    """
    What the current user may do with one workgroup's inventory.

    Attributes:
        is_guest: The user only has access through a guest workgroup.
        can_edit_stock: May add, adjust, move and dispose of containers.
        can_manage: May change locations, imports, novel compounds,
            ChemInventory, the export and the guest list.
        via_workgroup: For guests, the guest workgroup that gives access.
    """

    is_guest: bool
    can_edit_stock: bool
    can_manage: bool
    via_workgroup: Optional[str] = None


def _guest_workgroups(owner: models.WorkGroup) -> List[models.WorkGroup]:
    """The workgroups an inventory is shared with, by name."""
    return (
        db.session.query(models.WorkGroup)
        .join(
            models.InventoryShare,
            models.InventoryShare.guest_workgroup_id == models.WorkGroup.id,
        )
        .filter(models.InventoryShare.owner_workgroup_id == owner.id)
        .order_by(models.WorkGroup.name)
        .all()
    )


def get_access(
    owner: models.WorkGroup, user: Optional[models.User] = None
) -> Optional[InventoryAccess]:
    """
    Works out what a user may do with a workgroup's inventory.

    Membership of the owner workgroup comes first. Otherwise the user's best
    role across the guest workgroups decides, so a senior researcher in one
    guest workgroup can use stock even if they're a standard member of another.

    Args:
        owner: The workgroup whose inventory it is.
        user: The user. Defaults to the current user.

    Returns:
        The user's access, or None if they have none.
    """
    user = user or current_user
    role = services.workgroup.get_user_type(owner.name, user)
    if role is not None:
        is_editor = role in EDITOR_ROLES
        return InventoryAccess(
            is_guest=False, can_edit_stock=is_editor, can_manage=is_editor
        )

    best: Optional[InventoryAccess] = None
    for guest in _guest_workgroups(owner):
        guest_role = services.workgroup.get_user_type(guest.name, user)
        if guest_role is None:
            continue
        access = InventoryAccess(
            is_guest=True,
            can_edit_stock=guest_role in EDITOR_ROLES,
            can_manage=False,
            via_workgroup=guest.name,
        )
        if access.can_edit_stock:
            return access
        best = best or access
    return best


def list_accessible_inventories() -> List[Dict[str, Any]]:
    """
    Lists the inventories the current user can open: their own workgroups'
    and those shared with any of their workgroups.

    Returns:
        `{workgroup, isGuest, via}` for each, own workgroups first, each group
        sorted by name. `via` is the guest workgroup for shared inventories.
    """
    own_names = sorted(set(get_workgroups()), key=str.lower)
    if not own_names:
        return []

    shared = (
        db.session.query(models.InventoryShare)
        .join(
            models.WorkGroup,
            models.InventoryShare.guest_workgroup_id == models.WorkGroup.id,
        )
        .filter(models.WorkGroup.name.in_(own_names))
        .all()
    )
    shared_owners: Dict[str, str] = {}
    for share in shared:
        owner_name = share.owner_workgroup.name
        if owner_name not in own_names:
            shared_owners.setdefault(owner_name, share.guest_workgroup.name)

    return [
        {"workgroup": name, "isGuest": False, "via": None} for name in own_names
    ] + [
        {"workgroup": owner, "isGuest": True, "via": via}
        for owner, via in sorted(shared_owners.items(), key=lambda x: x[0].lower())
    ]


def serialise_guest(share: models.InventoryShare) -> Dict[str, Any]:
    """A guest workgroup as the sharing settings show it."""
    return {
        "id": share.guest_workgroup.id,
        "name": share.guest_workgroup.name,
        "institution": share.guest_workgroup.Institution.name,
        "addedBy": share.added_by.fullname if share.added_by else None,
        "addedAt": share.created_at.isoformat() if share.created_at else None,
    }


def list_guests(owner: models.WorkGroup) -> List[Dict[str, Any]]:
    """
    Lists the workgroups an inventory is shared with.

    Args:
        owner: The workgroup whose inventory it is.

    Returns:
        The serialised guests, sorted by name.
    """
    shares = (
        db.session.query(models.InventoryShare)
        .filter(models.InventoryShare.owner_workgroup_id == owner.id)
        .all()
    )
    guests = [serialise_guest(share) for share in shares]
    return sorted(guests, key=lambda guest: guest["name"].lower())


def _record_access_change(
    owner: models.WorkGroup, guest: models.WorkGroup, old: str, new: str
) -> None:
    """Records a guest being added or removed in the data access history."""
    message = services.data_access_history.DataAccessMessage(
        full_name=current_user.fullname,
        email=current_user.email,
        workgroup=owner.id,
        old_role=old,
        new_role=new,
        date=datetime.now().strftime("%Y-%m-%d"),
    )
    services.data_access_history.send_message(message)


def add_guest(owner: models.WorkGroup, data: Dict[str, Any]) -> Dict[str, Any]:
    """
    Shares an inventory with another workgroup.

    Args:
        owner: The workgroup whose inventory it is.
        data: The JSON body, `{"workgroup": <guest workgroup name>}`.

    Returns:
        The new guest, serialised.

    Raises:
        InventoryValidationError: If the name is missing, isn't a workgroup
            (or is one awaiting approval), is the owner itself or is already
            a guest.
    """
    name = data.get("workgroup")
    if not isinstance(name, str) or not name.strip():
        raise InventoryValidationError("Enter the name of a workgroup.")
    name = name.strip()
    if len(name) > WORKGROUP_NAME_MAX_LENGTH:
        raise InventoryValidationError("Workgroup names can't be that long.")

    guest = services.workgroup.from_name(name)
    # workgroups awaiting moderation can't be shared with (older workgroups
    # have no approval status)
    if guest is None or guest.approved is False:
        raise InventoryValidationError("There's no workgroup with that name.")
    if guest.id == owner.id:
        raise InventoryValidationError(
            "A workgroup can't share its inventory with itself."
        )
    already_shared = (
        db.session.query(models.InventoryShare)
        .filter_by(owner_workgroup_id=owner.id, guest_workgroup_id=guest.id)
        .first()
    )
    if already_shared:
        raise InventoryValidationError(
            f"The inventory is already shared with {guest.name}."
        )

    share = models.InventoryShare(
        owner_workgroup_id=owner.id,
        guest_workgroup_id=guest.id,
        added_by_id=current_user.id,
    )
    db.session.add(share)
    db.session.commit()
    _record_access_change(owner, guest, "No Access", f"Inventory guest: {guest.name}")
    return serialise_guest(share)


def get_share(
    owner: models.WorkGroup, guest_workgroup_id: int
) -> models.InventoryShare:
    """
    Gets the share between an owner and one of its guests.

    Raises:
        InventoryNotFoundError: If the inventory isn't shared with that workgroup.
    """
    share = (
        db.session.query(models.InventoryShare)
        .filter_by(owner_workgroup_id=owner.id, guest_workgroup_id=guest_workgroup_id)
        .first()
    )
    if share is None:
        raise InventoryNotFoundError()
    return share


def can_remove_guest(owner: models.WorkGroup, share: models.InventoryShare) -> bool:
    """
    Whether the current user may stop sharing an inventory with a guest: the
    owner's managers can, and so can the guest's own principal investigators
    and senior researchers, so a guest can leave.
    """
    access = get_access(owner)
    if access is not None and access.can_manage:
        return True
    guest_role = services.workgroup.get_user_type(
        share.guest_workgroup.name, current_user
    )
    return guest_role in EDITOR_ROLES


def remove_guest(owner: models.WorkGroup, share: models.InventoryShare) -> None:
    """
    Stops sharing an inventory with a guest workgroup. Its members lose access
    straight away; the stock changes they made stay in the ledger.

    Args:
        owner: The workgroup whose inventory it is.
        share: The share to remove, from get_share.
    """
    guest = share.guest_workgroup
    db.session.delete(share)
    db.session.commit()
    _record_access_change(owner, guest, f"Inventory guest: {guest.name}", "No Access")

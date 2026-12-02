"""
Exports a workgroup's inventory for external audits.

The export is a zip of CSV files:
- containers.csv: one row per container, with its compound, location, amount
  and dates. Disposed and archived containers are only included on request.
- ledger.csv: every recorded quantity change for the workgroup's containers,
  including disposed ones, so the audit trail is always complete.
- README.txt: which workgroup was exported, when, by whom and what each file
  holds.

Security notes:
- Callers check the user may export this workgroup's inventory. Everything
  here filters by the workgroup, as the rest of the inventory services do.
- Cells that a spreadsheet would treat as a formula (starting with =, +, -, @,
  a tab or a carriage return) are prefixed with an apostrophe, so text typed
  into the inventory can't run as a formula when an auditor opens the file.
  Numbers are written as numbers, so negative quantity changes are kept.
"""

import csv
import io
import zipfile
from datetime import date, datetime, timezone
from decimal import Decimal
from typing import Any, Iterable, List, Optional, Sequence

from sources import models
from sources.extensions import db
from sources.services.inventory import Chemical, _hazard_codes
from sqlalchemy.orm import joinedload

CONTAINER_HEADERS = (
    "Container ID",
    "Compound",
    "CAS",
    "SMILES",
    "InChIKey",
    "Novel compound",
    "Hazard codes",
    "Location",
    "Quantity",
    "Unit",
    "Supplier",
    "Lot number",
    "Purity",
    "Barcode",
    "Date received",
    "Date opened",
    "Expiry date",
    "Status",
    "Disposed date",
    "Created at (UTC)",
    "Updated at (UTC)",
)
LEDGER_HEADERS = (
    "Entry ID",
    "Recorded at (UTC)",
    "Container ID",
    "Compound",
    "CAS",
    "Lot number",
    "Change",
    "Unit",
    "Reason",
    "Reaction ID",
    "User",
    "User email",
    "Notes",
)
# first characters that make a spreadsheet read a cell as a formula
FORMULA_PREFIXES = ("=", "+", "-", "@", "\t", "\r")


def _safe_cell(value: Any) -> Any:
    """
    Makes a value safe to put in a CSV cell that may be opened in a spreadsheet.

    Args:
        value: The value.

    Returns:
        Numbers unchanged, dates and datetimes as ISO 8601, None as an empty
        string, and text with an apostrophe in front if it would otherwise be
        read as a formula.
    """
    if value is None:
        return ""
    if isinstance(value, bool):
        return "Yes" if value else "No"
    if isinstance(value, (int, float, Decimal)):
        return value
    if isinstance(value, datetime):
        return _utc(value)
    if isinstance(value, date):
        return value.isoformat()
    text = str(value)
    if text.startswith(FORMULA_PREFIXES):
        return "'" + text
    return text


def _utc(value: datetime) -> str:
    """Formats a datetime in UTC, to the second, as ISO 8601."""
    if value.tzinfo is not None:
        value = value.astimezone(timezone.utc)
    return value.replace(microsecond=0, tzinfo=None).isoformat()


def _container_status(item: models.InventoryItem) -> str:
    """Whether a container is active, disposed of or otherwise archived."""
    if item.disposed_date is not None:
        return "Disposed"
    if item.is_archived:
        return "Archived"
    return "Active"


def _container_row(item: models.InventoryItem) -> List[Any]:
    """
    One container as a row of containers.csv.

    Args:
        item: The container.

    Returns:
        The row's values, in the order of CONTAINER_HEADERS.
    """
    workgroup_compound = item.workgroup_compound
    chemical: Chemical = workgroup_compound.chemical
    return [
        item.id,
        chemical.name,
        chemical.cas,
        chemical.smiles,
        chemical.inchikey,
        workgroup_compound.novel_compound_id is not None,
        " ".join(_hazard_codes(chemical.hphrase)),
        item.location.name,
        item.quantity,
        item.unit,
        item.supplier,
        item.lot_number,
        item.purity,
        item.barcode,
        item.date_received,
        item.date_opened,
        item.expiry_date,
        _container_status(item),
        item.disposed_date,
        item.created_at,
        item.updated_at,
    ]


def _ledger_row(entry: models.InventoryLedgerEntry) -> List[Any]:
    """
    One quantity change as a row of ledger.csv.

    Args:
        entry: The ledger entry.

    Returns:
        The row's values, in the order of LEDGER_HEADERS.
    """
    item = entry.inventory_item
    chemical: Chemical = item.workgroup_compound.chemical
    return [
        entry.id,
        entry.created_at,
        item.id,
        chemical.name,
        chemical.cas,
        item.lot_number,
        entry.change,
        item.unit,
        entry.reason.value,
        entry.reaction_id,
        entry.user.fullname if entry.user else None,
        entry.user.email if entry.user else None,
        entry.notes,
    ]


def _csv_text(headers: Sequence[str], rows: Iterable[Sequence[Any]]) -> str:
    """
    Writes rows as CSV text, starting with a byte order mark so Excel reads it
    as UTF-8.

    Args:
        headers: The header row.
        rows: The data rows. Each value goes through _safe_cell.

    Returns:
        The CSV text.
    """
    buffer = io.StringIO()
    buffer.write("﻿")
    writer = csv.writer(buffer, lineterminator="\r\n")
    writer.writerow(headers)
    for row in rows:
        writer.writerow([_safe_cell(value) for value in row])
    return buffer.getvalue()


def _readme(
    workgroup: models.WorkGroup,
    exported_by: models.User,
    exported_at: datetime,
    include_archived: bool,
    container_count: int,
    ledger_count: int,
) -> str:
    """The README.txt that describes an export."""
    containers_note = (
        "all containers, including disposed and archived ones"
        if include_archived
        else "active containers only"
    )
    return "\r\n".join(
        [
            "AI4Green inventory export",
            "",
            f"Workgroup: {workgroup.name}",
            f"Institution: {workgroup.institution or ''}",
            f"Exported at (UTC): {_utc(exported_at)}",
            f"Exported by: {exported_by.fullname} <{exported_by.email}>",
            "",
            f"containers.csv: {container_count} rows, {containers_note}.",
            f"ledger.csv: {ledger_count} rows, every recorded quantity change "
            "for the workgroup's containers, including disposed ones.",
            "",
            "Quantities and changes are in each container's own unit.",
            "Times are in UTC. Text that a spreadsheet would read as a formula",
            "starts with an apostrophe.",
            "",
        ]
    )


def export_inventory(
    workgroup: models.WorkGroup,
    exported_by: models.User,
    include_archived: bool = False,
    exported_at: Optional[datetime] = None,
) -> bytes:
    """
    Builds the audit export of a workgroup's inventory.

    Args:
        workgroup: The workgroup whose inventory to export.
        exported_by: The user exporting it, named in the README.
        include_archived: Whether containers.csv includes disposed and
            archived containers. ledger.csv always covers every container.
        exported_at: When the export was made. Defaults to now.

    Returns:
        The zip file's bytes.
    """
    exported_at = exported_at or datetime.now(timezone.utc)

    items = (
        db.session.query(models.InventoryItem)
        .join(models.WorkgroupCompound)
        .options(
            joinedload(models.InventoryItem.location),
            joinedload(models.InventoryItem.workgroup_compound).joinedload(
                models.WorkgroupCompound.compound
            ),
            joinedload(models.InventoryItem.workgroup_compound).joinedload(
                models.WorkgroupCompound.novel_compound
            ),
        )
        .filter(models.WorkgroupCompound.workgroup_id == workgroup.id)
        .order_by(models.InventoryItem.id)
        .all()
    )
    exported_items = [
        item for item in items if include_archived or not item.is_archived
    ]
    ledger_entries = (
        db.session.query(models.InventoryLedgerEntry)
        .join(models.InventoryItem)
        .join(models.WorkgroupCompound)
        .options(joinedload(models.InventoryLedgerEntry.user))
        .filter(models.WorkgroupCompound.workgroup_id == workgroup.id)
        .order_by(
            models.InventoryLedgerEntry.created_at, models.InventoryLedgerEntry.id
        )
        .all()
    )

    archive = io.BytesIO()
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as zip_file:
        zip_file.writestr(
            "containers.csv",
            _csv_text(CONTAINER_HEADERS, map(_container_row, exported_items)),
        )
        zip_file.writestr(
            "ledger.csv", _csv_text(LEDGER_HEADERS, map(_ledger_row, ledger_entries))
        )
        zip_file.writestr(
            "README.txt",
            _readme(
                workgroup,
                exported_by,
                exported_at,
                include_archived,
                len(exported_items),
                len(ledger_entries),
            ),
        )
    return archive.getvalue()

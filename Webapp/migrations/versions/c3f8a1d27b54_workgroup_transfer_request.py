"""workgroup_transfer_request

- New WorkGroupTransferRequest table: a request to move a workgroup between
  institutions, with its three approvals (docs/institutions-plan.md §3.3).
  A partial unique index allows one pending transfer per workgroup.

Revision ID: c3f8a1d27b54
Revises: 9e2a6c4d1f07
Create Date: 2026-12-16 10:00:00.000000

"""

import sqlalchemy as sa
from alembic import op
from sqlalchemy.dialects import postgresql

# revision identifiers, used by Alembic.
revision = "c3f8a1d27b54"
down_revision = "9e2a6c4d1f07"
branch_labels = None
depends_on = None

TABLE = "WorkGroupTransferRequest"

transfer_status = postgresql.ENUM(
    "PENDING", "COMPLETED", "DENIED", name="transferstatus", create_type=False
)


def upgrade(engine_name):
    globals()["upgrade_%s" % engine_name]()


def downgrade(engine_name):
    globals()["downgrade_%s" % engine_name]()


def _person_fk(column: str) -> sa.ForeignKeyConstraint:
    return sa.ForeignKeyConstraint(
        [column],
        ["Person.id"],
        name=f"fk_{TABLE}_{column}_Person",
        ondelete="SET NULL",
    )


def upgrade_():
    conn = op.get_bind()
    transfer_status.create(conn, checkfirst=True)
    op.create_table(
        TABLE,
        sa.Column("id", sa.Integer(), nullable=False),
        sa.Column("workgroup_id", sa.Integer(), nullable=False),
        sa.Column("from_institution_id", sa.Integer(), nullable=False),
        sa.Column("to_institution_id", sa.Integer(), nullable=False),
        sa.Column("requested_by", sa.Integer(), nullable=True),
        sa.Column("created_at", sa.DateTime(), nullable=False),
        sa.Column("status", transfer_status, nullable=False),
        sa.Column("pi_approved_by", sa.Integer(), nullable=True),
        sa.Column("pi_approved_at", sa.DateTime(), nullable=True),
        sa.Column("source_approved_by", sa.Integer(), nullable=True),
        sa.Column("source_approved_at", sa.DateTime(), nullable=True),
        sa.Column("target_approved_by", sa.Integer(), nullable=True),
        sa.Column("target_approved_at", sa.DateTime(), nullable=True),
        sa.Column("decided_by", sa.Integer(), nullable=True),
        sa.Column("decided_at", sa.DateTime(), nullable=True),
        sa.ForeignKeyConstraint(
            ["workgroup_id"],
            ["WorkGroup.id"],
            name=f"fk_{TABLE}_workgroup_id_WorkGroup",
            ondelete="CASCADE",
        ),
        sa.ForeignKeyConstraint(
            ["from_institution_id"],
            ["Institution.id"],
            name=f"fk_{TABLE}_from_institution_id_Institution",
            ondelete="RESTRICT",
        ),
        sa.ForeignKeyConstraint(
            ["to_institution_id"],
            ["Institution.id"],
            name=f"fk_{TABLE}_to_institution_id_Institution",
            ondelete="RESTRICT",
        ),
        _person_fk("requested_by"),
        _person_fk("pi_approved_by"),
        _person_fk("source_approved_by"),
        _person_fk("target_approved_by"),
        _person_fk("decided_by"),
        sa.PrimaryKeyConstraint("id", name=f"pk_{TABLE}"),
    )
    for column in ("workgroup_id", "from_institution_id", "to_institution_id"):
        op.create_index(f"ix_{TABLE}_{column}", TABLE, [column])
    op.create_index(
        f"uq_{TABLE}_pending_workgroup",
        TABLE,
        ["workgroup_id"],
        unique=True,
        postgresql_where=sa.text("status = 'PENDING'"),
    )


def downgrade_():
    op.drop_table(TABLE)
    transfer_status.drop(op.get_bind(), checkfirst=True)


def upgrade_update():
    pass


def downgrade_update():
    pass


def upgrade_audit_log():
    pass


def downgrade_audit_log():
    pass

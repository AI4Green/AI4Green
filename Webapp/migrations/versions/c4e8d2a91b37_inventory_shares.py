"""inventory_shares

Revision ID: c4e8d2a91b37
Revises: 800a365a95de
Create Date: 2026-12-02 12:00:00.000000

"""
import sqlalchemy as sa
from alembic import op

# revision identifiers, used by Alembic.
revision = "c4e8d2a91b37"
down_revision = "800a365a95de"
branch_labels = None
depends_on = None


def upgrade(engine_name):
    globals()["upgrade_%s" % engine_name]()


def downgrade(engine_name):
    globals()["downgrade_%s" % engine_name]()


def upgrade_():
    op.create_table(
        "InventoryShare",
        sa.Column("id", sa.Integer(), nullable=False),
        sa.Column("owner_workgroup_id", sa.Integer(), nullable=False),
        sa.Column("guest_workgroup_id", sa.Integer(), nullable=False),
        sa.Column("added_by_id", sa.Integer(), nullable=True),
        sa.Column("created_at", sa.DateTime(timezone=True), nullable=False),
        sa.ForeignKeyConstraint(
            ["owner_workgroup_id"], ["WorkGroup.id"], ondelete="CASCADE"
        ),
        sa.ForeignKeyConstraint(
            ["guest_workgroup_id"], ["WorkGroup.id"], ondelete="CASCADE"
        ),
        sa.ForeignKeyConstraint(["added_by_id"], ["User.id"], ondelete="SET NULL"),
        sa.PrimaryKeyConstraint("id"),
        sa.UniqueConstraint(
            "owner_workgroup_id", "guest_workgroup_id", name="uq_inventory_share"
        ),
        sa.CheckConstraint(
            "owner_workgroup_id <> guest_workgroup_id",
            name="ck_inventory_share_not_self",
        ),
    )
    with op.batch_alter_table("InventoryShare", schema=None) as batch_op:
        batch_op.create_index(
            batch_op.f("ix_InventoryShare_owner_workgroup_id"),
            ["owner_workgroup_id"],
            unique=False,
        )
        batch_op.create_index(
            batch_op.f("ix_InventoryShare_guest_workgroup_id"),
            ["guest_workgroup_id"],
            unique=False,
        )


def downgrade_():
    with op.batch_alter_table("InventoryShare", schema=None) as batch_op:
        batch_op.drop_index(batch_op.f("ix_InventoryShare_guest_workgroup_id"))
        batch_op.drop_index(batch_op.f("ix_InventoryShare_owner_workgroup_id"))
    op.drop_table("InventoryShare")


def upgrade_update():
    pass


def downgrade_update():
    pass


def upgrade_audit_log():
    pass


def downgrade_audit_log():
    pass

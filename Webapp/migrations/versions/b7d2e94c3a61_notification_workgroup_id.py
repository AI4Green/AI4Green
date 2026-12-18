"""notification_workgroup_id

- Notification.workgroup_id: the workgroup a request or invitation is about,
  filled in from the workgroup name in Notification.wg, which is dropped.
  Notifications whose name matches no workgroup (renamed or deleted since)
  are left without one, as their links already led nowhere. Workgroup names
  can then be unique per institution (docs/institutions-plan.md §3.2).

Revision ID: b7d2e94c3a61
Revises: c3f8a1d27b54
Create Date: 2026-12-18 10:00:00.000000

"""

import sqlalchemy as sa
from alembic import op

# revision identifiers, used by Alembic.
revision = "b7d2e94c3a61"
down_revision = "c3f8a1d27b54"
branch_labels = None
depends_on = None

TABLE = "Notification"
FK = "fk_Notification_workgroup_id_WorkGroup"
INDEX = "ix_Notification_workgroup_id"


def upgrade(engine_name):
    globals()["upgrade_%s" % engine_name]()


def downgrade(engine_name):
    globals()["downgrade_%s" % engine_name]()


def upgrade_():
    op.add_column(TABLE, sa.Column("workgroup_id", sa.Integer(), nullable=True))
    op.create_foreign_key(
        FK, TABLE, "WorkGroup", ["workgroup_id"], ["id"], ondelete="SET NULL"
    )
    op.create_index(INDEX, TABLE, ["workgroup_id"])
    # names are unique until this change, but only match one workgroup to be safe
    op.execute(
        """
        UPDATE "Notification" AS n
        SET workgroup_id = w.id
        FROM "WorkGroup" AS w
        WHERE n.wg <> '' AND w.name = n.wg
        AND (SELECT count(*) FROM "WorkGroup" AS same WHERE same.name = n.wg) = 1
        """
    )
    op.drop_column(TABLE, "wg")


def downgrade_():
    op.add_column(TABLE, sa.Column("wg", sa.Text(), nullable=False, server_default=""))
    op.execute(
        """
        UPDATE "Notification" AS n
        SET wg = w.name
        FROM "WorkGroup" AS w
        WHERE w.id = n.workgroup_id
        """
    )
    op.alter_column(TABLE, "wg", server_default=None)
    op.drop_index(INDEX, table_name=TABLE)
    op.drop_constraint(FK, TABLE, type_="foreignkey")
    op.drop_column(TABLE, "workgroup_id")


def upgrade_update():
    pass


def downgrade_update():
    pass


def upgrade_audit_log():
    pass


def downgrade_audit_log():
    pass

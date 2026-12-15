"""institution_default_coshh_template

- Institution.default_coshh_template_id: the COSHH template an institution's
  forms start from (docs/institutions-plan.md §3.5). A stock template or one of
  the institution's own; cleared if that template is deleted.

Revision ID: 4b1d7e2c9a30
Revises: ddf8d10df944
Create Date: 2026-12-15 10:00:00.000000

"""

import sqlalchemy as sa
from alembic import op

# revision identifiers, used by Alembic.
revision = "4b1d7e2c9a30"
down_revision = "ddf8d10df944"
branch_labels = None
depends_on = None

FK_NAME = "fk_Institution_default_coshh_template_id_Template"


def upgrade(engine_name):
    globals()["upgrade_%s" % engine_name]()


def downgrade(engine_name):
    globals()["downgrade_%s" % engine_name]()


def upgrade_():
    with op.batch_alter_table("Institution", schema=None) as batch_op:
        batch_op.add_column(
            sa.Column("default_coshh_template_id", sa.Integer(), nullable=True)
        )
        batch_op.create_foreign_key(
            FK_NAME,
            "Template",
            ["default_coshh_template_id"],
            ["id"],
            ondelete="SET NULL",
        )


def downgrade_():
    with op.batch_alter_table("Institution", schema=None) as batch_op:
        batch_op.drop_constraint(FK_NAME, type_="foreignkey")
        batch_op.drop_column("default_coshh_template_id")


def upgrade_update():
    pass


def downgrade_update():
    pass


def upgrade_audit_log():
    pass


def downgrade_audit_log():
    pass

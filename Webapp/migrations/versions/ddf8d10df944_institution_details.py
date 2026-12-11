"""institution_details

- Institution gains description and contact_email, which its Admins edit
  (docs/institutions-plan.md §3.1).
- Anyone who signed up after 6dd08305e267 and before signups joined the Default
  Institution automatically becomes an Active Member of it.

Revision ID: ddf8d10df944
Revises: 6dd08305e267
Create Date: 2026-12-11 11:00:00.000000

"""

import sqlalchemy as sa
from alembic import op

# revision identifiers, used by Alembic.
revision = "ddf8d10df944"
down_revision = "6dd08305e267"
branch_labels = None
depends_on = None


def upgrade(engine_name):
    globals()["upgrade_%s" % engine_name]()


def downgrade(engine_name):
    globals()["downgrade_%s" % engine_name]()


def upgrade_():
    with op.batch_alter_table("Institution", schema=None) as batch_op:
        batch_op.add_column(
            sa.Column("description", sa.Text(), nullable=False, server_default="")
        )
        batch_op.add_column(sa.Column("contact_email", sa.Text(), nullable=True))

    op.get_bind().execute(
        sa.text(
            """
            INSERT INTO "InstitutionMembership"
                (person_id, institution_id, role, status, created_at)
            SELECT p.id, i.id, 'MEMBER'::institutionrole,
                   'ACTIVE'::membershipstatus, now()
            FROM "Person" AS p
            CROSS JOIN "Institution" AS i
            WHERE i.is_default
            AND NOT EXISTS (
                SELECT 1 FROM "InstitutionMembership" AS m
                WHERE m.person_id = p.id AND m.institution_id = i.id
            )
            """
        )
    )


def downgrade_():
    # the backfilled memberships are kept: 6dd08305e267 gives every person one
    with op.batch_alter_table("Institution", schema=None) as batch_op:
        batch_op.drop_column("contact_email")
        batch_op.drop_column("description")


def upgrade_update():
    pass


def downgrade_update():
    pass


def upgrade_audit_log():
    pass


def downgrade_audit_log():
    pass

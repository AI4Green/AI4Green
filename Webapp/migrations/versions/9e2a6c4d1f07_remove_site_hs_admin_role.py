"""remove_site_hs_admin_role

- Removes the site-level "H&S Admin" row from Role: H&S Admin is now an
  institution role (InstitutionRole.HS_ADMIN) only (docs/institutions-plan.md
  §2.3, PBI 9). 6dd08305e267 already moved its users to Standard and made them
  H&S Admins of the Default Institution; any user still holding it (for
  example, one added by an older seed or CLI since) is moved the same way
  first, because deleting a Role row deletes its users (User.role is
  ON DELETE CASCADE).
- The downgrade puts the row back, which 6dd08305e267's downgrade needs.

Revision ID: 9e2a6c4d1f07
Revises: 4b1d7e2c9a30
Create Date: 2026-12-15 17:00:00.000000

"""

import sqlalchemy as sa
from alembic import op

# revision identifiers, used by Alembic.
revision = "9e2a6c4d1f07"
down_revision = "4b1d7e2c9a30"
branch_labels = None
depends_on = None

HS_ADMIN_ROLE = "H&S Admin"
STANDARD_ROLE = "Standard"
HS_ADMIN_DESCRIPTION = "Health and safety admin who manages COSHH templates"


def upgrade(engine_name):
    globals()["upgrade_%s" % engine_name]()


def downgrade(engine_name):
    globals()["downgrade_%s" % engine_name]()


def upgrade_():
    conn = op.get_bind()
    if not conn.execute(
        sa.text('SELECT 1 FROM "Role" WHERE name = :hs_admin'),
        {"hs_admin": HS_ADMIN_ROLE},
    ).first():
        return
    standard_id = conn.execute(
        sa.text('SELECT id FROM "Role" WHERE name = :standard'),
        {"standard": STANDARD_ROLE},
    ).scalar()
    if standard_id is None:
        # nowhere to move its users to, and deleting the row would delete them
        raise RuntimeError(
            f'Role "{STANDARD_ROLE}" is missing: run `flask seed-db` first.'
        )
    default_id = conn.execute(
        sa.text('SELECT id FROM "Institution" WHERE is_default')
    ).scalar()

    if default_id is not None:
        # anyone still holding the site role becomes an H&S Admin of the
        # Default Institution, as 6dd08305e267 did; Admins stay Admins
        conn.execute(
            sa.text(
                """
                UPDATE "InstitutionMembership" AS m
                SET role = 'HS_ADMIN'::institutionrole,
                    status = 'ACTIVE'::membershipstatus
                FROM "User" AS u
                WHERE u.person = m.person_id
                AND m.institution_id = :institution_id
                AND m.role = 'MEMBER'::institutionrole
                AND u.role = (SELECT id FROM "Role" WHERE name = :hs_admin)
                """
            ),
            {"institution_id": default_id, "hs_admin": HS_ADMIN_ROLE},
        )
        conn.execute(
            sa.text(
                """
                INSERT INTO "InstitutionMembership"
                    (person_id, institution_id, role, status, created_at)
                SELECT DISTINCT u.person, :institution_id,
                       'HS_ADMIN'::institutionrole, 'ACTIVE'::membershipstatus,
                       now()
                FROM "User" AS u
                WHERE u.role = (SELECT id FROM "Role" WHERE name = :hs_admin)
                AND u.person IS NOT NULL
                AND NOT EXISTS (
                    SELECT 1 FROM "InstitutionMembership" AS m
                    WHERE m.person_id = u.person
                    AND m.institution_id = :institution_id
                )
                """
            ),
            {"institution_id": default_id, "hs_admin": HS_ADMIN_ROLE},
        )
    conn.execute(
        sa.text(
            """
            UPDATE "User" SET role = :standard_id
            WHERE role = (SELECT id FROM "Role" WHERE name = :hs_admin)
            """
        ),
        {"standard_id": standard_id, "hs_admin": HS_ADMIN_ROLE},
    )
    conn.execute(
        sa.text('DELETE FROM "Role" WHERE name = :hs_admin'),
        {"hs_admin": HS_ADMIN_ROLE},
    )


def downgrade_():
    # only the row comes back; 6dd08305e267's downgrade gives it its users back
    op.get_bind().execute(
        sa.text(
            """
            INSERT INTO "Role" (name, role_description)
            SELECT :hs_admin, :description
            WHERE NOT EXISTS (SELECT 1 FROM "Role" WHERE name = :hs_admin)
            """
        ),
        {"hs_admin": HS_ADMIN_ROLE, "description": HS_ADMIN_DESCRIPTION},
    )


def upgrade_update():
    pass


def downgrade_update():
    pass


def upgrade_audit_log():
    pass


def downgrade_audit_log():
    pass

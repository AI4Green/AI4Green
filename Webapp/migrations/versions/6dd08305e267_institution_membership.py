"""institution_membership

Institutions become tenants (docs/institutions-plan.md §2.3, §4):

- Institution gains status, is_default, created_by and updated_at, a unique index
  on its normalised name and a partial unique index so only one is the default.
- "Test User Institution" becomes "Default Institution" (is_default).
- New InstitutionMembership table. Every existing person becomes an Active Member
  of the Default Institution; site-level H&S Admins become H&S Admins of it and
  drop to Standard at site level.
- The site role "Admin" is renamed "Site Admin".
- TemplateInstance.institution_id, backfilled from the reaction's workgroup, or
  the Default Institution for standalone forms.
- Institution foreign keys change from CASCADE to RESTRICT, so deleting an
  institution can never silently delete research data.

Revision ID: 6dd08305e267
Revises: 800a365a95de
Create Date: 2026-12-10 16:00:00.000000

"""

import sqlalchemy as sa
from alembic import op
from sqlalchemy.dialects import postgresql

# revision identifiers, used by Alembic.
revision = "6dd08305e267"
down_revision = "800a365a95de"
branch_labels = None
depends_on = None

OLD_DEFAULT_NAME = "Test User Institution"
DEFAULT_NAME = "Default Institution"
# the id the default institution has always had (COSHH templates used it)
FALLBACK_DEFAULT_ID = 1

OLD_ADMIN_ROLE = "Admin"
SITE_ADMIN_ROLE = "Site Admin"
STANDARD_ROLE = "Standard"
HS_ADMIN_ROLE = "H&S Admin"

# (table, column) of every foreign key to Institution whose ondelete changes
INSTITUTION_FKS = [
    ("WorkGroup", "institution"),
    ("WorkGroup_request", "institution"),
    ("DataExportRequest", "institution"),
    ("ReactionApprovalRequest", "institution"),
    ("Template", "institution_id"),
]

institution_status = postgresql.ENUM(
    "PENDING", "ACTIVE", "ARCHIVED", name="institutionstatus", create_type=False
)
institution_role = postgresql.ENUM(
    "MEMBER", "HS_ADMIN", "ADMIN", name="institutionrole", create_type=False
)
membership_status = postgresql.ENUM(
    "PENDING", "ACTIVE", name="membershipstatus", create_type=False
)


def upgrade(engine_name):
    globals()["upgrade_%s" % engine_name]()


def downgrade(engine_name):
    globals()["downgrade_%s" % engine_name]()


def _institution_fk_name(table: str, column: str) -> str:
    """The existing foreign key on table.column that references Institution."""
    inspector = sa.inspect(op.get_bind())
    for fk in inspector.get_foreign_keys(table):
        if fk["referred_table"] == "Institution" and fk["constrained_columns"] == [
            column
        ]:
            return fk["name"]
    raise RuntimeError(f"No foreign key from {table}.{column} to Institution")


def _set_institution_fks_ondelete(ondelete: str, name_for) -> None:
    """
    Recreates every foreign key in INSTITUTION_FKS with the given ondelete.

    Args:
        ondelete: "RESTRICT" or "CASCADE".
        name_for: (table, column) -> the name to give the new constraint.
    """
    for table, column in INSTITUTION_FKS:
        op.drop_constraint(
            _institution_fk_name(table, column), table, type_="foreignkey"
        )
        op.create_foreign_key(
            name_for(table, column),
            table,
            "Institution",
            [column],
            ["id"],
            ondelete=ondelete,
        )


def _default_institution_id(conn):
    """The id of the default institution, or None in an empty database."""
    return conn.execute(
        sa.text('SELECT id FROM "Institution" WHERE is_default')
    ).scalar()


def upgrade_():
    conn = op.get_bind()

    # --- Institution columns and indexes ---------------------------------
    institution_status.create(conn, checkfirst=True)
    with op.batch_alter_table("Institution", schema=None) as batch_op:
        batch_op.add_column(sa.Column("updated_at", sa.DateTime(), nullable=True))
        batch_op.add_column(sa.Column("created_by", sa.Integer(), nullable=True))
        batch_op.add_column(
            sa.Column(
                "status",
                institution_status,
                nullable=False,
                server_default="ACTIVE",
            )
        )
        batch_op.add_column(
            sa.Column(
                "is_default",
                sa.Boolean(),
                nullable=False,
                server_default=sa.false(),
            )
        )
        batch_op.create_foreign_key(
            "fk_Institution_created_by_Person",
            "Person",
            ["created_by"],
            ["id"],
            ondelete="SET NULL",
        )

    # rename the one existing institution, matched by name, or by its usual id
    # in case the name was changed by hand
    default_id = conn.execute(
        sa.text('SELECT id FROM "Institution" WHERE name = :name'),
        {"name": OLD_DEFAULT_NAME},
    ).scalar()
    if default_id is None:
        default_id = conn.execute(
            sa.text('SELECT id FROM "Institution" WHERE id = :id'),
            {"id": FALLBACK_DEFAULT_ID},
        ).scalar()
    if default_id is not None:
        conn.execute(
            sa.text(
                'UPDATE "Institution" SET name = :name, is_default = true WHERE id = :id'
            ),
            {"name": DEFAULT_NAME, "id": default_id},
        )

    op.create_index(
        "uq_Institution_normalised_name",
        "Institution",
        [sa.text("lower(replace(replace(name, ' ', ''), '-', ''))")],
        unique=True,
    )
    op.create_index(
        "uq_Institution_is_default",
        "Institution",
        ["is_default"],
        unique=True,
        postgresql_where=sa.text("is_default"),
    )

    # --- InstitutionMembership -------------------------------------------
    institution_role.create(conn, checkfirst=True)
    membership_status.create(conn, checkfirst=True)
    op.create_table(
        "InstitutionMembership",
        sa.Column("id", sa.Integer(), nullable=False),
        sa.Column("person_id", sa.Integer(), nullable=False),
        sa.Column("institution_id", sa.Integer(), nullable=False),
        sa.Column("role", institution_role, nullable=False),
        sa.Column("status", membership_status, nullable=False),
        sa.Column("created_at", sa.DateTime(), nullable=False),
        sa.Column("approved_by", sa.Integer(), nullable=True),
        sa.ForeignKeyConstraint(
            ["person_id"],
            ["Person.id"],
            name="fk_InstitutionMembership_person_id_Person",
            ondelete="CASCADE",
        ),
        sa.ForeignKeyConstraint(
            ["institution_id"],
            ["Institution.id"],
            name="fk_InstitutionMembership_institution_id_Institution",
            ondelete="CASCADE",
        ),
        sa.ForeignKeyConstraint(
            ["approved_by"],
            ["Person.id"],
            name="fk_InstitutionMembership_approved_by_Person",
            ondelete="SET NULL",
        ),
        sa.PrimaryKeyConstraint("id", name="pk_InstitutionMembership"),
        sa.UniqueConstraint(
            "person_id",
            "institution_id",
            name="uq_InstitutionMembership_person_id",
        ),
    )
    op.create_index(
        "ix_InstitutionMembership_person_id",
        "InstitutionMembership",
        ["person_id"],
    )
    op.create_index(
        "ix_InstitutionMembership_institution_id",
        "InstitutionMembership",
        ["institution_id"],
    )

    # --- TemplateInstance.institution_id ---------------------------------
    with op.batch_alter_table("TemplateInstance", schema=None) as batch_op:
        batch_op.add_column(sa.Column("institution_id", sa.Integer(), nullable=True))
        batch_op.create_foreign_key(
            "fk_TemplateInstance_institution_id_Institution",
            "Institution",
            ["institution_id"],
            ["id"],
            ondelete="RESTRICT",
        )
        batch_op.create_index("ix_TemplateInstance_institution_id", ["institution_id"])
    conn.execute(
        sa.text(
            """
            UPDATE "TemplateInstance" AS ti
            SET institution_id = wg.institution
            FROM "Reaction" AS r
            JOIN "WorkBook" AS wb ON wb.id = r.workbooks
            JOIN "WorkGroup" AS wg ON wg.id = wb."group"
            WHERE ti.reaction_id = r.id
            """
        )
    )
    if default_id is not None:
        conn.execute(
            sa.text(
                'UPDATE "TemplateInstance" SET institution_id = :id '
                "WHERE institution_id IS NULL"
            ),
            {"id": default_id},
        )

    # --- foreign keys to Institution: CASCADE -> RESTRICT ----------------
    _set_institution_fks_ondelete(
        "RESTRICT", lambda table, column: f"fk_{table}_{column}_Institution"
    )

    # --- roles and memberships -------------------------------------------
    conn.execute(
        sa.text('UPDATE "Role" SET name = :new WHERE name = :old'),
        {"new": SITE_ADMIN_ROLE, "old": OLD_ADMIN_ROLE},
    )

    if default_id is not None:
        # every person joins the Default Institution; site-level H&S Admins
        # become its H&S Admins
        conn.execute(
            sa.text(
                """
                INSERT INTO "InstitutionMembership"
                    (person_id, institution_id, role, status, created_at)
                SELECT
                    p.id,
                    :institution_id,
                    CASE WHEN bool_or(r.name = :hs_admin)
                        THEN 'HS_ADMIN' ELSE 'MEMBER' END::institutionrole,
                    'ACTIVE'::membershipstatus,
                    now()
                FROM "Person" AS p
                LEFT JOIN "User" AS u ON u.person = p.id
                LEFT JOIN "Role" AS r ON r.id = u.role
                GROUP BY p.id
                """
            ),
            {"institution_id": default_id, "hs_admin": HS_ADMIN_ROLE},
        )
        conn.execute(
            sa.text(
                """
                UPDATE "User"
                SET role = (SELECT id FROM "Role" WHERE name = :standard)
                WHERE role IN (SELECT id FROM "Role" WHERE name = :hs_admin)
                AND EXISTS (SELECT 1 FROM "Role" WHERE name = :standard)
                """
            ),
            {"standard": STANDARD_ROLE, "hs_admin": HS_ADMIN_ROLE},
        )


def downgrade_():
    conn = op.get_bind()
    default_id = _default_institution_id(conn)

    # --- roles and memberships -------------------------------------------
    if default_id is not None:
        # Default Institution H&S Admins (and Admins) get the site-level role
        # back, unless they are Site Admins. Membership is per person, so if a
        # person has several User rows, all of them get it.
        conn.execute(
            sa.text(
                """
                UPDATE "User"
                SET role = (SELECT id FROM "Role" WHERE name = :hs_admin)
                WHERE role IN (SELECT id FROM "Role" WHERE name = :standard)
                AND person IN (
                    SELECT person_id FROM "InstitutionMembership"
                    WHERE institution_id = :institution_id
                    AND role IN ('HS_ADMIN', 'ADMIN')
                    AND status = 'ACTIVE'
                )
                AND EXISTS (SELECT 1 FROM "Role" WHERE name = :hs_admin)
                """
            ),
            {
                "hs_admin": HS_ADMIN_ROLE,
                "standard": STANDARD_ROLE,
                "institution_id": default_id,
            },
        )
    conn.execute(
        sa.text('UPDATE "Role" SET name = :old WHERE name = :new'),
        {"new": SITE_ADMIN_ROLE, "old": OLD_ADMIN_ROLE},
    )

    # --- foreign keys to Institution: RESTRICT -> CASCADE ----------------
    # Postgres's default names, which the constraints had before
    _set_institution_fks_ondelete(
        "CASCADE", lambda table, column: f"{table}_{column}_fkey"
    )

    # --- TemplateInstance.institution_id ---------------------------------
    with op.batch_alter_table("TemplateInstance", schema=None) as batch_op:
        batch_op.drop_index("ix_TemplateInstance_institution_id")
        batch_op.drop_constraint(
            "fk_TemplateInstance_institution_id_Institution", type_="foreignkey"
        )
        batch_op.drop_column("institution_id")

    # --- InstitutionMembership -------------------------------------------
    op.drop_index(
        "ix_InstitutionMembership_institution_id", table_name="InstitutionMembership"
    )
    op.drop_index(
        "ix_InstitutionMembership_person_id", table_name="InstitutionMembership"
    )
    op.drop_table("InstitutionMembership")
    membership_status.drop(conn, checkfirst=True)
    institution_role.drop(conn, checkfirst=True)

    # --- Institution columns and indexes ---------------------------------
    if default_id is not None:
        conn.execute(
            sa.text('UPDATE "Institution" SET name = :name WHERE id = :id'),
            {"name": OLD_DEFAULT_NAME, "id": default_id},
        )
    op.drop_index("uq_Institution_is_default", table_name="Institution")
    op.drop_index("uq_Institution_normalised_name", table_name="Institution")
    with op.batch_alter_table("Institution", schema=None) as batch_op:
        batch_op.drop_constraint("fk_Institution_created_by_Person", type_="foreignkey")
        batch_op.drop_column("is_default")
        batch_op.drop_column("status")
        batch_op.drop_column("created_by")
        batch_op.drop_column("updated_at")
    institution_status.drop(conn, checkfirst=True)


def upgrade_update():
    pass


def downgrade_update():
    pass


def upgrade_audit_log():
    pass


def downgrade_audit_log():
    pass

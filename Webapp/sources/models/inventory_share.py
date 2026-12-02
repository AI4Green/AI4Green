from sources.extensions import db


class InventoryShare(db.Model):
    """Gives a guest workgroup access to another workgroup's inventory.

    The owner workgroup's inventory stays the single copy of the stock; guests
    see and use it rather than getting their own. A workgroup can share with
    several guests and be a guest of several owners, while keeping its own
    inventory. Access isn't passed on: a guest of A can't see inventories
    shared with A.

    What guests may do is decided in services.inventory_access.
    """

    __tablename__ = "InventoryShare"
    __table_args__ = (
        db.UniqueConstraint(
            "owner_workgroup_id", "guest_workgroup_id", name="uq_inventory_share"
        ),
        db.CheckConstraint(
            "owner_workgroup_id <> guest_workgroup_id",
            name="ck_inventory_share_not_self",
        ),
    )

    id = db.Column(db.Integer, primary_key=True)
    owner_workgroup_id = db.Column(
        db.Integer,
        db.ForeignKey("WorkGroup.id", ondelete="CASCADE"),
        nullable=False,
        index=True,
    )
    guest_workgroup_id = db.Column(
        db.Integer,
        db.ForeignKey("WorkGroup.id", ondelete="CASCADE"),
        nullable=False,
        index=True,
    )
    added_by_id = db.Column(
        db.Integer, db.ForeignKey("User.id", ondelete="SET NULL"), nullable=True
    )
    created_at = db.Column(
        db.DateTime(timezone=True), default=db.func.now(), nullable=False
    )

    owner_workgroup = db.relationship(
        "WorkGroup",
        foreign_keys=[owner_workgroup_id],
        backref=db.backref(
            "inventory_guests", cascade="all, delete-orphan", passive_deletes=True
        ),
    )
    guest_workgroup = db.relationship(
        "WorkGroup",
        foreign_keys=[guest_workgroup_id],
        backref=db.backref(
            "shared_inventories", cascade="all, delete-orphan", passive_deletes=True
        ),
    )
    added_by = db.relationship("User")

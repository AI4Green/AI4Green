from datetime import datetime
from enum import Enum

from sources.extensions import db

from .base import Model


class TransferStatus(Enum):
    PENDING = "PENDING"
    COMPLETED = "COMPLETED"
    DENIED = "DENIED"


class WorkGroupTransferRequest(Model):
    """
    A request to move a workgroup from one institution to another
    (docs/institutions-plan.md §3.3). It needs three approvals, from a PI of the
    workgroup and an Admin of each institution; an approval counts once its
    time is set, even if the person who gave it has since been deleted.
    """

    __tablename__ = "WorkGroupTransferRequest"

    id = db.Column(db.Integer, primary_key=True)
    workgroup_id = db.Column(
        db.Integer,
        db.ForeignKey("WorkGroup.id", ondelete="CASCADE"),
        nullable=False,
        index=True,
    )
    from_institution_id = db.Column(
        db.Integer,
        db.ForeignKey("Institution.id", ondelete="RESTRICT"),
        nullable=False,
        index=True,
    )
    to_institution_id = db.Column(
        db.Integer,
        db.ForeignKey("Institution.id", ondelete="RESTRICT"),
        nullable=False,
        index=True,
    )
    requested_by = db.Column(
        db.Integer, db.ForeignKey("Person.id", ondelete="SET NULL"), nullable=True
    )
    created_at = db.Column(db.DateTime, nullable=False, default=datetime.now)
    status = db.Column(
        db.Enum(TransferStatus), nullable=False, default=TransferStatus.PENDING
    )

    pi_approved_by = db.Column(
        db.Integer, db.ForeignKey("Person.id", ondelete="SET NULL"), nullable=True
    )
    pi_approved_at = db.Column(db.DateTime, nullable=True)
    source_approved_by = db.Column(
        db.Integer, db.ForeignKey("Person.id", ondelete="SET NULL"), nullable=True
    )
    source_approved_at = db.Column(db.DateTime, nullable=True)
    target_approved_by = db.Column(
        db.Integer, db.ForeignKey("Person.id", ondelete="SET NULL"), nullable=True
    )
    target_approved_at = db.Column(db.DateTime, nullable=True)

    # who denied it, or whose approval completed it, and when
    decided_by = db.Column(
        db.Integer, db.ForeignKey("Person.id", ondelete="SET NULL"), nullable=True
    )
    decided_at = db.Column(db.DateTime, nullable=True)

    workgroup = db.relationship(
        "WorkGroup",
        backref=db.backref(
            "transfer_requests", cascade="all, delete-orphan", passive_deletes=True
        ),
    )
    from_institution = db.relationship(
        "Institution", foreign_keys=[from_institution_id]
    )
    to_institution = db.relationship("Institution", foreign_keys=[to_institution_id])
    requester = db.relationship("Person", foreign_keys=[requested_by])
    pi_approver = db.relationship("Person", foreign_keys=[pi_approved_by])
    source_approver = db.relationship("Person", foreign_keys=[source_approved_by])
    target_approver = db.relationship("Person", foreign_keys=[target_approved_by])
    decider = db.relationship("Person", foreign_keys=[decided_by])


# A workgroup can only have one transfer waiting at a time.
db.Index(
    "uq_WorkGroupTransferRequest_pending_workgroup",
    WorkGroupTransferRequest.workgroup_id,
    unique=True,
    postgresql_where=WorkGroupTransferRequest.status == TransferStatus.PENDING,
)

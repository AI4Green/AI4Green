from sources.extensions import db
from .base import Model


class Notification(Model):
    __tablename__ = "Notification"

    id = db.Column(
        db.Integer,
        primary_key=True
    )
    person = db.Column(
        db.ForeignKey("Person.id", ondelete="CASCADE"), nullable=False, index=True
    )
    type = db.Column(db.Text, nullable=False)
    info = db.Column(db.Text, nullable=False)
    time = db.Column(db.DateTime, nullable=False)
    status = db.Column(db.Text, nullable=False)
    # the workgroup a request or invitation is about, if any; its link uses the id
    workgroup_id = db.Column(
        db.ForeignKey("WorkGroup.id", ondelete="SET NULL"), nullable=True, index=True
    )
    # the workbook's name, within workgroup_id, for workbook membership requests
    wb = db.Column(db.Text, nullable=False, default="")
    wg_request = db.Column(db.Text, nullable=False, default="")

    workgroup = db.relationship("WorkGroup")

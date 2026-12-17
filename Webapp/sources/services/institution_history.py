"""
Audit log messages for institutions: requests and decisions, edits, archiving,
changes to who belongs to an institution and in what role, and workgroups
moving between institutions.

Sent to the "institution-history" queue. The audit_log_saver worker saves the
queues listed in its QUEUE_NAMES setting, so add this queue there.
"""

from dataclasses import asdict, dataclass
from datetime import datetime
from typing import Optional

from flask import current_app, json
from sources import models
from sources.services.message_queue.serde import MessageSerdeMixin

TOPIC = "institution-history"


@dataclass
class InstitutionAccessMessage(MessageSerdeMixin):
    """
    One institution event, for the institution-history topic.

    full_name and email identify who acted. member_email identifies the person
    whose membership changed, when that is someone else. workgroup and
    workgroup_name identify the workgroup an event is about, if any.
    """

    full_name: str
    email: str
    institution: int
    institution_name: str
    action: str
    date: str
    member_email: Optional[str] = None
    old_role: Optional[str] = None
    new_role: Optional[str] = None
    workgroup: Optional[int] = None
    workgroup_name: Optional[str] = None

    def serialise(self) -> str:
        """Convert a message into a JSON string.

        Returns:
            str: The message class formatted as a JSON string.
        """
        return json.dumps(asdict(self))

    @staticmethod
    def deserialise(data: dict) -> "InstitutionAccessMessage":
        """Convert a message from a JSON object to a message object.

        Args:
            data (dict): The JSON to decode.

        Returns:
            InstitutionAccessMessage: The message from the JSON.
        """
        return InstitutionAccessMessage(**data)


def send_message(message: InstitutionAccessMessage) -> None:
    """Send a message to the message queue's institution-history topic.

    Args:
        message (InstitutionAccessMessage): The message to send.
    """
    producer = current_app.config["MESSAGE_QUEUE_PRODUCER"]
    producer.send(TOPIC, message.serialise())


def record(
    actor: models.Person,
    institution: models.Institution,
    action: str,
    member: Optional[models.Person] = None,
    old_role: Optional[str] = None,
    new_role: Optional[str] = None,
    workgroup: Optional[models.WorkGroup] = None,
) -> None:
    """
    Builds and sends an InstitutionAccessMessage.

    Args:
        actor: Who acted.
        institution: The institution acted on.
        action: What happened, e.g. "Membership Approved".
        member: The person whose membership changed, if any.
        old_role: Their role before, if it changed.
        new_role: Their role after, if it changed.
        workgroup: The workgroup the event is about, if any.
    """
    send_message(
        InstitutionAccessMessage(
            full_name=actor.user.fullname,
            email=actor.user.email,
            institution=institution.id,
            institution_name=institution.name,
            action=action,
            date=datetime.now().strftime("%Y-%m-%d"),
            member_email=member.user.email if member is not None else None,
            old_role=old_role,
            new_role=new_role,
            workgroup=workgroup.id if workgroup is not None else None,
            workgroup_name=workgroup.name if workgroup is not None else None,
        )
    )

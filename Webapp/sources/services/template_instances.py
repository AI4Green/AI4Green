import uuid
from typing import Dict, List, Optional

from flask_login import current_user
from sources import models, services
from sources.extensions import db


class InstanceRefused(Exception):
    """A COSHH form that can't be created, with the message to show."""

    def __init__(self, message: str, status_code: int = 403):
        super().__init__(message)
        self.message = message
        self.status_code = status_code


def institution_for_new_instance(
    template: models.Template,
    reaction: Optional[models.Reaction],
    institution_id: Optional[int] = None,
) -> models.Institution:
    """
    The institution a new COSHH form belongs to: its reaction's workgroup's; for
    a standalone form the one chosen, else its template's, else the Default
    Institution.

    Args:
        template: The template it is made from.
        reaction: The reaction it is attached to, or None.
        institution_id: The institution chosen for a standalone form, if any.

    Returns:
        The institution.

    Raises:
        InstanceRefused: if a chosen institution doesn't exist, or the user
            isn't a member of it.
    """
    if reaction is not None:
        return reaction.workbook.WorkGroup.Institution
    if institution_id is not None:
        institution = services.institutions.get_institution(institution_id)
        # choosing an institution always needs membership of it, flag or not
        if institution is None or not services.institutions.has_institution_role(
            current_user.Person, institution, models.InstitutionRole.MEMBER
        ):
            raise InstanceRefused(
                "You can only create a COSHH form in an institution you are a "
                "member of.",
                404 if institution is None else 403,
            )
        return institution
    if template.institution_id is not None:
        return template.institution
    return services.institutions.get_default_institution()


def add_new_coshh_instance(
    template_id: int,
    reaction: Optional[models.Reaction],
    institution_id: Optional[int] = None,
) -> Optional[Dict]:
    """
    Creates a COSHH form from a COSHH template, optionally attached to a
    reaction, recording the institution it belongs to (see
    institution_for_new_instance). The user must be a member of that
    institution when services.institutions.membership_required(), and a
    reaction's workgroup must be approved. The template must be one the user
    may see, and a stock template or one of that institution's own.

    Args:
        template_id: The COSHH template id.
        reaction: The reaction to attach it to, or None for a standalone form.
        institution_id: The institution chosen for a standalone form, if any.

    Returns:
        The new instance as a dict, or None if the template isn't a COSHH
        template the user may see.

    Raises:
        InstanceRefused: if the user may not create it there.
    """
    template = services.templates.get_coshh_template_by_id(template_id)
    if template is None or not services.templates.can_view(template):
        return None

    institution = institution_for_new_instance(template, reaction, institution_id)
    if not services.templates.allowed_in(template, institution):
        raise InstanceRefused(
            f"A COSHH form in {institution.name} must use a stock template or one "
            f"of {institution.name}'s own.",
            400,
        )
    if reaction is not None:
        refusal = services.workgroup_requests.creation_refusal(
            current_user.Person, reaction.workbook.WorkGroup
        )
    else:
        refusal = services.institutions.membership_refusal(
            current_user.Person, institution, institution.name
        )
    if refusal:
        raise InstanceRefused(refusal)

    new_instance = models.COSHHInstance(
        uuid=str(uuid.uuid4()),
        template=template,
        owner_id=current_user.id,
        reaction_id=reaction.id if reaction else None,
        institution_id=institution.id,
        approver_id=current_user.id,  # todo: change this
    )
    db.session.add(new_instance)
    db.session.commit()

    return new_instance.to_dict()


def list_coshh_instances_as_dict() -> List[Dict]:
    """
    Queries COSHHInstance table and returns all coshh instances for the current user.
    Returns:
        List[models.COSHHInstance.to_summary_dict()], summaries of the user's COSHH forms
    """

    instances = models.COSHHInstance.query.filter_by(owner_id=current_user.id).all()
    return [instance.to_summary_dict() for instance in instances]


def can_view(instance: models.TemplateInstance) -> bool:
    """
    Whether the current user may see an instance (its owner).

    Args:
        instance: The instance.

    Returns:
        True if the user may see it.
    """
    return instance.owner_id == current_user.id


def can_edit(instance: models.TemplateInstance) -> bool:
    """
    Whether the current user may change an instance (its owner).

    Args:
        instance: The instance.

    Returns:
        True if the user may change it.
    """
    return instance.owner_id == current_user.id

"""
COSHH templates and who may use or change them (docs/institutions-plan.md §3.5).

A template's scope is its institution_id:
- NULL: a **stock** template. Any logged-in user may use it; Site Admins manage it.
- an institution: its Active members may use it; its H&S Admins and Admins (and
  Site Admins) manage it.

A COSHH form uses a stock template or one of its own institution's. Templates
can be copied ("imported") into an institution and changed there. Once a
template is in use its sections and fields are locked, so live forms never
change underneath their owners; copy it to make a new version.
"""

from datetime import datetime
from typing import Dict, List, Optional

import pytz
from flask_login import current_user
from sources import models, services
from sources.extensions import db
from sources.services.institutions import InstitutionPermission


class TemplateActionError(Exception):
    """A template action that can't be done, with the HTTP status to report."""

    def __init__(self, message: str, status_code: int = 400):
        super().__init__(message)
        self.message = message
        self.status_code = status_code


def _now() -> datetime:
    return datetime.now(pytz.timezone("Europe/London")).replace(tzinfo=None)


def _person() -> Optional[models.Person]:
    return current_user.Person if current_user.is_authenticated else None


# --- permissions ------------------------------------------------------------


def is_stock(template: models.Template) -> bool:
    """Whether a template is a stock template, shared with every institution."""
    return template.institution_id is None


def can_view(template: models.Template) -> bool:
    """
    Whether the current user may see and use a template: anyone for a stock
    template, Active members (and Site Admins) for an institution's.

    Args:
        template: The template.

    Returns:
        True if they may.
    """
    if not current_user.is_authenticated:
        return False
    if is_stock(template):
        return True
    return services.institutions.has_institution_role(
        _person(), template.institution, models.InstitutionRole.MEMBER
    )


def can_manage(template: models.Template) -> bool:
    """
    Whether the current user may change or delete a template: Site Admins for
    stock templates; the institution's H&S Admins and Admins (and Site Admins)
    for an institution's.

    Args:
        template: The template.

    Returns:
        True if they may.
    """
    if not current_user.is_authenticated:
        return False
    if is_stock(template):
        return services.institutions.is_site_admin(current_user)
    return services.institutions.can(
        _person(), template.institution, InstitutionPermission.MANAGE_TEMPLATES
    )


def can_manage_scope(institution: Optional[models.Institution]) -> bool:
    """
    Whether the current user may create templates in a scope: an institution,
    or None for stock.

    Args:
        institution: The institution, or None for stock.

    Returns:
        True if they may.
    """
    if institution is None:
        return services.institutions.is_site_admin(current_user)
    return institution.status == models.InstitutionStatus.ACTIVE and (
        services.institutions.can(
            _person(), institution, InstitutionPermission.MANAGE_TEMPLATES
        )
    )


def is_hs_admin() -> bool:
    """
    Whether the current user manages COSHH templates anywhere: a Site Admin
    (stock templates), or an H&S Admin or Admin of any institution.

    Returns:
        True if they do.
    """
    return current_user.is_authenticated and (
        services.institutions.is_site_admin(current_user)
        or services.institutions.has_role_in_any_institution(
            current_user.Person, models.InstitutionRole.HS_ADMIN
        )
    )


def manageable_scopes() -> List[Dict]:
    """
    Where the current user may create templates, for the scope selector: stock
    (Site Admins), then their institutions in which they manage templates.

    Returns:
        [{"institutionId": id or None, "name": ...}]
    """
    scopes = []
    if services.institutions.is_site_admin(current_user):
        scopes.append({"institutionId": None, "name": "Stock (all institutions)"})
    for membership in services.institutions.institutions_for(current_user.Person):
        if can_manage_scope(membership.institution):
            scopes.append(
                {
                    "institutionId": membership.institution.id,
                    "name": membership.institution.name,
                }
            )
    return scopes


def allowed_in(template: models.Template, institution: models.Institution) -> bool:
    """
    Whether a COSHH form in an institution may use a template: a stock
    template, or one of the institution's own.

    Args:
        template: The template.
        institution: The form's institution.

    Returns:
        True if it may.
    """
    return is_stock(template) or template.institution_id == institution.id


# --- listing ----------------------------------------------------------------


def _visible_query():
    query = db.session.query(models.COSHHTemplate)
    if services.institutions.is_site_admin(current_user):
        return query
    member_of = [
        membership.institution_id
        for membership in services.institutions.institutions_for(current_user.Person)
        if membership.status == models.MembershipStatus.ACTIVE
    ]
    return query.filter(
        db.or_(
            models.COSHHTemplate.institution_id.is_(None),
            models.COSHHTemplate.institution_id.in_(member_of),
        )
    )


def template_dict(
    template: models.Template, default_for: Optional[models.Institution] = None
) -> Dict:
    """
    A template as the current user sees it: its scope, whether they manage it,
    whether it is locked, and whether it is the default of an institution.

    Args:
        template: The template.
        default_for: The institution whose default to mark, if any.

    Returns:
        The template's dict.
    """
    result = template.to_dict()
    result.update(
        {
            "institutionId": template.institution_id,
            "institutionName": (
                template.institution.name if template.institution else None
            ),
            "isStock": is_stock(template),
            "canManage": can_manage(template),
            "isLocked": is_locked(template),
            "isDefault": bool(
                default_for is not None
                and default_for.default_coshh_template_id == template.id
            ),
        }
    )
    return result


def list_coshh_templates_as_dict(
    institution: Optional[models.Institution] = None,
) -> List[Dict]:
    """
    The COSHH templates the current user may use: stock templates and those of
    their institutions (Site Admins see every one).

    Args:
        institution: If given, list only the templates a form in this
            institution may use, and mark its default.

    Returns:
        The templates' dicts, stock first, then by name.
    """
    templates = _visible_query().all()
    if institution is not None:
        templates = [t for t in templates if allowed_in(t, institution)]
    templates.sort(key=lambda t: (not is_stock(t), t.name.lower()))
    return [template_dict(t, default_for=institution) for t in templates]


def get_coshh_template_by_id(template_id: int) -> Optional[models.COSHHTemplate]:
    """
    Get COSHHTemplate by template id
    Args:
        template_id: str, the template id

    Returns:
        models.COSHHTemplate, or None if there is no COSHH template with that id
    """
    return db.session.get(models.COSHHTemplate, template_id)


# --- creating and copying ---------------------------------------------------


def create_new_coshh_template(
    name: str,
    description: str,
    institution: Optional[models.Institution],
    source: Optional[models.COSHHTemplate] = None,
) -> Dict:
    """
    Creates a COSHH template in a scope, optionally copying the sections,
    fields and options of another template the user can see.

    Args:
        name: The template's name.
        description: Its description.
        institution: The institution it belongs to, or None for a stock template.
        source: A template to copy the structure of, if any.

    Returns:
        The new template's dict.

    Raises:
        TemplateActionError: if the user may not create templates there, or
            may not see the source.
    """
    if not can_manage_scope(institution):
        raise TemplateActionError(
            "You can't create templates there."
            if institution is not None
            else "Only Site Admins can create stock templates.",
            403,
        )
    if source is not None and not can_view(source):
        raise TemplateActionError("The template to import wasn't found.", 404)

    new_template = models.COSHHTemplate(
        name=name,
        description=description,
        time_of_creation=_now(),
        creator_id=current_user.id,
        institution_id=institution.id if institution is not None else None,
    )
    db.session.add(new_template)
    if source is not None:
        _copy_structure(source, new_template)
    db.session.commit()
    return template_dict(new_template)


def _copy_structure(source: models.COSHHTemplate, target: models.COSHHTemplate):
    """Deep-copies a template's sections, fields and select options."""
    for section in sorted(source.sections, key=lambda s: (s.sort_order or 0, s.id)):
        new_section = models.Section(
            name=section.name, sort_order=section.sort_order, template=target
        )
        for field in sorted(section.fields, key=lambda f: (f.sort_order or 0, f.id)):
            new_field = models.Field(
                name=field.name,
                sort_order=field.sort_order,
                mandatory=field.mandatory,
                input_type_id=field.input_type_id,
                section=new_section,
            )
            for option in field.select_field_options:
                db.session.add(
                    models.SelectFieldOptions(name=option.name, field=new_field)
                )
            db.session.add(new_field)
        db.session.add(new_section)


# --- the edit lock ----------------------------------------------------------


def is_locked(template: models.Template) -> bool:
    """
    Whether a template's sections and fields are locked because COSHH forms
    use it. Its name and description can still change.

    Args:
        template: The template.

    Returns:
        True if it is in use.
    """
    return len(template.template_instances) > 0


def require_unlocked(template: models.Template) -> None:
    """
    Refuses structural edits to a template in use.

    Args:
        template: The template.

    Raises:
        TemplateActionError: (409) if forms use it.
    """
    if is_locked(template):
        count = len(template.template_instances)
        raise TemplateActionError(
            f"This template is used by {count} COSHH form"
            f"{'' if count == 1 else 's'}, so its sections and fields can't "
            "change. Import it into a new template to make a new version.",
            409,
        )


# --- institution defaults ---------------------------------------------------


def set_institution_default(
    institution: models.Institution, template: Optional[models.Template]
) -> None:
    """
    Sets (or with None clears) the COSHH template an institution's forms start
    from. Its template managers may set a stock template or one of its own.

    Args:
        institution: The institution.
        template: The template, or None.

    Raises:
        TemplateActionError: if they may not, or the template doesn't fit.
    """
    if not can_manage_scope(institution):
        raise TemplateActionError("You do not have permission to do this.", 403)
    if template is not None:
        if not isinstance(template, models.COSHHTemplate) or not can_view(template):
            raise TemplateActionError("That template wasn't found.", 404)
        if not allowed_in(template, institution):
            raise TemplateActionError(
                "Choose a stock template or one of this institution's own."
            )
    institution.default_coshh_template_id = template.id if template else None
    institution.updated_at = datetime.now()
    db.session.commit()

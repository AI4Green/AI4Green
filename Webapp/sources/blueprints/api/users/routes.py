from typing import Any, Dict

from flask_login import current_user, login_required
from sources import services
from sources.auxiliary import get_user_workgroups

from . import users_api_bp


@users_api_bp.route("/me", methods=["GET"])
@login_required
def me() -> Dict[str, Any]:
    """
    The current user's details, site role, institutions and front-end permissions.

    COSHH templates are managed by H&S admins only. Workup templates are managed by
    workbook members, so they need no global permission here. Each institution
    carries the user's permissions in it (services.institutions.permissions_in).
    """
    person = current_user.Person
    site_admin = services.institutions.is_site_admin(current_user)
    permissions = ["ViewCoshhTemplates", "RequestInstitution"]
    if site_admin:
        permissions.extend(["ViewAdminDashboard", "ManageInstitutions"])
    if services.templates.is_hs_admin():
        permissions.extend(
            [
                "CreateCoshhTemplates",
                "EditCoshhTemplates",
                "DeleteCoshhTemplates",
            ]
        )
    return {
        "fullName": current_user.fullname,
        "userName": current_user.username,
        "email": current_user.email,
        # site-wide role name (a SiteRole value)
        "siteRole": current_user.Role.name if current_user.Role is not None else None,
        "permissions": permissions,
        "institutions": [
            {
                "id": membership.institution.id,
                "name": membership.institution.name,
                "isDefault": membership.institution.is_default,
                "institutionStatus": membership.institution.status.value,
                "role": membership.role.value,
                "status": membership.status.value,
                "permissions": services.institutions.permissions_in(
                    person, membership.institution
                ),
            }
            for membership in services.institutions.institutions_for(person)
        ],
        "workgroups": [
            {"id": workgroup.id, "name": workgroup.name}
            for workgroup in get_user_workgroups()
        ],
    }

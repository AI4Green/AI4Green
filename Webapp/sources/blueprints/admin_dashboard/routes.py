from flask import Response, flash, redirect, render_template, url_for
from flask_login import current_user, login_required
from sources import models, services
from sources.auxiliary import get_notification_number, get_workgroups
from sources.decorators import site_admin_required
from sources.extensions import db
from sources.services.institutions import InstitutionActionError

from . import admin_dashboard_bp


@admin_dashboard_bp.route("/admin_dashboard", methods=["GET", "POST"])
@admin_dashboard_bp.route(
    "/admin_dashboard/<request_institution>/<request_name>/<decision>",
    methods=["GET", "POST"],
)
@login_required
@site_admin_required
@admin_dashboard_bp.doc(
    security="sessionAuth",
    description="Requires login and admin user role.",
)
def admin_dashboard(
    request_institution: str = None, request_name: str = None, decision: str = None
) -> Response:
    """These routes display all active requests from database and perform the actions on approval/denial"""
    workgroups = get_workgroups()
    notification_number = get_notification_number()

    # if admin responds to a new workgroup request this block of code will process it and flash a message to the admin
    if request_institution:
        new_workgroup_request_message = handle_new_workgroup_request(
            request_institution, request_name, decision, current_user.Person
        )
        flash(new_workgroup_request_message)

    # get data to populate the admin dashboard
    compound_data_error_reports = services.compound.get_compound_data_error_reports()
    reaction_count = services.reaction.count()
    compound_count = services.compound.count()
    # other institutions' Admins decide their own workgroup requests
    default_institution = services.institutions.get_default_institution()
    new_workgroup_requests = services.workgroup_requests.pending_requests(
        default_institution
    )
    pending_institutions = services.institutions.search(
        "", models.InstitutionStatus.PENDING
    )
    all_users = services.user.list_all()
    all_workgroups = services.workgroup.list_all()
    all_workbooks = services.workbook.list_all()
    all_solvent_surfers = services.PCA_graph.list_all()
    all_retrosynthesis = (
        services.retrosynthesis.predictive_chemistry.saved_retrosyntheses.list_all()
    )
    recent_reactions = services.reaction.list_recent()
    controlled_substance_usage = services.controlled_substances.list_all()

    return render_template(
        "general/admin_dashboard.html",
        workgroups=workgroups,
        compound_data_error_reports=compound_data_error_reports,
        number_compounds_in_db=compound_count,
        number_reactions_in_db=reaction_count,
        number_surfers_in_db=len(all_solvent_surfers),
        new_workgroup_requests=new_workgroup_requests,
        pending_institutions=pending_institutions,
        notification_number=notification_number,
        users=all_users,
        wgs=all_workgroups,
        workbooks=all_workbooks,
        recent_reactions=recent_reactions,
        all_solvent_surfers=all_solvent_surfers,
        all_retrosynthesis=all_retrosynthesis,
        controlled_substance_usage=controlled_substance_usage,
    )


@admin_dashboard_bp.route("/admin_delete_user/<user_id>", methods=["GET", "POST"])
@login_required
@site_admin_required
@admin_dashboard_bp.doc(
    security="sessionAuth",
    description="Requires login and admin user role.",
)
def delete_user(user_id=None):
    user = services.user.from_id(user_id)

    if user:
        person = services.person.from_id(user.person)

        is_PI = person.workgroup_principal_investigator.first()
        is_SR = person.workgroup_senior_researcher.first()
        is_SM = person.workgroup_standard_member.first()

        if not is_PI and not is_SR and not is_SM:
            db.session.delete(user)
            db.session.delete(person)
            db.session.commit()
            flash("User deleted!")

        else:
            flash(
                "This user is a member of a workgroup and cannot be deleted at this time."
            )

    return redirect(url_for("admin_dashboard.admin_dashboard"))


def handle_new_workgroup_request(
    request_institution: str, request_name: str, decision: str, actor: models.Person
) -> str:
    """
    Processes a Site Admin's decision on a new workgroup request: approving
    lets the workgroup be used, denying deletes it.

    Args:
        request_institution - the name of the institution that the workgroup will be a part of
        request_name - the name of the new workgroup being requested
        decision - "approve" or "deny", from the button the admin clicked
        actor - the Site Admin deciding

    Returns:
        message - to be flashed to admin to give feedback on the decision.

    """
    new_workgroup_request = (
        db.session.query(models.WorkGroupRequest)
        .join(models.Institution)
        .filter(models.Institution.name == request_institution)
        .filter(models.WorkGroupRequest.name == request_name)
        .first()
    )
    if new_workgroup_request is None:
        return "This request could not be found"
    if new_workgroup_request.status == "inactive":
        return "This request has already been considered"
    if decision not in ("approve", "deny"):
        return "This request has not yet been considered"
    try:
        services.workgroup_requests.decide_request(
            new_workgroup_request, decision == "approve", actor
        )
    except InstitutionActionError as error:
        return error.message
    if decision == "deny":
        return "This request has been denied and workgroup removed"
    return "This request has been approved"

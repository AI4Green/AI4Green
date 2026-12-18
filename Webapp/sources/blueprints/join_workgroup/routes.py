from datetime import datetime

from flask import Response, flash, redirect, url_for
from flask_login import current_user, login_required
from sources import models, services
from sources.auxiliary import (
    make_objects_inactive,
    security_member_workgroup,
    workgroup_dict,
)
from sources.extensions import db

from . import join_workgroup_bp


@join_workgroup_bp.route("/join_workgroup/<int:workgroup_id>", methods=["GET", "POST"])
@login_required
@join_workgroup_bp.doc(security="sessionAuth")
def join_workgroup(workgroup_id: int) -> Response:
    """
    Sends a notification to the principal investigator of the workgroup to request membership.
    Args:
        workgroup_id: The id of the workgroup to join

    Returns:
        flask.Response: A redirect to the home page with a message indicating whether the request was successful.

    """
    wg = services.workgroup.from_id(workgroup_id)
    if wg is not None and security_member_workgroup(wg):
        flash("You are already a member of this workgroup!")
        return redirect(url_for("main.index"))

    # find person
    person = (
        db.session.query(models.Person)
        .join(models.User)
        .filter(models.User.email == current_user.email)
        .first()
    )

    if wg is None:
        flash("This Workgroup does not exist.")
        return redirect(url_for("main.index"))
    workgroup = wg.name
    # find all the PIs for the workgroup
    pis = wg.principal_investigator
    refusal = services.workgroup_requests.join_refusal(person, wg)
    if refusal:
        flash(refusal)
        return redirect(url_for("main.index"))

    # check to see if there is already an active request to join this workgroup from this user
    duplicates = (
        db.session.query(models.WGStatusRequest)
        .join(models.Person, models.WGStatusRequest.person == models.Person.id)
        .join(models.User)
        .filter(models.User.email == current_user.email)
        .join(models.WorkGroup)
        .filter(models.WorkGroup.id == wg.id)
        .filter(models.WGStatusRequest.status == "active")
        .all()
    )
    if duplicates:
        flash(
            "You have already submitted a membership request for this workgroup. You will receive a notification "
            "when your request has been considered."
        )
        return redirect(url_for("main.index"))
    for pi in pis:
        notification = models.Notification(
            person=pi.id,
            type="New Workgroup Membership Request",
            info="You have a new request for a member to join Workgroup, "
            + workgroup
            + ", of which you are Principal Investigator.",
            time=datetime.now(),
            status="active",
            workgroup_id=wg.id,
            wb="",
            wg_request="",
        )
        services.email_services.send_notification(pi)
        db.session.add(notification)
        db.session.commit()  # Have to commit to get the id for notification
        wg_request = models.WGStatusRequest(
            principal_investigator=pi.id,
            person=person.id,
            wg=wg.id,
            current_role="Non-Member",
            new_role="Standard Member",
            time=datetime.now(),
            status="active",
            notification=notification.id,
        )
        db.session.add(wg_request)
    db.session.commit()
    flash(
        "Your membership has been requested. You will receive a notification when your request has been considered."
    )
    return redirect(url_for("main.index"))


@join_workgroup_bp.route(
    "/join_workgroup_response/<notification>/<decision>", methods=["GET", "POST"]
)
@login_required
def join_workgroup_response(notification=None, decision=None):
    """
    Accept or reject a request by a user to join the workgroup
    Args:
        notification: The notification being responded to
        decision: The decision to accept or reject the request

    Returns:
        flask.Response: A redirect to the home page with a message indicating whether the request was successful.
    """
    if notification:
        person = services.person.from_current_user_email()
        notification = (
            db.session.query(models.Notification)
            .filter(models.Notification.id == notification)
            .filter(models.Notification.person == person.id)
            .first()
        )
        workgroup = notification.workgroup if notification else None
        if workgroup is None:
            flash("This invitation is no longer valid.")
            return redirect(url_for("main.index"))

        make_objects_inactive([notification])

        wg_request = (
            db.session.query(models.WGStatusRequest)
            .join(models.Person, models.WGStatusRequest.person == models.Person.id)
            .filter(models.WGStatusRequest.notification == notification.id)
            .join(models.User)
            .filter(models.User.email == current_user.email)
            .join(models.WorkGroup)
            .filter(models.WorkGroup.id == workgroup.id)
            .first()
        )
        if wg_request is None:
            db.session.rollback()
            flash("This invitation is no longer valid.")
            return redirect(url_for("main.index"))
        make_objects_inactive([wg_request])

        if decision == "accept":
            refusal = services.workgroup_requests.join_refusal(person, workgroup)
            if refusal:
                # keep the invitation open so they can accept once they've joined
                db.session.rollback()
                flash(refusal)
                return redirect(url_for("main.index"))

            user_type = wg_request.new_role

            getattr(person, workgroup_dict[user_type]["person_to_wg_attr"]).add(
                workgroup
            )

            # record role change
            message = services.data_access_history.DataAccessMessage(
                person.user.fullname,
                person.user.email,
                workgroup.id,
                old_role="No Access",
                new_role=workgroup_dict[user_type]["display_string"],
                date=datetime.now().strftime("%Y-%m-%d"),
            )
            services.data_access_history.send_message(message)

            flash(
                f"You have been successfully added to the Workgroup: {workgroup.name}"
            )

        else:
            flash(f"You have not been added to the Workgroup: {workgroup.name}")

        db.session.commit()

        return redirect(url_for("main.index"))

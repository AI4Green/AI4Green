from flask import Response, render_template
from flask_login import login_required
from flask_wtf import FlaskForm
from sources.auxiliary import (
    get_notification_number,
    get_user_workgroups,
    get_workbooks,
)
from wtforms import SelectField, SubmitField

from . import workgroup_membership_summary_bp


class SelectWorkgroupForm(FlaskForm):
    workgroups = SelectField("Workgroup")
    submit = SubmitField("Find Workbooks")


@workgroup_membership_summary_bp.route(
    "/workgroup_membership_summary", methods=["GET", "POST"]
)
@login_required
@workgroup_membership_summary_bp.doc(security="sessionAuth")
def workgroup_membership_summary() -> Response:
    """
    Workgroup membership summary page, all the workgroups the user belongs to and can find the workbooks
    in each workgroup they are a member of.

    Returns:
        flask.Response: renders the workgroup membership summary page
    """
    workgroups = {str(workgroup.id): workgroup for workgroup in get_user_workgroups()}
    # create the form
    form = SelectWorkgroupForm()
    form.workgroups.choices = [
        (workgroup_id, workgroup.name) for workgroup_id, workgroup in workgroups.items()
    ] or [("", "-select-")]
    # on valid submit
    selected = workgroups.get(form.workgroups.data)
    if form.validate_on_submit() and selected is not None:
        workbooks = get_workbooks(selected)
        if not workbooks:
            workbooks.append("You are not a member of any workbooks in this workgroup")
        return render_template(
            "work_structures/workgroup_membership_summary.html",
            form=form,
            workgroup=selected.name,
            workbooks=workbooks,
        )
    return render_template(
        "work_structures/workgroup_membership_summary.html",
        form=form,
    )

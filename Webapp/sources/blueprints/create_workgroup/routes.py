from flask import Response, flash, redirect, render_template, request, url_for
from flask_login import current_user, login_required
from flask_wtf import FlaskForm
from sources import services
from sources.auxiliary import get_workgroups
from sources.services.institutions import InstitutionActionError
from wtforms import SelectField, StringField, SubmitField, TextAreaField
from wtforms.validators import Length

from . import create_workgroup_bp


class CreateWorkgroupForm(FlaskForm):
    institution = SelectField("Institution", coerce=int)
    workgroup = StringField("Workgroup", validators=[Length(min=4, max=320)])
    info = TextAreaField(
        "Further Information",
        render_kw={
            "placeholder": "I am a Principal Investigator researching...",
            "rows": "4",
            "cols": "50",
        },
    )
    submit = SubmitField("Create Workgroup", render_kw={"class": "btn btn-primary"})


@create_workgroup_bp.route("/create_workgroup", methods=["GET", "POST"])
@login_required
@create_workgroup_bp.doc(security="sessionAuth")
def create_workgroup() -> Response:
    """
    Requests a workgroup in one of the user's institutions, with the user as
    its principal investigator. ?institution=<id> preselects the institution.
    The institution's Admins (Site Admins for the Default Institution) approve
    it.

    Returns:
        flask.Response: The rendered template for creating a workgroup
        or a redirect to the home page with a success message
    """
    person = current_user.Person
    institutions = services.workgroup_requests.institutions_to_request_in(person)
    # the Default Institution unless ?institution= (or the form) says otherwise
    form = CreateWorkgroupForm(
        institution=request.args.get("institution", type=int)
        or services.institutions.get_default_institution().id
    )
    form.institution.choices = [
        (institution.id, institution.name) for institution in institutions
    ]

    if request.method == "POST" and form.validate_on_submit():
        institution = next(
            (i for i in institutions if i.id == form.institution.data), None
        )
        try:
            if institution is None:
                raise InstitutionActionError(
                    "Please choose an institution you are a member of."
                )
            services.workgroup_requests.request_workgroup(
                person, institution, form.workgroup.data, form.info.data
            )
        except InstitutionActionError as error:
            flash(error.message)
        else:
            approvers = (
                "a Site Admin"
                if institution.is_default
                else f"an Admin of {institution.name}"
            )
            flash(
                "Your Workgroup has been created. It will show as under moderation "
                f"until it has been approved by {approvers}. You will receive a "
                "notification when your request has been approved."
            )
            return redirect(url_for("main.index"))
    return render_template(
        "work_structures/create_workgroup.html",
        form=form,
        workgroups=get_workgroups(),
    )

import re
from typing import Any, List, Mapping, Optional

from flask import abort
from sources import models, services
from sources.extensions import db
from sqlalchemy import func


def list_all() -> List[models.WorkGroup]:
    """
    Gets a list of all workgroups in the database

    Returns:
         List of all workgroups
    """
    return db.session.query(models.WorkGroup).all()


def from_name(name: str) -> models.WorkGroup:
    """
    Returns the first workgroup with this name. Names are unique only within an
    institution, so the app finds workgroups by id: this is for tests and scripts.
    """
    return (
        db.session.query(models.WorkGroup).filter(models.WorkGroup.name == name).first()
    )


def from_id(id: int) -> Optional[models.WorkGroup]:
    """Returns the database workgroup object from the id"""
    return db.session.query(models.WorkGroup).filter(models.WorkGroup.id == id).first()


def get_or_404(workgroup_id: int) -> models.WorkGroup:
    """
    Returns the workgroup with the given id, or aborts with 404 if there is none.

    Args:
        workgroup_id: the workgroup's id

    Returns:
        The workgroup.
    """
    workgroup = from_id(workgroup_id)
    if workgroup is None:
        abort(404)
    return workgroup


def matches(workgroup: models.WorkGroup):
    """The filter that selects the given workgroup."""
    return models.WorkGroup.id == workgroup.id


def from_request(data: Mapping[str, Any]) -> Optional[models.WorkGroup]:
    """
    The workgroup that request data (request.form, request.args or request.json)
    names by its workgroup_id.

    Args:
        data: the request data

    Returns:
        The workgroup, or None if the data names none or no workgroup matches.
    """
    if data is None:
        return None
    workgroup_id = data.get("workgroup_id")
    if workgroup_id in (None, ""):
        return None
    try:
        return from_id(int(workgroup_id))
    except (TypeError, ValueError):
        return None


def get_workgroup_pi(workgroup: models.WorkGroup) -> List[models.User]:
    """
    Gets a list of all Principal Investigator users for the specified workgroup
    Args:
        workgroup: the workgroup to search

    Returns:
        models.User, list of Users that are Principal Investigators for the specified workgroup
    """

    return (
        db.session.query(models.User)
        .join(models.Person)
        .join(models.t_Person_WorkGroup)
        .join(models.WorkGroup)
        .filter(matches(workgroup))
        .all()
    )


def get_workgroup_sr(workgroup: models.WorkGroup) -> List[models.User]:
    """
    Gets a list of all Senior Researcher users for the specified workgroup
    Args:
        workgroup: the workgroup to search

    Returns:
        models.User, list of Users that are Senior Researchers for the specified workgroup
    """

    return (
        db.session.query(models.User)
        .join(models.Person)
        .join(models.t_Person_WorkGroup_2)
        .join(models.WorkGroup)
        .filter(matches(workgroup))
        .all()
    )


def get_workgroup_sm(workgroup: models.WorkGroup) -> List[models.User]:
    """
    Gets a list of all Standard Member users for the specified workgroup
    Args:
        workgroup: the workgroup to search

    Returns:
        models.User, list of Users that are Standard Members for the specified workgroup
    """

    return (
        db.session.query(models.User)
        .join(models.Person)
        .join(models.t_Person_WorkGroup_3)
        .join(models.WorkGroup)
        .filter(matches(workgroup))
        .all()
    )


def get_user_type(workgroup: models.WorkGroup, user: models.User) -> Optional[str]:
    """
    Returns the user type of the current user in the specified workgroup
    Args:
        workgroup: the workgroup to search
        user: models.User, the user for which to check membership

    Returns:
        user_type: str, user membership type in specified workgroup or None if user is not in workgroup
    """
    user_type = None

    pi_list = get_workgroup_pi(workgroup)
    if user.email in [user.email for user in pi_list]:
        user_type = "principal_investigator"

    sr_list = get_workgroup_sr(workgroup)
    if user.email in [user.email for user in sr_list]:
        user_type = "senior_researcher"

    sm_list = get_workgroup_sm(workgroup)
    if user.email in [user.email for user in sm_list]:
        user_type = "standard_member"

    return user_type


def verify_wg_name(workgroup: models.WorkGroup, new_name: str) -> str:
    """
    Verifies a new name for a workgroup is unique within its institution, and
    contains only alphanumeric characters, spaces and dashes. Names are compared
    ignoring case, spaces and dashes.
    Args:
            workgroup: the workgroup being renamed
            new_name: str, the user input name which requires verification
    Returns:
            name: str, if passes all checks, the name is returned for use
            feedback: str, if check is flagged, feedback is returned with info
    """
    feedback = None
    normalised = services.utils.remove_spaces_and_dashes(new_name).lower()
    stored = func.lower(
        func.replace(func.replace(models.WorkGroup.name, " ", ""), "-", "")
    )
    duplicates = (
        db.session.query(models.WorkGroup)
        .filter(
            models.WorkGroup.institution == workgroup.institution,
            models.WorkGroup.id != workgroup.id,
            stored == normalised,
        )
        .first()
    )
    if duplicates:
        feedback = "Workgroup name already exists"

    elif re.search(
        r"[^a-zA-Z0-9- ]", new_name
    ):  # checks for any non-alphanumeric characters in string.
        feedback = "Error: Name contains invalid symbols."

    return feedback if feedback else new_name


def list_all_members(workgroup: models.WorkGroup) -> List[models.Person]:
    """
    Lists all members of a given workgroup by compiling data from three categories: senior researchers,
    standard members, and the principal investigator.
    Args:
        workgroup: models.WorkGroup, the workgroup from which members will be listed.
    Returns:
        List[models.Person], a list of all persons associated with the workgroup.
    """
    senior_researchers = get_workgroup_sr(workgroup)
    standard_members = get_workgroup_sm(workgroup)
    principal_investigator = get_workgroup_pi(workgroup)
    all_users = senior_researchers + standard_members + principal_investigator
    all_persons = [services.person.from_id(x.person) for x in all_users]

    return all_persons

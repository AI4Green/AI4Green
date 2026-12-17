from typing import List, Optional

from flask_login import current_user
from sources import models, services
from sources.extensions import db


def list_all() -> List[models.WorkBook]:
    """
    Gets a list of all workbooks. Used in admin dashboard.

    Returns:
         List of all workbooks
    """
    return (db.session.query(models.WorkBook)).all()


def get(primary_key: int) -> models.WorkBook:
    """
    Gets the workbook object from the primary key

    Args:
        primary_key: the integer id

    Returns:
        the workbook with the specified primary key
    """
    return (
        db.session.query(models.WorkBook)
        .filter(models.WorkBook.id == primary_key)
        .first()
    )


def get_workbooks_from_user_group_combination(
    workgroup: "services.workgroup.WorkGroupRef",
) -> List[models.WorkBook]:
    """
    gets list of workbook objects from user and workbook

    Args:
        workgroup: the workgroup to search, or its name
        user: flask_login.current_user, current user to retrieve workbooks for

    Returns:
        list of workbook objects for the specified user/workbook combination
    """
    return (
        db.session.query(models.WorkBook)
        .join(models.WorkGroup)
        .filter(services.workgroup.matches(workgroup))
        .join(models.t_Person_WorkBook)
        .join(models.Person)
        .join(models.User)
        .filter(models.User.email == current_user.email)
        .all()
    )


def get_workbook_from_group_book_name_combination(
    workgroup_name: "services.workgroup.WorkGroupRef", workbook_name: str
) -> Optional[models.WorkBook]:
    """
    Gets the workbook object from the workbook name and the workgroup it belongs to.
    Args:
        workgroup_name: the workgroup that the workbook belongs to, or its name
        workbook_name: the name of the workbook that we are looking for

    Returns:
        The workbook which matches the name and group combination
    """

    return (
        db.session.query(models.WorkBook)
        .filter(models.WorkBook.name == workbook_name)
        .join(models.WorkGroup)
        .filter(services.workgroup.matches(workgroup_name))
        .first()
    )


def get_newest_reaction_in_workbooks(
    workbooks: List[models.WorkBook],
) -> models.Reaction:
    """
    Finds the most recent reaction in specified workbooks.
    Args:
        workbooks: list, contains models.Workbook to search from.

    Returns:
        models.Reaction, most recent reaction in workbook
    """

    return (
        db.session.query(models.Reaction)
        .join(models.WorkBook)
        .filter(models.Reaction.workbooks.in_([x.id for x in workbooks]))
        .order_by(models.Reaction.time_of_creation.desc())
        .first()
    )


def workbooks_from_workgroup(
    workgroup_name: "services.workgroup.WorkGroupRef",
) -> List[models.WorkBook]:
    """
    Get a list of workbooks for a given workgroup, for the current user.

    Args:
        workgroup_name: the workgroup, or its name

    Returns:
        List of workbooks
    """
    workbooks = (
        db.session.query(models.WorkBook)
        .join(models.WorkGroup)
        .join(models.t_Person_WorkBook)
        .join(models.Person)
        .join(models.User)
        .filter(services.workgroup.matches(workgroup_name))
        .filter(models.User.email == current_user.email)
        .all()
    )
    return [x for x in workbooks if current_user.Person in x.users]


def add_compound_to_recent_list(
    workbook: models.WorkBook, compound: models.Compound, max_length: int = 100
):
    """Adds a compound to the recent compound list"""
    if compound not in workbook.recent_compounds:
        workbook.recent_compounds.append(compound)
    if len(workbook.recent_compounds) > max_length:
        oldest_compound = workbook.recent_compounds[0]
        workbook.recent_compounds.remove(oldest_compound)
    db.session.commit()


def is_member(workbook: models.WorkBook) -> bool:
    """
    Whether the current user is a member of the workbook.

    Args:
        workbook: The workbook to check.

    Returns:
        True if the current user is one of the workbook's users.
    """
    return current_user.is_authenticated and any(
        person.user is not None and person.user.id == current_user.id
        for person in workbook.users
    )

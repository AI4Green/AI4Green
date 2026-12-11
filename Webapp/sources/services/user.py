from datetime import datetime
from typing import List

from flask_login import current_user
from sources import models, services
from sources.extensions import db
from sqlalchemy import func


def list_all() -> List[models.User]:
    """
    Gets a list of all users in the database

    Returns:
         List of all users
    """
    return (
        db.session.query(models.User)
        .order_by(models.User.time_of_creation.desc())
        .all()
    )


def add(
    username: str, email: str, fullname: str, password_data: str, person: models.Person
):
    """
    Adds a user for a person, who joins the Default Institution.

    Args:
        username: Their username.
        email: Their email address.
        fullname: Their full name.
        password_data: Their password, to be hashed.
        person: Their Person.
    """
    models.User.create(
        username=username,
        email=email,
        fullname=fullname,
        Person=person,
        password_hash=models.User.set_password(password_data),
        privacy_policy_accepted_on=datetime.now(),
    )
    services.institutions.join_default_institution(person)


def from_id(user_id: int) -> models.User:
    """
    Gets user from User id
    Args:
        user_id: id of user to search for

    Returns:
        models.User with matching id
    """

    return db.session.query(models.User).filter(models.User.id == user_id).first()


def from_email(user_email: str) -> models.User:
    """
    Gets user from User email
    Args:
        user_email: email of user to search for

    Returns:
        models.User with matching email
    """
    return (
        db.session.query(models.User)
        .filter(func.lower(models.User.email) == user_email.lower())
        .first()
    )

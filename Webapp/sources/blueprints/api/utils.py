"""Helpers shared by the JSON API blueprints."""

from typing import Callable, TypeVar

from apiflask import abort
from flask import current_app, request

View = TypeVar("View", bound=Callable)

WRITE_METHODS = ("POST", "PUT", "PATCH")


def accepts_form_data(view: View) -> View:
    """
    Marks a write route that takes a multipart form (a file upload) instead of JSON,
    so require_json_writes lets it through. Put it directly above the view function.
    A route marked this way must protect itself from cross-site form posts another
    way (e.g. a custom header, which a form can't send).

    Args:
        view: The view function.

    Returns:
        The same view function.
    """
    view.accepts_form_data = True
    return view


def require_json_writes() -> None:
    """
    Refuses API writes that aren't JSON, unless the route is marked with
    accepts_form_data. This is what protects the write routes from cross-site form
    posts, as app-wide CSRF tokens are disabled for the API: a form can't send JSON.
    Registered as a before_request handler on the master API blueprint.
    """
    if request.method not in WRITE_METHODS or request.is_json:
        return
    view = current_app.view_functions.get(request.endpoint)
    if not getattr(view, "accepts_form_data", False):
        abort(415, "Send the request as JSON.")

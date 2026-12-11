from functools import wraps
from typing import Any, Callable, Optional, Union

from apiflask import abort
from flask import Response, flash, redirect, request, url_for
from flask_login import current_user
from sources import models, services
from sources.auxiliary import get_workbooks, get_workgroups


def _get_from_request(
    input_value: Union[str, None], search_str: str
) -> Union[str, None]:
    """
    Used for decorators. Searches request.args or request.form for search_str. If that value exists in the request it is returned, else the
    input_value is returned
    Args:
        input_value: Value for variable from decorator function to return if request returns None
        search_str: Variable name to search in request (either workbook or workgroup)

    Returns:
        request.args.get(search_str) or request.form.get(search_str) if either is not None else input_value
    """
    if search_str in request.args:
        return request.args.get(search_str)
    elif search_str in request.form.keys():
        return request.form.get(search_str)
    else:
        return input_value


def _is_demo() -> bool:
    """
    Checks whether demo or tutorial mode is active

    Returns:
        Bool: True if demo or tutorial is active else False

    """
    if request.form.get("demo") == "demo" or request.form.get("tutorial") == "yes":
        return True
    if request.args.get("demo") is None and request.args.get("tutorial") is None:
        return False
    return True


def principal_investigator_required(
    f: Callable[..., Response]
) -> Callable[..., Response]:
    """
        Decorates function f to check whether user is a Principal Investigator in the workgroup,
        and redirects to homepage if they are not.

        The workgroup to search is passed either through a URL variable (eg: url/<workgroup>/...) or extracted from a
        request using the _get_from_request function.

        NOTE: redirect may fail if f returns json to front end

    Returns:
        redirect to home if user is not PI else f
    """

    @wraps(f)
    def decorated_function(*args: Any, **kwargs: Any):
        workgroup = _get_from_request(kwargs.get("workgroup"), "workgroup")
        if (
            services.workgroup.get_user_type(workgroup, current_user)
            != "principal_investigator"
        ):
            flash("You do not have permission to view this page")
            return redirect(url_for("main.index"))
        kwargs["workgroup"] = workgroup
        return f(*args, **kwargs)

    return decorated_function


def principal_investigator_or_senior_researcher_required(
    f: Callable[..., Response]
) -> Callable[..., Response]:
    """
    Decorates function f to check whether user is a Principal Investigator or Senior Researcher in the workgroup,
    and redirects to homepage if they are not.

    The workgroup to search is passed either through a URL variable (eg: url/<workgroup>/...) or extracted from a
    request using the _get_from_request function.

    NOTE: redirect may fail if f returns json to front end

    Returns:
        redirect to home if user is not PI or SR else f
    """

    @wraps(f)
    def decorated_function(*args: Any, **kwargs: Any):
        workgroup = _get_from_request(kwargs.get("workgroup"), "workgroup")
        if services.workgroup.get_user_type(workgroup, current_user) not in [
            "principal_investigator",
            "senior_researcher",
        ]:
            flash("You do not have permission to view this page")
            return redirect(url_for("main.index"))
        kwargs["workgroup"] = workgroup
        return f(*args, **kwargs)

    return decorated_function


def workgroup_member_required(f: Callable[..., Response]) -> Callable[..., Response]:
    """
        Decorates function f to check whether user is member of the workgroup, and redirects to homepage if they are
        not.

        The workgroup to search is passed either through a URL variable (eg: url/<workgroup>/...) or extracted from a
        request using the _get_from_request function.

        NOTE: redirect may fail if f returns json to front end

    Returns:
        redirect to home if user is not in workgroup else f
    """

    @wraps(f)
    def decorated_function(*args: Any, **kwargs: Any):
        workgroup = _get_from_request(kwargs["workgroup"], "workgroup")
        if workgroup not in get_workgroups():
            flash("You do not have permission to view this page")
            return redirect(url_for("main.index"))
        kwargs["workgroup"] = workgroup
        return f(*args, **kwargs)

    return decorated_function


def workbook_member_required(f: Callable[..., Response]) -> Callable[..., Response]:
    """
        Decorates function f to check whether user is a member of the workbook,
        and redirects to homepage if they are not.

        The workgroup to search is passed either through a URL variable (eg: url/<workgroup>/...) or extracted from a
        request using the _get_from_request function.

        NOTE: redirect may fail if f returns json to front end

    Returns:
        redirect to home if user is not in workbook else f
    """

    @wraps(f)
    def decorated_function(*args: Any, **kwargs: Any):
        if not _is_demo():
            workgroup = _get_from_request(kwargs.get("workgroup"), "workgroup")
            workbook = _get_from_request(kwargs.get("workbook"), "workbook")
            if workbook not in get_workbooks(workgroup):
                flash("You do not have permission to view this page")
                return redirect((url_for("main.index")))
            kwargs["workgroup"] = workgroup
            kwargs["workbook"] = workbook
        return f(*args, **kwargs)

    return decorated_function


def site_admin_required(f: Callable[..., Response]) -> Callable[..., Response]:
    """
    Decorates a page route so only Site Admins can open it; anyone else is
    redirected to the homepage.

    Returns:
        f, wrapped.
    """

    @wraps(f)
    def decorated_function(*args: Any, **kwargs: Any):
        if not services.institutions.is_site_admin(current_user):
            flash("You do not have permission to view this page")
            return redirect(url_for("main.index"))
        return f(*args, **kwargs)

    return decorated_function


def hs_admin_required(f: Callable[..., Response]) -> Callable[..., Response]:
    """
        Decorates function f to check whether user is an H&S admin
        and redirects to homepage if they are not.

       The current user role is used to verify whether the user is an admin.

    Returns:
        redirect to home if user is not an admin
    """

    @wraps(f)
    def decorated_function(*args: Any, **kwargs: Any):
        if not services.templates.is_hs_admin():
            flash("You do not have permission to view this page")
            return redirect(url_for("main.index"))
        return f(*args, **kwargs)

    return decorated_function


InstitutionResolver = Callable[..., Optional[models.Institution]]


def institution_from(kwarg: str = "institution_id") -> InstitutionResolver:
    """
    An institution resolver for the institution decorators: looks the
    institution up by the id in one of the route's URL variables.

    Args:
        kwarg: The URL variable holding the institution id.

    Returns:
        A function from the route's keyword arguments to the institution, or None.
    """

    def resolve(**kwargs: Any) -> Optional[models.Institution]:
        try:
            return services.institutions.get_institution(int(kwargs[kwarg]))
        except (KeyError, TypeError, ValueError):
            return None

    return resolve


def _current_person() -> Optional[models.Person]:
    return current_user.Person if current_user.is_authenticated else None


def institution_role_required(
    min_role: models.InstitutionRole,
    institution_resolver: InstitutionResolver = institution_from(),
) -> Callable:
    """
    Decorates a page route so only people holding at least a role in an
    institution (and Site Admins) can open it; anyone else is redirected to
    the homepage.

    Args:
        min_role: The lowest acceptable role.
        institution_resolver: Finds the institution from the route's keyword
            arguments; see institution_from.

    Returns:
        The decorator.
    """

    def decorator(f: Callable[..., Response]) -> Callable[..., Response]:
        @wraps(f)
        def decorated_function(*args: Any, **kwargs: Any):
            institution = institution_resolver(**kwargs)
            if institution is None or not services.institutions.has_institution_role(
                _current_person(), institution, min_role
            ):
                flash("You do not have permission to view this page")
                return redirect(url_for("main.index"))
            return f(*args, **kwargs)

        return decorated_function

    return decorator


def _api_permission_required(is_permitted: Callable[..., bool]) -> Callable:
    """
    Builds a decorator for JSON API routes that requires a permission.

    Unlike the page decorators above, it does not flash a message and redirect,
    which a JSON client cannot follow. It aborts with a JSON error instead:
    401 if the user is not logged in, 403 if they lack the permission.

    Args:
        is_permitted: Called with the route's keyword arguments for each
            request; True if the current user may proceed. It may abort itself,
            e.g. with 404.

    Returns:
        The decorator.
    """

    def decorator(f: Callable[..., Response]) -> Callable[..., Response]:
        @wraps(f)
        def decorated_function(*args: Any, **kwargs: Any):
            if not current_user.is_authenticated:
                abort(401)
            if not is_permitted(**kwargs):
                abort(403, "You do not have permission to do this.")
            return f(*args, **kwargs)

        return decorated_function

    return decorator


def api_site_admin_required(f: Callable[..., Response]) -> Callable[..., Response]:
    """
    Decorates a JSON API route so only Site Admins can call it.

    Returns:
        f, wrapped to abort with 401 if not logged in or 403 if not a Site Admin.
    """
    return _api_permission_required(
        lambda **_: services.institutions.is_site_admin(current_user)
    )(f)


def api_hs_admin_required(f: Callable[..., Response]) -> Callable[..., Response]:
    """
    Decorates a JSON API route so only H&S Admins (of any institution) can call it.

    Returns:
        f, wrapped to abort with 401 if not logged in or 403 if not an H&S Admin.
    """
    return _api_permission_required(lambda **_: services.templates.is_hs_admin())(f)


def api_institution_role_required(
    min_role: models.InstitutionRole,
    institution_resolver: InstitutionResolver = institution_from(),
) -> Callable:
    """
    Decorates a JSON API route so only people holding at least a role in an
    institution (and Site Admins) can call it: 401 if not logged in, 404 if the
    institution doesn't exist or they can't see it, 403 if they lack the role.

    Args:
        min_role: The lowest acceptable role.
        institution_resolver: Finds the institution from the route's keyword
            arguments; see institution_from.

    Returns:
        The decorator.
    """

    def is_permitted(**kwargs: Any) -> bool:
        institution = institution_resolver(**kwargs)
        person = _current_person()
        if institution is None or not services.institutions.can_view(
            person, institution
        ):
            abort(404)
        return services.institutions.has_institution_role(person, institution, min_role)

    return _api_permission_required(is_permitted)

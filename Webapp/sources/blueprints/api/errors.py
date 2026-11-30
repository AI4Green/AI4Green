"""
The app's JSON error responses (APIFlask's error processor).

Errors keep APIFlask's shape, `{"message": ..., "detail": ...}`. The front end shows
`message`, so for request validation errors (from `@bp.input` schemas, see
dto/requests) it is set to the first field's message instead of APIFlask's general
"Validation error". The per-field messages stay in `detail`.
"""

from typing import Any, Dict, Tuple

from apiflask import HTTPError
from flask import current_app
from sources.dto.requests.base import first_error_message


def format_error(error: HTTPError) -> Tuple[Dict[str, Any], int, Dict[str, Any]]:
    """
    Builds the JSON response for an HTTP error.

    Args:
        error: The error, from abort(), a request validation failure or Werkzeug.

    Returns:
        The response body, status code and headers.
    """
    message = error.message
    is_validation_error = (
        error.status_code == current_app.config["VALIDATION_ERROR_STATUS_CODE"]
        and message == current_app.config["VALIDATION_ERROR_DESCRIPTION"]
    )
    if is_validation_error and error.detail:
        message = first_error_message(error.detail)
    body = {"message": message, "detail": error.detail, **error.extra_data}
    return body, error.status_code, error.headers

from apiflask import APIBlueprint

workgroup_transfers_api_bp = APIBlueprint(
    "workgroup_transfers", __name__, url_prefix="/workgroup-transfers"
)

from . import routes

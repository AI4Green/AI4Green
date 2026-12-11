from apiflask import APIBlueprint

institutions_api_bp = APIBlueprint("institutions", __name__, url_prefix="/institutions")

from . import routes


# Method registry — allows the driver to instantiate by name.

from .run_cell2location import Cell2LocationMethod
from .run_rctd import RCTDMethod
from .run_spotlight import SPOTlightMethod

REGISTRY = {
    "cell2location": Cell2LocationMethod,
    "rctd": RCTDMethod,
    "spotlight": SPOTlightMethod,
}


def get_method(name: str, config: dict | None = None):

    if name not in REGISTRY:
        raise KeyError(f"Unknown method: {name}. Available: {list(REGISTRY)}")
    
    return REGISTRY[name](config or {})
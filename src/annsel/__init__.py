from importlib.metadata import version
from importlib.util import find_spec

from narwhals import selectors

from . import datasets
from .core import col, obs_names, var_names
from .tl import AnnselAccessor, Group, GroupByAnndata
from .tl._operations import Filter as filter
from .tl._operations import Select as select

if find_spec("mudata") is not None:
    import mudata as _md

    if hasattr(_md, "register_mudata_namespace"):
        from .tl import mudata as _mudata

__all__ = [
    "AnnselAccessor",
    "Group",
    "GroupByAnndata",
    "col",
    "datasets",
    "filter",
    "obs_names",
    "select",
    "selectors",
    "var_names",
]

__version__ = version("annsel")

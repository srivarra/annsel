from importlib.metadata import version
from importlib.util import find_spec

from narwhals import (
    all_horizontal,
    any_horizontal,
    concat_str,
    lit,
    mean_horizontal,
    selectors,
    sum_horizontal,
    when,
)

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
    "all_horizontal",
    "any_horizontal",
    "col",
    "concat_str",
    "datasets",
    "filter",
    "lit",
    "mean_horizontal",
    "obs_names",
    "select",
    "selectors",
    "sum_horizontal",
    "var_names",
    "when",
]

__version__ = version("annsel")

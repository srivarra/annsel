from importlib.metadata import version

from . import datasets
from .core import col, obs_names, var_names
from .tl import AnnselAccessor, GroupByAnndata

__all__ = [
    "AnnselAccessor",
    "GroupByAnndata",
    "col",
    "datasets",
    "obs_names",
    "var_names",
]

__version__ = version("annsel")

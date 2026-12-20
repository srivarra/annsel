from collections.abc import Mapping
from dataclasses import dataclass

from annsel.core.typing import Predicates


@dataclass(frozen=True, kw_only=True)
class Filter:
    """Conditions to evaluate on one modality in ``mdata.an.filter(mod=...)``."""

    obs: Predicates | None = None
    var: Predicates | None = None
    x: Predicates | None = None
    obs_names: Predicates | None = None
    var_names: Predicates | None = None
    obsm: Mapping[str, Predicates] | None = None
    varm: Mapping[str, Predicates] | None = None
    layer: str | None = None


@dataclass(frozen=True, kw_only=True)
class Select:
    """Columns and features to keep in one modality in ``mdata.an.select(mod=...)``."""

    obs: Predicates | None = None
    var: Predicates | None = None
    x: Predicates | None = None

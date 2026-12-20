from collections.abc import Iterable, Mapping
from importlib.util import find_spec
from typing import Literal

import mudata as md
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from annsel.core.typing import Predicates
from annsel.tl._accessor import BaseAccessor
from annsel.tl._filter import _aligned_frame, _filter_df
from annsel.tl._group_by import Group, _positions
from annsel.tl._operations import Filter, Select
from annsel.tl._select import _select_df, _select_x

type Direction = Literal["ancestors", "descendants", "both"]


def _matches(frame: pd.DataFrame, condition: Predicates) -> np.ndarray:
    mask = np.zeros(len(frame), dtype=bool)
    mask[_filter_df(_positions(frame), condition).index] = True
    return mask


def _mask(data, spec: Filter, axis: Literal["obs", "var"]) -> np.ndarray | None:
    if axis == "obs":
        frame, condition, names, matrices = data.obs, spec.obs, spec.obs_names, spec.obsm
    else:
        frame, condition, names, matrices = data.var, spec.var, spec.var_names, spec.varm
    if condition is None and names is None and not matrices and (axis != "obs" or spec.x is None):
        return None
    mask = np.ones(len(frame), dtype=bool) if condition is None else _matches(frame, condition)
    if names is not None:
        mask &= _matches(frame.index.to_frame(name=f"{axis}_names"), names)
    if matrices:
        aligned = data.obsm if axis == "obs" else data.varm
        for key, predicate in matrices.items():
            mask &= _matches(_aligned_frame(aligned[key]), predicate)
    if axis == "obs" and spec.x is not None:
        mask &= _matches(data.to_df(layer=spec.layer), spec.x)
    return mask


def _restrict(mask: np.ndarray, mapping: np.ndarray, local: np.ndarray, *, shared: bool) -> None:
    # MuData maps global positions to one-based local positions, with 0 for absence.
    lookup = np.empty(len(local) + 1, dtype=bool)
    lookup[0] = not shared
    lookup[1:] = local
    mask &= lookup[mapping]


def _linked(mdata: md.MuData, seeds: np.ndarray, direction: Direction, key: str) -> np.ndarray:
    if direction not in ("ancestors", "descendants", "both"):
        raise ValueError("propagate must be 'ancestors', 'descendants', 'both', or None")
    if find_spec("mulink") is None:
        raise ImportError("Install annsel[mulink] to propagate feature filters")
    from mulink.query import get_ancestors, get_descendants

    graph = csr_matrix(mdata.varp[key])
    vertices = np.flatnonzero(seeds)
    if vertices.size:
        if direction in ("ancestors", "both"):
            seeds[get_ancestors(vertices, graph)] = True
        if direction in ("descendants", "both"):
            seeds[get_descendants(vertices, graph)] = True
    return seeds


class GroupByMuData(Group[md.MuData]):
    """A MuData subset and its global grouping keys."""

    @property
    def mdata(self) -> md.MuData:
        """The MuData subset, also available as ``data``."""
        return self.data


@md.register_mudata_namespace("an")
class MuDataAccessor(BaseAccessor[md.MuData, GroupByMuData]):
    """Filter, select, group, and pipe modalities through ``mdata.an``."""

    _group_type = GroupByMuData

    def __init__(self, mdata: md.MuData):
        super().__init__(mdata)

    def filter(
        self,
        *,
        obs: Predicates | None = None,
        var: Predicates | None = None,
        obs_names: Predicates | None = None,
        var_names: Predicates | None = None,
        obsm: Mapping[str, Predicates] | None = None,
        varm: Mapping[str, Predicates] | None = None,
        mod: Mapping[str, Filter] | None = None,
        propagate: Direction | None = None,
        link_key: str = "feature_mapping",
        copy: bool = False,
    ) -> md.MuData:
        """Filter global annotations and apply ``an.filter`` conditions to named modalities."""
        data = self._obj
        spec = Filter(obs=obs, var=var, obs_names=obs_names, var_names=var_names, obsm=obsm, varm=varm)
        rows = _mask(data, spec, "obs")
        cols = _mask(data, spec, "var")
        sources = None
        for name, operation in (mod or {}).items():
            if not isinstance(operation, Filter):
                raise TypeError("mod values must be an.filter(...) operations")
            modality = data.mod[name]
            local_obs = _mask(modality, operation, "obs")
            if local_obs is not None:
                if rows is None:
                    rows = np.ones(data.n_obs, dtype=bool)
                _restrict(rows, data.obsmap[name], local_obs, shared=data.axis != 1)
            local_var = _mask(modality, operation, "var")
            if local_var is not None:
                if cols is None:
                    cols = np.ones(data.n_vars, dtype=bool)
                _restrict(cols, data.varmap[name], local_var, shared=data.axis != 0)
                if propagate is not None:
                    if sources is None:
                        sources = np.zeros(data.n_vars, dtype=bool)
                    sources |= data.varmap[name] > 0

        if propagate is not None:
            if cols is None:
                raise ValueError("Propagation requires a feature filter")
            if sources is None:
                cols = _linked(data, cols, propagate, link_key)
            else:
                # Explicit constraints always win over features reached through links.
                sources &= cols
                cols &= _linked(data, sources, propagate, link_key)

        result = data[slice(None) if rows is None else rows, slice(None) if cols is None else cols]
        return result.copy() if copy else result

    def select(
        self,
        *,
        obs: Predicates | None = None,
        var: Predicates | None = None,
        mod: Iterable[str] | Mapping[str, Select] | None = None,
    ) -> md.MuData:
        """Copy selected modalities, global columns, and modality-specific columns or features."""
        data = self._obj
        operations = mod if isinstance(mod, Mapping) else {}
        names = set(data.mod) if mod is None else {mod} if isinstance(mod, str) else set(mod)
        if not names:
            raise ValueError("Select at least one modality")
        unknown = names.difference(data.mod)
        if unknown:
            raise KeyError(f"Unknown modalities: {sorted(unknown)}")
        rows = np.zeros(data.n_obs, dtype=bool)
        cols = np.zeros(data.n_vars, dtype=bool)
        for name in names:
            rows |= data.obsmap[name] > 0
            cols |= data.varmap[name] > 0
        for name, operation in operations.items():
            if not isinstance(operation, Select):
                raise TypeError("mod values must be an.select(...) operations")
            if operation.x is not None:
                modality = data.mod[name]
                selected = _select_x(modality.var_names, modality.X, operation.x)
                _restrict(cols, data.varmap[name], modality.var_names.isin(selected), shared=data.axis != 0)

        result = data[rows, cols].copy()
        for name in data.mod.keys() - names:
            del result.mod[name]
            for mapping in (result.obsmap, result.varmap, result.obsm, result.varm):
                mapping.pop(name, None)
        for name, operation in operations.items():
            _select_annotations(result.mod[name], operation.obs, operation.var)
        _select_annotations(result, obs, var)
        return result


def _select_annotations(data, obs: Predicates | None, var: Predicates | None) -> None:
    if obs is not None:
        data.obs = _select_columns(data.obs, obs)
    if var is not None:
        data.var = _select_columns(data.var, var)


def _select_columns(frame: pd.DataFrame, columns: Predicates) -> pd.DataFrame:
    selected = _select_df(frame, columns)
    # Narwhals drops the row index when no columns match.
    return selected if len(selected.columns) else frame.iloc[:, :0]

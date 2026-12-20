from collections.abc import Mapping

import mudata as md
import numpy as np
import pandas as pd

from annsel.core.typing import Predicates
from annsel.tl._accessor import BaseAccessor
from annsel.tl._filter import _filter_df
from annsel.tl._group_by import Group, _positions
from annsel.tl._operations import Filter


def _matches(frame: pd.DataFrame, condition: Predicates) -> np.ndarray:
    mask = np.zeros(len(frame), dtype=bool)
    mask[_filter_df(_positions(frame), condition).index] = True
    return mask


def _mask(data, spec: Filter, axis: str) -> np.ndarray | None:
    frame = getattr(data, axis)
    condition = getattr(spec, axis)
    names = getattr(spec, f"{axis}_names")
    matrices = getattr(spec, f"{axis}m")
    if condition is None and names is None and not matrices and (axis != "obs" or spec.x is None):
        return None
    mask = np.ones(len(frame), dtype=bool) if condition is None else _matches(frame, condition)
    if names is not None:
        mask &= _matches(frame.index.to_frame(name=f"{axis}_names"), names)
    if matrices:
        for key, predicate in matrices.items():
            mask &= _matches(pd.DataFrame(getattr(data, f"{axis}m")[key]), predicate)
    if axis == "obs" and spec.x is not None:
        mask &= _matches(data.to_df(layer=spec.layer), spec.x)
    return mask


def _restrict(mask: np.ndarray, mapping: np.ndarray, local: np.ndarray, *, shared: bool) -> None:
    # MuData maps global positions to one-based local positions, with 0 for absence.
    lookup = np.empty(len(local) + 1, dtype=bool)
    lookup[0] = not shared
    lookup[1:] = local
    mask &= lookup[mapping]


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
        copy: bool = False,
    ) -> md.MuData:
        """Filter global annotations and apply ``an.filter`` conditions to named modalities."""
        data = self._obj
        spec = Filter(obs=obs, var=var, obs_names=obs_names, var_names=var_names, obsm=obsm, varm=varm)
        rows = _mask(data, spec, "obs")
        cols = _mask(data, spec, "var")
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

        result = data[slice(None) if rows is None else rows, slice(None) if cols is None else cols]
        return result.copy() if copy else result

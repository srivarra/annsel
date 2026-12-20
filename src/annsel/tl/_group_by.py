from collections.abc import Generator, Iterator
from dataclasses import dataclass
from functools import cached_property
from itertools import product
from typing import Any

import anndata as ad
import narwhals as nw
import numpy as np
import pandas as pd
from anndata.experimental.backed import Dataset2D

from annsel.core.typing import Predicates


@dataclass
class GroupByAnndata:
    """Container for grouped AnnData objects and their metadata.

    Parameters
    ----------
    obs_values
        Values for the observation grouping columns in this group.
    var_values
        Values for the variable grouping columns in this group.
    adata
        The actual data subset.
    _obs_predicates
        Predicates used for observation grouping (internal).
    _var_predicates
        Predicates used for variable grouping (internal).

    Returns
    -------
    A container for grouped AnnData objects and their metadata.
    """

    # Values for those columns in this group
    obs_values: tuple[str, ...]
    var_values: tuple[str, ...]

    # The actual data subset
    adata: ad.AnnData

    # Predicates used for grouping (internal, not shown in repr)
    _obs_predicates: Predicates | None = None
    _var_predicates: Predicates | None = None

    @cached_property
    def _obs_column_names(self) -> tuple[str, ...]:
        """Cached property for observation column names."""
        if self._obs_predicates is None:
            return ()
        if isinstance(self._obs_predicates, str | nw.Expr):
            return _extract_names_from_expr(self._obs_predicates)
        else:
            return _extract_names_from_expr(*self._obs_predicates)

    @cached_property
    def _var_column_names(self) -> tuple[str, ...]:
        """Cached property for variable column names."""
        if self._var_predicates is None:
            return ()
        if isinstance(self._var_predicates, str | nw.Expr):
            return _extract_names_from_expr(self._var_predicates)
        else:
            return _extract_names_from_expr(*self._var_predicates)

    @cached_property
    def obs_dict(self):
        """Dictionary mapping observation column names to their values."""
        return dict(zip(self._obs_column_names, self.obs_values, strict=False))

    @cached_property
    def var_dict(self):
        """Dictionary mapping variable column names to their values."""
        var_cols = self._var_column_names
        return dict(zip(var_cols, self.var_values, strict=False))

    def _format_repr_branch(self, indent: str, branch_name: str, cols: tuple[str, ...], vals: tuple[str, ...]) -> str:
        """Helper to format a branch (Observations or Variables) for __repr__."""
        repr_str = f"{indent}├── {branch_name}:\n"
        if cols:
            for i, (col, val) in enumerate(zip(cols, vals, strict=False)):
                connector = "└──" if i == len(cols) - 1 else "├──"
                repr_str += f"{indent}│   {connector} {col}: {val}\n"
        else:
            repr_str += f"{indent}│   └── (all {branch_name.lower()})\n"
        return repr_str

    def __repr__(self):
        """Tree-like representation of the GroupData object."""
        indent = "  "
        repr_str = "GroupByAnnData:\n"

        # Observations branch
        repr_str += self._format_repr_branch(indent, "Observations", self._obs_column_names, self.obs_values)

        # Variables branch
        repr_str += self._format_repr_branch(indent, "Variables", self._var_column_names, self.var_values)

        # AnnData branch
        repr_str += f"{indent}└── AnnData:\n"

        # Get AnnData representation and properly indent it
        adata_repr = self.adata.__repr__()
        adata_lines = adata_repr.split("\n")
        for line in adata_lines:
            repr_str += f"{indent}    {line}\n"

        return repr_str.rstrip()


def _positions(frame: pd.DataFrame) -> pd.DataFrame:
    # Index labels can repeat, particularly across modalities.
    frame = frame.copy(deep=False)
    frame.index = pd.RangeIndex(len(frame))
    return frame


def _groups(
    frame: pd.DataFrame | Dataset2D, columns: Predicates | None
) -> Iterator[tuple[dict[str, Any], slice | np.ndarray]]:
    if columns is None:
        yield {}, slice(None)
        return
    if isinstance(frame, Dataset2D):
        frame = frame.to_memory()
    selected = nw.from_native(_positions(frame), eager_only=True).select(columns)
    names = selected.columns
    for values, group in selected.group_by(names, drop_null_keys=False):
        yield dict(zip(names, values, strict=True)), group.to_native().index.to_numpy()


def _group_by(
    adata: ad.AnnData, obs: Predicates | None, var: Predicates | None, copy: bool = False
) -> Generator[GroupByAnndata, None, None]:
    for (obs_keys, rows), (var_keys, cols) in product(_groups(adata.obs, obs), _groups(adata.var, var)):
        subset = adata[rows, cols]
        yield GroupByAnndata(
            obs_values=tuple(obs_keys.values()),
            var_values=tuple(var_keys.values()),
            adata=subset.copy() if copy else subset,
            _obs_predicates=tuple(obs_keys),
            _var_predicates=tuple(var_keys),
        )

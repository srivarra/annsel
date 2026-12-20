from collections.abc import Generator, Iterator
from dataclasses import dataclass
from itertools import product
from typing import Any

import anndata as ad
import narwhals as nw
import numpy as np
import pandas as pd
from anndata.experimental.backed import Dataset2D

from annsel.core.typing import Predicates


@dataclass
class Group[T]:
    """A subset of the input container and its grouping keys.

    ``data`` preserves the input type. ``obs_dict`` and ``var_dict`` map
    grouping columns to their values. An ungrouped axis has an empty mapping.
    """

    data: T
    obs_dict: dict[str, Any]
    var_dict: dict[str, Any]

    @property
    def obs_values(self) -> tuple[Any, ...]:
        """Observation key values in grouping order."""
        return tuple(self.obs_dict.values())

    @property
    def var_values(self) -> tuple[Any, ...]:
        """Variable key values in grouping order."""
        return tuple(self.var_dict.values())


class GroupByAnndata(Group[ad.AnnData]):
    """Access an AnnData subset and the annotation values that define its group.

    Retrieve groups from :meth:`annsel.AnnselAccessor.group_by`. The ``adata``
    attribute holds the subset. ``obs_values`` and ``var_values`` hold tuples
    in grouping column order. An ungrouped axis has an empty tuple.

    See Also
    --------
    annsel.AnnselAccessor.group_by : Iterate over groups on either or both axes.

    Examples
    --------
    >>> import annsel as an
    >>> adata = an.datasets.leukemic_bone_marrow_dataset()
    >>> group = next(adata.an.group_by(obs=an.col("donor_id")))
    >>> bool(group.adata.obs["donor_id"].eq(group.obs_dict["donor_id"]).all())
    True
    """

    @property
    def adata(self) -> ad.AnnData:
        """The AnnData subset, also available as ``data``."""
        return self.data

    def __repr__(self) -> str:
        lines = ["GroupByAnnData:"]
        for label, keys in (("Observations", self.obs_dict), ("Variables", self.var_dict)):
            lines.append(f"  ├── {label}:")
            if not keys:
                lines.append(f"  │   └── (all {label.lower()})")
            for i, (column, value) in enumerate(keys.items(), 1):
                branch = "└──" if i == len(keys) else "├──"
                lines.append(f"  │   {branch} {column}: {value}")
        lines.append("  └── AnnData:")
        lines.extend(f"      {line}" for line in repr(self.data).splitlines())
        return "\n".join(lines)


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
        yield GroupByAnndata(subset.copy() if copy else subset, obs_keys.copy(), var_keys.copy())

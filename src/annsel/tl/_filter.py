from collections.abc import Iterable, Mapping
from typing import Literal

import anndata as ad
import narwhals as nw
import numpy as np
import pandas as pd
from narwhals.typing import Frame
from scipy.sparse import issparse

from annsel.core.typing import Predicates
from annsel.tl._group_by import _positions
from annsel.tl._operations import Filter


@nw.narwhalify
def _filter_df(df: Frame, *predicates: Predicates) -> Frame:
    return df.filter(*predicates)


def _aligned_frame(matrix, index: pd.Index | None = None) -> pd.DataFrame:
    if issparse(matrix):
        return pd.DataFrame.sparse.from_spmatrix(matrix, index=index)
    return pd.DataFrame(matrix, index=index)


def _matches(frame: pd.DataFrame, condition: Predicates) -> np.ndarray:
    # Match by position: index labels can repeat.
    mask = np.zeros(len(frame), dtype=bool)
    mask[_filter_df(_positions(frame), condition).index] = True
    return mask


def _referenced_columns(condition: object) -> set[object] | None:
    """Collect the column names a condition may read, or return ``None`` if they depend on the data.

    The result can include names that are not columns, such as string literals.
    """
    if isinstance(condition, str):
        return {condition}
    if isinstance(condition, nw.Expr):
        # Narwhals has no public API for this. Without the attribute, read every column.
        nodes = getattr(condition, "_nodes", None)
        if nodes is None:
            return None
        parts: list[object] = []
        for node in nodes:
            parts.extend(node.exprs)
            if node.name == "col":
                parts.extend(node.kwargs["names"])
            elif node.name == "over":
                parts.extend(node.kwargs["partition_by"])
                parts.extend(node.kwargs["order_by"])
        first = nodes[0]
        # `all`, `nth`, `exclude`, `len` and selectors take no names up front.
        if not first.exprs and first.name not in ("col", "lit"):
            return None
    elif isinstance(condition, list | tuple):
        parts = list(condition)
    else:
        return set()
    names: set[object] = set()
    for part in parts:
        found = _referenced_columns(part)
        if found is None:
            return None
        names |= found
    return names


def _x_frame(adata: ad.AnnData, condition: Predicates, layer: str | None) -> pd.DataFrame:
    """Convert the features used by a condition to a dense table."""
    names = _referenced_columns(condition)
    if names is not None:
        adata = adata[:, adata.var_names.isin(names)]
    elif adata.isbacked:
        # `to_df` cannot read a backed matrix directly, but it can read a view.
        adata = adata[:, :]
    frame = adata.to_df(layer=layer)
    # Newer AnnData versions return sparse columns, which Narwhals does not support.
    if any(isinstance(dtype, pd.SparseDtype) for dtype in frame.dtypes):
        return pd.DataFrame(frame.sparse.to_coo().toarray(), index=frame.index, columns=frame.columns)
    return frame


def _mask(data, spec: Filter, axis: Literal["obs", "var"]) -> np.ndarray | None:
    """Combine all conditions on one axis, or return ``None`` if there are none."""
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
        x = spec.x
        if isinstance(x, Iterable) and not isinstance(x, str | nw.Expr | nw.Series):
            x = list(x)
        mask &= _matches(_x_frame(data, x, spec.layer), x)
    return mask


def _filter(
    adata: ad.AnnData,
    obs: Predicates | None = None,
    var: Predicates | None = None,
    x: Predicates | None = None,
    obs_names: Predicates | None = None,
    var_names: Predicates | None = None,
    obsm: Mapping[str, Predicates] | None = None,
    varm: Mapping[str, Predicates] | None = None,
    layer: str | None = None,
) -> ad.AnnData:
    spec = Filter(obs=obs, var=var, x=x, obs_names=obs_names, var_names=var_names, obsm=obsm, varm=varm, layer=layer)
    rows = _mask(adata, spec, "obs")
    cols = _mask(adata, spec, "var")
    return adata[slice(None) if rows is None else rows, slice(None) if cols is None else cols]

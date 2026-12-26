from collections.abc import Iterable

import anndata as ad
import narwhals as nw
import numpy as np
import pandas as pd
from anndata.experimental.backed import Dataset2D
from narwhals.selectors import Selector
from narwhals.typing import Frame

from annsel.core.typing import Predicates
from annsel.tl._group_by import _positions


@nw.narwhalify
def _select_df(df: Frame, *predicates: Predicates) -> Frame:
    return df.select(*predicates)


def _select_columns(frame: pd.DataFrame | Dataset2D, columns: Predicates) -> pd.DataFrame:
    """Evaluate a selection on an annotation table and keep its index."""
    if isinstance(frame, Dataset2D):
        frame = frame.to_memory()
    positioned = _positions(frame)
    selected = _select_df(positioned, columns)
    # Narwhals drops the row index when no columns match.
    if not len(selected.columns):
        return frame.iloc[:, :0]
    if not selected.index.equals(positioned.index):
        raise ValueError("Selected expressions must return one value per axis entry in the original order")
    selected.index = frame.index
    return selected


def _is_computed(column: object) -> bool:
    # Narwhals has no public way to tell `col("a")` from `col("a") * 2`.
    if not isinstance(column, nw.Expr) or isinstance(column, Selector):
        return False
    nodes = getattr(column, "_nodes", ())
    return len(nodes) > 1 or any(node.exprs for node in nodes)


def _select_x(features: pd.Index, matrix, columns: Predicates) -> pd.Index:
    """Resolve feature names in the requested order."""
    if isinstance(columns, Iterable) and not isinstance(columns, str | nw.Expr | nw.Series):
        columns = list(columns)
    # A matrix has one dtype for all features. Resolve selectors without densifying X.
    schema = pd.DataFrame(columns=features, dtype=matrix.dtype if matrix is not None else None)
    selected = _select_df(schema, columns).columns
    computed = any(map(_is_computed, columns if isinstance(columns, list) else [columns]))
    if computed or not selected.isin(features).all():
        raise ValueError("x selects features by name and cannot rename or compute them")
    return selected


def _select(
    adata: ad.AnnData,
    obs: Predicates | None = None,
    var: Predicates | None = None,
    x: Predicates | None = None,
) -> ad.AnnData:
    features: slice | np.ndarray = slice(None)
    if x is not None:
        features = adata.var_names.get_indexer(_select_x(adata.var_names, adata.X, x))
    result = adata[:, features]
    if obs is None and var is None:
        return result

    # A view cannot hold different annotation tables.
    result = result.to_memory() if result.isbacked else result.copy()
    # Evaluate on the full tables so that `x` does not change computed `var` columns.
    if obs is not None:
        result.obs = _select_columns(adata.obs, obs)
    if var is not None:
        result.var = _select_columns(adata.var, var).iloc[features]
    return result

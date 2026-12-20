from collections.abc import Collection
from functools import reduce
from operator import and_

import anndata as ad
import pandas as pd


def _get_final_indices(
    obj_names: pd.Index,
    *idx: Collection,
) -> pd.Index:
    """Given an iterable of indices, return the intersection of the indices w.r.t. the var_names or the obs_names.

    If all indices are empty, return an empty index.

    Parameters
    ----------
    obj_names
        The names of the objects to filter.
    idx
        The indices to filter.

    Returns
    -------
    The intersection of the indices.
    """
    # Filter out empty indices
    non_empty_idx = [i for i in idx if len(i) > 0]

    # If all indices were empty, return an empty index
    if not non_empty_idx:
        return pd.Index([])

    # Otherwise, compute the intersection of non-empty indices
    return obj_names.intersection(pd.Index(list(reduce(and_, map(set, non_empty_idx)))))


def _construct_adata_from_indices(
    adata: ad.AnnData,
    obs_idx: pd.Index,
    var_idx: pd.Index,
) -> ad.AnnData:
    _adata = adata[obs_idx, var_idx]

    return _adata

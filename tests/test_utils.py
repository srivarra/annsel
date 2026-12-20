import anndata as ad
import pandas as pd

from annsel.core.utils import _construct_adata_from_indices, _get_final_indices


def test_get_final_indices():
    indices = [pd.Index([1, 2, 3]), pd.Index([1, 2, 6])]
    assert _get_final_indices(pd.Index([1, 2, 3, 4, 5, 6]), *indices).equals(pd.Index([1, 2]))

    assert _get_final_indices(pd.Index([1]), []).equals(pd.Index([]))


def test_construct_adata_from_indices(rng):
    adata = ad.AnnData(X=rng.normal(size=(10, 10)))
    obs_idx = pd.Index([1, 2, 3])
    var_idx = pd.Index([4, 5, 6])
    adata_subset = _construct_adata_from_indices(adata, obs_idx, var_idx)
    assert adata_subset.n_obs == 3
    assert adata_subset.n_vars == 3

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

import annsel as an

md = pytest.importorskip("mudata", minversion="0.4.2")


@pytest.fixture
def multi():
    rna = ad.AnnData(
        np.array([[1, 0], [3, 4]]),
        obs=pd.DataFrame({"qc": [False, True], "batch": [1, 2]}, index=["a", "b"]),
        var=pd.DataFrame({"keep": [True, False]}, index=["g1", "g2"]),
    )
    rna.layers["counts"] = 2 * rna.X
    protein = ad.AnnData(
        np.array([[5], [6]]),
        obs=pd.DataFrame({"qc": [False, True]}, index=["c", "b"]),
        var=pd.DataFrame(index=["p"]),
    )
    data = md.MuData({"rna": rna, "protein": protein})
    data.obs["donor"] = ["one", "two", "one"]
    data.obs["extra"] = 1
    data.var["kind"] = ["gene", "gene", "protein"]
    data.varp["feature_mapping"] = csr_matrix(([1, 1], ([0, 1], [2, 2])), shape=(3, 3))
    return data


def test_groups_and_pipe(multi):
    groups = multi.an.group_by(obs=an.col("donor"), var=an.col("kind"))
    sizes = {}
    for group in groups:
        assert group.data is group.mdata
        sizes[group.obs_dict["donor"], group.var_dict["kind"]] = group.data.shape
    assert sizes == {
        ("one", "gene"): (2, 2),
        ("one", "protein"): (2, 1),
        ("two", "gene"): (1, 2),
        ("two", "protein"): (1, 1),
    }
    assert multi.an.group_by() is multi
    assert multi.an.pipe(len) == 3
    assert multi.an.pipe((lambda *, data: data.n_vars, "data")) == 3
    with pytest.raises(ValueError, match="both the pipe target"):
        multi.an.pipe((len, "data"), data=multi)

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


def test_global_and_local_alignment(multi):
    result = multi.an.filter(obs=an.col("donor") == "two", mod={"rna": an.filter(var=an.col("keep"))})
    assert result.is_view
    assert result.obs_names.tolist() == ["b"]
    assert result.var_names.tolist() == ["g1", "p"]
    assert result.mod["protein"].X.item() == 6
    assert result.mod["rna"].X.item() == 3
    np.testing.assert_array_equal(result.varp["feature_mapping"].toarray(), [[0, 1], [0, 0]])
    assert multi.shape == (3, 3)


def test_shared_axis_requires_membership_and_all_conditions(multi):
    op = an.filter(obs=an.col("qc"))
    result = multi.an.filter(mod={"protein": op, "rna": op}, copy=True)
    assert not result.is_view
    assert result.obs_names.tolist() == ["b"]
    assert multi.an.filter(mod={"rna": op}, obs=an.col("donor") == "one").n_obs == 0
    assert multi.an.filter(mod={"rna": an.filter(x=an.col("g1") > 4, layer="counts")}).obs_names.tolist() == ["b"]


def test_stacked_axis_duplicate_names():
    left = ad.AnnData(var=pd.DataFrame(index=["same", "other"]))
    right = ad.AnnData(var=pd.DataFrame(index=["same"]))
    data = md.MuData({"left": left, "right": right})
    result = data.an.filter(mod={"left": an.filter(var_names=an.var_names == "other")})
    assert result.var_names.tolist() == ["other", "same"]
    assert result.mod["right"].n_vars == 1


def test_shared_variables_and_stacked_observations():
    left = ad.AnnData(
        obs=pd.DataFrame(index=["a", "b"]),
        var=pd.DataFrame({"keep": [True, False]}, index=["x", "y"]),
    )
    right = ad.AnnData(obs=pd.DataFrame(index=["c"]), var=pd.DataFrame(index=["z", "x"]))
    data = md.MuData({"left": left, "right": right}, axis=1)
    result = data.an.filter(mod={"left": an.filter(obs_names=an.obs_names == "b", var=an.col("keep"))})
    assert result.obs_names.tolist() == ["b", "c"]
    assert result.var_names.tolist() == ["x"]
    assert result.mod["right"].var_names.tolist() == ["x"]


def test_select_modalities_and_columns(multi):
    result = multi.an.select(mod=["protein"], obs=an.col("donor"))
    assert set(result.mod) == set(result.varmap) == set(result.obsmap) == {"protein"}
    assert result.obs_names.tolist() == ["b", "c"]
    assert result.obs.columns.tolist() == ["donor"]
    assert result.varp["feature_mapping"].shape == (1, 1)
    assert multi.obs.columns.tolist() == ["donor", "extra"]
    selected = multi.an.select(mod={"rna": an.select(obs=an.col("qc"), x=an.col("g2")), "protein": an.select()})
    assert selected.mod["rna"].obs.columns.tolist() == ["qc"]
    assert selected.var_names.tolist() == ["g2", "p"]
    assert selected.varp["feature_mapping"][0, 1] == 1
    assert multi.mod["rna"].shape == (2, 2)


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


def test_invalid_operations(multi):
    with pytest.raises(KeyError, match="unknown"):
        multi.an.select(mod=["unknown"])
    with pytest.raises(TypeError, match=r"an\.filter"):
        multi.an.filter(mod={"rna": an.select()})

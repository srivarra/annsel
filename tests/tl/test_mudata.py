import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csc_matrix, csr_matrix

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


@pytest.mark.parametrize("axis", ["obs", "var"])
@pytest.mark.parametrize("local", [False, True])
@pytest.mark.parametrize("columns", [[], an.selectors.matches("^missing")])
def test_select_no_annotation_columns(multi, axis, local, columns):
    options = {axis: columns}
    if local:
        before = multi.mod["rna"]
        after = multi.an.select(mod={"rna": an.select(**options)}).mod["rna"]
    else:
        before = multi
        after = multi.an.select(**options)
    original = before.obs if axis == "obs" else before.var
    selected = after.obs if axis == "obs" else after.var
    pd.testing.assert_frame_equal(selected, original.iloc[:, :0])
    assert after.shape == before.shape
    assert len(original.columns) > 0


@pytest.mark.parametrize("axis", ["obs", "var"])
@pytest.mark.parametrize("local", [False, True])
@pytest.mark.parametrize("matrix", [csr_matrix, csc_matrix])
def test_sparse_aligned_filter(multi, axis, local, matrix):
    target = multi.mod["rna"] if local else multi
    key = f"{axis}m"
    aligned = target.obsm if axis == "obs" else target.varm
    aligned["scores"] = matrix(np.eye(target.n_obs if axis == "obs" else target.n_vars))
    options = {key: {"scores": an.col([1]) > 0}}
    result = multi.an.filter(mod={"rna": an.filter(**options)}) if local else multi.an.filter(**options)
    if axis == "obs":
        assert result.obs_names.tolist() == ["b"]
    else:
        assert result.var_names.tolist() == (["g2", "p"] if local else ["g2"])


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_reject_reduced_group_keys(multi, axis):
    annotations = multi.obs if axis == "obs" else multi.var
    annotations["k"] = [3, 1, 4]
    with pytest.raises(ValueError, match="one value per axis entry"):
        next(multi.an.group_by(**{axis: an.col("k").mean()}))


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


def test_global_and_modality_selectors(multi):
    cs = an.selectors
    result = multi.an.select(
        obs=cs.numeric(),
        mod={"rna": an.select(obs=cs.boolean(), x=cs.numeric() & cs.matches("2$")), "protein": an.select()},
    )
    assert result.obs.columns.tolist() == ["extra"]
    assert result.mod["rna"].obs.columns.tolist() == ["qc"]
    assert result.var_names.tolist() == ["g2", "p"]
    assert result.varp["feature_mapping"][0, 1] == 1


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


def test_many_to_many_and_explicit_filters(multi):
    pytest.importorskip("mulink")
    first = an.filter(var_names=an.var_names == "g1")
    result = multi.an.filter(mod={"rna": first}, propagate="both")
    assert result.var_names.tolist() == ["g1", "p"]
    assert result.link.query.ancestors("p").var_names.tolist() == ["g1", "p"]
    assert multi.an.filter(var_names=an.var_names == "p", propagate="ancestors").n_vars == 3
    excluded = an.filter(var_names=an.var_names == "missing")
    assert multi.an.filter(mod={"rna": first, "protein": excluded}, propagate="descendants").var_names.tolist() == [
        "g1"
    ]
    assert multi.an.filter(mod={"rna": excluded}, propagate="both").n_vars == 0
    assert multi.an.filter(mod={"rna": excluded}).var_names.tolist() == ["p"]


def test_transitive_many_to_many_links():
    pytest.importorskip("mulink")
    features = {"psm": ["s1", "s2"], "peptide": ["a", "b"], "protein": ["p1", "p2"]}
    data = md.MuData({name: ad.AnnData(var=pd.DataFrame(index=ids)) for name, ids in features.items()})
    # s1 -> a -> p1; s2 -> b -> p1 and p2.
    data.link.add_link(csr_matrix((np.ones(5), ([0, 1, 2, 3, 3], [2, 3, 4, 4, 5])), shape=(6, 6)))
    result = data.an.filter(var_names=an.var_names == "p1", propagate="both")
    assert result.var_names.tolist() == ["s1", "s2", "a", "b", "p1"]
    assert result.varp["feature_mapping"].nnz == 4
    descendants = data.an.filter(var_names=an.var_names == "s2", propagate="descendants")
    assert descendants.var_names.tolist() == ["s2", "b", "p1", "p2"]


@pytest.mark.parametrize("direction", ["ancestors", "descendants", "both"])
def test_mulink_hierarchy(direction):
    mulink = pytest.importorskip("mulink")
    data = mulink.simulate.hierarchical_mudata(n_mod=3, varp_key="edges")
    seed = "mod1-0"
    expected = {seed}
    if direction in ("ancestors", "both"):
        expected.update(data.link.query.ancestors(seed, key="edges").var_names)
    if direction in ("descendants", "both"):
        expected.update(data.link.query.descendants(seed, key="edges").var_names)
    result = data.an.filter(
        mod={"mod1": an.filter(var_names=an.var_names == seed)}, propagate=direction, link_key="edges"
    )
    assert result.var_names.tolist() == [v for v in data.var_names if v in expected]
    assert result.varp["edges"].shape == (len(expected), len(expected))


def test_invalid_operations(multi):
    with pytest.raises(KeyError, match="unknown"):
        multi.an.select(mod=["unknown"])
    with pytest.raises(TypeError, match=r"an\.filter"):
        multi.an.filter(mod={"rna": an.select()})
    with pytest.raises(ValueError, match="feature filter"):
        multi.an.filter(obs=an.col("donor") == "two", propagate="both")
    with pytest.raises(ValueError, match="propagate"):
        multi.an.filter(var_names=an.var_names == "p", propagate="sideways")

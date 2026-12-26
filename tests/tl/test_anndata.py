import anndata as ad
import anndata.tests.helpers as ath
import narwhals as nw
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csc_matrix, csr_matrix

import annsel as an


@pytest.fixture
def small_adata() -> ad.AnnData:
    return ad.AnnData(
        X=np.arange(8.0).reshape(4, 2),
        obs=pd.DataFrame({"n": [1, 2, 3, 4]}, index=list("wxyz")),
        var=pd.DataFrame({"m": [1, 2]}, index=["g1", "g2"]),
        obsm={"emb": np.arange(4.0).reshape(4, 1)},
        varm={"emb": np.arange(2.0).reshape(2, 1)},
    )


@pytest.mark.parametrize(
    "conditions",
    [
        {"obs": an.col("n") > 100, "x": an.col("g1") >= 0},
        {"obs": an.col("n") > 100, "obs_names": an.obs_names == "w"},
        {"obs": an.col("n") > 0, "obsm": {"emb": an.col([0]) < 0}},
        {"var": an.col("m") > 100, "var_names": an.var_names == "g1"},
        {"var": an.col("m") > 0, "varm": {"emb": an.col([0]) < 0}},
    ],
    ids=["x", "obs_names", "obsm", "var_names", "varm"],
)
def test_filter_keeps_nothing_when_one_condition_matches_nothing(small_adata: ad.AnnData, conditions):
    result = small_adata.an.filter(**conditions)

    empty_axis = 0 if "obs" in conditions else 1
    assert result.shape[empty_axis] == 0
    assert result.shape[1 - empty_axis] == small_adata.shape[1 - empty_axis]


X_CONDITIONS = {
    "col": an.col("g1") > 2,
    "cols": an.col("g1", "g2") > 2,
    "combined": (an.col("g1") > 2) & (an.col("g2") < 7),
    "tuple": (an.col("g1") > 2, an.col("g2") < 7),
    "horizontal": nw.sum_horizontal("g1", an.col("g2")) > 6,
    "when": nw.when(an.col("g1") > 2).then(an.col("g2")).otherwise(nw.lit(0)) > 5,
    "over": an.col("g1") == an.col("g1").max().over("g3"),
    "all": nw.all() > 2,
    "nth": nw.nth(1) > 2,
    "exclude": nw.exclude("g1") > 2,
    "selector": an.selectors.matches("^g[12]") > 2,
    "dtype": an.selectors.by_dtype(nw.Float32) > 2,
    "literal": nw.lit(True) & (an.col("g1") > 2),
}


@pytest.mark.parametrize("matrix", [np.asarray, csr_matrix, csc_matrix])
@pytest.mark.parametrize("backed", [False, True])
@pytest.mark.parametrize("name", list(X_CONDITIONS))
def test_filter_x_matches_dense_table(tmp_path, matrix, backed, name):
    values = np.array([[0, 1, 3], [2, 3, 3], [4, 5, 4], [6, 7, 4]], dtype=np.float32)
    adata = ad.AnnData(matrix(values), layers={"double": matrix(values * 2)})
    adata.var_names = ["g1", "g2", "g3"]
    condition = X_CONDITIONS[name]
    if backed:
        adata.write_h5ad(tmp_path / "x.h5ad")
        adata = ad.read_h5ad(tmp_path / "x.h5ad", backed="r")

    for layer, scale in ((None, 1), ("double", 2)):
        table = pd.DataFrame(values * scale, index=adata.obs_names, columns=adata.var_names)
        conditions = condition if isinstance(condition, tuple) else (condition,)
        expected = nw.from_native(table).filter(*conditions).to_native().index.tolist()
        assert adata.an.filter(x=condition, layer=layer).obs_names.tolist() == expected
    if backed:
        adata.file.close()


def test_filter_x_reads_only_named_features(small_adata: ad.AnnData, monkeypatch: pytest.MonkeyPatch):
    widths = []
    to_df = ad.AnnData.to_df
    monkeypatch.setattr(ad.AnnData, "to_df", lambda self, **kw: widths.append(self.n_vars) or to_df(self, **kw))

    assert small_adata.an.filter(x=(c for c in [an.col("g1") > 2])).obs_names.tolist() == ["y", "z"]
    assert widths == [1]


def test_filter_x_unknown_feature(small_adata: ad.AnnData):
    with pytest.raises(nw.exceptions.ColumnNotFoundError, match="missing"):
        small_adata.an.filter(x=an.col("missing") > 0)


def test_filter_layer_requires_x(small_adata: ad.AnnData):
    with pytest.raises(ValueError, match="layer only applies to x"):
        small_adata.an.filter(obs=an.col("n") > 1, layer="counts")
    with pytest.raises(ValueError, match="layer only applies to x"):
        an.filter(layer="counts")


def test_filter_with_duplicate_names(small_adata: ad.AnnData):
    small_adata.obs_names = ["w", "w", "y", "z"]
    small_adata.var_names = ["g", "g"]

    result = small_adata.an.filter(obs=an.col("n") > 1, obs_names=an.obs_names == "w", var=an.col("m") == 2)

    assert result.obs["n"].tolist() == [2]
    assert result.var["m"].tolist() == [2]


@pytest.mark.filter
class TestFilterAnnData:
    @pytest.mark.parametrize("matrix", [csr_matrix, csc_matrix])
    @pytest.mark.parametrize("axis", ["obs", "var"])
    def test_sparse_aligned_matrix(self, matrix, axis):
        adata = ad.AnnData(np.arange(9).reshape(3, 3))
        key = f"{axis}m"
        aligned = adata.obsm if axis == "obs" else adata.varm
        aligned["scores"] = matrix([[1, 0], [0, 2], [3, 1]])
        subset = adata.an.filter(**{key: {"scores": an.col([1]) > 0}})
        expected = adata[1:, :] if axis == "obs" else adata[:, 1:]
        ath.assert_adata_equal(subset, expected)

    def test_filter_var_names(self, lbm_dataset: ad.AnnData):
        """Test filtering by variable names."""
        adata = lbm_dataset.an.filter(var_names=an.var_names.str.starts_with("ENSG0000018"))
        verify_adata = lbm_dataset[:, lbm_dataset.var_names.str.startswith("ENSG0000018")]

        ath.assert_adata_equal(adata, verify_adata)

    def test_filter_var(self, lbm_dataset: ad.AnnData):
        """Test filtering by variable column."""
        adata = lbm_dataset.an.filter(var=an.col(["vst.mean"]) >= 1)
        verify_adata = lbm_dataset[:, lbm_dataset.var["vst.mean"] >= 1]

        ath.assert_adata_equal(adata, verify_adata)

    def test_filter_obs(self, lbm_dataset: ad.AnnData):
        """Test filtering by observation column."""
        adata = lbm_dataset.an.filter(obs=an.col("Cell_label") == "Lymphomyeloid prog")
        verify_adata = lbm_dataset[lbm_dataset.obs["Cell_label"] == "Lymphomyeloid prog"]

        ath.assert_adata_equal(adata, verify_adata)

    def test_filter_obs_names(self, lbm_dataset: ad.AnnData):
        """Test filtering by observation names."""
        adata = lbm_dataset.an.filter(obs_names=an.obs_names.str.ends_with("4"))
        verify_adata = lbm_dataset[lbm_dataset.obs_names.str.endswith("4")]

        ath.assert_adata_equal(adata, verify_adata)

    def test_filter_X_sparse(self, lbm_dataset: ad.AnnData):
        """Test filtering X with sparse matrix (default case)."""
        adata = lbm_dataset.an.filter(x=an.col(["ENSG00000206560"]) >= 1)
        verify_adata = lbm_dataset[lbm_dataset[:, "ENSG00000206560"].X >= 1, :]
        ath.assert_adata_equal(adata, verify_adata)

    def test_filter_X_dense(self, lbm_dataset: ad.AnnData):
        """Test filtering X with dense matrix."""
        # Convert to dense
        dense_adata = lbm_dataset.copy()
        dense_adata.X = dense_adata.X.toarray()

        adata = dense_adata.an.filter(x=an.col(["ENSG00000206560"]) >= 1)
        verify_adata = dense_adata[dense_adata[:, "ENSG00000206560"].X >= 1, :]
        ath.assert_adata_equal(adata, verify_adata)

    def test_filter_X_layer(self, lbm_dataset: ad.AnnData):
        """Test filtering X from a specific layer."""
        # Add a test layer
        lbm_dataset.layers["test"] = np.log1p(lbm_dataset.X.toarray())

        adata = lbm_dataset.an.filter(x=an.col(["ENSG00000206560"]) >= 1, layer="test")
        verify_adata = lbm_dataset[lbm_dataset[:, "ENSG00000206560"].layers["test"] >= 1, :]
        ath.assert_adata_equal(adata, verify_adata)

    def test_filter_obsm(self, lbm_dataset: ad.AnnData, rng: np.random.Generator):
        """Test filtering based on obsm matrices."""
        # Create a test obsm key if it doesn't exist
        if "X_test" not in lbm_dataset.obsm:
            lbm_dataset.obsm["X_test"] = rng.random((lbm_dataset.n_obs, 2))
            # Make some values specifically >0.8 for testing
            lbm_dataset.obsm["X_test"][0:5, 0] = 0.9

        # Filter cells where first coordinate in X_test > 0.8
        adata = lbm_dataset.an.filter(obsm={"X_test": an.col([0]) > 0.8})

        # Verify the filter worked correctly
        cells_with_high_values = lbm_dataset.obs_names[lbm_dataset.obsm["X_test"][:, 0] > 0.8]
        verify_adata = lbm_dataset[cells_with_high_values]

        ath.assert_adata_equal(adata, verify_adata)

    def test_filter_varm(self, lbm_dataset: ad.AnnData, rng: np.random.Generator):
        """Test filtering based on varm matrices."""
        # Create a test varm key if it doesn't exist
        if "PCs" not in lbm_dataset.varm:
            lbm_dataset.varm["PCs"] = rng.random((lbm_dataset.n_vars, 3))
            # Make some values specifically <0.2 for testing
            lbm_dataset.varm["PCs"][0:10, 0] = 0.1

        # Filter genes where first PC coordinate in PCs < 0.2
        adata = lbm_dataset.an.filter(varm={"PCs": an.col([0]) < 0.2})

        # Verify the filter worked correctly
        genes_with_low_values = lbm_dataset.var_names[lbm_dataset.varm["PCs"][:, 0] < 0.2]
        verify_adata = lbm_dataset[:, genes_with_low_values]

        ath.assert_adata_equal(adata, verify_adata)


@pytest.mark.pipe
class TestPipeAnnData:
    def test_pipe_simple(self, lbm_dataset: ad.AnnData):
        """Test basic pipe functionality."""

        def count_cells(adata):
            return adata.n_obs

        result = lbm_dataset.an.pipe(count_cells)
        assert result == lbm_dataset.n_obs

    def test_pipe_with_kwargs(self, lbm_dataset: ad.AnnData):
        """Test pipe with kwargs."""

        def subset_and_count(adata, cell_type):
            return adata[adata.obs["Cell_label"] == cell_type].n_obs

        result = lbm_dataset.an.pipe(subset_and_count, cell_type="Lymphomyeloid prog")
        verify_count = len(lbm_dataset[lbm_dataset.obs["Cell_label"] == "Lymphomyeloid prog"])
        assert result == verify_count

    def test_pipe_with_target(self, lbm_dataset: ad.AnnData):
        """Test pipe with explicit target argument."""

        def custom_filter(data_key, cell_type):
            return data_key[data_key.obs["Cell_label"] == cell_type]

        result = lbm_dataset.an.pipe((custom_filter, "data_key"), cell_type="Lymphomyeloid prog")

        verify_adata = lbm_dataset[lbm_dataset.obs["Cell_label"] == "Lymphomyeloid prog"]
        ath.assert_adata_equal(result, verify_adata)

    def test_pipe_chaining(self, lbm_dataset: ad.AnnData):
        """Test chaining multiple pipe operations."""

        def subset_by_cell_type(adata, cell_type):
            return adata[adata.obs["Cell_label"] == cell_type]

        def get_obs_names(adata):
            return adata.obs_names.tolist()

        result = lbm_dataset.an.pipe(subset_by_cell_type, cell_type="Lymphomyeloid prog").an.pipe(get_obs_names)

        verify_result = lbm_dataset[lbm_dataset.obs["Cell_label"] == "Lymphomyeloid prog"].obs_names.tolist()
        assert result == verify_result

    def test_pipe_raises_on_duplicate_target(self, lbm_dataset: ad.AnnData):
        """Test error handling for duplicate targets."""

        def dummy_func(adata_param):
            return adata_param

        with pytest.raises(ValueError, match="adata_param is both the pipe target and a keyword argument"):
            lbm_dataset.an.pipe((dummy_func, "adata_param"), adata_param=lbm_dataset)


@pytest.mark.select
class TestSelectAnnData:
    def test_requested_order(self, small_adata: ad.AnnData):
        small_adata.obs["t"] = list("aabb")
        small_adata.var["s"] = ["p", "q"]
        result = small_adata.an.select(obs=an.col(["t", "n"]), var=an.col(["s", "m"]), x=an.col(["g2", "g1"]))

        assert result.obs.columns.tolist() == ["t", "n"]
        assert result.var.columns.tolist() == ["s", "m"]
        assert result.var_names.tolist() == ["g2", "g1"]
        assert result.var["m"].tolist() == [2, 1]
        np.testing.assert_array_equal(result.X, small_adata.X[:, ::-1])

    def test_computed_annotations(self, small_adata: ad.AnnData):
        result = small_adata.an.select(
            obs=[an.col("n") * 2, (an.col("n") > 2).alias("high")],
            var=(an.col("m") / an.col("m").sum()).alias("share"),
            x=an.col("g2"),
        )

        assert result.obs.to_dict("list") == {"n": [2, 4, 6, 8], "high": [False, False, True, True]}
        assert result.obs_names.equals(small_adata.obs_names)
        assert result.var["share"].tolist() == [pytest.approx(2 / 3)]
        assert small_adata.obs["n"].tolist() == [1, 2, 3, 4]

    @pytest.mark.parametrize("expr", [an.col("n").mean(), an.col("n").filter(an.col("n") > 2)])
    def test_reject_wrong_length_annotations(self, small_adata: ad.AnnData, expr):
        with pytest.raises(ValueError, match="one value per axis entry"):
            small_adata.an.select(obs=expr)

    @pytest.mark.parametrize("expr", [an.col("g1") * 2, an.col("g1").alias("new"), [an.col("g2"), an.col("g1") + 1]])
    def test_reject_computed_features(self, small_adata: ad.AnnData, expr):
        with pytest.raises(ValueError, match="cannot rename or compute"):
            small_adata.an.select(x=expr)

    def test_duplicate_names(self, small_adata: ad.AnnData):
        small_adata.obs_names = ["w", "w", "y", "z"]
        small_adata.var_names = ["g", "g"]
        result = small_adata.an.select(obs=(an.col("n") * 2).alias("d"), var=an.col("m"))

        assert result.obs_names.tolist() == ["w", "w", "y", "z"]
        assert result.obs["d"].tolist() == [2, 4, 6, 8]
        assert result.shape == small_adata.shape

    def test_backed(self, small_adata: ad.AnnData, tmp_path):
        small_adata.write_h5ad(tmp_path / "small.h5ad")
        backed = ad.read_h5ad(tmp_path / "small.h5ad", backed="r")

        assert backed.an.select(x=an.col("g2")).isbacked
        result = backed.an.select(obs=an.col("n"), x=an.col("g2"))
        assert not result.isbacked
        np.testing.assert_array_equal(result.X, small_adata.X[:, [1]])
        backed.file.close()

    def test_annotation_selectors(self):
        from annsel import selectors as cs

        adata = ad.AnnData(np.eye(2))
        adata.obs["qc_count"] = [1, 2]
        adata.obs["qc_pass"] = [True, False]
        adata.obs["donor"] = pd.Categorical(["A", "B"])
        adata.obs["other"] = [3, 4]
        adata.var["vst.mean"] = [2.0, 4.0]
        adata.var["name"] = ["x", "y"]

        result = adata.an.select(obs=cs.matches("^qc_") & cs.numeric(), var=~cs.matches(r"^vst\."))
        pd.testing.assert_frame_equal(result.obs, adata.obs[["qc_count"]])
        pd.testing.assert_frame_equal(result.var, adata.var[["name"]])
        result = adata.an.select(obs=cs.boolean() | cs.categorical())
        pd.testing.assert_frame_equal(result.obs, adata.obs[["qc_pass", "donor"]])

    def test_empty_and_sparse_feature_selectors(self):
        adata = ad.AnnData(csr_matrix(np.eye(3, dtype=np.float32)))
        adata.var_names = ["MT-A", "B", "MT-C"]
        adata.obs["batch"] = [1, 2, 3]
        cs = an.selectors
        result = adata.an.select(obs=cs.matches("^missing"), x=cs.matches("^MT-") & cs.by_dtype(nw.Float32))
        assert result.obs.shape == (3, 0)
        assert result.obs_names.equals(adata.obs_names)
        assert result.var_names.tolist() == ["MT-A", "MT-C"]
        np.testing.assert_array_equal(result.X.toarray(), adata.X[:, [0, 2]].toarray())
        assert adata.an.select(x=cs.matches("^missing")).shape == (3, 0)

    def test_select_with_single_predicate(self, lbm_dataset: ad.AnnData):
        """Test selecting observations with a single predicate."""
        adata = lbm_dataset.an.select(obs=an.col(["Cell_label", "is_primary_data"]))

        verify_adata = lbm_dataset.copy()
        verify_adata.obs = verify_adata.obs[["Cell_label", "is_primary_data"]]
        ath.assert_adata_equal(adata, verify_adata)

    def test_select_with_multiple_predicates(self, lbm_dataset: ad.AnnData):
        """Test selecting observations and variables with multiple predicates."""
        adata = lbm_dataset.an.select(obs=an.col(["Cell_label"]), var=an.col(["vst.mean", "feature_type"]))

        verify_adata = lbm_dataset.copy()
        verify_adata.obs = verify_adata.obs[["Cell_label"]]
        verify_adata.var = verify_adata.var[["vst.mean", "feature_type"]]
        ath.assert_adata_equal(adata, verify_adata, exact=False)

    def test_select_with_x_predicate(self, lbm_dataset: ad.AnnData):
        """Test selecting observations with an X predicate."""
        adata = lbm_dataset.an.select(x=an.col(["ENSG00000204472", "ENSG00000206560"]))

        verify_adata = lbm_dataset[:, ["ENSG00000204472", "ENSG00000206560"]]

        ath.assert_adata_equal(adata, verify_adata)


@pytest.mark.groupby
class TestGroupByAnnData:
    @pytest.mark.parametrize("axis", ["obs", "var"])
    @pytest.mark.parametrize("expr", [an.col("k").mean(), an.col("k").drop_nulls(), nw.lit(1)])
    def test_reject_incomplete_group_keys(self, axis, expr):
        adata = ad.AnnData(np.eye(3))
        annotations = adata.obs if axis == "obs" else adata.var
        annotations["k"] = [3.0, np.nan, 1.0]
        with pytest.raises(ValueError, match="one value per axis entry"):
            next(adata.an.group_by(**{axis: expr}))

    def test_group_by_obs(self, lbm_dataset: ad.AnnData):
        """Test grouping by observation columns."""
        groups = list(lbm_dataset.an.group_by(obs=an.col("Cell_label")))

        # Verify number of groups matches unique Cell_label values
        assert len(groups) == lbm_dataset.obs["Cell_label"].nunique()

        # Verify each group is a GroupByAnndata instance
        for group in groups:
            # Verify group contains correct data
            cell_type = group.adata.obs["Cell_label"].iloc[0]
            verify_adata = lbm_dataset[lbm_dataset.obs["Cell_label"] == cell_type]
            ath.assert_adata_equal(group.adata, verify_adata)

            # Verify obs_dict contains the expected values
            assert group.obs_dict == {"Cell_label": cell_type}

    def test_group_by_var(self, lbm_dataset: ad.AnnData):
        """Test grouping by variable columns."""
        groups = list(lbm_dataset.an.group_by(var=an.col("feature_type")))

        # Verify number of groups matches unique feature_type values
        assert len(groups) == lbm_dataset.var["feature_type"].nunique()

        # Verify each group is a GroupByAnndata instance
        for group in groups:
            # Verify group contains correct data
            feature_type = group.adata.var["feature_type"].iloc[0]
            verify_adata = lbm_dataset[:, lbm_dataset.var["feature_type"] == feature_type]
            ath.assert_adata_equal(group.adata, verify_adata)

            # Verify var_dict contains the expected values
            assert group.var_dict == {"feature_type": feature_type}

    def test_group_by_multiple_columns(self, lbm_dataset: ad.AnnData):
        """Test grouping by multiple columns simultaneously."""
        groups = list(lbm_dataset.an.group_by(obs=an.col(["Cell_label", "sex"]), copy=True))

        # Verify number of groups matches unique combinations
        expected_groups = lbm_dataset.obs.groupby(["Cell_label", "sex"], observed=True).ngroups
        assert len(groups) == expected_groups

        # Verify each group has the correct columns in obs_dict
        for group in groups:
            assert set(group.obs_dict.keys()) == {"Cell_label", "sex"}

    def test_group_data_with_repeated_names(self):
        adata = ad.AnnData(np.array([[1], [2], [3]]))
        adata.obs["key"] = [1, 2, 1]
        adata.obs_names = ["same", "same", "other"]
        groups = {g.obs_values: g for g in adata.an.group_by(obs=an.col("key"))}
        assert groups[1,].data is groups[1,].adata
        np.testing.assert_array_equal(groups[1,].data.X[:, 0], [1, 3])
        np.testing.assert_array_equal(groups[2,].data.X[:, 0], [2])

    def test_group_by_aliased_expression_with_missing_keys(self):
        adata = ad.AnnData(np.arange(4).reshape(1, 4))
        adata.var_names = ["shared", "shared", "other", "last"]
        adata.var["feature"] = ["A1", None, "A2", "B1"]
        groups = list(adata.an.group_by(var=an.col("feature").str.slice(0, 1).alias("prefix")))

        assert len(groups) == 3
        assert groups[0].var_dict == {"prefix": "A"}
        np.testing.assert_array_equal(groups[0].data.X, [[0, 2]])
        np.testing.assert_array_equal(groups[1].data.X, [[1]])
        assert groups[2].var_dict == {"prefix": "B"}

    def test_group_by_no_kwargs(self, lbm_dataset: ad.AnnData):
        """Test grouping with no kwargs returns the original AnnData."""
        # When no grouping arguments are given, it should return the original adata
        # (or a copy if copy=True)
        grouped_obj = lbm_dataset.an.group_by()
        assert isinstance(grouped_obj, ad.AnnData)
        ath.assert_adata_equal(grouped_obj, lbm_dataset)

        # With copy=True
        copied_grouped_obj = lbm_dataset.an.group_by(copy=True)
        assert isinstance(copied_grouped_obj, ad.AnnData)
        ath.assert_adata_equal(copied_grouped_obj, lbm_dataset)
        # Ensure it's a copy, not the same object
        assert copied_grouped_obj is not lbm_dataset

    def test_group_by_obs_and_var(self, lbm_dataset: ad.AnnData):
        """Test grouping by both observations and variables."""
        groups = list(lbm_dataset.an.group_by(obs=an.col(["Cell_label"]), var=an.col(["feature_type"])))

        # Verify structure with both obs and var grouping
        for group in groups:
            # Check that obs and var dictionaries contain the expected keys
            assert "Cell_label" in group.obs_dict
            assert "feature_type" in group.var_dict

            # Verify the subset contains the expected data
            cell_type = group.obs_dict["Cell_label"]
            feature_type = group.var_dict["feature_type"]

            verify_adata = lbm_dataset[
                lbm_dataset.obs["Cell_label"] == cell_type, lbm_dataset.var["feature_type"] == feature_type
            ]

            ath.assert_adata_equal(group.adata, verify_adata)

    def test_repr_format(self, lbm_dataset: ad.AnnData):
        """Test the tree-like representation of GroupByAnndata."""
        # Test with both obs and var specified
        group = next(lbm_dataset.an.group_by(obs=an.col(["Cell_label"]), var=an.col(["feature_type"])))

        # Check that the representation is formatted correctly
        repr_str = repr(group)

        # Check structure elements
        assert repr_str.startswith("GroupByAnnData:")
        assert "├── Observations:" in repr_str
        assert "├── Variables:" in repr_str
        assert "└── AnnData:" in repr_str

        # Check if content is included
        cell_type = group.obs_dict["Cell_label"]
        feature_type = group.var_dict["feature_type"]

        assert f"Cell_label: {cell_type}" in repr_str
        assert f"feature_type: {feature_type}" in repr_str

    def test_repr_format_no_obs(self, lbm_dataset: ad.AnnData):
        """Test representation when obs is None (all observations)."""
        # Test with only var specified (obs=None)
        group = next(lbm_dataset.an.group_by(var=an.col(["feature_type"])))

        repr_str = repr(group)

        # Check structure elements
        assert repr_str.startswith("GroupByAnnData:")
        assert "├── Observations:" in repr_str
        assert "(all observations)" in repr_str
        assert "├── Variables:" in repr_str

        # Check that var content is included
        feature_type = group.var_dict["feature_type"]
        assert f"feature_type: {feature_type}" in repr_str

    def test_repr_format_no_var(self, lbm_dataset: ad.AnnData):
        """Test representation when var is None (all variables)."""
        # Test with only obs specified (var=None)
        group = next(lbm_dataset.an.group_by(obs=an.col(["Cell_label"])))

        repr_str = repr(group)

        # Check structure elements
        assert repr_str.startswith("GroupByAnnData:")
        assert "├── Observations:" in repr_str
        assert "├── Variables:" in repr_str
        assert "(all variables)" in repr_str

        # Check that obs content is included
        cell_type = group.obs_dict["Cell_label"]
        assert f"Cell_label: {cell_type}" in repr_str

    def test_repr_format_multiple_groups(self, lbm_dataset: ad.AnnData):
        """Test representation when multiple groups are present."""
        # Create a new AnnData with multiple groups
        group = next(
            lbm_dataset.an.group_by(
                obs=an.col(["Cell_label", "disease"]), var=an.col(["feature_type", "feature_is_filtered"])
            )
        )

        repr_str = repr(group)

        assert repr_str.startswith("GroupByAnnData:")
        assert "├── Observations:" in repr_str
        assert "├── Variables:" in repr_str
        assert "└── AnnData:" in repr_str

        cell_type = group.obs_dict["Cell_label"]
        disease = group.obs_dict["disease"]
        feature_type = group.var_dict["feature_type"]
        feature_is_filtered = group.var_dict["feature_is_filtered"]

        assert f"Cell_label: {cell_type}" in repr_str
        assert f"disease: {disease}" in repr_str
        assert f"feature_type: {feature_type}" in repr_str
        assert f"feature_is_filtered: {feature_is_filtered}" in repr_str

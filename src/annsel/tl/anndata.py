from collections.abc import Mapping

import anndata as ad

from annsel.core.typing import Predicates
from annsel.tl._accessor import BaseAccessor
from annsel.tl._filter import _filter
from annsel.tl._group_by import GroupByAnndata
from annsel.tl._select import _select


@ad.register_anndata_namespace("an")
class AnnselAccessor(BaseAccessor[ad.AnnData, GroupByAnndata]):
    """Methods available on ``adata.an`` after importing Annsel."""

    _group_type = GroupByAnndata

    def __init__(self, adata: ad.AnnData):
        super().__init__(adata)

    def filter(
        self,
        obs: Predicates | None = None,
        var: Predicates | None = None,
        x: Predicates | None = None,
        obs_names: Predicates | None = None,
        var_names: Predicates | None = None,
        obsm: Mapping[str, Predicates] | None = None,
        varm: Mapping[str, Predicates] | None = None,
        layer: str | None = None,
        copy: bool = False,
    ) -> ad.AnnData:
        """Keep observations and variables that meet the specified conditions.

        Parameters
        ----------
        obs
            Test columns in ``adata.obs`` to keep matching observations.
        var
            Test columns in ``adata.var`` to keep matching variables.
        x
            Test expression values in ``adata.X`` to keep observations.
            Use variable names as column names.
        obs_names
            Match observation IDs with :data:`annsel.core.expr.obs_names`.
        var_names
            Match variable IDs with :data:`annsel.core.expr.var_names`.
        obsm
            Map keys in ``adata.obsm`` to conditions on matrix columns.
            Each condition filters observations.
        varm
            Map keys in ``adata.varm`` to conditions on matrix columns.
            Each condition filters variables.
        layer
            Evaluate ``x`` on ``adata.layers[layer]`` instead of ``adata.X``.
        copy
            Return an independent copy instead of a view.

        Returns
        -------
        The subset of observations and variables, with aligned annotations.

        Raises
        ------
        ValueError
            If you pass ``layer`` without ``x``.

        See Also
        --------
        annsel.AnnselAccessor.select : Keep columns by name.
        annsel.core.expr.col : Build a column expression.

        Notes
        -----
        A tuple of conditions requires all of them to match. Use ``|`` for alternatives.
        Filtering with ``x`` converts the features named in the condition to a
        dense table. Selectors and ``nw.all()`` convert the entire matrix or layer.

        Examples
        --------
        >>> import annsel as an
        >>> adata = an.datasets.leukemic_bone_marrow_dataset()
        >>> monocytes = an.col("Cell_label") == "Classical Monocytes"
        >>> adata.an.filter(obs=monocytes).shape
        (9935, 458)
        >>> adata.an.filter(var=an.col("vst.mean") >= 3).shape
        (31586, 67)
        >>> adata.an.filter(obs=monocytes, var=an.col("vst.mean") >= 3).shape
        (9935, 67)

        See :ref:`tutorial-filter` for layers, embeddings, and index labels.
        """
        _adata = _filter(self._obj, obs, var, x, obs_names, var_names, obsm, varm, layer)
        return _adata if not copy else _adata.copy()

    def select(
        self,
        obs: Predicates | None = None,
        var: Predicates | None = None,
        x: Predicates | None = None,
        copy: bool = False,
    ) -> ad.AnnData:
        """Select annotation columns and features by name, pattern, or dtype.

        Parameters
        ----------
        obs
            Columns to keep in ``adata.obs``, or expressions that compute new
            ones. All observations remain.
        var
            Columns to keep in ``adata.var``, or expressions that compute new
            ones. This does not select genes.
        x
            Features to keep by name in ``adata.var_names``. This also subsets
            the rows of ``adata.var`` and other variable-aligned data.
        copy
            Return an independent copy instead of a view when only ``x`` is given.

        Returns
        -------
        An AnnData object with the selected columns in the order you list them.
        Omitted arguments keep all columns on the corresponding table or matrix.

        Raises
        ------
        ValueError
            If an ``obs`` or ``var`` expression changes the length of the axis,
            or if ``x`` renames or computes a feature.

        See Also
        --------
        annsel.AnnselAccessor.filter : Subset observations and variables by value.
        annsel.core.expr.col : Specify one or more column names.

        Notes
        -----
        Use ``an.selectors`` to select columns by name pattern or dtype.
        For ``x``, selectors use the variable names and the matrix dtype without
        densifying sparse matrices. Selecting ``obs`` or ``var`` always returns
        a copy, which loads the result into memory if ``adata`` is backed.

        Examples
        --------
        >>> import annsel as an
        >>> adata = an.datasets.leukemic_bone_marrow_dataset()
        >>> subset = adata.an.select(
        ...     obs=an.col(["Cell_label", "sex"]),
        ...     var=an.col("feature_name"),
        ...     x=an.col("ENSG00000205336"),
        ... )
        >>> subset.shape
        (31586, 1)

        Compute a column by giving an expression a new name:

        >>> scaled = (an.col("vst.mean") * 2).alias("double_mean")
        >>> adata.an.select(var=scaled).var.columns.tolist()
        ['double_mean']

        See :ref:`tutorial-select` for the distinction between ``var`` and ``x``.
        """
        _adata = _select(self._obj, obs, var, x)
        return _adata.copy() if copy and _adata.is_view else _adata

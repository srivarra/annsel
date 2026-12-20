from collections.abc import Callable, Generator, Mapping
from typing import Any, TypeVar

import anndata as ad

from annsel.core.extensions import register_anndata_accessor
from annsel.core.typing import Predicates
from annsel.tl._filter import _filter
from annsel.tl._group_by import GroupByAnndata, _group_by
from annsel.tl._select import _select

# Define type aliases
T = TypeVar("T")


@register_anndata_accessor("an")
class AnnselAccessor:
    """An extension for AnnData."""

    def __init__(self, adata: ad.AnnData):
        self._obj: ad.AnnData = adata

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

        See Also
        --------
        annsel.AnnselAccessor.select : Keep columns by name.
        annsel.core.expr.col : Build a column expression.

        Notes
        -----
        A tuple of conditions requires all of them to match. Use ``|`` for alternatives.
        Filtering with ``x`` calls :meth:`anndata.AnnData.to_df`, which converts
        the entire matrix or layer to a dense array if it is sparse.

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
        """Select annotation columns and features by name.

        Parameters
        ----------
        obs
            Columns to keep in ``adata.obs``. All observations remain.
        var
            Columns to keep in ``adata.var``. This does not select genes.
        x
            Features to keep by name in ``adata.var_names``. This also subsets
            the rows of ``adata.var`` and other variable-aligned data.
        copy
            Make an additional copy of the result.

        Returns
        -------
        An AnnData object with the selected columns. Omitted arguments keep all
        columns on the corresponding table or matrix.

        See Also
        --------
        annsel.AnnselAccessor.filter : Subset observations and variables by value.
        annsel.core.expr.col : Specify one or more column names.

        Notes
        -----
        Assigning the selected annotation tables can materialize the AnnData
        view even when ``copy=False``. Selecting with ``x`` also calls
        :meth:`anndata.AnnData.to_df`, which densifies sparse matrices.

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

        See :ref:`tutorial-select` for the distinction between ``var`` and ``x``.
        """
        _adata = _select(self._obj, obs, var, x)
        return _adata if not copy else _adata.copy()

    def group_by(
        self,
        obs: Predicates | None = None,
        var: Predicates | None = None,
        copy: bool = False,
    ) -> ad.AnnData | Generator[GroupByAnndata, None, None]:
        """Iterate over subsets grouped by observation or variable annotations.

        Parameters
        ----------
        obs
            Columns in ``obs`` that define observation groups.
        var
            Columns in ``var`` that define variable groups.
        copy
            Copy each subset instead of returning a view.

        Returns
        -------
        An iterator of groups. Each group's ``adata`` holds a subset of the
        same type as the input. Without grouping columns, return the original
        object or its copy directly.

        See Also
        --------
        annsel.GroupByAnndata : Access a subset and its grouping keys.
        annsel.AnnselAccessor.filter : Apply conditions within a group.

        Notes
        -----
        On first iteration, Annsel prepares the indices for all groups on each
        axis. It then yields one subset at a time. Grouping both axes yields
        every combination of observation and variable groups.

        Examples
        --------
        >>> import annsel as an
        >>> adata = an.datasets.leukemic_bone_marrow_dataset()
        >>> groups = adata.an.group_by(obs=an.col("donor_id"), var=an.col("feature_type"))
        >>> group = next(groups)
        >>> group.adata.is_view
        True

        See :ref:`tutorial-group-by` for iteration and group metadata.
        """
        # Handle the case where no grouping is requested
        if obs is None and var is None:
            return self._obj if not copy else self._obj.copy()

        # Otherwise, call the internal generator function
        gb_adata = _group_by(self._obj, obs, var, copy=copy)
        return gb_adata

    def pipe(self, func: Callable[..., T] | tuple[Callable[..., T], str], *args: Any, **kwargs: Any) -> Any:
        """Pass the current object to a callable and return its result.

        Parameters
        ----------
        func
            A callable accepting the object as its first argument, or a
            ``(callable, keyword)`` tuple to pass the object by keyword.
        *args
            Additional positional arguments for the callable.
        **kwargs
            Additional keyword arguments for the callable.

        Returns
        -------
        Whatever the callable returns. Continue chaining with ``.an`` only
        if the result is an AnnData object.

        Raises
        ------
        ValueError
            If the data keyword in ``func`` also appears in ``kwargs``.

        Examples
        --------
        >>> import annsel as an
        >>> adata = an.datasets.leukemic_bone_marrow_dataset()
        >>> adata.an.filter(var=an.col("vst.mean") >= 3).an.pipe(len)
        31586

        See :ref:`tutorial-pipe` for keyword arguments and Scanpy examples.
        """
        if isinstance(func, tuple):
            func, target = func
            if target in kwargs:
                raise ValueError(f"{target} is both the pipe target and a keyword argument")
            kwargs[target] = self._obj
        else:
            args = (self._obj, *args)
        return func(*args, **kwargs)

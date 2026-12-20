from collections.abc import Iterable

import narwhals as nw


def col(*names: str | Iterable[str]) -> nw.Expr:
    """Reference one or more columns by name.

    Parameters
    ----------
    *names
        Column names passed separately or as an iterable.

    Returns
    -------
    A Narwhals expression. The method argument determines which table or
    matrix supplies the columns.

    See Also
    --------
    annsel.AnnselAccessor.filter : Keep rows matching an expression.
    annsel.AnnselAccessor.select : Choose columns by name.

    Examples
    --------
    >>> import annsel as an
    >>> monocytes = an.col("Cell_label") == "Classical Monocytes"
    >>> annotations = an.col(["Cell_label", "sex"])
    """
    return nw.col(*names)


obs_names: nw.Expr = col("obs_names")
"""
Match observation index labels in the ``obs_names`` argument to ``filter``.

Examples
--------
>>> import annsel as an
>>> adata = an.datasets.leukemic_bone_marrow_dataset()
>>> subset = adata.an.filter(obs_names=an.obs_names.str.starts_with("645"))
"""

var_names: nw.Expr = col("var_names")
"""Match variable index labels in the ``var_names`` argument to ``filter``.

Examples
--------
>>> import annsel as an
>>> adata = an.datasets.leukemic_bone_marrow_dataset()
>>> subset = adata.an.filter(var_names=an.var_names.str.starts_with("ENSG"))
"""

# Expressions

{func}`an.col <annsel.core.expr.col>` builds a [Narwhals expression](https://narwhals-dev.github.io/narwhals/api-reference/expr/).
It doesn't read data until you pass it to a method. For example, `obs=an.col("cell_type")`
refers to a column in `adata.obs`, while `x=an.col("CD3D")` refers to a feature named `CD3D`.

| Operation | Expression |
| --- | --- |
| Select multiple columns | `an.col(["cell_type", "donor"])` |
| Match one value | `an.col("cell_type") == "B cell"` |
| Match any listed value | `an.col("cell_type").is_in(["B cell", "T cell"])` |
| Set a threshold | `an.col("n_genes") >= 200` |
| Match a string prefix | `an.col("gene_symbol").str.starts_with("MT-")` |
| Match index labels | `an.var_names.str.starts_with("ENSG")` |

Combine conditions with `&` for AND or `|` for OR. Parenthesize each comparison.
Passing a tuple to `filter` also requires every condition to match.

```python
adata.an.filter(obs=(an.col("n_genes") >= 200) & (an.col("donor") == "A"))
adata.an.filter(obs=(an.col("n_genes") >= 200, an.col("donor") == "A"))
```

See {ref}`tutorial-filter` for examples using the sample dataset.

```{eval-rst}
.. currentmodule:: annsel.core.expr
.. autosummary::
   :toctree: ../generated/

   col
   obs_names
   var_names
```

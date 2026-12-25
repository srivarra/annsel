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

## Combine columns

These [Narwhals functions](https://narwhals-dev.github.io/narwhals/api-reference/narwhals/) are also available on `an`.

| Function | Result |
| --- | --- |
| `an.sum_horizontal("CD3D", "CD3E")` | Sum of the values |
| `an.mean_horizontal("CD3D", "CD3E")` | Mean of the values |
| `an.any_horizontal(..., ignore_nulls=True)` | True if any condition is true |
| `an.all_horizontal(..., ignore_nulls=True)` | True if every condition is true |
| `an.concat_str("donor", "batch", separator="-")` | Values joined into one string |
| `an.when(condition).then(value).otherwise(value)` | One of two values, depending on a condition |
| `an.lit("A")` | A constant. Without it, `then` and `otherwise` read strings as column names. |

Keep cells by their total expression of two genes:

```python
adata.an.filter(x=an.sum_horizontal("CD3D", "CD3E") > 2)
```

Group cells by a label you compute:

```python
depth = an.when(an.col("n_genes") >= 200).then(an.lit("deep")).otherwise(an.lit("shallow"))
adata.an.group_by(obs=depth.alias("depth"))
```

## Compare within groups

Add `.over()` to compute a value for each group and compare every row with it.
This keeps the cell with the most genes from each donor, including ties:

```python
adata.an.filter(obs=an.col("n_genes") == an.col("n_genes").max().over("donor"))
```

This keeps cells above the mean for their donor:

```python
adata.an.filter(obs=an.col("n_genes") > an.col("n_genes").mean().over("donor"))
```

## Selectors

`an.selectors` exposes [Narwhals selectors](https://narwhals-dev.github.io/narwhals/api-reference/selectors/).
Use `an.col` when you know the column names. Use a selector when the names depend on the dataset.

```python
from annsel import selectors as cs

adata.an.select(obs=cs.categorical(), var=cs.matches(r"^vst\."))
```

| Selector | Columns to keep |
| --- | --- |
| `cs.all()` | All columns |
| `cs.matches("^qc_")` | Names starting with `qc_` |
| `cs.numeric()` | Numeric columns |
| `cs.boolean()` | Boolean columns |
| `cs.categorical()` | Categorical columns |
| `cs.string()` | String columns |
| `cs.datetime()` | Datetime columns |
| `cs.by_dtype(nw.Float32)` | 32-bit floats, with `import narwhals as nw` |

Combine selectors with `&` for intersection, `|` for union, or `~` for complement.

```python
adata.an.select(
    obs=cs.numeric() & cs.matches("^qc_"),
    var=~cs.matches("_id$"),
    x=cs.matches("^MT-"),
)
```

`matches` checks column names, not values. For `x`, it checks `var_names`.
To filter cells by a value instead, use `adata.an.filter(obs=an.col("cell_type") == "B cell")`.

A selector that matches no `obs` or `var` columns keeps the axis and removes its annotations.
An `x` selector that matches no features returns zero variables.

## Predicate types

`Predicate` is the type alias for a single input: a Narwhals expression, a column name, or a Narwhals series.
`Predicates` accepts a single input or an iterable of inputs. The method determines which inputs to use.

- {meth}`~annsel.AnnselAccessor.filter` expects boolean conditions, such as `an.col("age") >= 18`.
- {meth}`~annsel.AnnselAccessor.select` expects column selections, such as `an.col(["age", "donor"])`. For `obs` and `var`, it also accepts computed columns, such as `(an.col("age") >= 18).alias("adult")`.
- {meth}`~annsel.AnnselAccessor.group_by` expects grouping keys, such as `an.col("donor")`.

```{eval-rst}
.. currentmodule:: annsel.core.typing

.. autosummary::
   :toctree: ../generated

   Predicate
   Predicates
```

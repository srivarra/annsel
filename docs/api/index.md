# API reference

Import Annsel to register the `adata.an` namespace on {class}`~anndata.AnnData` objects.

```python
import annsel as an
```

## AnnData accessor

Call these methods on `adata.an`, for example `adata.an.filter(obs=an.col("n_genes") >= 200)`.

```{eval-rst}
.. currentmodule:: annsel

.. autosummary::
   :nosignatures:

   ~AnnselAccessor.filter
   ~AnnselAccessor.select
   ~AnnselAccessor.group_by
   ~AnnselAccessor.pipe
```

## Expressions

Use `an.col` for columns and `an.obs_names` or `an.var_names` for index labels.
See {doc}`core` for operators and examples.

```{eval-rst}
.. currentmodule:: annsel.core.expr

.. autosummary::
   :nosignatures:

   col
   obs_names
   var_names
```

## Group objects

```{eval-rst}
.. currentmodule:: annsel

.. autosummary::
   :nosignatures:

   Group
   GroupByAnndata
```

## Extensions

Use {func}`anndata.register_anndata_namespace` to {doc}`add your own namespace <extensions>`.

## Datasets

```{eval-rst}
.. currentmodule:: annsel.datasets

.. autosummary::
   :nosignatures:

   leukemic_bone_marrow_dataset
```

## Types

{data}`~annsel.core.typing.Predicate` describes a single input.
{obj}`~annsel.core.typing.Predicates` also accepts an iterable of inputs.
See {doc}`types` for how each method uses them.

```{toctree}
:hidden:
:maxdepth: 2

tools
mudata
core
groups
extensions
datasets
types
```

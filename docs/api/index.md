# API reference

```{toctree}
:hidden:
:maxdepth: 2

tools
mudata
core
groups
datasets
```

Import Annsel to register the `.an` namespace on {class}`~anndata.AnnData` and, when installed, MuData objects.

```python
import annsel as an
```

## AnnData

Call these methods on `adata.an`. See the {doc}`AnnData examples <tools>` for usage.

```{eval-rst}
.. currentmodule:: annsel

.. autosummary::
   :nosignatures:

   ~AnnselAccessor.filter
   ~AnnselAccessor.select
   ~AnnselAccessor.group_by
   ~AnnselAccessor.pipe
```

## MuData

Call these methods on `mdata.an`. See {doc}`mudata` for installation and examples.

| Method | Use it to |
| --- | --- |
| [`filter`](mudata.md#filter) | Filter global annotations or apply conditions to individual modalities. |
| [`select`](mudata.md#select) | Keep specific modalities, annotation columns, or features. |
| [`group_by`](mudata.md#group-and-pipe) | Iterate over subsets defined by global annotations. |
| [`pipe`](mudata.md#group-and-pipe) | Pass the MuData object to a function. |

With [MuLink](mudata.md#follow-mulink-feature-links), `filter` can also keep linked features across modalities.

## Expressions

Use `an.col` for columns and `an.obs_names` or `an.var_names` for index labels.
Use [`an.selectors`](core.md#selectors) to choose columns by name pattern or dtype.
Use [functions such as `an.sum_horizontal`](core.md#combine-columns) to combine several columns.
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

See {doc}`groups` for the subset and grouping keys available on each result.

```{eval-rst}
.. currentmodule:: annsel

.. autosummary::
   :nosignatures:

   Group
   GroupByAnndata
```

## Datasets

See {doc}`datasets` for download and caching details.

```{eval-rst}
.. currentmodule:: annsel.datasets

.. autosummary::
   :nosignatures:

   leukemic_bone_marrow_dataset
```

# Group objects

Each item from {meth}`~annsel.AnnselAccessor.group_by` pairs a subset with its grouping keys.
Use `group.data` for either AnnData or {doc}`MuData <mudata>`. The container-specific
names `group.adata` and `group.mdata` refer to the same subset.

`Group[T]` preserves the container type in functions that work with either kind of group:

```python
import annsel as an

def subset[T](group: an.Group[T]) -> T:
    return group.data
```

Use `group.obs_dict` or `group.var_dict` to label the result.

```{eval-rst}
.. currentmodule:: annsel

.. autosummary::
   :nosignatures:
   :toctree: ../generated

   Group
   GroupByAnndata
```

See {ref}`tutorial-group-by` for a plotting example.

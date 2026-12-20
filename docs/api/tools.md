# AnnData accessor

Importing `annsel` registers `adata.an` on both new and existing AnnData objects.
Use `an` for the imported module and `adata.an` for methods bound to your data.

```python
import annsel as an

adata = an.datasets.leukemic_bone_marrow_dataset()
adata.an.filter(obs=an.col("Cell_label") == "Classical Monocytes")
```

See {doc}`../notebooks/all_of_annsel` for examples of each method.

```{eval-rst}
.. currentmodule:: annsel

.. autosummary::
    :toctree: ../generated
    :nosignatures:

    AnnselAccessor.filter
    AnnselAccessor.select
    AnnselAccessor.group_by
    AnnselAccessor.pipe
```

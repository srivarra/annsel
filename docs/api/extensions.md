# Extensions

Annsel uses {func}`anndata.register_anndata_namespace` to register `adata.an`.
To add your own methods, use AnnData's decorator directly in place of the removed
`annsel.register_anndata_accessor`. Choose a name that doesn't conflict with an existing attribute.

```python
import anndata as ad

@ad.register_anndata_namespace("counts")
class Counts:
    def __init__(self, adata: ad.AnnData):
        self._adata = adata

    def by(self, column: str):
        return self._adata.obs[column].value_counts()
```

AnnData checks the `adata` type annotation and caches the namespace on first access.
Call the new method on any AnnData object with the relevant observation column:

```python
import annsel as an

adata = an.datasets.leukemic_bone_marrow_dataset()
adata.counts.by("Cell_label")
```

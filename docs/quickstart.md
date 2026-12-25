# Quickstart

annsel adds an `an` accessor to {class}`~anndata.AnnData` objects once it is imported.
Its methods take {func}`an.col <annsel.core.expr.col>` expressions, built on [narwhals][], to {meth}`~annsel.AnnselAccessor.filter`, {meth}`~annsel.AnnselAccessor.select` and {meth}`~annsel.AnnselAccessor.group_by` the `obs` and `var` axes.

The example dataset needs the `datasets` extra: `pip install 'annsel[datasets]'`.

```python
import annsel as an

adata = an.datasets.leukemic_bone_marrow_dataset()

adata.an.filter(
    obs=(
        an.col(["Cell_label"]).is_in(["Classical Monocytes", "CD8+CD103+ tissue resident memory T cells"]),
        an.col(["sex"]) == "male",
    ),
    var=an.col(["vst.mean"]) >= 3,
)

adata.an.select(obs=an.col(["Cell_label"]), var=an.col(["vst.mean"]))

for group in adata.an.group_by(obs=an.col(["Cell_label"])):
    print(group)
```

The {doc}`tutorial <notebooks/all_of_annsel>` goes into more detail and the {doc}`API reference <api/index>` lists every function.

[narwhals]: https://narwhals-dev.github.io/narwhals/

# MuData

Install `pip install 'annsel[mudata]'` for the `mdata.an` namespace. Importing `annsel` registers the namespace when MuData is available.

## Filter

Pass `obs`, `var`, `obs_names`, `var_names`, `obsm`, or `varm` to filter global annotations. For modality-specific data, pass a dictionary of `an.filter()` operations to `mod`. These operations also accept `x` and `layer`.

```python
import annsel as an

subset = mdata.an.filter(
    obs=an.col("donor") == "A",
    mod={
        "rna": an.filter(var=an.col("highly_variable")),
        "atac": an.filter(var=an.col("n_cells") >= 100),
    },
)
```

On a shared axis, each filtered modality must contain the observation or feature and match the condition. On a stacked axis, each condition applies only to its own modality. For example, with `axis=0`, filtering RNA cells restricts the whole object, while filtering RNA genes leaves ATAC peaks alone. The result is a view unless you pass `copy=True`.

## Select

`select` returns a copy. List the modalities to keep and use `obs` or `var` to select global annotation columns. IDs absent from every retained modality drop out.

```python
subset = mdata.an.select(mod=["rna", "protein"], obs=an.col(["cell_type", "donor"]))
```

To select local annotations or features, use a mapping instead of a list. Only the named modalities remain. An empty `an.select()` keeps all columns in that modality.

```python
subset = mdata.an.select(mod={
    "rna": an.select(obs=an.col("n_genes"), x=an.col(["CD3D", "CD3E"])),
    "protein": an.select(),
})
```

## Group and pipe

`group_by` groups global annotation columns. Pass both `obs` and `var` to iterate over their combinations. Each {doc}`group <groups>` exposes its subset as `group.data` or `group.mdata`. Pass `copy=True` for independent subsets. Without grouping columns, the method returns the original object or its copy.

```python
for group in mdata.an.group_by(obs=an.col("donor")):
    print(group.obs_dict, group.mdata.shape)
```

`mdata.an.pipe(func)` calls `func(mdata)`. Use `mdata.an.pipe((func, "data"))` to call `func(data=mdata)` instead.

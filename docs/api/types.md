# Types

`Predicate` is the type alias for a single input: a Narwhals expression, a column name, or a Narwhals series.
`Predicates` accepts a single input or an iterable of them. The operation determines which inputs make sense.

- {meth}`~annsel.AnnselAccessor.filter` expects conditions that produce boolean values, such as `an.col("age") >= 18`. A tuple combines conditions with AND.
- {meth}`~annsel.AnnselAccessor.select` expects column selections, such as `an.col(["age", "donor"])`.
- {meth}`~annsel.AnnselAccessor.group_by` expects grouping keys, such as `an.col("donor")`.

See {doc}`core` for more examples.

```{eval-rst}
.. currentmodule:: annsel.core.typing

.. autosummary::
   :toctree: ../generated

   Predicate
   Predicates
```

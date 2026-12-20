from collections.abc import Iterable

import narwhals as nw

Predicate = nw.Expr | str | nw.Series

# Final recursive type
type Predicates = Predicate | Iterable[Predicate]

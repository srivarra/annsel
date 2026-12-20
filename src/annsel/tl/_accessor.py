from collections.abc import Callable, Iterator
from itertools import product
from typing import Any, Concatenate, Protocol, Self, overload

import numpy as np
import pandas as pd
from anndata.experimental.backed import Dataset2D

from annsel.core.typing import Predicates
from annsel.tl._group_by import Group, _groups


class _AnnotatedData(Protocol):
    @property
    def obs(self) -> pd.DataFrame | Dataset2D: ...

    @property
    def var(self) -> pd.DataFrame | Dataset2D: ...

    def __getitem__(self, index: tuple[slice | np.ndarray, slice | np.ndarray], /) -> Self: ...

    def copy(self) -> Self: ...


class BaseAccessor[T: _AnnotatedData, G: Group[Any]]:
    """Shared operations on a container of type T with group results of type G."""

    _group_type: type[G]

    def __init__(self, obj: T):
        self._obj = obj

    @overload
    def pipe[R, **P](self, func: Callable[Concatenate[T, P], R], *args: P.args, **kwargs: P.kwargs) -> R: ...

    @overload
    def pipe[R](self, func: tuple[Callable[..., R], str], *args: Any, **kwargs: Any) -> R: ...

    def pipe[R](self, func: Callable[..., R] | tuple[Callable[..., R], str], *args: Any, **kwargs: Any) -> R:
        """Pass the current object to a callable and return its result.

        Parameters
        ----------
        func
            A callable accepting the object as its first argument, or a
            ``(callable, keyword)`` tuple to pass the object by keyword.
        *args
            Additional positional arguments for the callable.
        **kwargs
            Additional keyword arguments for the callable.

        Returns
        -------
        Whatever the callable returns. Continue chaining with ``.an`` only
        if the result is an AnnData or MuData object.

        Raises
        ------
        ValueError
            If the data keyword in ``func`` also appears in ``kwargs``.

        Examples
        --------
        >>> import annsel as an
        >>> adata = an.datasets.leukemic_bone_marrow_dataset()
        >>> adata.an.filter(var=an.col("vst.mean") >= 3).an.pipe(len)
        31586

        See :ref:`tutorial-pipe` for keyword arguments and Scanpy examples.
        """
        if isinstance(func, tuple):
            func, target = func
            if target in kwargs:
                raise ValueError(f"{target} is both the pipe target and a keyword argument")
            kwargs[target] = self._obj
            return func(*args, **kwargs)
        return func(self._obj, *args, **kwargs)

    @overload
    def group_by(self, obs: None = None, var: None = None, copy: bool = False) -> T: ...

    @overload
    def group_by(self, obs: Predicates, var: Predicates | None = None, copy: bool = False) -> Iterator[G]: ...

    @overload
    def group_by(self, obs: None, var: Predicates, copy: bool = False) -> Iterator[G]: ...

    @overload
    def group_by(self, *, var: Predicates, copy: bool = False) -> Iterator[G]: ...

    def group_by(
        self, obs: Predicates | None = None, var: Predicates | None = None, copy: bool = False
    ) -> T | Iterator[G]:
        """Iterate over subsets grouped by observation or variable annotations.

        Parameters
        ----------
        obs
            Columns in ``obs`` that define observation groups.
        var
            Columns in ``var`` that define variable groups.
        copy
            Copy each subset instead of returning a view.

        Returns
        -------
        An iterator of groups. Each group's ``data`` holds a subset of the
        same type as the input. Without grouping columns, return the original
        object or its copy directly.

        Raises
        ------
        ValueError
            On iteration, if a grouping expression changes the length or
            order of the axis. Use row-wise expressions rather than reductions.

        See Also
        --------
        annsel.Group : Access a subset and its grouping keys.
        annsel.AnnselAccessor.filter : Apply conditions within a group.

        Notes
        -----
        On first iteration, Annsel prepares the indices for all groups on each
        axis. It then yields one subset at a time. Grouping both axes yields
        every combination of observation and variable groups.

        Examples
        --------
        >>> import annsel as an
        >>> adata = an.datasets.leukemic_bone_marrow_dataset()
        >>> groups = adata.an.group_by(obs=an.col("donor_id"), var=an.col("feature_type"))
        >>> group = next(groups)
        >>> group.data.is_view
        True

        See :ref:`tutorial-group-by` for iteration and group metadata.
        """
        if obs is None and var is None:
            return self._obj.copy() if copy else self._obj
        return self._iter_groups(obs, var, copy)

    def _iter_groups(self, obs: Predicates | None, var: Predicates | None, copy: bool) -> Iterator[G]:
        for (obs_keys, rows), (var_keys, cols) in product(_groups(self._obj.obs, obs), _groups(self._obj.var, var)):
            subset = self._obj[rows, cols]
            yield self._group_type(subset.copy() if copy else subset, obs_keys.copy(), var_keys.copy())

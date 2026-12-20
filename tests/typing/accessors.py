"""Static checks for the concrete accessors. The `.an` namespaces are registered at runtime."""

from collections.abc import Iterator
from typing import assert_type

from anndata import AnnData
from mudata import MuData

from annsel import AnnselAccessor, GroupByAnndata, col
from annsel.tl.mudata import GroupByMuData, MuDataAccessor


def _obs_label(data: AnnData, row: int, *, prefix: str) -> str:
    return f"{prefix}{data.obs_names[row]}"


def _modality(data: MuData, name: str) -> AnnData:
    modality = data.mod[name]
    assert isinstance(modality, AnnData)
    return modality


def check_anndata(data: AnnData) -> None:
    accessor = AnnselAccessor(data)
    assert_type(accessor.group_by(), AnnData)
    assert_type(accessor.group_by(obs=col("batch")), Iterator[GroupByAnndata])
    assert_type(accessor.group_by(var="feature"), Iterator[GroupByAnndata])
    assert_type(accessor.group_by(None, "feature"), Iterator[GroupByAnndata])
    assert_type(next(accessor.group_by("batch", "feature")).data, AnnData)
    assert_type(accessor.pipe(_obs_label, 0, prefix="cell:"), str)
    assert_type(accessor.pipe((_obs_label, "data"), row=0, prefix="cell:"), str)
    accessor.group_by(obs=42)  # ty: ignore[no-matching-overload]
    accessor.pipe(_modality, "rna")  # ty: ignore[no-matching-overload]
    accessor.pipe(_obs_label, 0)  # ty: ignore[no-matching-overload]
    accessor.pipe(_obs_label, 0, prefix=1)  # ty: ignore[no-matching-overload]


def check_mudata(data: MuData) -> None:
    accessor = MuDataAccessor(data)
    assert_type(accessor.group_by(copy=True), MuData)
    assert_type(accessor.group_by(obs="batch"), Iterator[GroupByMuData])
    assert_type(accessor.group_by(var=col("feature")), Iterator[GroupByMuData])
    assert_type(accessor.group_by(None, "feature"), Iterator[GroupByMuData])
    assert_type(next(accessor.group_by("batch", "feature")).data, MuData)
    assert_type(accessor.pipe(_modality, "rna"), AnnData)
    assert_type(accessor.pipe((_modality, "data"), name="rna"), AnnData)
    accessor.group_by(var=42)  # ty: ignore[no-matching-overload]
    accessor.pipe(_obs_label, 0, prefix="cell:")  # ty: ignore[no-matching-overload]
    accessor.pipe(_modality, 1)  # ty: ignore[no-matching-overload]

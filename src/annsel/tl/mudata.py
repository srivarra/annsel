import mudata as md

from annsel.tl._accessor import BaseAccessor
from annsel.tl._group_by import Group


class GroupByMuData(Group[md.MuData]):
    """A MuData subset and its global grouping keys."""

    @property
    def mdata(self) -> md.MuData:
        """The MuData subset, also available as ``data``."""
        return self.data


@md.register_mudata_namespace("an")
class MuDataAccessor(BaseAccessor[md.MuData, GroupByMuData]):
    """Filter, select, group, and pipe modalities through ``mdata.an``."""

    _group_type = GroupByMuData

    def __init__(self, mdata: md.MuData):
        super().__init__(mdata)

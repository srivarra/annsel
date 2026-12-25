from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Literal

import anndata as ad

ANNSEL_OS_CACHE = "annsel-cxg-datasets"

CZI_DATASETS_BASE_URL = "https://datasets.cellxgene.cziscience.com/"


@dataclass
class CXRDataset:
    """A dataclass for a dataset from the CellXGene repository.

    Attributes
    ----------
    name
        The filename of the dataset.
    sha256
        The SHA256 checksum of the dataset.
    """

    name: str
    sha256: str


class CXRDatasetsRegistry(Enum):
    """A collection of cell x gene datasets."""

    LEUKEMIC_BONE_MARROW_DONORS = CXRDataset(
        name="a48b7e8a-9db3-45f1-9729-c87738c0082f.h5ad",
        sha256="e09ea1acda5c7ca39ae42da134ea8cf9e553d99931ee3d6372316ff0137dc93a",
    )
    """
    Leukemic Bone Marrow Donors dataset.
    """

    @property
    def fname(self) -> str:
        """Return the filename.

        Returns
        -------
        The record's filename.
        """
        return self.value.name

    @property
    def sha256(self) -> str:
        """Return the SHA256 checksum.

        Returns
        -------
        The record's SHA256 checksum.
        """
        return self.value.sha256

    def fetch(self) -> Path:
        """Download and return the path to the dataset.

        Returns
        -------
        The absolute path to the dataset.

        Raises
        ------
        ImportError
            If the ``datasets`` extra is not installed.
        """
        try:
            import pooch
            import tqdm  # noqa: F401  # pooch needs it for the progress bar
        except ImportError as e:
            msg = "Downloading datasets needs extra dependencies: pip install 'annsel[datasets]'"
            raise ImportError(msg) from e

        p = pooch.create(
            path=pooch.os_cache(ANNSEL_OS_CACHE),
            base_url=CZI_DATASETS_BASE_URL,
            registry={
                self.fname: self.sha256,
            },
        )
        return Path(p.fetch(self.fname, progressbar=True))


def leukemic_bone_marrow_dataset(
    backed: bool | Literal["r", "r+"] | None = None,
) -> ad.AnnData:
    """Load bone marrow data from 15 donors with leukemia.

    Parameters
    ----------
    backed
        Use ``None`` to load the data into memory, ``"r"`` for read-only
        file access, or ``"r+"`` to allow writes to the cached file.

    Returns
    -------
    An AnnData object with 31,586 cells, 458 genes, cell type and donor
    annotations, and embeddings in ``obsm``.

    Notes
    -----
    Requires the ``datasets`` extra: ``pip install 'annsel[datasets]'``.
    The first call downloads 25.7 MB from `CELLxGENE`_.

    .. _CELLxGENE: https://cellxgene.cziscience.com/e/b3a5a10f-b1cb-4e8e-abce-bf345448625b.cxg/

    References
    ----------
    :cite:p:`Triana2021`

    Examples
    --------
    >>> import annsel as an
    >>> adata = an.datasets.leukemic_bone_marrow_dataset()
    >>> adata.shape
    (31586, 458)
    """
    _adata_path: Path = CXRDatasetsRegistry.LEUKEMIC_BONE_MARROW_DONORS.fetch()

    adata = ad.io.read_h5ad(
        str(_adata_path),
        backed=backed,
    )
    adata.strings_to_categoricals()
    return adata

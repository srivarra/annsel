# Installation

annsel needs Python {{ requires_python }} and AnnData 0.12.7 or newer.
We recommend [uv][], which installs Python for you and keeps each project’s dependencies in their own virtual environment.

## PyPI

Install the latest release from [PyPI][]:

:::::{tab-set}
::::{tab-item} uv
:sync: uv

```bash
uv add annsel
```
::::

::::{tab-item} Pip
:sync: pip

```bash
pip install annsel
```
::::
:::::

## Optional dependencies

The example datasets in {doc}`api/datasets` need the `datasets` extra:

:::::{tab-set}
::::{tab-item} uv
:sync: uv

```bash
uv add 'annsel[datasets]'
```
::::

::::{tab-item} Pip
:sync: pip

```bash
pip install 'annsel[datasets]'
```
::::
:::::

## Development version

Install the latest development version from GitHub:

:::::{tab-set}
::::{tab-item} uv
:sync: uv

```bash
uv add git+https://github.com/srivarra/annsel.git
```
::::

::::{tab-item} Pip
:sync: pip

```bash
pip install git+https://github.com/srivarra/annsel.git
```
::::
:::::

To work on annsel itself, see {doc}`contributing`.

[uv]: https://docs.astral.sh/uv/
[pypi]: https://pypi.org/project/annsel

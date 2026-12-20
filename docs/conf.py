# Configuration file for the Sphinx documentation builder.
# `scverse_doc` sets the theme and shared defaults, see https://scverse-doc.readthedocs.io
# For the full list of options, see https://www.sphinx-doc.org/page/usage/configuration.html

from datetime import datetime
from importlib.metadata import metadata

from scverse_doc.config import DEFAULTS
from scverse_doc.registry import intersphinx

# NOTE: If you installed your project in editable mode, this might be stale.
#       If this is the case, reinstall it to refresh the metadata
info = metadata("annsel")
project = info["Name"]
author = info["Author"]
copyright = f"{datetime.now():%Y}, {author}."
version = release = info["Version"]
urls = dict(pu.split(", ") for pu in info.get_all("Project-URL"))  # type: ignore
source_repository = urls["Source"]

extensions = [
    "scverse_doc",
    "scverse_misc.sphinx_ext",
    "sphinxcontrib.bibtex",
    "sphinx_autodoc_typehints",
    "IPython.sphinxext.ipython_console_highlighting",
    "sphinx.ext.linkcode",  # `scverse_doc` resolves the `[source]` links
]

myst_enable_extensions = [*DEFAULTS.myst_enable_extensions, "substitution"]
myst_substitutions = {
    "requires_python": info["Requires-Python"],
}

bibtex_bibfiles = ["references.bib"]
bibtex_reference_style = "author_year"
typehints_defaults = "braces"
always_use_bars_union = True  # use `|` instead of `Union` in types even when building with Python ≤3.14

# The tutorial notebook is stored without outputs, so execute it (and cache the results).
nb_execution_mode = "cache"

intersphinx_mapping = intersphinx() | {
    "narwhals": ("https://narwhals-dev.github.io/narwhals", None),
}

html_static_path = ["_static"]
html_css_files = ["css/custom.css"]

xref_overrides = {
    # If building the documentation fails because a type annotation links to a private path
    # (e.g. `igraph._igraph.GraphBase`), map it to the documented name here.
    # For a missing link that can't be fixed this way, add it to `nitpick_ignore` instead.
    # `type` aliases are documented with the `py:type` role, but annotations reference them as classes.
    "annsel.core.typing.Predicates": ("py:type", "annsel.core.typing.Predicates"),
}

nitpick_ignore = [
    ("py:class", "T"),  # Group[T].data is a type parameter, not a Python class.
    ("py:data", "typing.Union"),
    ("py:class", "annsel.tl.anndata.T"),  # the `TypeVar` of `AnnselAccessor.pipe`
]

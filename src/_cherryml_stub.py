"""Make `import peint` work without cherryml.

PEINT declares `cherryml @ git+https://github.com/songlab-cal/CherryML`. cherryml
depends on ete3, which publishes no wheel for recent Pythons, so on a machine that
cannot compile it the dependency cannot be installed at all. That blocks `import
peint` even though none of it is needed here: `peint/__init__.py` pulls in
`.models` and `.datasets`, those reach `peint.io` and `peint.utils`, and those
import names out of `cherryml.io`, `cherryml.markov_chain` and friends.

Nothing on the path this pipeline uses -- load_model -> PeintTransformerVanilla ->
forward -> logits -- calls any of those names. cherryml is used by the classical
baseline models (`peint/models/_equ.py`, `_lg.py`, `_wag.py`), by the dataset
builders, and by the simulation code, none of which s07 touches. PEINT's own
caching decorators, which do run at import time, live in `peint/caching` and are
self-contained.

So the stub satisfies the imports and nothing else. Every stubbed name raises when
called, rather than returning something harmless: if a future change puts cherryml
on the live path, it should fail loudly here instead of quietly producing numbers
that look fine. If you need the classical baselines or the simulation code, install
the real cherryml (conda has ete3) and drop `install()`.
"""
from __future__ import annotations
import sys
import types

_SUBMODULES = {
    "cherryml.io": (
        "Tree", "get_msa_num_residues", "get_msa_num_sequences", "get_msa_num_sites",
        "read_contact_map", "read_msa", "read_pickle", "read_rate_matrix",
        "read_site_rates", "read_tree", "write_msa", "write_pickle",
        "write_rate_matrix", "write_site_rates", "write_tree",
    ),
    "cherryml.markov_chain": ("matrix_exponential_reversible",
                              "FactorizedReversibleModel", "get_lg_path"),
    "cherryml.estimation_end_to_end": ("lg_end_to_end_with_cherryml_optimizer",),
    "cherryml.caching": ("secure_parallel_output", "cached", "cached_computation",
                         "cached_parallel_computation", "set_cache_dir"),
    "cherryml.utils": ("get_families", "get_process_args", "amino_acids",
                       "gap_character"),
    "cherryml.benchmarking": (),
    "cherryml.benchmarking.pfam_15k": (),
}

_MESSAGE = (
    "{name} is a cherryml stub: cherryml is not installed (its ete3 dependency has "
    "no wheel for this Python). The PEINT transformer does not need it, but this "
    "code path does. See src/_cherryml_stub.py."
)


class _Missing:
    """Imports fine, raises on use."""

    def __init__(self, name: str) -> None:
        self._name = name

    def __call__(self, *a, **k):
        raise NotImplementedError(_MESSAGE.format(name=self._name))

    def __getattr__(self, attr: str) -> "_Missing":
        return _Missing(f"{self._name}.{attr}")

    def __repr__(self) -> str:
        return f"<cherryml stub {self._name}>"


def _module(name: str, attrs: tuple[str, ...]) -> types.ModuleType:
    m = types.ModuleType(name)
    m.__doc__ = f"stub for {name}; see src/_cherryml_stub.py"
    for a in attrs:
        setattr(m, a, _Missing(f"{name}.{a}"))
    # anything not listed resolves lazily, so a new import in a later PEINT
    # release does not need this file edited
    m.__getattr__ = lambda attr, _n=name: _Missing(f"{_n}.{attr}")  # type: ignore[attr-defined]
    return m


def install() -> bool:
    """Register the stubs. No-op, returning False, if the real cherryml imports."""
    try:
        import cherryml  # noqa: F401
        return False
    except ImportError:
        pass

    root = _module("cherryml", ())
    sys.modules.setdefault("cherryml", root)
    for name, attrs in _SUBMODULES.items():
        mod = _module(name, attrs)
        sys.modules.setdefault(name, mod)
        # `from cherryml import markov_chain` looks on the parent first
        parts = name.split(".")
        parent = sys.modules[".".join(parts[:-1])]
        setattr(parent, parts[-1], mod)
    return True

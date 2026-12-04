"""GenomeIR: representación intermedia del genoma y sus circuitos."""
from . import adapters, contract
from .module import MODULE, build, run_fn

__all__ = ["MODULE", "adapters", "build", "contract", "run_fn"]

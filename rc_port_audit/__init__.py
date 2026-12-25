"""Small-network reference implementations for cumulative DC error."""
from .incremental import reduce_incremental
from .filter_neon import reduce_certified
from .oracle import audit, exact_ports
from .reducer import reduce_dc

__all__ = ["audit", "exact_ports", "reduce_dc", "reduce_incremental", "reduce_certified"]

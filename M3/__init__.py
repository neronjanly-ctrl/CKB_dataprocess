"""M3: UniProt/PDBe/RCSB Metadata Retrieval, Domain-Coverage Filtering & Top-3 Selection."""

from .selector import discover_candidate_pool, finalize_m3_selection

__all__ = ["discover_candidate_pool", "finalize_m3_selection"]

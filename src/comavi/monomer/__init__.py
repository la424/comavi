"""First-class monomer-only evaluation mode for COMAVI v9."""

from __future__ import annotations

from .afdb_fetch import AFDBFetchResult, fetch_alphafold_monomer, validate_uniprot_accession
from .pipeline import (
    MONOMER_SCOPE_INTERPRETATION,
    MonomerEvaluationResult,
    MonomerVariantRecord,
    run_monomer_evaluation,
)

__all__ = [
    "AFDBFetchResult",
    "MONOMER_SCOPE_INTERPRETATION",
    "MonomerEvaluationResult",
    "MonomerVariantRecord",
    "fetch_alphafold_monomer",
    "run_monomer_evaluation",
    "validate_uniprot_accession",
]

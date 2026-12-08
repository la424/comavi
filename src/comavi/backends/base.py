"""Abstract EnergyBackend interface and registry for COMAVI v9."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


class MissingBackendDependencyError(RuntimeError):
    """Raised when an optional experimental backend dependency (e.g., PyTorch) is unavailable."""


@dataclass(frozen=True)
class BackendEnergyResult:
    """Standardized output contract returned by every EnergyBackend."""

    backend_name: str
    variant_id: str
    status: str
    energetics_status: str
    validation_status: str
    license_type: str
    monomer_ddg: float | None = None
    monomer_sd: float | None = None
    complex_fold_ddg: float | None = None
    complex_fold_sd: float | None = None
    binding_ddg: float | None = None
    binding_sd: float | None = None
    mechanism_call: str | None = None
    qc_results: tuple[dict[str, Any], ...] = ()
    advisories: tuple[str, ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "backend_name": self.backend_name,
            "variant_id": self.variant_id,
            "status": self.status,
            "energetics_status": self.energetics_status,
            "validation_status": self.validation_status,
            "license_type": self.license_type,
            "monomer_ddg": self.monomer_ddg,
            "monomer_sd": self.monomer_sd,
            "complex_fold_ddg": self.complex_fold_ddg,
            "complex_fold_sd": self.complex_fold_sd,
            "binding_ddg": self.binding_ddg,
            "binding_sd": self.binding_sd,
            "mechanism_call": self.mechanism_call,
            "qc_results": list(self.qc_results),
            "advisories": list(self.advisories),
            "metadata": dict(self.metadata),
        }


class EnergyBackend(ABC):
    """Abstract base class for pluggable COMAVI v9 energy backends."""

    name: str
    supports_monomer: bool
    supports_ppi_binding: bool
    license_type: str
    validation_status: str

    @abstractmethod
    def score_variant(
        self,
        *,
        structure_path: str | Path,
        chain_id: str,
        position: int,
        ref_aa: str,
        alt_aa: str,
        variant_id: str | None = None,
        partner_chains: tuple[str, ...] = (),
        **kwargs: Any,
    ) -> BackendEnergyResult:
        """Evaluate a single missense variant on a supplied structure."""


_BACKEND_REGISTRY: dict[str, type[EnergyBackend]] = {}


def register_backend(backend_cls: type[EnergyBackend]) -> None:
    """Register an EnergyBackend subclass by its canonical lowercase name."""

    key = str(backend_cls.name).strip().lower()
    _BACKEND_REGISTRY[key] = backend_cls


def list_backends() -> dict[str, dict[str, Any]]:
    """Return metadata for all registered backends."""

    return {
        key: {
            "name": cls.name,
            "supports_monomer": cls.supports_monomer,
            "supports_ppi_binding": cls.supports_ppi_binding,
            "license_type": cls.license_type,
            "validation_status": cls.validation_status,
        }
        for key, cls in sorted(_BACKEND_REGISTRY.items())
    }


def get_backend(name: str, **kwargs: Any) -> EnergyBackend:
    """Instantiate a registered EnergyBackend by name."""

    key = str(name).strip().lower().replace("-", "_")
    if key not in _BACKEND_REGISTRY:
        available = ", ".join(sorted(_BACKEND_REGISTRY))
        raise KeyError(f"Unknown EnergyBackend '{name}'. Registered backends: {available}")
    return _BACKEND_REGISTRY[key](**kwargs)

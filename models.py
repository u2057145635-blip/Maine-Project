from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Dict, List, Optional
import numpy as np

# CODATA conversion factor from Hartree (E_h) to electron-volts (eV)
HARTREE_TO_EV = 27.211386245988


class PointType(str, Enum):
    """Classification of stationary points on the potential energy surface."""
    MINIMUM = "minimum"
    TRANSITION_STATE = "ts"


class MethodRung(str, Enum):
    """Classification of electronic-structure methods across Jacob's ladder."""
    GGA = "GGA"
    META_GGA = "Meta-GGA"
    HYBRID_GGA = "Hybrid-GGA"
    HYBRID_META_GGA = "Hybrid-Meta-GGA"
    RANGE_SEPARATED = "Range-Separated Hybrid"
    DOUBLE_HYBRID = "Double-Hybrid"
    COUPLED_CLUSTER = "Coupled-Cluster"


@dataclass(frozen=True)
class StationaryPoint:
    """Represents a minimum or transition state on the PES."""
    name: str                                # e.g., "M1", "M4", "TS12"
    point_type: PointType                    # minimum or transition state
    symbols: List[str]                       # Atomic symbols, e.g., ['C', 'C', 'N', ...]
    coordinates: np.ndarray                  # Cartesian coordinates of shape (N_atoms, 3) in Angstroms
    imaginary_freq: Optional[float] = None   # Imaginary vibrational frequency in cm^-1 (for TS)

    @property
    def n_atoms(self) -> int:
        """Total number of atoms in the molecule."""
        return len(self.symbols)


@dataclass(frozen=True)
class ElectronicMethod:
    """Represents a DFT functional or Coupled-Cluster method paired with a basis set."""
    name: str                # e.g., "Pr2SCAN50", "CCSDT(Q)"
    rung: MethodRung         # Rung on Jacob's ladder or Coupled-Cluster
    basis_set: str           # e.g., "cc-pVTZ", "cc-pVQZ"

    @property
    def label(self) -> str:
        """Unique string identifier combining method name and basis set."""
        return f"{self.name}/{self.basis_set}"


@dataclass(frozen=True)
class CalculationRecord:
    """Stores a single electronic-structure calculation result for a stationary point."""
    point_name: str
    method: ElectronicMethod
    energy_hartree: float
    converged: bool = True
    geometry: Optional[StationaryPoint] = None


@dataclass
class PESDataset:
    """Central container holding stationary-point geometries and benchmark records."""
    reference_geometries: Dict[str, StationaryPoint] = field(default_factory=dict)
    records: List[CalculationRecord] = field(default_factory=list)

    def add_geometry(self, point: StationaryPoint) -> None:
        """Registers a reference stationary-point geometry."""
        self.reference_geometries[point.name] = point

    def add_record(self, record: CalculationRecord) -> None:
        """Appends a single calculation record to the dataset."""
        self.records.append(record)

    def get_methods(self, basis_set: Optional[str] = None) -> List[ElectronicMethod]:
        """Returns all unique electronic methods, optionally filtered by basis set."""
        seen: Dict[str, ElectronicMethod] = {}
        for rec in self.records:
            if basis_set is None or rec.method.basis_set == basis_set:
                seen[rec.method.label] = rec.method
        return list(seen.values())

    def get_relative_energies(
        self,
        method_label: str,
        reference_point: str = "M4",
        only_converged: bool = True,
    ) -> Dict[str, float]:
        """Computes relative energies in eV referenced to `reference_point` (default: M4)."""
        filtered = [
            r for r in self.records
            if r.method.label == method_label and (not only_converged or r.converged)
        ]
        energy_map = {r.point_name: r.energy_hartree for r in filtered}

        if reference_point not in energy_map:
            raise ValueError(
                f"Reference point '{reference_point}' not found for method '{method_label}'."
            )

        ref_energy = energy_map[reference_point]
        return {
            pt: (e_ha - ref_energy) * HARTREE_TO_EV
            for pt, e_ha in energy_map.items()
        }

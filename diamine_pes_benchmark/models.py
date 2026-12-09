"""Core data structures for the diaminoethane radical cation benchmark."""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Dict, List, Optional

import numpy as np

__authors__ = "Neda Zolghadri Jahromi"
__date__ = "2026-12-02"

# CODATA conversion factor from Hartree to electron-volts.
HARTREE_TO_EV = 27.211386245988


class PointType(str, Enum):
    """Classification of stationary points on a potential energy surface."""

    MINIMUM = "minimum"
    TRANSITION_STATE = "transition_state"


class MethodRung(str, Enum):
    """Classification of electronic-structure methods on Jacob's ladder."""

    GGA = "GGA"
    META_GGA = "Meta-GGA"
    HYBRID_GGA = "Hybrid-GGA"
    HYBRID_META_GGA = "Hybrid-Meta-GGA"
    RANGE_SEPARATED = "Range-Separated Hybrid"
    DOUBLE_HYBRID = "Double-Hybrid"
    COUPLED_CLUSTER = "Coupled-Cluster"


@dataclass(frozen=True)
class StationaryPoint:
    """Represent a minimum or transition state on a potential energy surface.

    :param name:
        Identifier of the stationary point (for example, "M1" or "TS12").
    :param point_type:
        Classification as a minimum or transition state.
    :param symbols:
        Ordered list of atomic symbols.
    :param coordinates:
        Cartesian coordinates of shape (number_of_atoms, 3) in Angstroms.
    :param imaginary_frequency:
        Imaginary vibrational frequency in inverse centimeters for a
        transition state.
    """

    name: str
    point_type: PointType
    symbols: List[str]
    coordinates: np.ndarray
    imaginary_frequency: Optional[float] = None

    @property
    def number_of_atoms(self) -> int:
        """Return the total number of atoms in the molecule.

        :return:
            Total number of atoms.
        """
        return len(self.symbols)


@dataclass(frozen=True)
class ElectronicMethod:
    """Represent a quantum-chemical method paired with a basis set.

    :param name:
        Name of the functional or wave-function method.
    :param rung:
        Category on Jacob's ladder or Coupled-Cluster hierarchy.
    :param basis_set:
        Basis set identifier (for example, "cc-pVTZ").
    """

    name: str
    rung: MethodRung
    basis_set: str

    @property
    def label(self) -> str:
        """Return a unique label combining method name and basis set.

        :return:
            Formatted string containing method name and basis set.
        """
        return f"{self.name}/{self.basis_set}"


@dataclass(frozen=True)
class CalculationRecord:
    """Store a single electronic-structure calculation result.

    :param point_name:
        Name of the stationary point.
    :param method:
        Electronic-structure method and basis set used.
    :param energy_hartree:
        Total electronic energy in Hartree.
    :param converged:
        Flag indicating whether the calculation converged.
     :param scf_converged:
        Flag indicating whether SCF converged at least once.
    :param opt_converged:
        Flag indicating whether geometry optimization converged.
    :param terminated_normally:
        Flag indicating whether ORCA terminated normally.
    :param imaginary_freq_count:
        Number of imaginary (negative) vibrational frequencies.
    :param geometry:
        Optional stationary-point geometry associated with this record.
    """

    point_name: str
    method: ElectronicMethod
    energy_hartree: float
    converged: bool = True
    scf_converged: bool = True
    opt_converged: bool = False
    terminated_normally: bool = True
    imaginary_freq_count: int = 0
    geometry: Optional[StationaryPoint] = None


@dataclass
class PotentialEnergySurfaceDataset:
    """Central container holding stationary-point geometries and records.

    :param reference_geometries:
        Dictionary mapping stationary-point names to geometries.
    :param records:
        List of electronic-structure calculation records.
    """

    reference_geometries: Dict[str, StationaryPoint] = field(
        default_factory=dict
    )
    records: List[CalculationRecord] = field(default_factory=list)

    def add_geometry(self, point: StationaryPoint) -> None:
        """Register a reference stationary-point geometry.

        :param point:
            Stationary-point geometry to store.
        :return:
            None.
        """
        self.reference_geometries[point.name] = point

    def add_record(self, record: CalculationRecord) -> None:
        """Append a single calculation record to the dataset.

        :param record:
            Calculation record to append.
        :return:
            None.
        """
        self.records.append(record)

    def get_methods(
        self, basis_set: Optional[str] = None
    ) -> List[ElectronicMethod]:
        """Return unique electronic methods, optionally filtered by basis set.

        :param basis_set:
            Optional basis set name used to filter methods.
        :return:
            List of unique electronic methods.
        """
        seen_methods: Dict[str, ElectronicMethod] = {}
        for record in self.records:
            if basis_set is None or record.method.basis_set == basis_set:
                seen_methods[record.method.label] = record.method
        return list(seen_methods.values())

    def get_relative_energies(
        self,
        method_label: str,
        reference_point: str = "M4",
        only_converged: bool = True,
    ) -> Dict[str, float]:
        """Compute relative energies in electron-volts.

        :param method_label:
            Combined method and basis set label (for example,
            "Pr2SCAN50/cc-pVTZ").
        :param reference_point:
            Name of the stationary point used as the zero-energy reference.
        :param only_converged:
            If True, exclude calculations that did not converge.
        :return:
            Dictionary mapping stationary-point names to relative energies
            in electron-volts.
        """
        filtered_records = [
            record
            for record in self.records
            if record.method.label == method_label
            and (not only_converged or record.converged)
        ]
        energy_map = {
            record.point_name: record.energy_hartree
            for record in filtered_records
        }

        if reference_point not in energy_map:
            raise ValueError(
                f"Reference point '{reference_point}' not found "
                f"for method '{method_label}'."
            )

        reference_energy = energy_map[reference_point]
        return {
            point_name: (energy_hartree - reference_energy) * HARTREE_TO_EV
            for point_name, energy_hartree in energy_map.items()
        }

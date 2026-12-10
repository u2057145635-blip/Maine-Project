"""Unit tests for core data structures in diamine_pes_benchmark.models."""

import numpy as np
import pytest

from diamine_pes_benchmark.models import (
    HARTREE_TO_EV,
    CalculationRecord,
    ElectronicMethod,
    MethodRung,
    PointType,
    PotentialEnergySurfaceDataset,
    StationaryPoint,
)


def test_stationary_point_atom_count_and_fields():
    """Verify atom count property and stationary point attributes."""
    coords = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.45, 0.0, 0.0],
            [-0.5, 1.2, 0.0],
        ],
        dtype=float,
    )
    point = StationaryPoint(
        name="TS12",
        point_type=PointType.TRANSITION_STATE,
        symbols=["C", "N", "H"],
        coordinates=coords,
        imaginary_frequency=-245.5,
    )

    assert point.name == "TS12"
    assert point.point_type == PointType.TRANSITION_STATE
    assert point.number_of_atoms == 3
    assert point.imaginary_frequency == pytest.approx(-245.5)


def test_electronic_method_label():
    """Verify canonical method label formatting."""
    method = ElectronicMethod(
        name="Pr2SCAN50",
        rung=MethodRung.DOUBLE_HYBRID,
        basis_set="cc-pVTZ",
    )

    assert method.label == "Pr2SCAN50/cc-pVTZ"


def test_dataset_relative_energies_and_convergence_filter():
    """Verify relative energy calculation in eV and converged filtering."""
    method = ElectronicMethod(
        name="Pr2SCAN50",
        rung=MethodRung.DOUBLE_HYBRID,
        basis_set="cc-pVTZ",
    )
    dataset = PotentialEnergySurfaceDataset()
    dataset.add_record(
        CalculationRecord(
            point_name="M4",
            method=method,
            energy_hartree=-190.500000,
            converged=True,
        )
    )
    dataset.add_record(
        CalculationRecord(
            point_name="M1",
            method=method,
            energy_hartree=-190.489000,
            converged=True,
        )
    )
    dataset.add_record(
        CalculationRecord(
            point_name="TS12",
            method=method,
            energy_hartree=-190.400000,
            converged=False,
        )
    )

    rel_converged = dataset.get_relative_energies(
        method_label="Pr2SCAN50/cc-pVTZ",
        reference_point="M4",
        only_converged=True,
    )
    assert rel_converged["M4"] == pytest.approx(0.0)
    assert rel_converged["M1"] == pytest.approx(0.011 * HARTREE_TO_EV)
    assert "TS12" not in rel_converged

    rel_all = dataset.get_relative_energies(
        method_label="Pr2SCAN50/cc-pVTZ",
        reference_point="M4",
        only_converged=False,
    )
    assert "TS12" in rel_all
    assert rel_all["TS12"] == pytest.approx(0.100 * HARTREE_TO_EV)


def test_dataset_missing_reference_raises_value_error():
    """Verify ValueError is raised when reference point is absent."""
    method = ElectronicMethod(
        name="B3LYP",
        rung=MethodRung.HYBRID_GGA,
        basis_set="def2-TZVP",
    )
    dataset = PotentialEnergySurfaceDataset()
    dataset.add_record(
        CalculationRecord(
            point_name="M1",
            method=method,
            energy_hartree=-190.450000,
        )
    )

    with pytest.raises(ValueError):
        dataset.get_relative_energies(
            method_label="B3LYP/def2-TZVP",
            reference_point="M4",
        )

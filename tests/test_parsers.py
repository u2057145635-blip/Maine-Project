"""Unit and integration tests for diamine_pes_benchmark.parsers."""

import pytest

from diamine_pes_benchmark.models import (
    CalculationRecord,
    ElectronicMethod,
    MethodRung,
    PotentialEnergySurfaceDataset,
)

try:
    from diamine_pes_benchmark.parsers import read_orca_output
except ImportError:
    from parsers import read_orca_output


CC_METHODS = [
    "CCSD",
    "CCSD(T)",
    "CCSD-F12",
    "CCSD(T)-F12",
    "CC2",
    "CC3",
]
BASIS_SETS = [
    "cc_pvdz",
    "cc_pvtz",
    "cc_pvqz",
    "CBS(2/3)",
    "CBS(3/4)",
    "cc-pvdz-F12",
    "cc-pvtz-F12",
    "cc-pvqz-F12",
]

CONVERGED_TS_LOG = """\
FINAL SINGLE POINT ENERGY     -190.512345678900
SCF CONVERGED AFTER 14 CYCLES
THE OPTIMIZATION HAS CONVERGED
VIBRATIONAL FREQUENCIES
   0:      0.00 cm**-1
   1:   -185.40 cm**-1
   2:    512.30 cm**-1
ORCA TERMINATED NORMALLY
"""

UNCONVERGED_LOG = """\
FINAL SINGLE POINT ENERGY     -190.410000000000
"""


def _default_rung() -> MethodRung:
    """Select a valid MethodRung enum member from models.py."""
    for candidate in ("COUPLED_CLUSTER", "WAVEFUNCTION", "POST_HF", "OTHER"):
        if hasattr(MethodRung, candidate):
            return getattr(MethodRung, candidate)
    return next(iter(MethodRung))


def _make_cc_method(method_name: str, basis_set: str) -> ElectronicMethod:
    """Build an ElectronicMethod instance for coupled-cluster benchmarks."""
    return ElectronicMethod(
        name=method_name,
        rung=_default_rung(),
        basis_set=basis_set,
    )


def _safe_slug(value: str) -> str:
    """Sanitize method or basis names for temporary file paths."""
    for ch in ("(", ")", "/", "-", " "):
        value = value.replace(ch, "_")
    return value.strip("_")


@pytest.mark.parametrize("method_name", CC_METHODS)
@pytest.mark.parametrize("basis_set", BASIS_SETS)
def test_read_orca_output_unit_converged_ts(
    tmp_path,
    method_name,
    basis_set,
):
    """Unit test: parse energy and diagnostics across CC methods and bases."""
    method = _make_cc_method(method_name, basis_set)
    file_name = (
        f"ts12_{_safe_slug(method_name)}_{_safe_slug(basis_set)}.out"
    )
    log_path = tmp_path / file_name
    log_path.write_text(CONVERGED_TS_LOG, encoding="utf-8")

    record = read_orca_output(str(log_path), "TS12", method)

    assert isinstance(record, CalculationRecord)
    assert record.point_name == "TS12"
    assert record.method == method
    assert record.energy_hartree == pytest.approx(-190.512345678900)
    assert record.scf_converged is True
    assert record.opt_converged is True
    assert record.terminated_normally is True
    assert record.imaginary_freq_count == 1


@pytest.mark.parametrize("method_name", CC_METHODS)
def test_read_orca_output_unit_unconverged_log(tmp_path, method_name):
    """Unit test: verify false diagnostic flags on incomplete CC logs."""
    method = _make_cc_method(method_name, "cc_pvdz")
    log_path = tmp_path / "fail_cc.out"
    log_path.write_text(UNCONVERGED_LOG, encoding="utf-8")

    record = read_orca_output(str(log_path), "M2", method)

    assert record.energy_hartree == pytest.approx(-190.410000000000)
    assert record.scf_converged is False
    assert record.opt_converged is False
    assert record.terminated_normally is False
    assert record.imaginary_freq_count == 0


@pytest.mark.parametrize("method_name", CC_METHODS)
@pytest.mark.parametrize("basis_set", BASIS_SETS)
def test_read_orca_output_dataset_integration(
    tmp_path,
    method_name,
    basis_set,
):
    """Integration test: combine parsed CC logs with PES dataset."""
    method = _make_cc_method(method_name, basis_set)
    ref_path = tmp_path / "m4.out"
    ts_path = tmp_path / "ts12.out"
    ref_path.write_text(
        "FINAL SINGLE POINT ENERGY     -190.520000000000\n"
        "SCF CONVERGED AFTER 10 CYCLES\n"
        "ORCA TERMINATED NORMALLY\n",
        encoding="utf-8",
    )
    ts_path.write_text(CONVERGED_TS_LOG, encoding="utf-8")

    dataset = PotentialEnergySurfaceDataset()
    dataset.add_record(read_orca_output(str(ref_path), "M4", method))
    dataset.add_record(read_orca_output(str(ts_path), "TS12", method))

    rel_energies = dataset.get_relative_energies(
        method_label=method.label,
        reference_point="M4",
    )
    assert rel_energies["M4"] == pytest.approx(0.0)
    assert rel_energies["TS12"] > 0.0

"""Readers for XYZ geometry files and ORCA calculation outputs."""

from __future__ import annotations

from pathlib import Path
from typing import List, Optional, Tuple, Union

import numpy as np

from .models import (
    CalculationRecord,
    ElectronicMethod,
    PointType,
    StationaryPoint,
)

__authors__ = "Neda"
__date__ = "2026-12-04"


def read_xyz_file(
    file_path: Union[str, Path],
    point_name: Optional[str] = None,
    point_type: PointType = PointType.MINIMUM,
    imaginary_frequency: Optional[float] = None,
) -> StationaryPoint:
    """Read atomic symbols and coordinates from a standard XYZ file.

    :param file_path:
        Path to the XYZ coordinate file.
    :param point_name:
        Name of the stationary point; defaults to the file stem if None.
    :param point_type:
        Whether the structure is a minimum or a transition state.
    :param imaginary_frequency:
        Imaginary vibrational frequency in inverse centimeters, if applicable.
    :return:
        A StationaryPoint object containing the molecular geometry.
    """
    path = Path(file_path)
    with path.open("r", encoding="utf-8") as file_handle:
        lines = file_handle.readlines()

    if len(lines) < 3:
        raise ValueError(f"XYZ file '{path}' does not contain enough lines.")

    try:
        number_of_atoms = int(lines[0].strip())
    except ValueError as exc:
        raise ValueError(
            f"Invalid atom count in XYZ file '{path}'."
        ) from exc

    if number_of_atoms <= 0:
        raise ValueError(f"Atom count must be positive in XYZ file '{path}'.")

    coordinate_lines = lines[2:2 + number_of_atoms]

    if len(coordinate_lines) < number_of_atoms:
        raise ValueError(f"Incomplete coordinate block in '{path}'.")

    symbols: List[str] = []
    coordinates_list: List[List[float]] = []

    for line_idx, line in enumerate(coordinate_lines, start=3):
        columns = line.split()
        if len(columns) < 4:
            raise ValueError(
                f"Malformed coordinate line {line_idx} in '{path}': "
                f"{line.strip()!r}"
            )
        symbols.append(columns[0])
        coordinates_list.append(
            [float(columns[1]), float(columns[2]), float(columns[3])]
        )

    resolved_name = point_name if point_name is not None else path.stem
    coordinates = np.array(coordinates_list, dtype=float)

    return StationaryPoint(
        name=resolved_name,
        point_type=point_type,
        symbols=symbols,
        coordinates=coordinates,
        imaginary_frequency=imaginary_frequency,
    )


def _extract_orca_diagnostics(
    path: Path,
) -> Tuple[Optional[float], bool, bool, bool, int, int]:
    """Parse key convergence and vibrational diagnostics from ORCA output."""
    final_energy: Optional[float] = None
    scf_converged = False
    opt_converged = False
    terminated_normally = False
    scf_converged_count = 0
    imaginary_freq_count = 0

    with path.open("r", encoding="utf-8", errors="replace") as file_handle:
        for line in file_handle:
            stripped = line.strip()

            if stripped.startswith("FINAL SINGLE POINT ENERGY"):
                parts = stripped.split()
                final_energy = float(parts[-1])

            if "SCF CONVERGED AFTER" in stripped:
                scf_converged = True
                scf_converged_count += 1

            if "THE OPTIMIZATION HAS CONVERGED" in stripped:
                opt_converged = True

            if "ORCA TERMINATED NORMALLY" in stripped:
                terminated_normally = True

            # Count negative vibrational frequencies in cm**-1
            if "cm**-1" in stripped and ":" in stripped:
                tokens = stripped.split()
                try:
                    freq_val = float(tokens[1])
                    if freq_val < 0.0:
                        imaginary_freq_count += 1
                except (IndexError, ValueError):
                    pass

    return (
        final_energy,
        scf_converged,
        opt_converged,
        terminated_normally,
        scf_converged_count,
        imaginary_freq_count,
    )


def read_orca_output(
    file_path: Union[str, Path],
    point_name: str,
    method: ElectronicMethod,
    geometry: Optional[StationaryPoint] = None,
) -> CalculationRecord:
    """Extract the final electronic energy and status from an ORCA output.

    :param file_path:
        Path to the ORCA output file.
    :param point_name:
        Identifier of the stationary point.
    :param method:
        ElectronicMethod used for the calculation.
    :param geometry:
        Optional StationaryPoint geometry linked to this calculation.
    :return:
        A CalculationRecord with the extracted energy in Hartree.
    """
    path = Path(file_path)
    (
        final_energy,
        scf_converged,
        opt_converged,
        terminated_normally,
        scf_converged_count,
        imaginary_freq_count,
    ) = _extract_orca_diagnostics(path)

    if final_energy is None:
        raise ValueError(f"No final energy found in '{path}'.")

    # Require optimization convergence when multiple SCF/optimization cycles
    # occur
    converged = scf_converged and terminated_normally
    if scf_converged_count > 1 and not opt_converged:
        converged = False

    return CalculationRecord(
        point_name=point_name,
        method=method,
        energy_hartree=final_energy,
        converged=converged,
        scf_converged=scf_converged,
        opt_converged=opt_converged,
        terminated_normally=terminated_normally,
        imaginary_freq_count=imaginary_freq_count,
        geometry=geometry,
    )
    def _extract_pybest_diagnostics(

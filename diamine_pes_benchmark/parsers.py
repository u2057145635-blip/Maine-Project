"""Readers for XYZ geometry files and ORCA calculation outputs."""

from __future__ import annotations

from pathlib import Path
from typing import List, Optional, Union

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

    number_of_atoms = int(lines[0].strip())
    coordinate_lines = lines[2:2 + number_of_atoms]

    if len(coordinate_lines) < number_of_atoms:
        raise ValueError(f"Incomplete coordinate block in '{path}'.")

    symbols: List[str] = []
    coordinates_list: List[List[float]] = []

    for line in coordinate_lines:
        columns = line.split()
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
    final_energy: Optional[float] = None
    scf_converged = False
    terminated_normally = False

    with path.open("r", encoding="utf-8", errors="replace") as file_handle:
        for line in file_handle:
            stripped = line.strip()
            if stripped.startswith("FINAL SINGLE POINT ENERGY"):
                parts = stripped.split()
                final_energy = float(parts[-1])
            elif "SCF CONVERGED AFTER" in stripped:
                scf_converged = True
            elif "ORCA TERMINATED NORMALLY" in stripped:
                terminated_normally = True

    if final_energy is None:
        raise ValueError(f"No final energy found in '{path}'.")

    converged = scf_converged and terminated_normally

    return CalculationRecord(
        point_name=point_name,
        method=method,
        energy_hartree=final_energy,
        converged=converged,
        geometry=geometry,
    )

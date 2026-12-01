from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import numpy.typing as npt
from ase import Atoms
from ase.constraints import FixConstraint

import pyfixi.fixicpp


class FixBondLengths(FixConstraint):
    """Constrain bond lengths with an ASE-compatible RATTLE iteration.

    ``iterations`` is accepted and ignored for compatibility with ASE.
    ``maxiter`` and ``atoms`` are Fixi extensions and are keyword-only.
    Constraint forces and virials use ASE's internal timestep units.
    """

    maxiter = 500

    def __init__(
        self,
        pairs: npt.ArrayLike,
        tolerance: float = 1e-13,
        bondlengths: Optional[npt.ArrayLike] = None,
        iterations: Optional[int] = None,
        *,
        maxiter: Optional[int] = None,
        atoms: Optional[Atoms] = None,
    ) -> None:
        del iterations  # Kept solely for parity with ase.constraints.FixBondLengths.

        pairs_array = np.asarray(pairs)
        if pairs_array.size == 0:
            pairs_array = np.empty((0, 2), dtype=int)
        if pairs_array.ndim != 2 or pairs_array.shape[1] != 2:
            raise ValueError("pairs must have shape (n_pairs, 2)")
        if not np.issubdtype(pairs_array.dtype, np.integer):
            raise TypeError("constraint atom indices must be integers")
        self.pairs = np.array(pairs_array, dtype=int, copy=True)
        if (self.pairs < 0).any():
            raise ValueError("constraint atom indices must be non-negative")
        if (self.pairs[:, 0] == self.pairs[:, 1]).any():
            raise ValueError("a bond constraint must reference two different atoms")

        self.tolerance = float(tolerance)
        if not np.isfinite(self.tolerance) or self.tolerance < 0.0:
            raise ValueError("tolerance must be finite and non-negative")

        configured_maxiter = type(self).maxiter if maxiter is None else maxiter
        if isinstance(configured_maxiter, bool) or not isinstance(
            configured_maxiter, (int, np.integer)
        ):
            raise TypeError("maxiter must be an integer")
        self.maxiter = int(configured_maxiter)
        if self.maxiter <= 0:
            raise ValueError("maxiter must be positive")

        self.bondlengths: Optional[npt.NDArray[np.float64]]
        if bondlengths is None:
            self.bondlengths = None
        else:
            lengths = np.asarray(bondlengths, dtype=float)
            if lengths.ndim != 1 or len(lengths) != len(self.pairs):
                raise ValueError("bondlengths must contain one value per pair")
            if not np.isfinite(lengths).all() or (lengths <= 0.0).any():
                raise ValueError("bondlengths must be finite and positive")
            self.bondlengths = np.array(lengths, dtype=float, copy=True)

        self.fixi_pairs: Optional[List[Any]] = None
        self.rattle: Optional[Any] = None
        self._scaled_virial: Optional[npt.NDArray[np.float64]] = None

        if atoms is not None:
            self._validate_atom_count(atoms)
            if self.bondlengths is None:
                self.bondlengths = self.initialize_bond_lengths(atoms)
        self._construct_fixi_objects()

    def _validate_atom_count(self, atoms: Atoms) -> None:
        if self.pairs.size and self.pairs.max() >= len(atoms):
            raise IndexError("constraint atom index is outside the Atoms object")

    def _construct_fixi_objects(self) -> None:
        self._scaled_virial = None
        if self.bondlengths is None:
            self.fixi_pairs = None
            self.rattle = None
            return

        fixi_pairs = []
        for pair, distance in zip(self.pairs, self.bondlengths):
            fixi_pair = pyfixi.fixicpp.FixedBondLengthPair()
            fixi_pair.i = int(pair[0])
            fixi_pair.j = int(pair[1])
            fixi_pair.dij = float(distance)
            fixi_pairs.append(fixi_pair)

        self.fixi_pairs = fixi_pairs
        self.rattle = pyfixi.fixicpp.Rattle(
            self.maxiter, self.tolerance, self.fixi_pairs
        )

    def _ensure_initialized(self, atoms: Atoms) -> None:
        self._validate_atom_count(atoms)
        if self.rattle is None:
            self.bondlengths = self.initialize_bond_lengths(atoms)
            self._construct_fixi_objects()

    @staticmethod
    def _writable_float_array(values: npt.ArrayLike) -> Tuple[np.ndarray, bool]:
        array = np.asarray(values)
        direct = (
            array.dtype == np.float64
            and array.flags.c_contiguous
            and array.flags.writeable
        )
        if direct:
            return array, True
        return np.ascontiguousarray(array, dtype=np.float64), False

    def get_removed_dof(self, atoms: Atoms) -> int:
        return len(self.pairs)

    def initialize_bond_lengths(self, atoms: Atoms) -> npt.NDArray[np.float64]:
        self._validate_atom_count(atoms)
        return np.array(
            [atoms.get_distance(int(i), int(j), mic=True) for i, j in self.pairs],
            dtype=float,
        )

    # Compatibility with the name used by older Fixi releases.
    compute_initial_bond_lengths = initialize_bond_lengths

    def adjust_positions(self, atoms: Atoms, newpositions: npt.ArrayLike) -> None:
        self._ensure_initialized(atoms)
        adjusted_positions, direct = self._writable_float_array(newpositions)
        if adjusted_positions.shape != (len(atoms), 3):
            raise ValueError("newpositions must have shape (n_atoms, 3)")

        reference_positions = np.ascontiguousarray(atoms.positions, dtype=float)
        cell = np.asarray(atoms.cell, dtype=float)
        masses = np.ascontiguousarray(atoms.get_masses(), dtype=float)
        self.max_position_correction = self.rattle.adjust_positions(
            reference_positions,
            adjusted_positions,
            masses,
            cell,
            atoms.get_pbc(),
        )
        # Retain the old attribute name for callers that used it directly.
        self.hij_max = self.max_position_correction
        if not direct:
            np.asarray(newpositions)[...] = adjusted_positions
        self._scaled_virial = np.asarray(
            self.rattle.get_scaled_virial(), dtype=float
        ).copy()

    def get_constraint_forces(
        self, n_atoms: int, dt: float
    ) -> npt.NDArray[np.float64]:
        if self.rattle is None or self._scaled_virial is None:
            raise RuntimeError("constraint forces are unavailable before adjust_positions")
        return np.asarray(
            self.rattle.get_constraint_forces(int(n_atoms), float(dt)), dtype=float
        )

    def get_virial(self, dt: float) -> npt.NDArray[np.float64]:
        if self._scaled_virial is None:
            raise RuntimeError("the constraint virial is unavailable before adjust_positions")
        timestep = float(dt)
        if not np.isfinite(timestep) or timestep == 0.0:
            raise ValueError("dt must be finite and non-zero")
        return self._scaled_virial / timestep**2

    def adjust_momenta(self, atoms: Atoms, momenta: npt.ArrayLike) -> None:
        self._ensure_initialized(atoms)
        momenta_array, direct = self._writable_float_array(momenta)
        if momenta_array.shape != (len(atoms), 3):
            raise ValueError("momenta must have shape (n_atoms, 3)")

        masses = np.ascontiguousarray(atoms.get_masses(), dtype=float)
        adjusted_velocities = np.ascontiguousarray(
            momenta_array / masses[:, None], dtype=float
        )
        positions = np.ascontiguousarray(atoms.positions, dtype=float)
        cell = np.asarray(atoms.cell, dtype=float)

        self.max_momentum_correction = self.rattle.adjust_velocities(
            positions,
            adjusted_velocities,
            masses,
            cell,
            atoms.get_pbc(),
        )
        self.hij_max_v = self.max_momentum_correction
        momenta_array[...] = adjusted_velocities * masses[:, None]
        if not direct:
            np.asarray(momenta)[...] = momenta_array

    def adjust_forces(self, atoms: Atoms, forces: npt.ArrayLike) -> None:
        """Project forces in the same manner as ASE's FixBondLengths."""
        self.constraint_forces = -np.asarray(forces).copy()
        self.adjust_momenta(atoms, forces)
        self.constraint_forces += forces

    def get_indices(self) -> npt.NDArray[np.int_]:
        return np.unique(self.pairs.ravel())

    def index_shuffle(self, atoms: Atoms, ind: Any) -> None:
        """Update pairs and target lengths after an Atoms slice/reordering."""
        selected = np.atleast_1d(np.arange(len(atoms))[ind])
        index_map = np.full(len(atoms), -1, dtype=int)
        index_map[selected] = np.arange(len(selected))
        remapped = index_map[self.pairs]
        keep = (remapped != -1).all(axis=1)
        if not keep.any():
            raise IndexError("Constraint not part of slice")

        self.pairs = remapped[keep]
        if self.bondlengths is not None:
            self.bondlengths = self.bondlengths[keep].copy()
        self._construct_fixi_objects()

    def copy(self) -> FixBondLengths:
        """Copy without routing through ASE's built-in constraint registry."""
        return type(self)(
            pairs=self.pairs.copy(),
            tolerance=self.tolerance,
            bondlengths=(
                None if self.bondlengths is None else self.bondlengths.copy()
            ),
            maxiter=self.maxiter,
        )

    def __deepcopy__(self, memo: Dict[int, Any]) -> FixBondLengths:
        copied = self.copy()
        memo[id(self)] = copied
        return copied

    def todict(self) -> Dict[str, Any]:
        # ASE's registry will deserialize this as its built-in FixBondLengths.
        # Keeping the standard schema makes trajectories portable.
        return {
            "name": "FixBondLengths",
            "kwargs": {
                "pairs": self.pairs.tolist(),
                "tolerance": self.tolerance,
            },
        }

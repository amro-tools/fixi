from ase.units import fs
from ase.md import VelocityVerlet
from ase import Atoms
from ase.optimize.fire2 import FIRE2
from pyfixi import check_constraints
import numpy as np
import numpy.typing as npt
from pyfixi.constraints import FixBondLengths
from ase.calculators.lj import LennardJones
import pytest


def velocity_verlet_step(
    atoms: Atoms, forces: npt.NDArray, dt: float, apply_constraint: bool
):

    p = atoms.get_momenta()
    p += 0.5 * dt * forces
    masses = atoms.get_masses()[:, None]
    r = atoms.get_positions()

    unadjusted_positions = r + dt * p / masses

    # if we have constraints then this will do the first part of the
    # RATTLE algorithm:
    atoms.set_positions(unadjusted_positions, apply_constraint=apply_constraint)

    return unadjusted_positions


def check(atoms):
    fixi_constraint = atoms._get_constraints()[0]

    hij_max, hij_max_v = check_constraints(
        fixi_constraint.fixi_pairs,
        atoms.get_positions(),
        atoms.get_velocities(),
        atoms.cell.array,
        atoms.get_pbc(),
    )

    assert hij_max < fixi_constraint.tolerance
    assert hij_max_v < fixi_constraint.tolerance


def run(atoms):
    atoms_copy = atoms.copy()
    atoms_copy.calc = atoms.calc

    DT = 0.5
    fixi_constraint = atoms._get_constraints()[0]

    # Apply the constraint and calculate the constraint forces using fixi
    forces = atoms.get_forces(apply_constraint=False)

    print("\n")
    print("=" * 40)
    print("  Before verlet step")
    print("=" * 40)

    print(f"{atoms.positions = }")
    print(f"{forces = }")

    print("=" * 40)
    print("  After verlet step (with constraints)")
    print("=" * 40)

    unadjusted_positions = velocity_verlet_step(
        atoms, forces, dt=DT, apply_constraint=True
    )

    scaled_virial = np.trace(fixi_constraint.rattle.get_scaled_virial())
    virial = np.trace(fixi_constraint.get_virial(DT))
    assert virial == pytest.approx(scaled_virial / DT**2)

    constraint_forces = fixi_constraint.get_constraint_forces(len(atoms), DT)
    adjusted_positions_constrained = atoms.get_positions()

    print(f"{unadjusted_positions=}")
    print(f"{constraint_forces=}")
    print(f"{adjusted_positions_constrained=}")
    print(f"{scaled_virial=}")
    print(f"{virial=}")

    print("=" * 40)
    print("  After verlet step (without constraints)")
    print("=" * 40)

    forces_potential = atoms_copy.get_forces(apply_constraint=False)
    forces_total = forces_potential + 1.0 * constraint_forces

    unadjusted_positions = velocity_verlet_step(
        atoms_copy, forces_total, dt=DT, apply_constraint=False
    )
    positions_constraint_forces = atoms_copy.get_positions()

    max_diff = np.max(
        np.abs(adjusted_positions_constrained - positions_constraint_forces)
    )

    print(f"{forces_potential=}")
    print(f"{forces_total=}")
    print(f"{constraint_forces=}")

    print(f"{positions_constraint_forces=}")
    print(f"{adjusted_positions_constrained=}")

    print(f"{max_diff = }")

    assert np.all(
        np.isclose(adjusted_positions_constrained, positions_constraint_forces)
    )


def test_constraint_forces_water(water_system):
    run(water_system)


def test_constraint_forces_lj(lj_dimer):
    run(lj_dimer)

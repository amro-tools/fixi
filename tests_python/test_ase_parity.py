import numpy as np
import pytest
from ase import Atoms
from ase.constraints import FixBondLengths as ASEFixBondLengths
from ase.constraints import dict2constraint
from ase.geometry import find_mic

from pyfixi.constraints import FixBondLengths


def test_position_adjustment_matches_ase_reference_geometry():
    atoms = Atoms(
        "HeNe", positions=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], masses=[1.0, 2.0]
    )
    proposed = np.array([[0.0, 0.0, 0.0], [1.2, 0.3, 0.0]])
    ase_positions = proposed.copy()
    fixi_positions = proposed.copy()

    ASEFixBondLengths([(0, 1)], bondlengths=[1.0]).adjust_positions(
        atoms, ase_positions
    )
    FixBondLengths([(0, 1)], bondlengths=[1.0]).adjust_positions(
        atoms, fixi_positions
    )

    np.testing.assert_allclose(fixi_positions, ase_positions, atol=2e-13, rtol=0.0)


def test_periodic_image_continuation_matches_ase():
    atoms = Atoms(
        "H2",
        positions=[[0.0, 0.0, 0.0], [4.9, 0.0, 0.0]],
        cell=[10.0, 10.0, 10.0],
        pbc=True,
    )
    proposed = np.array([[0.0, 0.0, 0.0], [5.1, 0.0, 0.0]])
    ase_positions = proposed.copy()
    fixi_positions = proposed.copy()

    ASEFixBondLengths([(0, 1)], bondlengths=[4.9]).adjust_positions(
        atoms, ase_positions
    )
    FixBondLengths([(0, 1)], bondlengths=[4.9]).adjust_positions(
        atoms, fixi_positions
    )

    np.testing.assert_allclose(fixi_positions, ase_positions, atol=2e-13, rtol=0.0)


def test_triclinic_momentum_projection_matches_ase():
    cell = np.array([[2.0, 0.0, 0.0], [1.0, 2.0, 0.0], [0.0, 0.0, 5.0]])
    atoms = Atoms(
        "H2",
        positions=[[0.0, 0.0, 0.0], [1.4, 1.2, 0.0]],
        masses=[1.0, 1.0],
        cell=cell,
        pbc=[True, True, False],
    )
    displacement, distance = find_mic(
        atoms.positions[0] - atoms.positions[1], atoms.cell, atoms.pbc
    )
    momenta = np.array([[1.0, 0.2, 0.0], [0.0, 0.0, 0.0]])
    ase_momenta = momenta.copy()
    fixi_momenta = momenta.copy()

    ASEFixBondLengths([(0, 1)], bondlengths=[distance]).adjust_momenta(
        atoms, ase_momenta
    )
    FixBondLengths([(0, 1)], bondlengths=[distance]).adjust_momenta(
        atoms, fixi_momenta
    )

    np.testing.assert_allclose(fixi_momenta, ase_momenta, atol=2e-13, rtol=0.0)
    assert displacement @ (fixi_momenta[0] - fixi_momenta[1]) == pytest.approx(
        0.0, abs=2e-13
    )


def test_nonconvergence_raises_like_ase():
    atoms = Atoms("H2", positions=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    proposed = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    constraint = FixBondLengths(
        [(0, 1)], bondlengths=[1.0], maxiter=1, tolerance=1e-13
    )

    with pytest.raises(RuntimeError, match="did not converge"):
        constraint.adjust_positions(atoms, proposed)


def test_constraint_force_and_virial_timestep_scaling():
    atoms = Atoms(
        "HeNe", positions=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], masses=[1.0, 2.0]
    )
    proposed = np.array([[0.0, 0.0, 0.0], [1.2, 0.3, 0.0]])
    constraint = FixBondLengths([(0, 1)], bondlengths=[1.0])
    adjusted = proposed.copy()
    constraint.adjust_positions(atoms, adjusted)

    scaled_forces = constraint.rattle.get_scaled_constraint_forces(len(atoms))
    scaled_virial = constraint.rattle.get_scaled_virial()
    for timestep in (0.5, 2.0):
        forces = constraint.get_constraint_forces(len(atoms), timestep)
        np.testing.assert_allclose(forces * timestep**2, scaled_forces)
        np.testing.assert_allclose(
            constraint.get_virial(timestep) * timestep**2, scaled_virial
        )
        reconstructed = (
            proposed
            + 0.5
            * timestep**2
            * forces
            / atoms.get_masses()[:, np.newaxis]
        )
        np.testing.assert_allclose(reconstructed, adjusted, atol=2e-13, rtol=0.0)


def test_slicing_copying_and_ase_serialization():
    atoms = Atoms("H3", positions=[[0, 0, 0], [1, 0, 0], [2.5, 0, 0]])
    constraint = FixBondLengths(
        [(0, 1), (1, 2)], bondlengths=[1.0, 1.5], maxiter=37
    )
    atoms.set_constraint(constraint)

    sliced = atoms[[1, 2]]
    sliced_constraint = sliced.constraints[0]
    assert isinstance(sliced_constraint, FixBondLengths)
    np.testing.assert_array_equal(sliced_constraint.pairs, [[0, 1]])
    np.testing.assert_allclose(sliced_constraint.bondlengths, [1.5])

    copied = constraint.copy()
    assert isinstance(copied, FixBondLengths)
    assert copied.maxiter == 37
    assert copied is not constraint
    assert copied.rattle is not constraint.rattle

    restored = dict2constraint(constraint.todict())
    assert isinstance(restored, ASEFixBondLengths)
    np.testing.assert_array_equal(restored.pairs, constraint.pairs)


def test_constructor_validation_and_eager_initialization():
    atoms = Atoms("H2", positions=[[0, 0, 0], [1, 0, 0]])
    eager = FixBondLengths([(0, 1)], atoms=atoms)
    assert eager.rattle is not None
    np.testing.assert_allclose(eager.bondlengths, [1.0])

    with pytest.raises(ValueError, match="one value per pair"):
        FixBondLengths([(0, 1), (1, 2)], bondlengths=[1.0])
    with pytest.raises(ValueError, match="non-negative"):
        FixBondLengths([(-1, 0)], bondlengths=[1.0])
    with pytest.raises(ValueError, match="different atoms"):
        FixBondLengths([(0, 0)], bondlengths=[1.0])

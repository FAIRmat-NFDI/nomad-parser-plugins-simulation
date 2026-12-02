"""Isolated tests of LAMMPS molecule hierarchy construction."""

import numpy as np
import pytest

from nomad_simulation_parsers.parsers.lammps.parser import LammpsArchiveWriter


@pytest.mark.unit
@pytest.mark.parametrize('residue_id', [0, 7])
def test_single_residue_molecules_share_type_name(residue_id):
    particle_arrays = {
        'molnums': np.repeat([10, 20], 3),
        'resids': np.full(6, residue_id),
    }
    writer = LammpsArchiveWriter()

    molecules = [
        writer._create_molecule(molecule_id, 'P', particle_arrays)
        for molecule_id in (10, 20)
    ]

    assert [molecule.name for molecule in molecules] == ['P', 'P']
    for index, molecule in enumerate(molecules):
        np.testing.assert_array_equal(
            molecule.particle_indices, np.arange(index * 3, (index + 1) * 3)
        )
        assert molecule.branch_label == 'molecule'
        assert len(molecule.sub_systems) == 0

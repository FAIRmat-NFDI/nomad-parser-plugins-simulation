"""Isolated tests of LAMMPS molecule hierarchy construction."""

from types import SimpleNamespace

import numpy as np
import pytest
from nomad_simulations.schema_packages.general import Simulation
from nomad_simulations.schema_packages.model_system import (
    ModelSystem,
    SystemDefinition,
)

from nomad_simulation_parsers.parsers.lammps.parser import LammpsArchiveWriter


@pytest.mark.unit
@pytest.mark.parametrize('residue_id', [0, 7])
def test_single_residue_molecules_share_type_name(residue_id):
    particle_arrays = {
        'moltypes': np.full(6, 'P'),
        'molnums': np.repeat([10, 20], 3),
        'resids': np.full(6, residue_id),
        'resnames': np.full(6, 'X'),
        'types': np.full(6, 'C'),
        'elements': np.full(6, 'C'),
    }
    writer = LammpsArchiveWriter()
    writer._mdanalysistraj_parser = SimpleNamespace(
        universe=None,
        get=lambda key, default=None: (
            particle_arrays if key == 'atoms_info' else default
        ),
    )
    simulation = Simulation(
        model_system=ModelSystem(system_definitions=[SystemDefinition()])
    )

    writer._parse_molecular_hierarchy(simulation)

    molecules = simulation.model_system.system_definitions[0].sub_systems[0].sub_systems
    assert [molecule.name for molecule in molecules] == ['P', 'P']
    for index, molecule in enumerate(molecules):
        np.testing.assert_array_equal(
            molecule.particle_indices, np.arange(index * 3, (index + 1) * 3)
        )
        assert molecule.branch_label == 'molecule'
        assert len(molecule.sub_systems) == 0

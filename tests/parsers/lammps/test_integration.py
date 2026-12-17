import numpy as np
import pytest
from nomad.utils import get_logger

from tests.parsers.common import (
    SimulationParserTestSuite,
    WorkflowTestSuite,
    approx,
)

LOGGER = get_logger(__name__)


class LammpsParserIntegrationSuite(SimulationParserTestSuite):
    expected_program_name = 'LAMMPS'
    required_simulation_sections = ('model_method', 'model_system')


class LammpsMDIntegrationSuite(LammpsParserIntegrationSuite, WorkflowTestSuite):
    workflow_name = 'MolecularDynamics'


@pytest.mark.integration
class TestLammpsMethylNaphthaleneArchive(LammpsMDIntegrationSuite):
    archive_fixture = 'methyl_naphthalene_archive'

    def test_npt_method_from_main_and_auxiliary_logs(self, archive):
        method = archive.workflow2.method
        assert method.thermodynamic_ensemble == 'NPT'
        assert method.integrator_type == 'velocity_verlet'
        assert method.integration_timestep.to('fs').magnitude == approx(2)
        assert method.n_steps == 30000
        assert method.coordinate_save_frequency == 10000
        assert method.thermodynamics_save_frequency == 100
        assert method.thermostat_parameters[0].coupling_constant.to(
            'fs'
        ).magnitude == approx(100)
        assert method.barostat_parameters[0].coupling_type == 'isotropic'
        assert np.diag(
            method.barostat_parameters[0].coupling_constant.to('fs').magnitude
        ) == approx([1000, 1000, 1000])
        assert method.barostat_parameters[0].reference_pressure.to(
            'atm'
        ).magnitude == approx(np.eye(3) * 800)

    def test_archive_contains_trajectory_and_topology(self, archive):
        simulation = archive.data

        assert len(simulation.model_system.configurations) == 4
        assert simulation.model_system.configurations[0].positions.shape == (1134, 3)
        assert simulation.model_system.system_definitions[0].bond_list.shape[1] == 2
        assert (
            simulation.model_system.system_definitions[0]
            .particle_states[100]
            .chemical_symbol
            == 'H'
        )
        self.assert_identity_populated_once(archive)

    def test_archive_has_valid_particle_indices(self, archive):
        system = archive.data.model_system.configurations[0]
        definition = system.system_definition
        assert definition.sub_systems
        for group in definition.sub_systems:
            assert np.all(group.particle_indices >= 0)
            assert np.all(group.particle_indices < definition.n_particles)


@pytest.mark.integration
class TestLammpsHexaneArchive(LammpsMDIntegrationSuite):
    archive_fixture = 'hexane_archive'

    def test_nvt_method_from_main_and_auxiliary_logs(self, archive):
        method = archive.workflow2.method
        assert method.thermodynamic_ensemble == 'NVT'
        assert method.integration_timestep.to('fs').magnitude == approx(0.25)
        assert method.n_steps == 80000
        assert method.coordinate_save_frequency == 400
        assert method.thermodynamics_save_frequency == 400
        assert method.thermostat_parameters[0].thermostat_type == 'nose_hoover'
        assert method.thermostat_parameters[0].reference_temperature.to(
            'K'
        ).magnitude == approx(300)
        assert method.thermostat_parameters[0].coupling_constant.to(
            'fs'
        ).magnitude == approx(100)

    def test_archive_contains_nvt_structure(self, archive):
        simulation = archive.data
        assert len(simulation.model_system.configurations) == 201
        assert simulation.model_method

        system = simulation.model_system.configurations[5]
        definition = system.system_definition
        assert system.lattice_vectors[1][1].to('nanometer').magnitude == approx(2.24235)
        assert definition.periodic_boundary_conditions == [True, True, True]
        assert len(simulation.model_system.system_definitions) == 1
        assert (
            simulation.model_system.system_definitions[0]
            .particle_states[91]
            .chemical_symbol
            == 'H'
        )
        assert (
            simulation.model_system.system_definitions[0]
            .particle_states[94]
            .chemical_symbol
            == 'C'
        )
        assert simulation.model_system.system_definitions[0].bond_list[200, 0] == 194
        self.assert_identity_populated_once(archive)


@pytest.mark.large_fixture
class TestLammpsPolymerMeltArchive(LammpsParserIntegrationSuite):
    archive_fixture = 'polymer_melt_minimization_archive'

    def test_archive_contains_minimization_trajectory(self, archive):
        simulation = archive.data
        assert len(simulation.model_system.configurations) == 159
        assert simulation.model_method

        topology = simulation.model_system.configurations[0]
        topology_definition = topology.system_definition
        assert topology.positions.shape == (7200, 3)
        assert topology_definition.n_particles == 7200
        lattice_length = topology.lattice_vectors[0][0].to('nanometer').magnitude
        assert lattice_length == approx(4.80158)
        assert topology_definition.periodic_boundary_conditions == [True, True, True]
        assert topology_definition.bond_list.shape == (7100, 2)
        assert topology_definition.sub_systems
        assert len(simulation.model_system.system_definitions) == 1
        assert simulation.model_system.configurations[0].positions[468][0].to(
            'angstrom'
        ).magnitude == approx(4.2341122)
        self.assert_identity_populated_once(archive)

    def test_polymer_occurrences_share_type_names(self, archive):
        group = archive.data.model_system.system_definitions[0].sub_systems[0]
        molecules = group.sub_systems

        assert group.name == 'group_molecule_1'
        assert len(molecules) == 100
        assert {molecule.name for molecule in molecules} == {'molecule_1'}
        assert len({tuple(molecule.particle_indices) for molecule in molecules}) == 100
        first_groups = molecules[0].sub_systems
        assert [subgroup.name for subgroup in first_groups] == [
            'group_monomer_1',
            'group_monomer_2',
            'group_monomer_3',
        ]
        for molecule in molecules:
            assert [subgroup.name for subgroup in molecule.sub_systems] == [
                subgroup.name for subgroup in first_groups
            ]
            assert [len(subgroup.sub_systems) for subgroup in molecule.sub_systems] == [
                1,
                8,
                1,
            ]
            for subgroup in molecule.sub_systems:
                assert len({monomer.name for monomer in subgroup.sub_systems}) == 1
                assert subgroup.name == f'group_{subgroup.sub_systems[0].name}'
                assert set(subgroup.particle_indices) <= set(molecule.particle_indices)


@pytest.mark.integration
class TestLammpsDcdArchive(LammpsMDIntegrationSuite):
    archive_fixture = 'methane_dcd_archive'

    def test_reads_dcd_trajectory(self, archive):
        simulation = archive.data
        assert len(simulation.model_system.configurations) == 201

        topology = simulation.model_system.configurations[0]
        topology_definition = topology.system_definition
        assert topology.positions.shape == (320, 3)
        assert topology_definition.n_particles == 320
        assert len(topology_definition.particle_states) == 320
        assert len(simulation.model_system.system_definitions) == 1
        position = (
            simulation.model_system.configurations[56]
            .positions[7][0]
            .to('meter')
            .magnitude
        )
        assert position == approx(-1.0751316e-10)
        self.assert_identity_populated_once(archive)


@pytest.mark.integration
class TestLammpsMethaneXyzArchive(LammpsMDIntegrationSuite):
    archive_fixture = 'methane_xyz_archive'

    def test_reads_xyz_trajectory(self, archive):
        simulation = archive.data
        assert len(simulation.model_system.configurations) == 201

        topology = simulation.model_system.configurations[0]
        topology_definition = topology.system_definition
        assert topology.positions.shape == (320, 3)
        assert topology_definition.n_particles == 320
        assert len(topology_definition.particle_states) == 320
        assert len(simulation.model_system.system_definitions) == 1
        position = (
            simulation.model_system.configurations[13]
            .positions[7][0]
            .to('meter')
            .magnitude
        )
        assert position == approx(-8.00436e-10)
        self.assert_identity_populated_once(archive)

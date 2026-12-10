import MDAnalysis
import numpy as np
import pytest
from nomad.datamodel import EntryArchive
from nomad.units import ureg
from nomad.utils import get_logger
from nomad_simulations.schema_packages.force_field import (
    ForceCalculations,
    ParticleParametersContainer,
)
from nomad_simulations.schema_packages.outputs import TrajectoryOutputs
from nomad_simulations.schema_packages.particle_state import AtomState, CGBeadState
from packaging.version import Version

from nomad_simulation_parsers.parsers.gromacs.parser import ENERGY_UNIT
from tests.parsers.common import (
    SimulationParserTestSuite,
    WorkflowTestSuite,
    assert_approx,
)


class GromacsParserIntegrationSuite(SimulationParserTestSuite, WorkflowTestSuite):
    expected_program_name = 'GROMACS'
    required_simulation_sections = ('model_method', 'model_system', 'outputs')


@pytest.mark.integration
class TestGromacsTrajectoryOutputs:
    def test_sparse_energy_samples_link_only_to_saved_coordinates(
        self, fe_test_archive
    ):
        archive = EntryArchive.m_from_dict(fe_test_archive.m_to_dict())
        assert len(archive.data.model_system) == 2
        assert [output.step for output in archive.data.outputs] == [0, 5, 10, 15, 20]
        assert all(system.time is not None for system in archive.data.model_system)
        for output, index in zip(archive.data.outputs, [0, None, None, None, 1]):
            output.normalize(archive, get_logger(__name__))
            if index is None:
                assert output.model_system_ref is None
            else:
                assert (
                    output.model_system_ref.m_resolved()
                    is archive.data.model_system[index]
                )

    def test_minimization_results_keep_source_step_energy_alignment(
        self, polymer_melt_archive
    ):
        archive = EntryArchive.m_from_dict(polymer_melt_archive.m_to_dict())
        source_steps = [output.step for output in archive.data.outputs]
        source_energies = archive.workflow2.results.energies.to(
            'joule'
        ).magnitude.copy()
        archive.workflow2.normalize(archive, get_logger(__name__))
        assert [
            task.outputs[0].section.step for task in archive.workflow2.tasks
        ] == source_steps
        assert not hasattr(archive.workflow2.results, 'steps')
        assert_approx(
            archive.workflow2.results.energies.to('joule').magnitude,
            source_energies,
        )

    @pytest.mark.parametrize(
        'archive_fixture', ['fe_test_archive', 'polymer_melt_archive']
    )
    @pytest.mark.parametrize('with_def_id', [False, True])
    def test_trajectory_output_round_trip(self, request, archive_fixture, with_def_id):
        archive = request.getfixturevalue(archive_fixture)
        restored = EntryArchive.m_from_dict(archive.m_to_dict(with_def_id=with_def_id))

        assert restored.workflow2.m_def is archive.workflow2.m_def
        assert len(restored.data.outputs) == len(archive.data.outputs)
        for source, output in zip(archive.data.outputs, restored.data.outputs):
            assert type(output) is TrajectoryOutputs
            assert output.step == source.step
            assert output.time == source.time
            assert output.total_energies[0].value == source.total_energies[0].value
            if source.model_system_ref is None:
                assert output.model_system_ref is None
            else:
                index = source.model_system_ref.m_parent_index
                assert (
                    output.model_system_ref.m_resolved()
                    is restored.data.model_system[index]
                )


@pytest.mark.integration
class TestGromacsWaterArchive(GromacsParserIntegrationSuite):
    archive_fixture = 'water_archive'
    workflow_name = 'MolecularDynamics'

    def test_water_particles_remain_atomic(self, archive):
        particle_states = archive.data.model_system[0].particle_states

        assert all(isinstance(state, AtomState) for state in particle_states)
        assert [state.chemical_symbol for state in particle_states].count('O') == 216
        assert [state.chemical_symbol for state in particle_states].count('H') == 432

    def test_archive_contains_trajectory_topology_and_bonds(self, archive):
        simulation = archive.data

        assert simulation.program.name == 'GROMACS'
        assert simulation.model_system
        assert simulation.outputs
        self.assert_identity_populated_once(archive)

        system = simulation.model_system[0]
        assert system.positions is not None
        assert system.bond_list is not None
        assert system.bond_list.shape[1] == 2
        assert system.bond_list.shape[0] == 432
        assert system.sub_systems

    def test_force_field_includes_particle_parameters(self, archive):
        numerical_settings = archive.data.model_method[0].numerical_settings

        assert len(numerical_settings) == 2
        force_calculations = [
            settings
            for settings in numerical_settings
            if isinstance(settings, ForceCalculations)
        ]
        particle_parameters = [
            settings
            for settings in numerical_settings
            if isinstance(settings, ParticleParametersContainer)
        ]
        assert len(force_calculations) == 1
        assert len(particle_parameters) == 1
        assert_approx(force_calculations[0].vdw_cutoff.to('nanometer').magnitude, 0.8)
        assert_approx(
            force_calculations[0].coulomb_cutoff.to('nanometer').magnitude, 0.8
        )
        assert [
            parameter.particle_type
            for parameter in particle_parameters[0].particle_parameters
        ] == ['OW', 'HW1', 'HW2']

    def test_archive_has_valid_molecular_hierarchy(self, archive):
        system = archive.data.model_system[0]
        molecule_group = system.sub_systems[0]

        assert molecule_group.branch_label == 'molecule_group'
        assert molecule_group.sub_systems
        molecule = molecule_group.sub_systems[0]
        assert molecule.branch_label == 'molecule'
        assert molecule.composition_formula
        assert molecule.particle_indices is not None

        n_particles = system.n_particles

        def check_indices(subsystem, parent_indices=None):
            indices = subsystem.particle_indices
            assert indices is not None
            assert len(indices) > 0
            assert np.all(indices >= 0)
            assert np.all(indices < n_particles)
            if parent_indices is not None:
                assert np.all(np.isin(indices, parent_indices))
            for child in subsystem.sub_systems or []:
                check_indices(child, indices)

        for group in system.sub_systems:
            check_indices(group)


@pytest.mark.integration
class TestGromacsProteinSmallArchive(GromacsParserIntegrationSuite):
    archive_fixture = 'protein_small_archive'
    workflow_name = 'GeometryOptimization'

    def test_protein_small_archive_contains_polymer_hierarchy(self, archive):
        system = archive.data.model_system[0]

        assert system.sub_systems
        multi_residue_group = next(
            (
                group
                for group in system.sub_systems
                if group.sub_systems and group.sub_systems[0].sub_systems
            ),
            None,
        )
        assert multi_residue_group is not None
        assert multi_residue_group.branch_label == 'molecule_group'

        molecule = multi_residue_group.sub_systems[0]
        assert molecule.branch_label == 'molecule'
        assert molecule.sub_systems

        monomer_group = molecule.sub_systems[0]
        assert monomer_group.branch_label == 'monomer_group'
        assert 'group_' in monomer_group.name
        assert monomer_group.sub_systems

        monomer = monomer_group.sub_systems[0]
        assert monomer.branch_label == 'monomer'
        assert monomer.composition_formula
        assert monomer.particle_indices is not None
        assert len(monomer.particle_indices) > 0

        for group in system.sub_systems:
            assert group.branch_label == 'molecule_group'
            for molecule in group.sub_systems or []:
                assert molecule.branch_label == 'molecule'
                for monomer_group in molecule.sub_systems or []:
                    assert monomer_group.branch_label == 'monomer_group'
                    for monomer in monomer_group.sub_systems or []:
                        assert monomer.branch_label == 'monomer'


@pytest.mark.integration
class TestGromacsHierarchyDisambiguationArchive(GromacsParserIntegrationSuite):
    archive_fixture = 'hierarchy_disambiguation_archive'
    workflow_name = 'MolecularDynamics'

    def test_preserves_coarse_grained_particle_identities(self, archive):
        topology, *trajectory_frames = archive.data.model_system

        assert all(isinstance(state, CGBeadState) for state in topology.particle_states)
        assert [state.get_label() for state in topology.particle_states] == [
            'WN1',
            'WP1',
        ] * 6
        assert all(
            state.mass.to(ureg.amu).magnitude == 72
            for state in topology.particle_states
        )
        assert all(not frame.particle_states for frame in trajectory_frames)

    def test_same_residue_groups_are_scoped_to_their_parent_chain(self, archive):
        system = archive.data.model_system[0]

        assert system.n_particles == 12
        assert len(system.sub_systems) == 6

        for chain_index, chain_group in enumerate(system.sub_systems):
            chain_letter = chr(ord('A') + chain_index)
            chain_name = f'Protein_chain_{chain_letter}'
            residue_name = f'sA_{chain_index}'
            expected_indices = np.array([2 * chain_index, 2 * chain_index + 1])

            assert chain_group.name == f'group_{chain_name}'
            assert chain_group.branch_label == 'molecule_group'
            assert np.array_equal(chain_group.particle_indices, expected_indices)
            assert len(chain_group.sub_systems) == 1

            chain = chain_group.sub_systems[0]
            assert chain.name == chain_name
            assert chain.branch_label == 'molecule'
            assert np.array_equal(chain.particle_indices, expected_indices)
            assert len(chain.sub_systems) == 1

            residue_group = chain.sub_systems[0]
            assert residue_group.name == f'group_{residue_name}'
            assert residue_group.branch_label == 'monomer_group'
            assert np.array_equal(residue_group.particle_indices, expected_indices)
            assert [residue.name for residue in residue_group.sub_systems] == [
                residue_name,
                residue_name,
            ]
            assert [residue.branch_label for residue in residue_group.sub_systems] == [
                'monomer',
                'monomer',
            ]
            assert [
                residue.particle_indices.tolist()
                for residue in residue_group.sub_systems
            ] == [[expected_indices[0]], [expected_indices[1]]]


class GromacsIntegratorArchiveSuite(GromacsParserIntegrationSuite):
    required_simulation_sections = ('model_method',)
    workflow_name = 'MolecularDynamics'


@pytest.mark.integration
class TestGromacsIntegratorSdArchive(GromacsIntegratorArchiveSuite):
    archive_fixture = 'integrator_sd_archive'

    def test_integrator_settings(self, archive):
        method = archive.workflow2.method
        assert method.thermodynamic_ensemble == 'NVE'
        assert method.integrator_type == 'langevin_goga'
        assert method.thermostat_parameters


@pytest.mark.integration
class TestGromacsIntegratorMdvvArchive(GromacsIntegratorArchiveSuite):
    archive_fixture = 'integrator_mdvv_archive'

    def test_integrator_settings(self, archive):
        method = archive.workflow2.method
        assert method.thermodynamic_ensemble == 'NVE'
        assert method.integrator_type == 'velocity_verlet'


@pytest.mark.integration
class TestGromacsIntegratorBdArchive(GromacsIntegratorArchiveSuite):
    archive_fixture = 'integrator_bd_archive'

    def test_integrator_settings(self, archive):
        method = archive.workflow2.method
        assert method.thermodynamic_ensemble == 'NVE'
        assert method.integrator_type == 'brownian'


@pytest.mark.integration
class TestGromacsIntegratorVRescaleArchive(GromacsIntegratorArchiveSuite):
    archive_fixture = 'integrator_vrescale_archive'

    def test_integrator_settings(self, archive):
        method = archive.workflow2.method
        assert method.thermodynamic_ensemble == 'NVT'
        assert method.integrator_type == 'leap_frog'
        assert method.thermostat_parameters[0].thermostat_type == 'velocity_rescaling'


@pytest.mark.integration
class TestGromacsIntegratorNosehooverArchive(GromacsIntegratorArchiveSuite):
    archive_fixture = 'integrator_nosehoover_archive'

    def test_integrator_settings(self, archive):
        method = archive.workflow2.method
        assert method.thermodynamic_ensemble == 'NPT'
        assert method.integrator_type == 'leap_frog'
        assert method.thermostat_parameters[0].thermostat_type == 'nose_hoover'
        assert method.barostat_parameters[0].barostat_type == 'parrinello_rahman'


@pytest.mark.integration
class TestGromacsPolymerMeltArchive(GromacsParserIntegrationSuite):
    archive_fixture = 'polymer_melt_archive'
    required_simulation_sections = ('model_method', 'outputs')
    workflow_name = 'GeometryOptimization'

    def test_minimization_workflow_and_outputs(self, archive):
        workflow = archive.workflow2

        assert workflow.method.optimization_method == 'steepest_descent'
        assert workflow.method.n_steps_maximum == 5000
        assert len(workflow.results.energies) == 11
        assert_approx(
            workflow.results.energies[2].to(ENERGY_UNIT).magnitude,
            49650.90234375001,
        )
        assert_approx(
            workflow.results.final_force_maximum.to(
                ENERGY_UNIT / ureg.nanometer
            ).magnitude,
            676.0214199999999,
        )
        assert len(archive.data.outputs) == 11

    @pytest.mark.skipif(
        Version(MDAnalysis.__version__) > Version('2.9'),
        reason='Incompatible polymer_melt TPR file for MDAnalysis',
    )
    def test_minimization_sub_systems(self, archive):
        system = archive.data.model_system[0]

        assert len(system.sub_systems) == 1
        molecule_group = system.sub_systems[0]
        assert molecule_group.branch_label == 'molecule_group'
        assert molecule_group.name == 'group_S1P1'
        assert len(molecule_group.sub_systems) == 100
        assert molecule_group.sub_systems[52].branch_label == 'molecule'

        molecule = molecule_group.sub_systems[52]
        assert molecule.name == 'S1P1'
        assert molecule.sub_systems
        monomer_group = molecule.sub_systems[0]
        assert monomer_group.branch_label == 'monomer_group'
        assert monomer_group.name == 'group_ETHOX'
        assert monomer_group.sub_systems
        assert monomer_group.sub_systems[7].branch_label == 'monomer'


@pytest.mark.integration
class TestGromacsFeTestArchive(GromacsParserIntegrationSuite):
    archive_fixture = 'fe_test_archive'
    workflow_name = 'MolecularDynamics'

    def test_md_verbose_archive_content(self, archive):
        simulation = archive.data
        method = archive.workflow2.method
        outputs = simulation.outputs

        assert simulation.program.name == 'GROMACS'
        assert method.thermodynamic_ensemble == 'NPT'
        assert method.integrator_type == 'leap_frog'
        assert_approx(method.integration_timestep, 5e-16, rtol=1e-12)
        assert method.n_steps == 20
        assert method.coordinate_save_frequency == 20
        assert method.thermodynamics_save_frequency == 5
        assert method.thermostat_parameters[0].thermostat_type == 'berendsen'
        assert method.barostat_parameters[0].barostat_type == 'berendsen'
        assert method.barostat_parameters[0].coupling_type == 'isotropic'

        assert len(outputs) == 5
        assert_approx(outputs[3].temperatures[0].value.magnitude, 291.80401611328125)
        assert_approx(
            outputs[2].total_energies[0].value.to(ENERGY_UNIT).magnitude,
            -19663.486328125,
        )
        assert_approx(
            outputs[0].total_energies[0].value.to(ENERGY_UNIT).magnitude,
            -19699.189453125,
        )
        contributions = outputs[0].total_energies[0].contributions
        assert len(contributions) == 3
        assert_approx(
            contributions[0].value.to(ENERGY_UNIT).magnitude,
            -23393.28125,
        )
        assert_approx(
            contributions[1].value.to(ENERGY_UNIT).magnitude,
            3694.0922851562505,
        )
        assert_approx(
            contributions[2].value.to(ENERGY_UNIT).magnitude,
            0.9067516922950745,
        )
        assert outputs[0].total_forces[0].value.shape == (1516, 3)
        assert_approx(
            outputs[0]
            .total_forces[0]
            .value[5][2]
            .to(ENERGY_UNIT / ureg.nanometer)
            .magnitude,
            -477.73454314849005,
        )

        assert len(simulation.model_system) == 2
        first_system, second_system = simulation.model_system
        for system in simulation.model_system:
            assert system.n_particles == 1516
            assert list(system.periodic_boundary_conditions) == [True, True, True]
            assert system.lattice_vectors is not None
        assert first_system.positions.shape == (1516, 3)
        assert_approx(
            second_system.positions[800][1].to('nanometer').magnitude,
            2.4740036685955142,
        )
        assert_approx(
            first_system.velocities[500][0].to('nanometer / picosecond').magnitude,
            0.8694772949218749,
        )
        assert_approx(
            first_system.lattice_vectors[2][2].to('nanometer').magnitude,
            2.469330073751052,
        )
        assert first_system.bond_list[200, 0] == 289
        assert simulation.model_method[0].contributions


@pytest.mark.integration
class TestGromacsFreeEnergyArchive(GromacsParserIntegrationSuite):
    archive_fixture = 'fep_archive'
    workflow_name = 'MolecularDynamics'

    def test_fep_xvg_fields_are_populated(self, archive):
        workflow = archive.workflow2
        assert workflow is not None
        method = workflow.method
        assert method is not None
        parameters = method.free_energy_calculation_parameters
        assert parameters

        fep = parameters[0]
        assert fep.n_frames == 5001
        assert fep.n_states == 11
        assert fep.times is not None
        assert len(fep.times) == 5001
        assert fep.energy_derivative is not None
        assert fep.energy_differences is not None
        assert fep.energy_differences.shape == (5001, 11)
        assert fep.pv_energy is not None

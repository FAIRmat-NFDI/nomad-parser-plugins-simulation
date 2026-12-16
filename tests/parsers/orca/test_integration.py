from contextlib import nullcontext

import numpy as np
import pytest
from nomad_simulations.schema_packages.basis_set import BasisSetContainer
from nomad_simulations.schema_packages.model_method import (
    CC,
    DFT,
    HF,
    MultireferenceCI,
    MultireferencePT,
    OrbitalLocalization,
    PerturbationMethod,
)
from nomad_simulations.schema_packages.numerical_settings import (
    LocalCorrelationSettings,
)
from nomad_simulations.schema_packages.properties.molecular_orbitals import (
    MolecularOrbitals,
)

from tests.parsers.common import SimulationParserTestSuite, WorkflowTestSuite, approx


class OrcaParserIntegrationSuite(SimulationParserTestSuite):
    """ORCA-specific configuration of the shared integration suite (molecular,
    so lattice vectors and periodic boundary conditions are not required)."""

    expected_program_name = 'ORCA'


class TestRIMP2Water(OrcaParserIntegrationSuite):
    archive_fixture = 'ri_mp2_water_archive'

    @pytest.mark.integration
    def test_mp2_method_and_basis_sets(self, archive):
        assert archive.data.program.version == '5.0.4'
        assert len(archive.data.model_method) == 1
        method = archive.data.model_method[0]
        assert isinstance(method, PerturbationMethod)
        assert method.type == 'MP'
        assert method.order == 2
        assert method.relativity is None

        basis_sets = [
            settings
            for settings in method.numerical_settings
            if isinstance(settings, BasisSetContainer)
        ]
        assert len(basis_sets) == 1
        assert [
            component.basis_set for component in basis_sets[0].basis_set_components
        ] == ['def2-SVP', 'def2-SVP/C']
        assert [
            (component.type, component.n_total_basis_functions)
            for component in basis_sets[0].basis_set_components
        ] == [('GTO', 24), ('GTO', 76)]

    @pytest.mark.integration
    def test_model_system_and_molecular_orbitals(self, archive):
        model_system = archive.data.model_system
        assert len(model_system.configurations) == 1
        system = model_system.configurations[0]
        definition = system.system_definition
        assert model_system.representative_configuration is system
        assert [state.chemical_symbol for state in definition.particle_states] == [
            'O',
            'H',
            'H',
        ]
        assert system.positions[0][2].to('angstrom').magnitude == pytest.approx(0.11779)
        assert definition.total_charge == 0
        assert definition.total_spin_multiplicity == 1

        assert len(archive.data.outputs) == 1
        output = archive.data.outputs[0]
        assert output.model_system_ref is system
        assert len(output.molecular_orbitals) == 1

        molecular_orbitals = output.molecular_orbitals[0]
        assert isinstance(molecular_orbitals, MolecularOrbitals)
        assert molecular_orbitals.n_mo == 24
        assert molecular_orbitals.n_ao == 24
        assert molecular_orbitals.kind == 'canonical'
        assert molecular_orbitals.occupations[0] == pytest.approx(2.0)
        assert molecular_orbitals.occupations[-1] == pytest.approx(0.0)
        assert molecular_orbitals.value[0].to('electron_volt').magnitude == (
            pytest.approx(-559.0826)
        )


@pytest.mark.large_fixture
class TestCASCIQuantumDots(OrcaParserIntegrationSuite):
    # The CoPc CASCI/NEVPT2 mainfile is ~19 MB, too large for the default PR
    # gate; `large_fixture` moves this class to the nightly gate.
    archive_fixture = 'casci_qd_archive'
    # This CASCI/NEVPT2 run carries no parsed output block.
    required_simulation_sections = ('model_method', 'model_system')

    @pytest.mark.integration
    def test_casci_qd_archive_identity(self, archive):
        assert archive.data.program.version == '4.2.1'

        definition = archive.data.model_system.system_definitions[0]
        assert definition.total_charge == 0
        assert definition.total_spin_multiplicity == 2

    @pytest.mark.integration
    def test_multireference_methods_basis_sets_and_relativity(self, archive):
        casci = next(
            method
            for method in archive.data.model_method
            if isinstance(method, MultireferenceCI)
        )
        nevpt = next(
            method
            for method in archive.data.model_method
            if isinstance(method, MultireferencePT)
        )

        assert casci.type == 'CASCI'
        assert casci.active_space.n_active_electrons == 13
        assert casci.active_space.n_active_orbitals == 8
        assert casci.active_space.orbital_space_type == 'CAS'
        assert list(casci.state_multiplicities) == [4, 2]
        assert list(casci.n_roots_per_multiplicity) == [40, 115]

        assert nevpt.type == 'NEVPT'
        assert nevpt.order == 2
        assert nevpt.name == 'QD-SC-NEVPT2'

        casci_basis = next(
            settings
            for settings in casci.numerical_settings
            if isinstance(settings, BasisSetContainer)
        )
        assert [
            (component.basis_set, component.role)
            for component in casci_basis.basis_set_components
        ] == [('cc-pVTZ-DK', 'orbital'), ('SARC/J', 'auxiliary_scf')]

        nevpt_basis = next(
            settings
            for settings in nevpt.numerical_settings
            if isinstance(settings, BasisSetContainer)
        )
        assert [
            (component.basis_set, component.role)
            for component in nevpt_basis.basis_set_components
        ] == [('cc-pVTZ-DK', 'orbital'), ('cc-pVTZ/C', 'auxiliary_post_hf')]

        for method in (casci, nevpt):
            # Regression guard (#220): a multireference method must not carry a
            # spurious DFT contribution. The `scf_settings` subtree exists for
            # every calculation, so a dotted DFT annotation path resolved
            # universally and the mapper injected a hollow DFT here; DFT stays
            # root-anchored to avoid it.
            assert not any(isinstance(c, DFT) for c in method.contributions)
            relativity = method.relativity
            assert relativity.level == 'scalar'
            assert relativity.approximation == 'DKH'
            assert relativity.dkh_order == 2


@pytest.mark.large_fixture
class CASSCFArchiveSuite(OrcaParserIntegrationSuite):
    required_simulation_sections = ('model_method', 'model_system')

    @pytest.mark.integration
    def test_casscf_archive_identity(self, archive):
        assert archive.data.program.version == '4.2.1'
        assert len(archive.data.model_system.configurations) == 1
        assert archive.data.model_method


class TestCASSCFStateAveraged(CASSCFArchiveSuite):
    archive_fixture = 'casscf_state_averaged_archive'


class TestCASSCFStateSpecific(CASSCFArchiveSuite):
    archive_fixture = 'casscf_state_specific_archive'


class TestDLPNOCoupledCluster(OrcaParserIntegrationSuite, WorkflowTestSuite):
    archive_fixture = 'dlpno_cc_archive'
    workflow_name = 'SerialWorkflow'

    @pytest.mark.integration
    def test_coupled_cluster_methods(self, archive):
        hf = next(
            method for method in archive.data.model_method if isinstance(method, HF)
        )
        localization = next(
            method
            for method in archive.data.model_method
            if isinstance(method, OrbitalLocalization)
        )
        mp2 = next(
            method
            for method in archive.data.model_method
            if isinstance(method, PerturbationMethod)
        )
        cc = next(
            method for method in archive.data.model_method if isinstance(method, CC)
        )

        assert hf.reference_form == 'RHF'
        assert localization.method == 'Foster-Boys'
        assert localization.n_localized_orbitals == 54
        assert mp2.type == 'MP'
        assert mp2.order == 2
        assert mp2.local_correlation.type == 'DLPNO'
        assert cc.type == 'CCSD'
        assert list(cc.excitation_order) == [1, 2]
        assert cc.perturbative_correction == '(T)'
        assert list(cc.perturbative_correction_order) == [3]
        assert cc.local_correlation.type == 'DLPNO'

        mp2_local_settings = next(
            settings
            for settings in mp2.numerical_settings
            if isinstance(settings, LocalCorrelationSettings)
        )
        assert len(mp2_local_settings.screening_thresholds) == 8
        assert mp2_local_settings.screening_thresholds[0].name == 'TCutPairs'
        assert mp2_local_settings.screening_thresholds[0].value == pytest.approx(1e-6)

        cc_local_settings = next(
            settings
            for settings in cc.numerical_settings
            if isinstance(settings, LocalCorrelationSettings)
        )
        assert len(cc_local_settings.screening_thresholds) == 13
        assert cc_local_settings.screening_thresholds[-1].name == 'TCutDOWeak'
        assert cc_local_settings.screening_thresholds[-1].value == pytest.approx(4e-3)


class OrcaGeometryOptimizationSuite(OrcaParserIntegrationSuite, WorkflowTestSuite):
    workflow_name = 'GeometryOptimization'
    is_converged = True

    @pytest.mark.integration
    def test_geometry_optimization_trajectory(self, archive):
        simulation = archive.data

        n_single_points = self.n_steps + int(self.is_converged)

        model_system = simulation.model_system
        configurations = model_system.configurations
        assert len(configurations) == n_single_points
        assert len(simulation.outputs) == n_single_points
        assert model_system.representative_configuration is configurations[-1]
        assert [
            len(definition.particle_states)
            for definition in model_system.system_definitions
        ] == [self.n_atoms]
        assert all(
            configuration.positions.shape == (self.n_atoms, 3)
            for configuration in configurations
        )
        assert [
            configurations.index(output.model_system_ref)
            for output in simulation.outputs
        ] == list(range(n_single_points))

    @pytest.mark.integration
    def test_per_step_energy_and_scf_data(self, archive):
        outputs = archive.data.outputs

        assert [
            output.total_energies[0].value.to('hartree').magnitude for output in outputs
        ] == pytest.approx(self.energies)
        assert [
            len(output.scf_steps.energies_total) for output in outputs
        ] == self.scf_iterations
        assert all(
            len(output.scf_steps.delta_energies_total)
            == len(output.scf_steps.energies_total)
            for output in outputs
        )
        assert all(
            len(output.scf_steps.delta_density_matrix_max)
            == len(output.scf_steps.energies_total)
            for output in outputs
        )
        assert all(
            len(output.scf_steps.delta_density_matrix_rms)
            == len(output.scf_steps.energies_total)
            for output in outputs
        )

    @pytest.mark.integration
    def test_geometry_optimization_workflow(self, archive):
        workflow = archive.workflow2

        assert workflow.method.optimization_type == 'atomic'
        assert workflow.method.optimization_method == 'BFGS'
        assert workflow.method.sampling_frequency == 1

        force_target = workflow.method.convergence_targets[0]
        assert force_target.m_def.name == 'ForceConvergenceTarget'
        assert force_target.threshold_type == 'maximum'
        assert force_target.threshold.to('hartree / bohr').magnitude == approx(
            self.force_threshold
        )

        energy_target = workflow.method.single_point_convergence_targets[0]
        assert energy_target.m_def.name == 'EnergyConvergenceTarget'
        assert energy_target.threshold_type == 'absolute'
        assert energy_target.threshold.to('hartree').magnitude == approx(1e-8)

        assert workflow.results.is_converged is self.is_converged
        assert workflow.results.n_steps == self.n_steps
        assert list(workflow.results.steps) == list(range(self.n_steps))
        assert workflow.results.final_force_maximum.to('hartree / bohr').magnitude == (
            approx(self.final_force)
        )
        assert workflow.results.final_displacement_maximum.to('bohr').magnitude == (
            approx(self.final_displacement)
        )


class TestOrca6GeometryOptimization(OrcaGeometryOptimizationSuite):
    archive_fixture = 'orca_6_optimization_archive'
    n_steps = 5
    n_atoms = 3
    energies = [
        -76.365745915290,
        -76.366381764866,
        -76.366429652180,
        -76.366444025963,
        -76.366444062916,
        -76.366444063527,
    ]
    scf_iterations = [15, 9, 7, 6, 3, 2]
    force_threshold = 0.0001000000
    final_force = 0.0000177027
    final_displacement = 0.0000369167

    @pytest.mark.integration
    def test_scf_durations_are_mapped(self, archive):
        assert [
            len(output.scf_steps.durations) for output in archive.data.outputs
        ] == self.scf_iterations


class TestOrca6UnconvergedGeometryOptimization(OrcaGeometryOptimizationSuite):
    archive_fixture = 'orca_6_unconverged_optimization_archive'
    is_converged = False
    n_steps = 2
    n_atoms = 3
    energies = [-76.365745915290, -76.366381764866]
    scf_iterations = [15, 9]
    force_threshold = 0.0001000000
    final_force = 0.0042659240
    final_displacement = 0.0148658788


class TestOrca4GeometryOptimization(OrcaGeometryOptimizationSuite):
    archive_fixture = 'orca_4_optimization_archive'
    n_steps = 5
    n_atoms = 3
    energies = [
        -76.365725501042,
        -76.366356332856,
        -76.366403888790,
        -76.366419828387,
        -76.366419849341,
        -76.366419841490,
    ]
    scf_iterations = [13, 9, 6, 5, 3, 1]
    force_threshold = 0.0001000000
    final_force = 0.0000173643
    final_displacement = 0.0000365511

    @pytest.mark.integration
    def test_scf_durations_are_absent(self, archive):
        assert all(
            output.scf_steps.durations is None for output in archive.data.outputs
        )


class TestDFTPrintMOs(OrcaParserIntegrationSuite):
    archive_fixture = 'dft_mos_archive'

    @pytest.mark.integration
    def test_archive_serialization_round_trip(self, archive):
        # The MO coefficients are HDF5-backed here; skip the generic round-trip,
        # which detaches from the upload-backed context.
        pytest.skip('HDF5-backed coefficients are not round-tripped in isolation')

    @pytest.mark.integration
    def test_model_system_serialization_round_trip(self, archive):
        pytest.skip('HDF5-backed coefficients are not round-tripped in isolation')

    @pytest.mark.integration
    def test_dft_method(self, archive):
        dft = next(
            method for method in archive.data.model_method if isinstance(method, DFT)
        )
        assert dft.reference_form == 'RKS'
        assert dft.xc.functional_key == 'B88+LYP'
        assert dft.xc.global_exact_exchange == pytest.approx(0.2)

    @pytest.mark.integration
    def test_molecular_orbital_coefficients(self, archive):
        molecular_orbitals = archive.data.outputs[0].molecular_orbitals[0]
        assert molecular_orbitals.n_mo == 77
        assert molecular_orbitals.n_ao == 77
        coefficients = molecular_orbitals.coefficients
        coefficient_context = (
            nullcontext(coefficients)
            if isinstance(coefficients, np.ndarray)
            else coefficients
        )
        with coefficient_context as coefficients:
            assert coefficients.shape == (77, 77)
            assert coefficients[0, 0] == pytest.approx(-0.000034)
            assert coefficients[5, 9] == pytest.approx(0.995146)
            assert coefficients[-1, -1] == pytest.approx(-0.006075)
        assert molecular_orbitals.occupations[28] == pytest.approx(0.0)
        assert molecular_orbitals.value[0].to('electron_volt').magnitude == (
            pytest.approx(-520.4853)
        )

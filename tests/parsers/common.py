"""Reusable contracts for public simulation parser archives.

The assertions in this module deliberately stop at parser-independent NOMAD
invariants. Source-format recognition and scientific values belong in each
parser's own tests.
"""

import numpy as np
import pytest
from nomad.client import normalize_all
from nomad.datamodel import EntryArchive, EntryMetadata
from nomad.utils import get_logger


def assert_representative_configuration_is_set(representative, model_system):
    """The representative configuration is set and it is one of the configurations.
    For Configuration and SystemDefinition, equality defaults to identity,
    so "in" works.
    """
    assert representative is not None
    assert representative.m_resolved() in model_system.configurations


def approx(expected, **kwargs):
    """Shared wrapper for pytest's approximate-value matcher."""
    if 'atol' in kwargs:
        kwargs['abs'] = kwargs.pop('atol')
    if 'rtol' in kwargs:
        kwargs['rel'] = kwargs.pop('rtol')
    return pytest.approx(expected, **kwargs)


def assert_approx(actual, expected, **kwargs):
    """Assert approximate equality for scalars and array-like values."""
    if np.ndim(actual) or np.ndim(expected):
        np.testing.assert_allclose(actual, expected, **kwargs)
    else:
        assert actual == approx(expected, **kwargs)


class _SimulationParserSuite:
    """Configuration and fixtures shared by parser contract suites."""

    archive_fixture: str
    expected_program_name: str

    n_system_definitions: int | None = 1  # None means no check

    @pytest.fixture(scope='class')
    @classmethod
    def archive(cls, request) -> EntryArchive:
        return request.getfixturevalue(cls.archive_fixture)


class SimulationParserTestSuite(_SimulationParserSuite):
    """Common public-archive integration contracts for a parser.

    Subclasses only need to name a module-scoped archive fixture and the
    expected program name. The class name intentionally does not start with
    ``Test`` so pytest only collects configured subclasses.
    """

    required_simulation_sections = ('model_method', 'model_system', 'outputs')
    require_lattice_vectors = False
    require_periodic_boundary_conditions = False

    @pytest.mark.integration
    def test_archive_is_valid(self, archive):
        errors, warnings = archive.m_validate()

        assert errors == []
        assert warnings == []

    @pytest.mark.integration
    def test_archive_has_required_sections(self, archive):
        simulation = archive.data
        required_sections = self.required_simulation_sections or ()

        assert simulation is not None
        assert simulation.program is not None
        assert simulation.program.name == self.expected_program_name
        for section_name in required_sections:
            assert getattr(simulation, section_name), (
                f'missing required Simulation.{section_name} section'
            )

    @pytest.mark.integration
    def test_archive_serialization_round_trip(self, archive):
        restored = EntryArchive.m_from_dict(archive.m_to_dict())
        errors, warnings = restored.m_validate()

        assert errors == []
        assert warnings == []
        assert restored.data.program.name == self.expected_program_name
        assert len(restored.data.model_method) == len(archive.data.model_method)
        assert len(restored.data.outputs) == len(archive.data.outputs)

    @pytest.mark.integration
    def test_archive_has_model_systems(self, archive):
        required_sections = self.required_simulation_sections or ()
        if 'model_system' not in required_sections:
            pytest.skip('model-system contract is not required for this parser case')
        assert archive.data is not None
        assert archive.data.model_system

    @pytest.mark.integration
    def test_representative_systems_are_complete(self, archive):
        """Representative configuration must contain positions, lattice vectors,
        and (on its system definition) periodic boundary conditions if required by
        the parser contract."""
        required_sections = self.required_simulation_sections or ()
        if 'model_system' not in required_sections:
            pytest.skip('model-system contract is not required for this parser case')

        for system_definition in archive.data.model_system.system_definitions:
            representative = system_definition.representative_configuration
            if representative:
                representative = representative.m_resolved()
                assert representative.positions is not None
                pbc = system_definition.periodic_boundary_conditions
                if self.require_periodic_boundary_conditions:
                    assert pbc is not None
                if self.require_lattice_vectors or (pbc is not None and any(pbc)):
                    assert representative.lattice_vectors is not None

    def _check_system_definitions_have_particle_states(self, validator, archive):
        required_sections = self.required_simulation_sections or ()
        if 'model_system' not in required_sections:
            pytest.skip('model-system contract is not required for this parser case')
        system_definitions = archive.data.model_system.system_definitions
        assert len(system_definitions) == self.n_system_definitions
        for system_definition in system_definitions:
            assert system_definition.particle_states
            assert all(validator(state) for state in system_definition.particle_states)

    def _test_system_definitions_have_labels(self, archive):
        """The default check for test_system_definitions_are_complete(),
        because most parsers provide labels."""
        self._check_system_definitions_have_particle_states(
            (lambda state: state.get_label() is not None), archive
        )

    def _test_system_definitions_have_numbers(self, archive):
        """For special parsers/cases where the topology definition contains atomic
        numbers and not labels. Can be used to override the default
        test_system_definitions_are_complete() in subclasses in a consistent way."""
        self._check_system_definitions_have_particle_states(
            (lambda state: state.atomic_number is not None), archive
        )

    def _test_system_definitions_have_particle_states(self, archive):
        """For special parsers/cases where the system definitions have particle states,
        but they are not reliably populated.  Can be used to override the default
        test_system_definitions_are_complete() in subclasses in a consistent way.
        The existance of particle states is still checked, but no further checks
        are done on their identities."""
        self._check_system_definitions_have_particle_states(
            (lambda state: True), archive
        )

    @pytest.mark.integration
    def test_system_definitions_are_complete(self, archive):
        """System definitions must contain per-particle identity."""
        self._test_system_definitions_have_labels(archive)

    @pytest.mark.integration
    def test_particle_numbers_match(self, archive):
        """Particle numbers must match between the configuration
        and its system definition."""
        required_sections = self.required_simulation_sections or ()
        if 'model_system' not in required_sections:
            pytest.skip('model-system contract is not required for this parser case')
        for configuration in archive.data.model_system.configurations:
            n_particles = len(configuration.system_definition.particle_states)
            assert configuration.positions.shape == (n_particles, 3)

    @pytest.mark.integration
    def test_model_system_serialization_round_trip(self, archive):
        required_sections = self.required_simulation_sections or ()
        if 'model_system' not in required_sections:
            pytest.skip('model-system contract is not required for this parser case')
        restored = EntryArchive.m_from_dict(archive.m_to_dict())

        restored_system = restored.data.model_system
        model_system = archive.data.model_system
        assert len(restored_system.configurations) == len(model_system.configurations)
        assert len(restored_system.system_definitions) == len(
            model_system.system_definitions
        )


class WorkflowTestSuite(_SimulationParserSuite):
    """Common workflow contracts for public parser archives."""

    workflow_name: str = 'SimulationWorkflow'

    @pytest.mark.integration
    def test_archive_has_workflow(self, archive):
        assert archive.workflow2 is not None
        assert archive.workflow2.m_def.name == self.workflow_name

    @pytest.mark.integration
    def test_workflow_serialization_round_trip(self, archive):
        restored = EntryArchive.m_from_dict(archive.m_to_dict())

        assert restored.workflow2.m_def.name == archive.workflow2.m_def.name


class SimulationParserPipelineTestSuite(_SimulationParserSuite):
    """Common NOMAD normalization compatibility contract for a parser."""

    composition_formulas: list[str] | None = None
    chemical_formulas: list[str] | None = None

    @pytest.fixture(scope='class')
    @classmethod
    def normalized_archive(cls, archive: EntryArchive) -> EntryArchive:
        normalized = EntryArchive.m_from_dict(archive.m_to_dict())
        normalized.metadata = EntryMetadata(mainfile='mainfile.out')
        normalize_all(normalized, logger=get_logger(__name__))
        return normalized

    @pytest.mark.pipeline
    def test_normalizer_consumes_archive(self, normalized_archive):
        model_system = normalized_archive.data.model_system
        assert model_system is not None

        # A representative configuration is set and it is one of the configurations.
        representative = model_system.representative_configuration
        assert_representative_configuration_is_set(representative, model_system)

        # There is at least one system definition.
        assert model_system.system_definitions

        # Each system definition has particle states. If it has configurations,
        # the representative configuration is set and it is one of the configurations
        # and its system definition is the same as the system definition.
        # TODO:design: Allow for system definitions without configurations.
        for system_definition in model_system.system_definitions:
            assert system_definition.particle_states
            if model_system.configurations:
                representative = system_definition.representative_configuration
                assert_representative_configuration_is_set(
                    representative,
                    model_system,
                )
                representative_definition = representative.system_definition
                assert representative_definition is not None
                representative_definition = representative_definition.m_resolved()
                assert representative_definition == system_definition

        # Each configuration has a system definition,
        # and it is one of the system definitions.
        for configuration in model_system.configurations:
            system_definition = configuration.system_definition
            assert system_definition is not None
            assert system_definition.m_resolved() in model_system.system_definitions

        # Results and properties are present.
        assert normalized_archive.results is not None
        assert normalized_archive.results.properties is not None

    @pytest.mark.pipeline
    def test_composition_formula(self, normalized_archive):
        if self.composition_formulas is None:
            pytest.skip('composition formula contract is not set for this case')
        for system_definition, expected_formula in zip(
            normalized_archive.data.model_system.system_definitions,
            self.composition_formulas,
            strict=True,
        ):
            assert system_definition.composition_formula == expected_formula

    @pytest.mark.pipeline
    def test_chemical_formula(self, normalized_archive):
        if self.chemical_formulas is None:
            pytest.skip('chemical formula contract is not set for this case')
        for system_definition, expected_formula in zip(
            normalized_archive.data.model_system.system_definitions,
            self.chemical_formulas,
            strict=True,
        ):
            assert system_definition.chemical_formula is not None
            assert system_definition.chemical_formula.hill == expected_formula

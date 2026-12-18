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


def assert_identity_populated_once(archive: EntryArchive, topology_index: int) -> None:
    """Assert per-particle identity is stored on exactly one system definition.

    The per-particle identity (``particle_states``) is shared by all
    configurations of a trajectory or a geometry-optimization step series and
    must be written once, on the system definition, never duplicated per
    configuration. Duplicating it scales the archive and the Elasticsearch index
    document with ``n_configurations x n_particles`` and can push a single entry
    past the Elasticsearch payload limit, failing the whole upload
    (FAIRmat-NFDI/nomad-simulations#474).
    """
    definitions = archive.data.model_system.system_definitions
    populated = [
        i for i, definition in enumerate(definitions) if definition.particle_states
    ]
    assert len(populated) == 1, (
        f'`particle_states` populated on {len(populated)}/{len(definitions)} '
        f'system definitions; expected exactly one. '
        f'Offending definition indices: {populated[:10]}'
    )
    assert populated[0] == topology_index, (
        f'`particle_states` found on system definition {populated[0]}, '
        f'expected definition {topology_index}'
    )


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


def get_representative_system(archive: EntryArchive, *, default_index: int):
    """Return the representative configuration, or the configuration at
    ``default_index`` when the parser stated none."""
    model_system = archive.data.model_system
    if model_system.representative_configuration is not None:
        return model_system.representative_configuration
    return model_system.configurations[default_index]


class _SimulationParserSuite:
    """Configuration and fixtures shared by parser contract suites."""

    archive_fixture: str
    expected_program_name: str
    DEFAULT_REPRESENTATIVE = -1
    DEFAULT_TOPOLOGY = 0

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

    def assert_identity_populated_once(
        self, archive: EntryArchive, topology_index: int | None = None
    ) -> None:
        if topology_index is None:
            topology_index = self.DEFAULT_TOPOLOGY
        assert_identity_populated_once(archive, topology_index=topology_index)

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
    def test_representative_system_is_complete(self, archive):
        """Representative configuration must contain positions, lattice vectors,
        and (on its system definition) periodic boundary conditions if required by
        the parser contract."""
        required_sections = self.required_simulation_sections or ()
        if 'model_system' not in required_sections:
            pytest.skip('model-system contract is not required for this parser case')
        representative = get_representative_system(
            archive, default_index=self.DEFAULT_REPRESENTATIVE
        )
        assert representative.positions is not None
        definition = representative.system_definition
        pbc = definition.periodic_boundary_conditions if definition else None

        if self.require_periodic_boundary_conditions:
            assert pbc is not None

        if self.require_lattice_vectors or (pbc is not None and any(pbc)):
            assert representative.lattice_vectors is not None

    def _test_topology_frame_has_particle_states(self, validator, archive):
        required_sections = self.required_simulation_sections or ()
        if 'model_system' not in required_sections:
            pytest.skip('model-system contract is not required for this parser case')
        topology = archive.data.model_system.system_definitions[self.DEFAULT_TOPOLOGY]
        assert topology.particle_states
        assert all(validator(state) for state in topology.particle_states)

    @pytest.mark.integration
    def test_topology_frame_is_complete(self, archive):
        """Topology system definition must contain per-particle identity."""
        self._test_topology_frame_has_particle_states(
            (lambda state: state.get_label() is not None), archive
        )

    def _test_topology_frame_has_numbers(self, archive):
        """For special parsers/cases where the topology definition contains atomic
        numbers and not labels. Can be used to override the default
        test_topology_frame_is_complete() in subclasses in a consistent way."""
        self._test_topology_frame_has_particle_states(
            (lambda state: state.atomic_number is not None), archive
        )

    @pytest.mark.integration
    def test_particle_numbers_match(self, archive):
        """Particle numbers must match between the representative configuration
        and its system definition."""
        required_sections = self.required_simulation_sections or ()
        if 'model_system' not in required_sections:
            pytest.skip('model-system contract is not required for this parser case')
        representative = get_representative_system(
            archive, default_index=self.DEFAULT_REPRESENTATIVE
        )
        particle_states = representative.system_definition.particle_states
        assert representative.positions.shape == (len(particle_states), 3)

    @pytest.mark.integration
    def test_identity_populated_once(self, archive):
        # Per-particle identity must be stored on exactly one system definition,
        # not duplicated across a trajectory / optimization sequence (see
        # FAIRmat-NFDI/nomad-simulations#474, FAIRmat-NFDI/nomad-simulations#543).
        model_system = archive.data.model_system
        definitions = model_system.system_definitions if model_system else []
        if not any(definition.particle_states for definition in definitions):
            pytest.skip('fixture does not contain particle-state identities')
        assert_identity_populated_once(archive, topology_index=self.DEFAULT_TOPOLOGY)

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

        # there is one representative configuration, and it is one of the configurations
        representative = model_system.representative_configuration
        assert representative is not None
        representative = representative.m_resolved()
        assert any(
            configuration is representative
            for configuration in model_system.configurations
        )

        # there is at least one system definition
        assert model_system.system_definitions

        # allow for system definitions without configurations,
        # representative configuration per system definition,
        # and its system definition is the same as the system definition
        for system_definition in model_system.system_definitions:
            representative = system_definition.representative_configuration
            if representative:
                representative = representative.m_resolved()
                representative_definition = representative.system_definition
                assert representative_definition is not None
                representative_definition = representative_definition.m_resolved()
                assert representative_definition == system_definition

        # each configuration has a system definition,
        # and it is one of the system definitions
        for configuration in model_system.configurations:
            system_definition = configuration.system_definition
            assert system_definition is not None
            system_definition = system_definition.m_resolved()
            assert system_definition in model_system.system_definitions

        # results and properties are present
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

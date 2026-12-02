"""Representative data are mapped at their final paths before archive writing."""

import pytest
from nomad.datamodel import EntryArchive, EntryMetadata
from nomad.datamodel.results import Material, Results
from nomad.units import ureg
from nomad.utils import get_logger
from nomad_simulations.schema_packages.general import Simulation
from nomad_simulations.schema_packages.model_system import ModelSystem

from nomad_simulation_parsers.parsers.fhiaims.parser import (
    FHIAimsMetainfoParser,
    FHIAimsOutMappingParser,
)
from nomad_simulation_parsers.parsers.utils.frames import representative_frames
from nomad_simulation_parsers.schema_packages import fhiaims


@pytest.fixture
def mapped_archive():
    parser = FHIAimsOutMappingParser(
        data={
            'array_size_parameters': {},
            'full_scf': [{'structure': {'positions': [[0, 0, 0]], 'labels': ['He']}}],
            'geometry_optimization': [
                {
                    'structure': {'positions': [[2, 0, 0]], 'labels': ['He']},
                    'optimization_step': 10,
                },
                {'energy': {'Total energy': 1 * ureg.eV}, 'optimization_step': 20},
            ],
        }
    )
    target = FHIAimsMetainfoParser(
        data_object=Simulation(), annotation_key=fhiaims.TEXT_KEY
    )
    parser.convert(target, remove=False, debug=True)
    return EntryArchive(metadata=EntryMetadata(), data=target.data_object)


@pytest.mark.parametrize('with_def_id', [False, True])
def test_mapping_places_identity_on_last_retained_geometry(mapped_archive, with_def_id):
    archive = EntryArchive.m_from_dict(
        mapped_archive.m_to_dict(with_def_id=with_def_id)
    )
    first, last = archive.data.model_system
    assert first.positions[0, 0].to('angstrom').magnitude == 0
    assert not first.particle_states and not first.is_representative
    assert last.particle_states[0].chemical_symbol == 'He'
    assert last.is_representative
    assert archive.data.outputs[0].step == 20
    assert archive.data.outputs[0].model_system_ref is None


@pytest.mark.pipeline
def test_results_hierarchy_uses_the_mapped_representative_geometry(mapped_archive):
    topology_module = pytest.importorskip(
        'nomad_results_normalizer.normalizers.topology'
    )
    last = mapped_archive.data.model_system[-1]
    last.type = 'molecule'
    last.sub_systems = [ModelSystem(name='group', particle_indices=[0])]
    mapped_archive.results = Results(material=Material())
    topology_module.TopologyNormalizer().normalize(mapped_archive, get_logger(__name__))
    root = mapped_archive.results.material.topology[0]
    assert root.atoms.positions[0, 0].to('angstrom').magnitude == pytest.approx(2)
    assert mapped_archive.data.model_system[0].positions[0, 0].magnitude == 0


@pytest.mark.unit
class TestRepresentativeSourceFrames:
    def test_constructs_shared_payload_once_on_an_existing_selection(self):
        positions = [[0, 0, 0]]
        source = [
            {'positions': positions, 'step': 5, 'is_representative': True},
            {'positions': [[1, 0, 0]], 'step': 10},
        ]
        calls = []

        def shared(frame):
            calls.append(frame['step'])
            return {'particle_states': [{'chemical_symbol': 'He'}]}

        frames = representative_frames(iter(source), shared=shared)
        assert calls == [5]
        assert frames[0]['positions'] is positions
        assert 'particle_states' in frames[0] and 'particle_states' not in frames[1]
        assert 'particle_states' not in source[0]
        assert 'is_representative' not in source[1]
        assert [frame['is_representative'] for frame in frames] == [True, False]

    @pytest.mark.parametrize('selection,expected', [(0, 0), (-1, 2), (-2, 1)])
    def test_explicit_selection_overrides_flags(self, selection, expected):
        frames = representative_frames(
            [{'is_representative': True}, {}, {}],
            representative=selection,
            shared=lambda frame: {'identity': 'shared'},
        )
        assert [i for i, frame in enumerate(frames) if frame['is_representative']] == [
            expected
        ]
        assert [i for i, frame in enumerate(frames) if 'identity' in frame] == [
            expected
        ]

    def test_selector_can_skip_an_incomplete_last_frame(self):
        frames = representative_frames(
            [{'usable': True}, {'usable': False}],
            representative=lambda frames: next(
                i for i, frame in enumerate(frames) if frame['usable']
            ),
            shared=lambda frame: {'identity': 'He'},
        )
        assert frames[0]['is_representative'] and 'identity' in frames[0]
        assert not frames[1]['is_representative'] and 'identity' not in frames[1]

    def test_preserves_genuine_per_frame_identity_and_references(self):
        state_a, state_b, reference = object(), object(), object()
        frames = representative_frames(
            [
                {'particle_states': state_a, 'model_system_ref': reference},
                {'particle_states': state_b},
            ],
            shared=lambda frame: {'shared_bonds': [(0, 1)]},
        )
        assert frames[0]['particle_states'] is state_a
        assert frames[1]['particle_states'] is state_b
        assert frames[0]['model_system_ref'] is reference
        assert 'shared_bonds' not in frames[0]
        assert frames[1]['shared_bonds'] == [(0, 1)]
        assert not frames[0]['is_representative'] and frames[1]['is_representative']

    @pytest.mark.parametrize(
        'source,selection', [([], None), ([{}], lambda frames: None)]
    )
    def test_no_selected_frame_does_not_call_shared_factory(self, source, selection):
        def shared(frame):
            pytest.fail('No shared payload should be constructed.')

        frames = representative_frames(source, representative=selection, shared=shared)
        assert not any(frame['is_representative'] for frame in frames)

    def test_multiple_flags_require_a_deliberate_choice(self):
        source = [{'is_representative': True}, {'is_representative': True}]
        with pytest.raises(ValueError, match='Multiple representative frames'):
            representative_frames(source)
        frames = representative_frames(source, representative=-1)
        assert [frame['is_representative'] for frame in frames] == [False, True]
        assert all(frame['is_representative'] for frame in source)

    @pytest.mark.parametrize('source,selection', [([{}], 1), ([{}], -2), ([], 0)])
    def test_invalid_selection_is_diagnosed(self, source, selection):
        with pytest.raises(IndexError, match='outside the retained frames'):
            representative_frames(source, representative=selection)

    def test_conflicting_shared_data_is_not_overwritten(self):
        source = [{'particle_states': ['reported']}]
        with pytest.raises(ValueError, match='particle_states'):
            representative_frames(
                source, shared=lambda frame: {'particle_states': ['guessed']}
            )
        assert source == [{'particle_states': ['reported']}]

    def test_factory_receives_a_read_only_source_view(self):
        def shared(frame):
            frame['positions'] = []
            return {}

        source = [{'positions': [[0, 0, 0]]}]
        with pytest.raises(TypeError):
            representative_frames(source, shared=shared)
        assert source == [{'positions': [[0, 0, 0]]}]

    @pytest.mark.parametrize('payload', [None, []])
    def test_invalid_factory_result_is_diagnosed(self, payload):
        with pytest.raises(TypeError, match='must be a mapping'):
            representative_frames([{}], shared=lambda frame: payload)

    def test_empty_input_skips_a_custom_selector(self):
        def unexpected(frames):
            pytest.fail('A callback ran for empty input.')

        assert (
            representative_frames([], representative=unexpected, shared=unexpected)
            == []
        )

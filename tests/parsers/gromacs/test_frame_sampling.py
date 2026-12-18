from pathlib import Path
from shutil import copyfile
from unittest.mock import Mock, call

import numpy as np
import pytest
from MDAnalysis.lib.formats.libmdaxdr import TRRFile, XTCFile
from nomad.datamodel import EntryArchive
from nomad.units import ureg
from nomad.utils import get_logger
from structlog.testing import capture_logs

from nomad_simulation_parsers.parsers.gromacs.parser import (
    GromacsArchiveWriter,
    GromacsMDAnalysisParser,
    GromacsParser,
)
from tests.parsers.gromacs.conftest import DATA_DIR

SAMPLING_MESSAGE = 'Sampled GROMACS trajectory frames.'
FINAL_FRAME_WARNING = (
    'Could not read positions at the end of the GROMACS optimization trajectory.'
)
MINI_MAINFILE = DATA_DIR / 'hierarchy_disambiguation' / 'frame49-mini.log'


def parse_sample(mainfile: Path, particle_budget: int):
    parser = GromacsParser()
    parser.archive_writer.cum_max_atoms = particle_budget
    archive = EntryArchive()
    with capture_logs() as logs:
        parser.parse(str(mainfile), archive, get_logger(__name__))
    return archive.data.model_system, logs


@pytest.mark.unit
@pytest.mark.parametrize(
    ('n_frames', 'n_particles', 'budget', 'keep_final', 'expected'),
    [
        (0, 0, 10, True, ([], 1)),
        (5, 2, 10, True, ([0, 1, 2, 3, 4], 1)),
        (5, 2, 3, False, ([0], 5)),
        (5, 2, 6, True, ([0, 2, 4], 2)),
        (6, 2, 8, True, ([0, 2, 4, 5], 2)),
        (5, 2, 1, True, ([4], 5)),
    ],
)
def test_frame_sample(n_frames, n_particles, budget, keep_final, expected):
    writer = GromacsArchiveWriter()
    writer.cum_max_atoms = budget

    assert writer._sample_frame_indices(n_frames, n_particles, keep_final) == expected


@pytest.mark.integration
def test_xtc_only_sample_uses_actual_saved_frames():
    # This run has nstxout=0 and stores its positions only in the XTC.
    with XTCFile(str(MINI_MAINFILE.with_suffix('.xtc'))) as raw:
        n_particles = raw.n_atoms
        source_steps = [frame.step for frame in raw]
    assert len(source_steps) == 2
    system, logs = parse_sample(MINI_MAINFILE, n_particles)

    assert [frame.step for frame in system.configurations] == source_steps[:1]
    first = system.configurations[0]
    assert system.representative_configuration is first
    assert system.system_definitions[0].representative_configuration is first
    summaries = [log for log in logs if log['event'] == SAMPLING_MESSAGE]
    assert summaries == [
        {
            'event': SAMPLING_MESSAGE,
            'log_level': 'info',
            'source_frames': 2,
            'retained_frames': 1,
            'particle_budget': n_particles,
            'stride': 2,
        }
    ]


@pytest.mark.unit
def test_unsampled_trajectory_has_no_sampling_summary():
    writer = GromacsArchiveWriter()
    writer._mdanalysis_parser._frame_indices = [0, 1]
    with capture_logs() as logs:
        writer._log_frame_sampling(n_frames=2, stride=1)
    assert not logs


@pytest.fixture
def optimization_trajectory(tmp_path):
    # Use the small topology with a synthetic minimization trajectory. The
    # bundled minimizations only have a single saved geometry.
    for suffix in ('.log', '.tpr', '.edr'):
        source = MINI_MAINFILE.with_suffix(suffix)
        copyfile(source, tmp_path / source.name)
    (tmp_path / 'mdout.mdp').write_text('integrator = steep\nnstxout = 3\n')
    trajectory = tmp_path / MINI_MAINFILE.with_suffix('.trr').name
    with XTCFile(str(MINI_MAINFILE.with_suffix('.xtc'))) as raw:
        frame = raw.read()
        n_particles = raw.n_atoms
    with TRRFile(str(trajectory), mode='w') as generated:
        for index, step in enumerate([2, 5, 8, 11, 14]):
            generated.write(
                frame.x + index,
                None,
                None,
                frame.box,
                step,
                float(step),
                0,
                n_particles,
            )
    return tmp_path / MINI_MAINFILE.name, n_particles, frame.x


@pytest.mark.integration
@pytest.mark.parametrize('truncate_final_frame', [False, True])
def test_sampled_optimization_uses_latest_readable_frame(
    optimization_trajectory, truncate_final_frame
):
    mainfile, n_particles, initial_positions = optimization_trajectory
    expected_index, expected_step = 4, 14
    if truncate_final_frame:
        trajectory = mainfile.with_suffix('.trr')
        with trajectory.open('r+b') as handle:
            handle.truncate(trajectory.stat().st_size - 10)
        expected_index, expected_step = 3, 11
    budget = n_particles * 2
    system, logs = parse_sample(mainfile, budget)

    warnings = [log for log in logs if log['event'] == FINAL_FRAME_WARNING]
    if truncate_final_frame:
        (warning,) = warnings
        assert warning['log_level'] == 'warning'
        assert warning['last_frame_index'] == 4
        assert warning['representative_frame_index'] == expected_index
        assert warning['representative_step'] == expected_step
    else:
        assert not warnings
    summaries = [log for log in logs if log['event'] == SAMPLING_MESSAGE]
    assert summaries == [
        {
            'event': SAMPLING_MESSAGE,
            'log_level': 'info',
            'source_frames': 5,
            'retained_frames': 2,
            'particle_budget': budget,
            'stride': 3,
            'last_source_frame_index': 4,
            'representative_step': expected_step,
        }
    ]
    assert len(system.configurations) == 2
    assert system.configurations[0].step == 2
    final = system.configurations[1]
    assert final.step == expected_step
    definition = system.system_definitions[0]
    assert system.representative_configuration is final
    assert definition.representative_configuration is final
    np.testing.assert_allclose(
        final.positions.to(ureg.nm).magnitude,
        initial_positions + expected_index,
        rtol=1e-6,
    )


@pytest.mark.unit
@pytest.mark.parametrize(
    ('indices', 'valid_indices', 'expected_reads', 'retained_steps'),
    [
        ([0, 4], {0, 4}, [4, 0], [0, None]),
        ([0, 4], {0, 3}, [4, 3, 0], [0, 30]),
        ([0, 4], {0}, [4, 3, 2, 1, 0], [0]),
        ([4], {3}, [4, 3], [30]),
        ([4], set(), [4, 3, 2, 1, 0], []),
    ],
)
def test_optimization_representative_requires_coordinates_not_step(
    indices, valid_indices, expected_reads, retained_steps
):
    parser = GromacsMDAnalysisParser(logger=get_logger(__name__))
    parser._frame_indices = indices
    parser._representative_is_last = True
    parser.data_object = Mock()
    parser.data_object._results = {}

    def get_frame_data(index):
        return {
            'step': 10 * index if index != 4 else None,
            'positions': np.ones((2, 3)) if index in valid_indices else None,
        }

    parser.data_object.get_frame_data.side_effect = get_frame_data
    parser.get_sub_systems = Mock(return_value=[])

    with capture_logs() as logs:
        parsed = parser.to_dict()

    frames = parsed['frames']
    (definition,) = parser.get_system_definitions(parsed['topologies'], frames)
    warnings = [log for log in logs if log['event'] == FINAL_FRAME_WARNING]
    assert [frame['step'] for frame in frames] == retained_steps
    assert parser.data_object.get_frame_data.call_args_list == [
        call(index) for index in expected_reads
    ]
    representative = len(retained_steps) - 1 if retained_steps else None
    assert parser.get_representative_configuration_index(frames) == representative
    assert definition.get('representative_configuration_index') == representative
    if 4 in valid_indices:
        assert not warnings
    else:
        (warning,) = warnings
        assert warning['last_frame_index'] == 4
        assert warning['log_level'] == 'warning'
        assert warning['representative_frame_index'] == max(valid_indices, default=None)
        assert warning['representative_step'] == (
            retained_steps[-1] if retained_steps else None
        )


@pytest.mark.unit
def test_unreadable_sampled_frame_is_logged_and_skipped():
    parser = GromacsMDAnalysisParser(logger=get_logger(__name__))
    parser._frame_indices = [0, 1, 2]
    parser.data_object = Mock()
    parser.data_object.get_frame_data.side_effect = [
        {'step': 0, 'positions': np.zeros((2, 3))},
        {'step': None, 'positions': None},
        {'step': 20, 'positions': None},  # Readable record with forces only.
    ]

    with capture_logs() as logs:
        frames = parser._read_frames()

    assert [frame['step'] for frame in frames] == [0, 20]
    assert parser.data_object.get_forces.call_args_list == [call(0), call(2)]
    (warning,) = logs
    assert warning['log_level'] == 'warning'
    assert warning['frame_index'] == 1

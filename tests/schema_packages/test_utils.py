"""Unit tests for `add_mapping_annotation`'s `m_def=` handling.

The `m_def=` path must re-target the keyed annotation onto the subclass and
leave no trace on the shared definition: the removed
`Section.more['mapper_m_def']` write leaked across parser plugins (the
mapping parser consumed it for whichever parser built its mappers first,
stripping e.g. FHI-aims' `KSpace`/`SelfConsistency` whenever the orca schema
package was imported).
"""

import importlib
import subprocess
import sys

import pytest
from nomad_file_parser.mapping_parser import MAPPING_ANNOTATION_KEY
from nomad_simulations.schema_packages import general, model_method, numerical_settings

from nomad_simulation_parsers import schema_packages
from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

TEST_KEY = '_test_mdef'


@pytest.mark.parametrize(
    'modules', [('gromacs', 'h5md', 'fhiaims'), ('fhiaims', 'h5md', 'gromacs')]
)
def test_trajectory_mapping_annotations_survive_import_order(modules, tmp_path):
    code = """
import importlib
import json
import sys
from pathlib import Path
from nomad.datamodel import EntryArchive
from nomad_file_parser.mapping_parser import MAPPING_ANNOTATION_KEY
from nomad_simulations.schema_packages.general import Simulation
from nomad_simulations.schema_packages.outputs import TrajectoryOutputs

for name in sys.argv[3:]:
    importlib.import_module('nomad_simulation_parsers.schema_packages.' + name)
from nomad_simulation_parsers.schema_packages import gromacs, h5md

for quantity, mapper in [
    (TrajectoryOutputs.step, '.step'), (TrajectoryOutputs.time, '.time'),
]:
    annotations = quantity.m_annotations[MAPPING_ANNOTATION_KEY]
    for key in [gromacs.LOG_KEY, gromacs.EDR_KEY, h5md.HDF5_KEY]:
        assert annotations[key].mapper == mapper

archive_path = Path(sys.argv[1])
if sys.argv[2] == 'write':
    archive = EntryArchive(data=Simulation(outputs=[
        gromacs.Outputs(step=0), h5md.TrajectoryOutputs(step=10, time=2.5),
    ]))
    archive_path.write_text(json.dumps(archive.m_to_dict(with_def_id=True)))
    sys.exit(0)
restored = EntryArchive.m_from_dict(json.loads(archive_path.read_text()))
assert type(restored.data.outputs[0]) is gromacs.Outputs
assert restored.data.outputs[0].step == 0
assert restored.data.outputs[0].time is None
assert type(restored.data.outputs[1]) is h5md.TrajectoryOutputs
assert restored.data.outputs[1].step == 10
assert restored.data.outputs[1].time.to('ps').magnitude == 2.5
"""
    archive_path = tmp_path / 'trajectory.json'
    for mode, import_order in [('write', modules), ('read', modules[::-1])]:
        result = subprocess.run(
            [sys.executable, '-c', code, str(archive_path), mode, *import_order],
            capture_output=True,
            text=True,
            check=False,
        )
        assert result.returncode == 0, result.stdout + result.stderr


@pytest.fixture(autouse=True)
def _cleanup_test_key():
    """Annotations persist on the shared nomad_simulations definitions for
    the lifetime of the process; strip the throwaway key after each test."""
    yield
    for definition in (
        model_method.ModelMethod.numerical_settings,
        numerical_settings.Smearing.m_def,
    ):
        definition.m_annotations.get(MAPPING_ANNOTATION_KEY, {}).pop(TEST_KEY, None)
    model_method.ModelMethod.numerical_settings.more.pop('mapper_m_def', None)


def test_m_def_retargets_onto_subclass():
    sub_section = model_method.ModelMethod.numerical_settings
    add_mapping_annotation(
        sub_section, TEST_KEY, '.@', m_def=numerical_settings.Smearing.m_def
    )

    smearing_annotations = numerical_settings.Smearing.m_def.m_annotations.get(
        MAPPING_ANNOTATION_KEY, {}
    )
    assert TEST_KEY in smearing_annotations
    assert smearing_annotations[TEST_KEY].mapper == '.@'
    # the subsection itself stays bare: resolution goes through the
    # polymorphic inheriting-section scan, scoped by the annotation key
    assert TEST_KEY not in sub_section.m_annotations.get(MAPPING_ANNOTATION_KEY, {})
    # deprecation guard: no unkeyed side channel on the shared definition
    assert 'mapper_m_def' not in sub_section.more


def test_m_def_fall_through_for_non_inheriting_section():
    sub_section = model_method.ModelMethod.numerical_settings
    # Program is not a subclass of NumericalSettings: the keyed annotation
    # falls through onto the subsection itself (documented behavior)
    add_mapping_annotation(sub_section, TEST_KEY, '.@', m_def=general.Program.m_def)

    assert TEST_KEY in sub_section.m_annotations.get(MAPPING_ANNOTATION_KEY, {})
    assert 'mapper_m_def' not in sub_section.more


def test_no_slot_after_importing_all_schema_packages():
    """Guards every current and future in-repo `m_def=` caller at once."""
    entry_points = [
        value
        for value in list(vars(schema_packages).values())
        if isinstance(value, schema_packages.EntryPoint)
    ]
    for entry_point in entry_points:
        importlib.import_module(entry_point.module)

    for definition in (
        model_method.ModelMethod.numerical_settings,
        general.Simulation.model_method,
        general.Simulation.outputs,
        general.Simulation.model_system,
    ):
        assert 'mapper_m_def' not in definition.more, definition

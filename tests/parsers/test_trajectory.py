"""Source-selection contracts for native trajectory annotations."""

import pytest
from nomad.datamodel import EntryArchive
from nomad.units import ureg
from nomad_simulations.schema_packages.general import Simulation

from nomad_simulation_parsers.parsers.fhiaims.parser import (
    FHIAimsMetainfoParser,
    FHIAimsOutMappingParser,
)
from nomad_simulation_parsers.schema_packages import fhiaims


@pytest.mark.parametrize('with_def_id', [False, True])
def test_native_source_selection_preserves_sparse_restarted_associations(with_def_id):
    structure = {'positions': [[0, 0, 0]], 'labels': ['H']}
    source = {
        'array_size_parameters': {},
        'full_scf': [{'structure': structure}],
        'geometry_optimization': [
            {
                'structure': structure,
                'optimization_step': 0,
                'energy': {'Total energy': 1 * ureg.eV},
            },
            {'optimization_step': 5, 'energy': {'Total energy': 2 * ureg.eV}},
            {
                'structure': structure,
                'optimization_step': 10,
                'energy': {'Total energy': 3 * ureg.eV},
            },
            {
                'structure': structure,
                'optimization_step': 0,
                'energy': {'Total energy': 4 * ureg.eV},
            },
            {'structure': structure},
        ],
    }
    parser = FHIAimsOutMappingParser(data=source)
    target = FHIAimsMetainfoParser(
        data_object=Simulation(), annotation_key=fhiaims.TEXT_KEY
    )
    parser.convert(target, remove=False, debug=True)
    archive = EntryArchive.m_from_dict(
        EntryArchive(data=target.data_object).m_to_dict(with_def_id=with_def_id)
    )
    assert len(archive.data.model_system) == 5
    assert len(archive.data.outputs) == 4
    assert [system.is_representative for system in archive.data.model_system] == [
        False
    ] * 4 + [True]
    assert [len(system.particle_states) for system in archive.data.model_system] == [
        0
    ] * 4 + [1]
    assert [output.step for output in archive.data.outputs] == [0, 5, 10, 0]
    assert [
        output.model_system_ref.m_resolved().m_parent_index
        if output.model_system_ref is not None
        else None
        for output in archive.data.outputs
    ] == [1, None, 2, 3]
    assert [
        output.total_energies[0].value.to('eV').magnitude
        for output in archive.data.outputs
    ] == [1, 2, 3, 4]


def test_metadata_does_not_create_empty_source_records():
    parser = FHIAimsOutMappingParser(data={})
    source = {'geometry_optimization': [{'optimization_step': 5}]}
    assert parser.get_sections(source, include=['structure']) == []
    assert parser.get_sections(source, include=['energy'], trajectory=True) == []
    assert (
        parser.get_sections(
            {'full_scf': [{'sub_structure': {'unmapped': True}}]},
            include=['structure', 'lattice_vectors', 'sub_structure'],
        )
        == []
    )


def test_source_selection_is_stateless_across_workflow_kinds():
    parser = FHIAimsOutMappingParser(data={})
    source = {'full_scf': [{'energy': {'Total energy': 1 * ureg.eV}}]}
    assert parser.get_sections(source, include=['energy'], trajectory=True) == []
    assert len(parser.get_sections(source, include=['energy'], trajectory=False)) == 1

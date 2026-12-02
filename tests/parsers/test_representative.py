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

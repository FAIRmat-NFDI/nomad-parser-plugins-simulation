import pytest
from nomad.datamodel import EntryArchive, EntryMetadata
from nomad.datamodel.results import Material, Results
from nomad.units import ureg
from nomad.utils import get_logger
from nomad_simulations.schema_packages.atoms_state import AtomsState
from nomad_simulations.schema_packages.general import Simulation
from nomad_simulations.schema_packages.model_system import ModelSystem
from nomad_simulations.schema_packages.outputs import Outputs
from nomad_simulations.schema_packages.properties import Temperature

from nomad_simulation_parsers.parsers.utils.archive import finalize_representative


@pytest.mark.parametrize('with_def_id', [False, True])
def test_final_frame_receives_shared_payload_and_reference_paths(with_def_id):
    state = AtomsState(chemical_symbol='He')
    group = ModelSystem(name='group', particle_indices=[0])
    first = ModelSystem(
        particle_states=[state], sub_systems=[group], positions=[[0, 0, 0]]
    )
    last = ModelSystem(positions=[[1, 0, 0]])
    output = Outputs(
        model_system_ref=first,
        temperatures=[
            Temperature(value=300, entity_ref='/data/model_system/0/particle_states/0'),
            Temperature(value=400, entity_ref='/data/model_system/0/sub_systems/0'),
        ],
    )
    archive = EntryArchive(
        data=Simulation(model_system=[first, last], outputs=[output])
    )
    finalize_representative(archive, get_logger(__name__))
    assert not first.particle_states and not first.sub_systems
    assert last.particle_states[0] is state
    assert last.sub_systems[0] is group
    assert output.model_system_ref is first
    assert archive.data.representative_system_index == 1
    restored = EntryArchive.m_from_dict(archive.m_to_dict(with_def_id=with_def_id))
    assert (
        restored.data.outputs[0].temperatures[0].entity_ref.m_resolved()
        is restored.data.model_system[-1].particle_states[0]
    )
    assert (
        restored.data.outputs[0].temperatures[1].entity_ref.m_resolved()
        is restored.data.model_system[-1].sub_systems[0]
    )


def test_distinct_frame_identity_is_not_overwritten():
    systems = [
        ModelSystem(
            particle_states=[AtomsState(chemical_symbol=symbol)], positions=[[0, 0, 0]]
        )
        for symbol in ['H', 'He']
    ]
    archive = EntryArchive(data=Simulation(model_system=systems))
    finalize_representative(archive, get_logger(__name__))
    assert [system.particle_states[0].chemical_symbol for system in systems] == [
        'H',
        'He',
    ]
    assert systems[-1].is_representative


def test_incompatible_shared_identity_is_retained_and_diagnosed(caplog):
    first = ModelSystem(
        particle_states=[AtomsState(chemical_symbol='He')],
        sub_systems=[ModelSystem(name='group', particle_indices=[0])],
        positions=[[0, 0, 0]],
    )
    last = ModelSystem(positions=[[1, 0, 0], [2, 0, 0]])
    archive = EntryArchive(data=Simulation(model_system=[first, last]))
    finalize_representative(archive, get_logger(__name__))
    assert first.particle_states and first.sub_systems
    assert not last.particle_states and not last.sub_systems
    assert last.is_representative
    assert 'incompatible particle counts' in caplog.text


@pytest.mark.pipeline
def test_results_hierarchy_uses_the_representative_geometry():
    topology_module = pytest.importorskip(
        'nomad_results_normalizer.normalizers.topology'
    )
    first = ModelSystem(
        type='molecule',
        positions=[[0, 0, 0]] * ureg.angstrom,
        particle_states=[AtomsState(chemical_symbol='He')],
        sub_systems=[ModelSystem(name='group', particle_indices=[0])],
    )
    last = ModelSystem(type='molecule', positions=[[2, 0, 0]] * ureg.angstrom)
    archive = EntryArchive(
        metadata=EntryMetadata(),
        data=Simulation(model_system=[first, last]),
        results=Results(material=Material()),
    )
    logger = get_logger(__name__)
    finalize_representative(archive, logger)
    topology_module.TopologyNormalizer().normalize(archive, logger)
    root = archive.results.material.topology[0]
    assert root.atoms.positions[0, 0].to('angstrom').magnitude == pytest.approx(2)
    assert archive.data.model_system[0].positions[0, 0].magnitude == 0

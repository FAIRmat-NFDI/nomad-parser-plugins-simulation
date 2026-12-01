import pytest
from nomad.datamodel import EntryArchive
from nomad.utils import get_logger
from nomad_simulations.schema_packages.general import Simulation
from nomad_simulations.schema_packages.model_system import ModelSystem
from nomad_simulations.schema_packages.outputs import Outputs, TrajectoryOutputs
from nomad_simulations.schema_packages.properties import TotalEnergy

from nomad_simulation_parsers.parsers.utils.trajectory import (
    populate_optimization_steps,
)


@pytest.mark.parametrize('with_def_id', [False, True])
def test_source_records_disambiguate_unequal_sampling_and_restarted_steps(with_def_id):
    simulation = Simulation(
        model_system=[ModelSystem() for _ in range(4)],
        outputs=[
            Outputs(total_energies=[TotalEnergy(value=value)]) for value in [1, 2, 3]
        ],
    )
    logger = get_logger(__name__)
    energies = [output.total_energies[0] for output in simulation.outputs]
    populate_optimization_steps(
        simulation,
        # Extra initial/final structures; source step 0 occurs in two runs.
        [(0, None), (2, 0), (5, 10), (7, 0)],
        [(7, 0), (3, 5), (5, 10)],
        TrajectoryOutputs,
        logger,
    )
    assert all(
        output.total_energies[0] is energy
        for output, energy in zip(simulation.outputs, energies, strict=True)
    )
    archive = EntryArchive.m_from_dict(
        EntryArchive(data=simulation).m_to_dict(with_def_id=with_def_id)
    )

    assert [system.time_step for system in archive.data.model_system] == [
        None,
        0,
        10,
        0,
    ]
    assert [output.step for output in archive.data.outputs] == [0, 5, 10]
    for output, index, energy in zip(archive.data.outputs, [3, None, 2], [1, 2, 3]):
        output.normalize(archive, logger)
        assert output.time is None
        assert output.total_energies[0].value.magnitude == energy
        if index is None:
            assert output.model_system_ref is None
        else:
            assert (
                output.model_system_ref.m_resolved() is archive.data.model_system[index]
            )


def test_source_record_count_mismatch_does_not_guess_associations(caplog):
    simulation = Simulation(model_system=[ModelSystem()], outputs=[Outputs()])
    populate_optimization_steps(
        simulation, [(0, 0), (1, 5)], [(1, 5)], TrajectoryOutputs, get_logger(__name__)
    )
    assert simulation.model_system[0].time_step is None
    assert simulation.outputs[0].model_system_ref is None
    assert 'mapped section counts differ' in caplog.text

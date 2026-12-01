"""Associate optimization outputs with configurations through source records."""

from nomad.metainfo import Reference
from nomad_simulations.schema_packages.general import Simulation
from nomad_simulations.schema_packages.outputs import TrajectoryOutputs
from structlog.stdlib import BoundLogger


def populate_optimization_steps(
    simulation: Simulation,
    system_records: list[tuple[int, int | None]],
    output_records: list[tuple[int, int | None]],
    output_class: type[TrajectoryOutputs],
    logger: BoundLogger,
) -> None:
    """Use each mapper's source-record order, not output/system list alignment.

    Each record contains a source-block identifier and its optimization step.
    Systems and outputs may be different subsets of the source blocks. Their
    mapper result counts must match their respective source-record selections.
    Repeated step numbers (e.g. restarts) are disambiguated by source block.
    """
    if len(simulation.model_system) != len(system_records) or len(
        simulation.outputs
    ) != len(output_records):
        logger.warning(
            'Cannot associate optimization records: mapped section counts differ '
            'from the source selections.'
        )
        return

    systems = {}
    for system, (record_id, step) in zip(
        simulation.model_system, system_records, strict=True
    ):
        system.time_step = step
        systems[record_id] = system

    for index, (record_id, step) in enumerate(output_records):
        parsed = simulation.outputs[index]
        output = output_class()
        for quantity in parsed.m_def.all_quantities.values():
            if quantity.derived is None and parsed.m_is_set(quantity):
                value = parsed.m_get(quantity)
                if isinstance(quantity.type, Reference) and value is not None:
                    value = value.m_resolved()
                output.m_set(quantity.name, value)

        simulation.outputs[index] = output
        # Move existing property sections rather than serializing large arrays
        # or reloading HDF5 sidecars outside their archive context.
        for name, subsection in parsed.m_def.all_sub_sections.items():
            children = list(parsed.m_get_sub_sections(subsection))
            for child_index in reversed(range(len(children))):
                parsed.m_remove_sub_section(subsection, child_index)
            for child in children:
                output.m_add_sub_section(output.m_def.all_sub_sections[name], child)
        output.step = step
        output.model_system_ref = systems.get(record_id)

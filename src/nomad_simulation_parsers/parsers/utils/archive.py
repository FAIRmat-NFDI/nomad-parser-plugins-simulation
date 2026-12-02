"""Archive finalization for the simulation parser suite's frame convention."""

from nomad.metainfo import Reference
from nomad.utils import get_logger
from nomad_file_parser import ArchiveWriter
from nomad_simulations.schema_packages.general import Simulation


def finalize_representative(archive, logger) -> None:
    """Attach an already shared identity/hierarchy payload to the last frame.

    This is a parser-suite placement convention, not a schema identity resolver.
    Distinct per-frame payloads are left intact. Property sections, geometry and
    output-to-system references are never reconstructed or reassigned.
    """
    simulation = archive.data
    if not isinstance(simulation, Simulation) or not simulation.model_system:
        return
    systems = simulation.model_system
    target = systems[-1]
    moves = []
    for name in ['particle_states', 'sub_systems']:
        carriers = [system for system in systems if getattr(system, name)]
        if len(carriers) != 1 or carriers[0] is target:
            continue
        source = carriers[0]
        states = source.particle_states
        if (
            states
            and target.positions is not None
            and len(states) != len(target.positions)
        ):
            logger.warning(
                'Shared representative payload has incompatible particle counts; '
                'retaining its source frame.'
            )
            continue
        moves.append(
            (source, name, f'{source.m_path()}/{name}', f'{target.m_path()}/{name}')
        )

    updates = _reference_updates(archive, moves) if moves else []
    for source, name, _, _ in moves:
        subsection = source.m_def.all_sub_sections[name]
        children = list(getattr(source, name))
        for index in reversed(range(len(children))):
            source.m_remove_sub_section(subsection, index)
        for child in children:
            target.m_add_sub_section(target.m_def.all_sub_sections[name], child)
    for section, quantity, value in updates:
        section.m_set(quantity, value)
    for system in systems:
        system.is_representative = system is target
    simulation.representative_system_index = len(systems) - 1


def _relocated_reference(value, moves):
    path = getattr(value, 'm_proxy_value', None)
    if isinstance(path, str):
        for _, _, old, new in moves:
            for prefix in ['', '#']:
                if path == prefix + old or path.startswith(prefix + old + '/'):
                    return prefix + new + path[len(prefix + old) :]
    return value


def _reference_updates(archive, moves):
    # Direct section references follow their moved objects. Update only lazy
    # archive-local paths into the relocated identity/hierarchy subtrees.
    updates = []
    reference_quantities = {}
    for section in [archive, *archive.m_all_contents()]:
        definition = section.m_def
        if definition not in reference_quantities:
            reference_quantities[definition] = [
                quantity
                for quantity in definition.all_quantities.values()
                if isinstance(quantity.type, Reference)
            ]
        for quantity in reference_quantities[definition]:
            if not section.m_is_set(quantity):
                continue
            value = section.m_get(quantity)
            values = list(value) if quantity.shape else [value]
            relocated = [_relocated_reference(item, moves) for item in values]
            if any(a is not b for a, b in zip(values, relocated, strict=True)):
                updates.append(
                    (section, quantity, relocated if quantity.shape else relocated[0])
                )
    return updates


class SimulationArchiveWriter(ArchiveWriter):
    """Finalize suite-produced frames after every writer has finished mapping."""

    def write(self, mainfile, archive, logger=None, child_archives=None):
        super().write(mainfile, archive, logger or get_logger(__name__), child_archives)
        finalize_representative(archive, self.logger)
        for child_archive in (child_archives or {}).values():
            finalize_representative(child_archive, self.logger)

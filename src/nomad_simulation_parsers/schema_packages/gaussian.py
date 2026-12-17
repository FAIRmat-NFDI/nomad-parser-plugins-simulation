from typing import TYPE_CHECKING

if TYPE_CHECKING:
    pass

from nomad.metainfo import SchemaPackage
from nomad_simulations.schema_packages import (
    general,
    model_method,
    model_system,
    outputs,
    particle_state,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

OUT_KEY = 'gaussian_out'

m_package = SchemaPackage()


# general.Program
add_mapping_annotation(general.Program.name, OUT_KEY, '.name')
add_mapping_annotation(general.Program.version, OUT_KEY, '.version')


# model_system.ModelSystem
add_mapping_annotation(
    model_system.ModelSystem.system_definitions, OUT_KEY, '.system_definitions'
)
add_mapping_annotation(
    model_system.ModelSystem.configurations, OUT_KEY, '.configurations'
)
add_mapping_annotation(
    model_system.ModelSystem.representative_configuration_index,
    OUT_KEY,
    '.representative_configuration_index',
)


# model_system.SystemDefinition
add_mapping_annotation(
    model_system.SystemDefinition.representative_configuration_index,
    OUT_KEY,
    '.representative_configuration_index',
)


# model_system.Configuration
add_mapping_annotation(
    model_system.Configuration.system_definition_index,
    OUT_KEY,
    '.system_definition_index',
)
add_mapping_annotation(
    model_system.Configuration.positions,
    OUT_KEY,
    '.positions',
)


# particle_state.AtomState
add_mapping_annotation(
    particle_state.AtomState.m_def,
    OUT_KEY,
    '.particle_states',
)
add_mapping_annotation(
    particle_state.AtomState.atomic_number,
    OUT_KEY,
    '.atomic_number',
)

add_mapping_annotation(
    particle_state.AtomState.chemical_symbol,
    OUT_KEY,
    '.chemical_symbol',
)


# outputs.TotalEnergy
add_mapping_annotation(outputs.TotalEnergy.value, OUT_KEY, '.value')


# outputs.TotalForce
add_mapping_annotation(outputs.TotalForce.value, OUT_KEY, '.value')


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_energies, OUT_KEY, '.total_energies')
add_mapping_annotation(outputs.Outputs.total_forces, OUT_KEY, '.total_forces')
add_mapping_annotation(
    outputs.Outputs.model_system_ref_index, OUT_KEY, '.model_system_ref_index'
)


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.functional_key, OUT_KEY, '.functional_key'
)


# model_method.DFT
add_mapping_annotation(model_method.DFT.name, OUT_KEY, '.name')
add_mapping_annotation(model_method.DFT.xc, OUT_KEY, '.xc')
add_mapping_annotation(
    model_method.DFT.m_def,
    OUT_KEY,
    ('get_dft_method', ['.@']),
)


# general.Simulation
add_mapping_annotation(
    general.Simulation.program, OUT_KEY, ('get_program_data', ['.@'])
)
add_mapping_annotation(
    general.Simulation.model_system,
    OUT_KEY,
    ('get_model_system', ['.@']),
)
add_mapping_annotation(general.Simulation.outputs, OUT_KEY, ('get_outputs', ['.@']))
add_mapping_annotation(general.Simulation.m_def, OUT_KEY, '@')

try:
    m_package.__init_metainfo__()
except Exception:
    pass

from nomad.metainfo import SchemaPackage
from nomad_simulations.schema_packages import (
    general,
    model_method,
    model_system,
    outputs,
    variables,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

m_package = SchemaPackage()


OUT_KEY = 'crystal_out'
F25_KEY = 'crystal_f25'


# general.Program
add_mapping_annotation(general.Program.version, OUT_KEY, '.program_version')


# model_system.AtomState
add_mapping_annotation(model_system.AtomState.chemical_symbol, OUT_KEY, '.label')
add_mapping_annotation(model_system.AtomState.atomic_number, OUT_KEY, '.number')
add_mapping_annotation(model_system.AtomState.m_def, OUT_KEY, '.atoms')


# model_system.SystemDefinition
add_mapping_annotation(
    model_system.SystemDefinition.periodic_boundary_conditions,
    OUT_KEY,
    ('get_periodic_boundary_conditions', ['.lattice_vectors']),
)
add_mapping_annotation(
    model_system.SystemDefinition.representative_configuration_index,
    OUT_KEY,
    '.representative_configuration_index',
)


# model_system.Configuration
add_mapping_annotation(
    model_system.Configuration.lattice_vectors, OUT_KEY, '.lattice_vectors'
)
add_mapping_annotation(model_system.Configuration.positions, OUT_KEY, '.positions')
add_mapping_annotation(
    model_system.Configuration.system_definition_index, OUT_KEY, '.@ && `0`'
)


# model_system.ModelSystem
add_mapping_annotation(
    model_system.ModelSystem.system_definitions,
    OUT_KEY,
    ('get_system_definitions', ['.@']),
)
add_mapping_annotation(
    model_system.ModelSystem.configurations, OUT_KEY, ('get_systems', ['.@'])
)
add_mapping_annotation(
    model_system.ModelSystem.representative_configuration_index,
    OUT_KEY,
    ('get_representative_configuration_index', ['.geo_opt']),
)


# model_method.XCComponent
add_mapping_annotation(model_method.XCComponent.canonical_label, OUT_KEY, '.name')


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.components, OUT_KEY, ('get_xc_functionals', ['.@'])
)


# model_method.DFT
add_mapping_annotation(model_method.DFT.xc, OUT_KEY, '.@')
add_mapping_annotation(model_method.DFT.m_def, OUT_KEY, '.dft')


# outputs.TotalEnergy
add_mapping_annotation(outputs.TotalEnergy.value, OUT_KEY, '.energy')


# outputs.TotalForce
add_mapping_annotation(outputs.TotalForce.value, OUT_KEY, '.forces')


# outputs.ElectronicDensityOfStates
add_mapping_annotation(outputs.ElectronicDensityOfStates.value, F25_KEY, '.values')


# variables.Energy2
add_mapping_annotation(variables.Energy2.points, F25_KEY, '.energies')
add_mapping_annotation(variables.Energy2.m_def, F25_KEY, '.@')


# outputs.ElectronicBandStructure
add_mapping_annotation(
    outputs.ElectronicBandStructure.value,
    F25_KEY,
    '.value',
    unit='hartree',
)


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_energies, OUT_KEY, '.@')
add_mapping_annotation(outputs.Outputs.total_forces, OUT_KEY, '.@')
add_mapping_annotation(outputs.Outputs.scf_steps, OUT_KEY, '.scf_steps')
add_mapping_annotation(
    outputs.Outputs.model_system_ref_index, OUT_KEY, '.model_system_ref_index'
)
# TODO Implement parser for `f9`/`f98`
add_mapping_annotation(outputs.Outputs.electronic_dos, F25_KEY, ('get_dos', ['.dos']))
add_mapping_annotation(
    outputs.Outputs.electronic_band_structures,
    F25_KEY,
    ('get_band_structures', ['.segments']),
)
# TODO(legacy-parity): no explicit crystal band-gap section was populated in
# legacy parser output; keep unmapped until dedicated legacy-equivalent source
# is confirmed.


# general.Simulation
add_mapping_annotation(general.Simulation.program, OUT_KEY, '.@')
add_mapping_annotation(
    general.Simulation.wall_start, OUT_KEY, ('to_unix_time', ['.start_timestamp'])
)
add_mapping_annotation(
    general.Simulation.wall_end, OUT_KEY, ('to_unix_time', ['.end_timestamp'])
)
add_mapping_annotation(general.Simulation.model_system, OUT_KEY, '@')
add_mapping_annotation(general.Simulation.outputs, OUT_KEY, ('get_outputs', ['.@']))
add_mapping_annotation(general.Simulation.outputs, F25_KEY, '.@')
add_mapping_annotation(general.Simulation.m_def, [OUT_KEY, F25_KEY], '@')


# outputs.SCFSteps
add_mapping_annotation(outputs.SCFSteps.energies_total, OUT_KEY, '.energies_total')
add_mapping_annotation(
    outputs.SCFSteps.delta_energies_total, OUT_KEY, '.delta_energies_total'
)
add_mapping_annotation(
    outputs.SCFSteps.code_specific_quantities, OUT_KEY, '.code_specific_quantities'
)


try:
    m_package.__init_metainfo__()
except Exception:
    pass

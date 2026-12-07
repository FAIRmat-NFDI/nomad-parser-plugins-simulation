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


# model_system.AtomsState
add_mapping_annotation(model_system.AtomsState.chemical_symbol, OUT_KEY, '.label')
add_mapping_annotation(model_system.AtomsState.atomic_number, OUT_KEY, '.number')


# model_system.Representation
add_mapping_annotation(
    model_system.Representation.lattice_vectors, OUT_KEY, '.lattice_vectors'
)
add_mapping_annotation(
    model_system.Representation.periodic_boundary_conditions,
    OUT_KEY,
    ('get_periodic_boundary_conditions', ['.lattice_vectors']),
)
add_mapping_annotation(model_system.Representation.m_def, OUT_KEY, '.@')


# model_system.ModelSystem
add_mapping_annotation(model_system.ModelSystem.positions, OUT_KEY, '.positions')


# model_system.AtomsState
add_mapping_annotation(model_system.AtomsState.m_def, OUT_KEY, '.atoms')


# model_method.XCComponent
add_mapping_annotation(model_method.XCComponent.canonical_label, OUT_KEY, '.name')


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.components, OUT_KEY, ('get_xc_functionals', ['.@'])
)


# model_method.DFT
add_mapping_annotation(model_method.DFT.xc, OUT_KEY, '.@')


# outputs.TotalEnergy
add_mapping_annotation(outputs.TotalEnergy.value, OUT_KEY, '.energy')


# outputs.TotalForce
add_mapping_annotation(outputs.TotalForce.value, OUT_KEY, '.forces')


# outputs.ElectronicDensityOfStates
add_mapping_annotation(outputs.ElectronicDensityOfStates.value, F25_KEY, '.values')


# variables.Energy2
add_mapping_annotation(variables.Energy2.points, F25_KEY, '.energies')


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
add_mapping_annotation(
    general.Simulation.model_system, OUT_KEY, ('get_systems', ['.@'])
)


# model_method.DFT
add_mapping_annotation(model_method.DFT.m_def, OUT_KEY, '.dft')


# general.Simulation
add_mapping_annotation(general.Simulation.outputs, OUT_KEY, ('get_outputs', ['.@']))
add_mapping_annotation(general.Simulation.outputs, F25_KEY, '.@')


# outputs.SCFSteps
add_mapping_annotation(outputs.SCFSteps.energies_total, OUT_KEY, '.energies_total')
add_mapping_annotation(
    outputs.SCFSteps.delta_energies_total, OUT_KEY, '.delta_energies_total'
)
add_mapping_annotation(
    outputs.SCFSteps.code_specific_quantities, OUT_KEY, '.code_specific_quantities'
)


# general.Simulation
add_mapping_annotation(general.Simulation.m_def, [OUT_KEY, F25_KEY], '@')


# variables.Energy2
add_mapping_annotation(variables.Energy2.m_def, F25_KEY, '.@')


try:
    m_package.__init_metainfo__()
except Exception:
    pass

from nomad.metainfo import SchemaPackage
from nomad_simulations.schema_packages import (
    general,
    model_method,
    model_system,
    outputs,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

m_package = SchemaPackage()

OUT_KEY = 'octopus_out'
INFO_KEY = 'octopus_info'
EIGENVALUES_KEY = 'octopus_eigenvalues'


# general.Program
add_mapping_annotation(general.Program.version, OUT_KEY, '.Version')


# model_method.XCComponent
add_mapping_annotation(model_method.XCComponent.canonical_label, OUT_KEY, '.@')


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.components,
    OUT_KEY,
    ('get_xc_functionals', ['.theory_level']),
)


# model_method.DFT
add_mapping_annotation(model_method.DFT.xc, OUT_KEY, '.@')
add_mapping_annotation(model_method.DFT.m_def, OUT_KEY, '.@')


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
    model_system.SystemDefinition.periodic_boundary_conditions, OUT_KEY, '.pbc'
)
add_mapping_annotation(
    model_system.SystemDefinition.representative_configuration_index,
    OUT_KEY,
    '.representative_configuration_index',
)


# model_system.Configuration
add_mapping_annotation(model_system.Configuration.positions, OUT_KEY, '.positions')
add_mapping_annotation(
    model_system.Configuration.lattice_vectors, OUT_KEY, '.lattice_vectors'
)
add_mapping_annotation(
    model_system.Configuration.system_definition_index, OUT_KEY, '.@ && `0`'
)


# model_system.AtomState
add_mapping_annotation(model_system.AtomState.m_def, OUT_KEY, '.labels')
add_mapping_annotation(model_system.AtomState.chemical_symbol, OUT_KEY, '.@')


# outputs.TotalEnergy
add_mapping_annotation(outputs.TotalEnergy.value, OUT_KEY, '.energy')
add_mapping_annotation(outputs.TotalEnergy.value, INFO_KEY, '.Total || .value')


# outputs.TotalForce
add_mapping_annotation(outputs.TotalForce.value, INFO_KEY, '.forces')


# outputs.ElectronicEigenvalues
add_mapping_annotation(
    outputs.ElectronicEigenvalues.value, [INFO_KEY, EIGENVALUES_KEY], '.eigenvalues'
)
add_mapping_annotation(
    outputs.ElectronicEigenvalues.occupation,
    [INFO_KEY, EIGENVALUES_KEY],
    '.occupations',
)
add_mapping_annotation(
    outputs.ElectronicEigenvalues.highest_occupied,
    [INFO_KEY, EIGENVALUES_KEY],
    '.highest_occupied',
)


# outputs.ElectronicBandStructure
add_mapping_annotation(
    outputs.ElectronicBandStructure.value, [INFO_KEY, EIGENVALUES_KEY], '.value'
)
add_mapping_annotation(
    outputs.ElectronicBandStructure.highest_occupied,
    [INFO_KEY, EIGENVALUES_KEY],
    '.highest_occupied',
)


# outputs.ElectronicBandGap
add_mapping_annotation(
    outputs.ElectronicBandGap.value, [INFO_KEY, EIGENVALUES_KEY], '.value'
)
add_mapping_annotation(
    outputs.ElectronicBandGap.spin_channel, [INFO_KEY, EIGENVALUES_KEY], '.spin_channel'
)


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_energies, OUT_KEY, '.@')
add_mapping_annotation(outputs.Outputs.total_energies, INFO_KEY, '.energies')
add_mapping_annotation(outputs.Outputs.total_forces, INFO_KEY, '.@')
add_mapping_annotation(
    outputs.Outputs.model_system_ref_index,
    INFO_KEY,
    ('get_model_system_ref_index', ['.@']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_eigenvalues,
    INFO_KEY,
    ('get_eigenvalues', ['eigenvalues.eigenvalues']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_eigenvalues,
    EIGENVALUES_KEY,
    ('get_eigenvalues', ['eigenvalues']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_structures,
    INFO_KEY,
    ('get_band_structures', ['eigenvalues.eigenvalues']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_structures,
    EIGENVALUES_KEY,
    ('get_band_structures', ['eigenvalues']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_gaps,
    INFO_KEY,
    ('get_band_gaps', ['eigenvalues.eigenvalues']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_gaps,
    EIGENVALUES_KEY,
    ('get_band_gaps', ['eigenvalues']),
)
# TODO(legacy-parity): legacy Octopus parser did not populate explicit
# electronic DOS result sections.


# general.Simulation
add_mapping_annotation(general.Simulation.program, OUT_KEY, ('get_header', ['.header']))
add_mapping_annotation(
    general.Simulation.model_system, OUT_KEY, ('get_model_system', ['.minimization'])
)
add_mapping_annotation(
    general.Simulation.outputs,
    OUT_KEY,
    ('get_outputs', ['.minimization || .time_dependent[].iteration']),
)
add_mapping_annotation(general.Simulation.outputs, [INFO_KEY, EIGENVALUES_KEY], '.@')


add_mapping_annotation(
    general.Simulation.m_def, [OUT_KEY, INFO_KEY, EIGENVALUES_KEY], '@'
)


try:
    m_package.__init_metainfo__()
except Exception:
    pass

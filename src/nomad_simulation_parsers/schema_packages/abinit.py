from nomad.metainfo import SchemaPackage
from nomad_simulations.schema_packages import (
    general,
    model_method,
    model_system,
    outputs,
    variables,
    workflow,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

m_package = SchemaPackage()

OUT_KEY = 'abinit_out'
DOS_KEY = 'abinit_dos'


# workflow.geometry_optimization.GeometryOptimizationMethod
add_mapping_annotation(
    workflow.geometry_optimization.GeometryOptimizationMethod.optimization_method,
    OUT_KEY,
    ('get_workflow_method', []),
)


add_mapping_annotation(
    workflow.geometry_optimization.GeometryOptimizationMethod.m_def, OUT_KEY, '@'
)


# workflow.GeometryOptimization
add_mapping_annotation(workflow.GeometryOptimization.m_def, OUT_KEY, '@')


# general.Program
add_mapping_annotation(general.Program.version, OUT_KEY, '.program_version')


# model_system.AtomState
add_mapping_annotation(model_system.AtomState.chemical_symbol, OUT_KEY, '.label')
add_mapping_annotation(
    model_system.AtomState.m_def, OUT_KEY, ('get_atoms', []), cache=True
)


# model_system.SystemDefinition
add_mapping_annotation(
    model_system.SystemDefinition.periodic_boundary_conditions,
    OUT_KEY,
    ('get_periodic_boundary_conditions', ['dataset[0].x_abinit_vprim']),
)
add_mapping_annotation(
    model_system.SystemDefinition.representative_configuration_index,
    OUT_KEY,
    ('get_representative_configuration_index', ['.dataset']),
)


# model_system.Configuration
add_mapping_annotation(
    model_system.Configuration.lattice_vectors,
    OUT_KEY,
    'dataset[0].x_abinit_vprim',
    unit='bohr',
)
add_mapping_annotation(
    model_system.Configuration.positions,
    OUT_KEY,
    '.cartesian_coordinates',
    unit='bohr',
)
add_mapping_annotation(
    model_system.Configuration.system_definition_index, OUT_KEY, '.@ && `0`'
)


# model_system.ModelSystem
# The single system definition is the root (`[@]` wraps it in a one-element list);
# the configurations are the initial structure and the relaxation steps.
add_mapping_annotation(model_system.ModelSystem.system_definitions, OUT_KEY, '[@]')
add_mapping_annotation(
    model_system.ModelSystem.configurations, OUT_KEY, ('get_systems', [])
)
add_mapping_annotation(
    model_system.ModelSystem.representative_configuration_index,
    OUT_KEY,
    ('get_representative_configuration_index', ['.dataset']),
)


# model_method.XCComponent
add_mapping_annotation(
    model_method.XCComponent.canonical_label, OUT_KEY, '.XC_functional_name'
)
add_mapping_annotation(model_method.XCComponent.libxc_id, OUT_KEY, '.libxc_id')
add_mapping_annotation(model_method.XCComponent.unidentified, OUT_KEY, '.unidentified')


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.components, OUT_KEY, ('get_xc_functionals', [])
)


# model_method.DFT
add_mapping_annotation(model_method.DFT.xc, OUT_KEY, '.@')
add_mapping_annotation(model_method.DFT.m_def, OUT_KEY, '.@')


# outputs.TotalEnergy
add_mapping_annotation(outputs.TotalEnergy.value, OUT_KEY, '.value || .energy_total')
add_mapping_annotation(outputs.TotalEnergy.name, OUT_KEY, '.name')
add_mapping_annotation(
    outputs.TotalEnergy.contributions, OUT_KEY, ('get_energy_contributions', ['.@'])
)


# outputs.TotalForce
add_mapping_annotation(outputs.TotalForce.value, OUT_KEY, '.cartesian_forces')


# outputs.ElectronicDensityOfStates
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.value,
    [OUT_KEY, DOS_KEY],
    '.value',
    unit='1 / hartree',
)


# variables.Energy2
add_mapping_annotation(variables.Energy2.points, DOS_KEY, '.energies', unit='hartree')
add_mapping_annotation(variables.Energy2.m_def, DOS_KEY, '.@')


# outputs.ElectronicBandStructure
add_mapping_annotation(
    outputs.ElectronicBandStructure.value, OUT_KEY, '.energies', unit='hartree'
)
add_mapping_annotation(
    outputs.ElectronicBandStructure.occupation, OUT_KEY, '.occupations'
)
add_mapping_annotation(
    outputs.ElectronicBandStructure.spin_channel, OUT_KEY, '.spin_channel'
)


# outputs.ElectronicBandGap
add_mapping_annotation(
    outputs.ElectronicBandGap.value, OUT_KEY, '.value', unit='hartree'
)
add_mapping_annotation(outputs.ElectronicBandGap.spin_channel, OUT_KEY, '.spin_channel')


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_energies, OUT_KEY, '.@')
add_mapping_annotation(outputs.Outputs.total_forces, OUT_KEY, '.@')
add_mapping_annotation(outputs.Outputs.scf_steps, OUT_KEY, '.scf_steps')
add_mapping_annotation(
    outputs.Outputs.model_system_ref_index, OUT_KEY, '.model_system_ref_index'
)
add_mapping_annotation(outputs.Outputs.electronic_dos, DOS_KEY, ('get_dos', ['.data']))
add_mapping_annotation(
    outputs.Outputs.electronic_band_structures,
    OUT_KEY,
    ('get_bandstructures', ['.eigenvalues', '.occupation_numbers']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_gaps,
    OUT_KEY,
    ('get_band_gaps', ['.eigenvalues', '.occupation_numbers']),
)


# outputs.SCFSteps
add_mapping_annotation(outputs.SCFSteps.energies_total, OUT_KEY, '.energies_total')
add_mapping_annotation(
    outputs.SCFSteps.delta_energies_total, OUT_KEY, '.delta_energies_total'
)
add_mapping_annotation(
    outputs.SCFSteps.code_specific_quantities, OUT_KEY, '.code_specific_quantities'
)


# general.Simulation
add_mapping_annotation(general.Simulation.program, OUT_KEY, '.@')
add_mapping_annotation(
    general.Simulation.datetime,
    OUT_KEY,
    ('get_datetime', ['x_abinit_start_date', 'x_abinit_start_time']),
)
add_mapping_annotation(general.Simulation.model_system, OUT_KEY, '@')
add_mapping_annotation(general.Simulation.outputs, OUT_KEY, ('get_outputs', []))
add_mapping_annotation(general.Simulation.outputs, DOS_KEY, '.@')


add_mapping_annotation(general.Simulation.m_def, OUT_KEY, '@')
add_mapping_annotation(general.Simulation.m_def, DOS_KEY, '.@')


try:
    m_package.__init_metainfo__()
except Exception:
    pass

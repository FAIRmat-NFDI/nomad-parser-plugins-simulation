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

OUT_KEY = 'ams_out'


# general.Program
add_mapping_annotation(general.Program.version, OUT_KEY, '.program_version')


# model_system.AtomState
add_mapping_annotation(model_system.AtomState.chemical_symbol, OUT_KEY, '.@')
add_mapping_annotation(model_system.AtomState.m_def, OUT_KEY, '.labels_positions[0]')


# model_system.ModelSystem
# One system definition (the atoms do not change during a run), one configuration
# per geometry optimization or molecular dynamics step.
add_mapping_annotation(
    model_system.ModelSystem.system_definitions,
    OUT_KEY,
    (
        'get_system_definitions',
        [
            '.geometry_optimization.step || molecular_dynamics.step || .single_point',
            '.geometry_optimization',
            'molecular_dynamics',
        ],
    ),
)
add_mapping_annotation(
    model_system.ModelSystem.configurations,
    OUT_KEY,
    (
        'get_configurations',
        ['.geometry_optimization.step || molecular_dynamics.step || .single_point'],
        dict(with_geometry=True),
    ),
)
add_mapping_annotation(
    model_system.ModelSystem.representative_configuration_index,
    OUT_KEY,
    (
        'get_representative_configuration_index',
        [
            '.geometry_optimization.step || molecular_dynamics.step || .single_point',
            '.geometry_optimization',
            'molecular_dynamics',
        ],
    ),
)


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
    model_system.Configuration.system_definition_index, OUT_KEY, '.@ && `0`'
)
add_mapping_annotation(model_system.Configuration.step, OUT_KEY, '.step')
add_mapping_annotation(
    model_system.Configuration.positions, OUT_KEY, '.labels_positions[1]'
)
add_mapping_annotation(
    model_system.Configuration.lattice_vectors, OUT_KEY, '.lattice_vectors'
)


# model_method.DFT
add_mapping_annotation(model_method.DFT.xc, OUT_KEY, '.@')
add_mapping_annotation(
    model_method.DFT.m_def,
    OUT_KEY,
    '.geometry_optimization || molecular_dynamics || .single_point',
)


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.functional_key,
    OUT_KEY,
    ('get_functional_key', ['.model_parameters.dft_potential']),
)


# outputs.TotalEnergy
add_mapping_annotation(outputs.TotalEnergy.value, OUT_KEY, '.value || .energy_total')
add_mapping_annotation(
    outputs.TotalEnergy.contributions,
    OUT_KEY,
    ('get_contributions', ['.energies']),
)


# outputs.TotalForce
add_mapping_annotation(outputs.TotalForce.value, OUT_KEY, '.value || .forces_total')
add_mapping_annotation(
    outputs.TotalForce.contributions, OUT_KEY, ('get_contributions', ['.forces'])
)


# outputs.ElectronicEigenvalues
add_mapping_annotation(outputs.ElectronicEigenvalues.value, OUT_KEY, '.eigenvalues')
add_mapping_annotation(
    outputs.ElectronicEigenvalues.occupation, OUT_KEY, '.occupations'
)


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_energies, OUT_KEY, '.@')
add_mapping_annotation(outputs.Outputs.total_forces, OUT_KEY, '.@')
add_mapping_annotation(
    outputs.Outputs.model_system_ref_index, OUT_KEY, '.configuration_index'
)
add_mapping_annotation(
    outputs.Outputs.electronic_eigenvalues,
    OUT_KEY,
    ('get_eigenvalues', ['.eigenvalues || .band_energy_ranges']),
)
add_mapping_annotation(outputs.Outputs.scf_steps, OUT_KEY, ('get_scf_steps', ['.@']))
add_mapping_annotation(
    outputs.Outputs.electronic_band_gaps,
    OUT_KEY,
    ('get_band_gaps', ['.band_gap || .band_gap_info || .band_energy_ranges']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_dos, OUT_KEY, ('get_dos', ['.total_dos'])
)


# outputs.ElectronicBandGap
add_mapping_annotation(outputs.ElectronicBandGap.value, OUT_KEY, '.value')
add_mapping_annotation(outputs.ElectronicBandGap.spin_channel, OUT_KEY, '.spin_channel')


# outputs.ElectronicDensityOfStates
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.value, OUT_KEY, '.value', unit='1 / hartree'
)
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.spin_channel, OUT_KEY, '.spin_channel'
)


# variables.Energy2
add_mapping_annotation(variables.Energy2.m_def, OUT_KEY, '.@')
add_mapping_annotation(variables.Energy2.points, OUT_KEY, '.energies', unit='hartree')


# general.Simulation
add_mapping_annotation(general.Simulation.program, OUT_KEY, '.@')
add_mapping_annotation(general.Simulation.model_system, OUT_KEY, '@')
add_mapping_annotation(
    general.Simulation.outputs,
    OUT_KEY,
    (
        'get_configurations',
        ['.geometry_optimization.step || molecular_dynamics.step || .single_point'],
    ),
)
add_mapping_annotation(general.Simulation.m_def, OUT_KEY, '@')


# outputs.SCFSteps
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

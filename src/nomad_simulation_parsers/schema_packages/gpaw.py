from nomad.metainfo import SchemaPackage
from nomad_simulations.schema_packages import (
    general,
    model_method,
    model_system,
    outputs,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

m_package = SchemaPackage()

GPW_KEY = 'gpaw_gpw'


# general.Program
add_mapping_annotation(general.Program.version, GPW_KEY, '.program_version')


# model_system.SystemDefinition
add_mapping_annotation(
    model_system.SystemDefinition.periodic_boundary_conditions,
    GPW_KEY,
    '.boundary_conditions',
)
add_mapping_annotation(
    model_system.SystemDefinition.representative_configuration_index,
    GPW_KEY,
    '.@ && `0`',
)


# model_system.Configuration
add_mapping_annotation(model_system.Configuration.lattice_vectors, GPW_KEY, '.unitcell')
add_mapping_annotation(model_system.Configuration.positions, GPW_KEY, '.atom_positions')
add_mapping_annotation(
    model_system.Configuration.system_definition_index, GPW_KEY, '.@ && `0`'
)


# model_system.AtomState
add_mapping_annotation(model_system.AtomState.chemical_symbol, GPW_KEY, '.@')
add_mapping_annotation(model_system.AtomState.m_def, GPW_KEY, '.labels')


# model_system.ModelSystem
# A .gpw file holds a single structure: one system definition and one configuration,
# both read from the root (`[@]` wraps it in a one-element list).
add_mapping_annotation(model_system.ModelSystem.system_definitions, GPW_KEY, '[@]')
add_mapping_annotation(model_system.ModelSystem.configurations, GPW_KEY, '[@]')
add_mapping_annotation(
    model_system.ModelSystem.representative_configuration_index, GPW_KEY, '.@ && `0`'
)


# model_method.DFT
add_mapping_annotation(model_method.DFT.xc, GPW_KEY, '.@')
add_mapping_annotation(model_method.DFT.m_def, GPW_KEY, '.@')


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.functional_key, GPW_KEY, '.xcfunctional'
)


# outputs.TotalEnergy
add_mapping_annotation(outputs.TotalEnergy.value, GPW_KEY, '.total || .value')
add_mapping_annotation(outputs.TotalEnergy.contributions, GPW_KEY, '.contributions')


# outputs.TotalForce
add_mapping_annotation(outputs.TotalForce.value, GPW_KEY, '.total || .value')


# outputs.ElectronicEigenvalues
add_mapping_annotation(outputs.ElectronicEigenvalues.value, GPW_KEY, '.value')
add_mapping_annotation(outputs.ElectronicEigenvalues.occupation, GPW_KEY, '.occupation')
add_mapping_annotation(outputs.ElectronicEigenvalues.n_levels, GPW_KEY, '.n_levels')
add_mapping_annotation(
    outputs.ElectronicEigenvalues.highest_occupied,
    GPW_KEY,
    '.highest_occupied',
)
add_mapping_annotation(
    outputs.ElectronicEigenvalues.spin_channel, GPW_KEY, '.spin_channel'
)


# outputs.ElectronicBandStructure
add_mapping_annotation(outputs.ElectronicBandStructure.value, GPW_KEY, '.value')
add_mapping_annotation(
    outputs.ElectronicBandStructure.highest_occupied,
    GPW_KEY,
    '.highest_occupied',
)


# outputs.ElectronicBandGap
add_mapping_annotation(outputs.ElectronicBandGap.value, GPW_KEY, '.value')
add_mapping_annotation(outputs.ElectronicBandGap.spin_channel, GPW_KEY, '.spin_channel')


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_forces, GPW_KEY, ('get_forces', []))
add_mapping_annotation(
    outputs.Outputs.electronic_eigenvalues, GPW_KEY, ('get_eigenvalues', [])
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_structures,
    GPW_KEY,
    ('get_band_structures', []),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_gaps,
    GPW_KEY,
    ('get_band_gaps', []),
)
add_mapping_annotation(outputs.Outputs.total_energies, GPW_KEY, ('get_energies', []))
add_mapping_annotation(outputs.Outputs.scf_steps, GPW_KEY, ('get_scf_steps', []))
add_mapping_annotation(outputs.Outputs.model_system_ref_index, GPW_KEY, '.@ && `0`')


# general.Simulation
add_mapping_annotation(general.Simulation.program, GPW_KEY, '.@')
add_mapping_annotation(general.Simulation.model_system, GPW_KEY, '.@')
add_mapping_annotation(general.Simulation.outputs, GPW_KEY, '.@')
add_mapping_annotation(general.Simulation.m_def, GPW_KEY, '.@')


# outputs.SCFSteps
add_mapping_annotation(
    outputs.SCFSteps.code_specific_quantities, GPW_KEY, '.code_specific_quantities'
)


try:
    m_package.__init_metainfo__()
except Exception:
    pass

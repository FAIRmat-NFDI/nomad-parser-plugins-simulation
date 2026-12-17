from nomad.metainfo import SchemaPackage
from nomad_simulations.schema_packages import (
    basis_set,
    general,
    model_method,
    model_system,
    numerical_settings,
    outputs,
    particle_state,
    properties,
    variables,
    workflow,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

m_package = SchemaPackage()

INFO_KEY = 'info'
INPUT_XML_KEY = 'input_xml'
EIGVAL_KEY = 'eigval'
BANDSTRUCTURE_XML_KEY = 'bandstructure_xml'
DOS_XML_KEY = 'dos_xml'
GEO_OPT_KEY = 'geo_opt'
SPECIES_XML_KEY = 'species_xml'


add_mapping_annotation(
    general.Simulation.m_def,
    [
        INFO_KEY,
        INPUT_XML_KEY,
        EIGVAL_KEY,
        BANDSTRUCTURE_XML_KEY,
        DOS_XML_KEY,
        GEO_OPT_KEY,
        SPECIES_XML_KEY,
    ],
    '@',
)


# general.Simulation
add_mapping_annotation(general.Simulation.program, INFO_KEY, '.@')

add_mapping_annotation(general.Simulation.model_system, INFO_KEY, '@')
add_mapping_annotation(
    general.Simulation.model_method,
    INFO_KEY,
    '.initialization.xc_functional',
    m_def=model_method.DFT.m_def,
)
add_mapping_annotation(
    general.Simulation.outputs, INFO_KEY, ('get_configurations', ['.@'])
)
add_mapping_annotation(
    general.Simulation.outputs, [EIGVAL_KEY, BANDSTRUCTURE_XML_KEY, DOS_XML_KEY], '.@'
)

# add_mapping_annotation(
#       general.Simulation.model_method,
#       INPUT_XML_KEY,
#       '.input.groundstate',
#       m_def=model_method.DFT.m_def,
# )

# add_mapping_annotation(
#    model_method.DFT.m_def,
#     INPUT_XML_KEY,
#     '.input.groundstate',
# )


# general.Program
add_mapping_annotation(general.Program.version, INFO_KEY, '.program_version')
add_mapping_annotation(general.Program.version_internal, INFO_KEY, '.hash_id')


# model_method.DFT
add_mapping_annotation(model_method.DFT.xc, [INFO_KEY, INPUT_XML_KEY], '.@')
add_mapping_annotation(
    model_method.DFT.is_spin_polarized,
    INFO_KEY,
    ('get_is_spin_polarized', ['initialization.x_exciting_spin_treatment']),
)


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.functional_key,
    INFO_KEY,
    ('get_xc_functional_key', ['.type']),
)
add_mapping_annotation(
    model_method.XCFunctional.components,
    INFO_KEY,
    ('get_xc_functional_components', ['.type']),
)
add_mapping_annotation(
    model_method.XCFunctional.components,
    INPUT_XML_KEY,
    ('get_xc_functionals', ['.libxc']),
)


# model_method.XCComponent
add_mapping_annotation(
    model_method.XCComponent.canonical_label, [INFO_KEY, INPUT_XML_KEY], '.libxc'
)


# numerical_settings.Smearing
add_mapping_annotation(numerical_settings.Smearing.m_def, INFO_KEY, '.@')
add_mapping_annotation(
    numerical_settings.Smearing.kind,
    INFO_KEY,
    ('get_smearing_kind', ['initialization.smearing_kind']),
)
add_mapping_annotation(
    numerical_settings.Smearing.width, INFO_KEY, 'initialization.smearing_width'
)


# numerical_settings.KSpace
add_mapping_annotation(
    numerical_settings.KSpace.m_def, [INFO_KEY, BANDSTRUCTURE_XML_KEY], '.@'
)
add_mapping_annotation(
    numerical_settings.KSpace.k_mesh, INFO_KEY, ('get_k_mesh', ['initialization'])
)
add_mapping_annotation(
    numerical_settings.KSpace.k_line_path, BANDSTRUCTURE_XML_KEY, '.@'
)


# numerical_settings.KMesh
add_mapping_annotation(numerical_settings.KMesh.grid, INFO_KEY, '.grid')
add_mapping_annotation(numerical_settings.KMesh.n_points, INFO_KEY, '.n_total_points')
add_mapping_annotation(
    numerical_settings.KMesh.dimensionality, INFO_KEY, '.dimensionality'
)


# basis_set.BasisSetContainer
add_mapping_annotation(
    basis_set.BasisSetContainer.m_def, [INFO_KEY, SPECIES_XML_KEY], '.@'
)


# basis_set.APWPlaneWaveBasisSet
add_mapping_annotation(basis_set.APWPlaneWaveBasisSet.m_def, INFO_KEY, '.@')
add_mapping_annotation(
    basis_set.APWPlaneWaveBasisSet.cutoff_fractional,
    INFO_KEY,
    'initialization.x_exciting_rgkmax',
)


# model_system.ModelSystem
# One system definition (the atoms do not change during a run), one configuration
# per ground state, hybrids run and structure optimization step.
add_mapping_annotation(
    model_system.ModelSystem.system_definitions,
    INFO_KEY,
    ('get_system_definitions', ['.@']),
)
add_mapping_annotation(
    model_system.ModelSystem.configurations,
    INFO_KEY,
    ('get_configurations', ['.@']),
    cache=True,
)
add_mapping_annotation(
    model_system.ModelSystem.representative_configuration_index,
    INFO_KEY,
    ('get_representative_configuration_index', ['.@']),
)


# model_system.SystemDefinition
add_mapping_annotation(
    model_system.SystemDefinition.n_particles,
    INFO_KEY,
    'initialization.x_exciting_number_of_atoms',
)
add_mapping_annotation(
    model_system.SystemDefinition.periodic_boundary_conditions,
    INFO_KEY,
    '.periodic_boundary_conditions',
)
add_mapping_annotation(
    model_system.SystemDefinition.representative_configuration_index,
    INFO_KEY,
    '.representative_configuration_index',
)


# model_system.Configuration
add_mapping_annotation(
    model_system.Configuration.system_definition_index, INFO_KEY, '.@ && `0`'
)
add_mapping_annotation(model_system.Configuration.positions, INFO_KEY, '.positions')
add_mapping_annotation(
    model_system.Configuration.lattice_vectors, INFO_KEY, '.lattice_vectors'
)
add_mapping_annotation(
    model_system.Configuration.volume,
    INFO_KEY,
    'initialization.x_exciting_unit_cell_volume',
)


# particle_state.AtomState
add_mapping_annotation(particle_state.AtomState.m_def, INFO_KEY, '.atoms')
add_mapping_annotation(particle_state.AtomState.chemical_symbol, INFO_KEY, '.symbol')
add_mapping_annotation(particle_state.AtomState.mass, INFO_KEY, '.atomic_mass')


# basis_set.MuffinTinRegion
add_mapping_annotation(
    basis_set.MuffinTinRegion.m_def, INFO_KEY, 'initialization.species'
)
add_mapping_annotation(basis_set.MuffinTinRegion.radius, INFO_KEY, '.muffin_tin_radius')
add_mapping_annotation(
    basis_set.MuffinTinRegion.l_max, INFO_KEY, 'initialization.x_exciting_lmaxapw'
)
add_mapping_annotation(
    basis_set.MuffinTinRegion.species_scope,
    INFO_KEY,
    ('get_muffin_tin_species_scope', ['.file', 'initialization.species']),
)

add_mapping_annotation(basis_set.MuffinTinRegion.m_def, SPECIES_XML_KEY, '.@')
add_mapping_annotation(
    basis_set.MuffinTinRegion.l_channels,
    SPECIES_XML_KEY,
    ('build_l_channels', ['spdb.sp.basis']),
)


# basis_set.APWLChannel
add_mapping_annotation(basis_set.APWLChannel.m_def, SPECIES_XML_KEY, '.@')
add_mapping_annotation(basis_set.APWLChannel.name, SPECIES_XML_KEY, '.name')


# basis_set.APWOrbital
add_mapping_annotation(
    basis_set.APWOrbital.m_def, SPECIES_XML_KEY, '.orbitals[?"@type"]'
)
add_mapping_annotation(basis_set.APWOrbital.type, SPECIES_XML_KEY, '."@type"')
add_mapping_annotation(
    basis_set.APWOrbital.energy_parameter,
    SPECIES_XML_KEY,
    ('get_orbital_energy_parameter', ['.@']),
)
add_mapping_annotation(
    basis_set.APWOrbital.differential_order,
    SPECIES_XML_KEY,
    ('get_orbital_differential_order', ['.@']),
)
add_mapping_annotation(
    basis_set.APWOrbital.energy_status,
    SPECIES_XML_KEY,
    ('get_energy_status', ['.@']),
)


# basis_set.APWLocalOrbital
add_mapping_annotation(
    basis_set.APWLocalOrbital.m_def,
    SPECIES_XML_KEY,
    '.orbitals[?wf]',
)


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_energies, INFO_KEY, '.@')
add_mapping_annotation(outputs.Outputs.total_forces, INFO_KEY, ('get_forces', ['.@']))
add_mapping_annotation(
    outputs.Outputs.model_system_ref_index, INFO_KEY, '.configuration_index'
)
add_mapping_annotation(
    outputs.Outputs.electronic_eigenvalues, EIGVAL_KEY, ('get_eigenvalues', ['.@'])
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_gaps, EIGVAL_KEY, ('get_band_gaps', ['.@'])
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_structures,
    BANDSTRUCTURE_XML_KEY,
    ('get_bandstructures', ['.@']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_dos, DOS_XML_KEY, 'dos.totaldos.diagram'
)
add_mapping_annotation(outputs.Outputs.scf_steps, INFO_KEY, ('get_scf_steps', ['@']))


# properties.TotalEnergy
add_mapping_annotation(
    properties.TotalEnergy.value, INFO_KEY, '.final.energy_total || energy_total'
)


# properties.forces.TotalForce
add_mapping_annotation(properties.forces.TotalForce.value, INFO_KEY, '.forces')


# outputs.ElectronicEigenvalues
add_mapping_annotation(outputs.ElectronicEigenvalues.n_levels, EIGVAL_KEY, '.n_states')
add_mapping_annotation(outputs.ElectronicEigenvalues.value, EIGVAL_KEY, '.eigenvalues')
add_mapping_annotation(
    outputs.ElectronicEigenvalues.occupation, EIGVAL_KEY, '.occupancies'
)


# outputs.ElectronicBandGap
add_mapping_annotation(
    outputs.ElectronicBandGap.spin_channel, EIGVAL_KEY, '.spin_channel'
)
add_mapping_annotation(outputs.ElectronicBandGap.value, EIGVAL_KEY, '.value', unit='eV')


# outputs.ElectronicBandStructure
add_mapping_annotation(
    outputs.ElectronicBandStructure.n_levels, BANDSTRUCTURE_XML_KEY, '.n_states'
)
add_mapping_annotation(
    outputs.ElectronicBandStructure.value, BANDSTRUCTURE_XML_KEY, '.energies'
)
add_mapping_annotation(
    outputs.ElectronicBandStructure.k_path, BANDSTRUCTURE_XML_KEY, '.k_path'
)


# variables.Energy2
add_mapping_annotation(
    variables.Energy2.points,
    DOS_XML_KEY,
    ('to_float', [r'.point[*]."@e"']),
    unit='hartree',
)
add_mapping_annotation(variables.Energy2.m_def, DOS_XML_KEY, '.@')


# numerical_settings.KLinePath
add_mapping_annotation(
    numerical_settings.KLinePath.high_symmetry_path_names,
    BANDSTRUCTURE_XML_KEY,
    'bandstructure.vertex[*]."@label"',
)
add_mapping_annotation(
    numerical_settings.KLinePath.high_symmetry_path_values,
    BANDSTRUCTURE_XML_KEY,
    ('reshape_coords', ['bandstructure.vertex[*]."@coord"']),
)


# outputs.ElectronicDensityOfStates
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.value,
    DOS_XML_KEY,
    ('to_float', [r'.point[*]."@dos"']),
    unit='1/hartree',
)
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.projected_dos,
    DOS_XML_KEY,
    'dos.partialdos.diagram',
)


# outputs.SCFSteps
add_mapping_annotation(outputs.SCFSteps.durations, INFO_KEY, '.durations')
add_mapping_annotation(outputs.SCFSteps.energies_total, INFO_KEY, '.energies_total')
add_mapping_annotation(
    outputs.SCFSteps.delta_energies_total, INFO_KEY, '.delta_energies_total'
)
add_mapping_annotation(
    outputs.SCFSteps.delta_potential_rms, INFO_KEY, '.delta_potential_rms'
)
add_mapping_annotation(outputs.SCFSteps.delta_charge_abs, INFO_KEY, '.delta_charge_abs')
add_mapping_annotation(outputs.SCFSteps.delta_force_abs, INFO_KEY, '.delta_force_abs')


# workflow.GeometryOptimization
add_mapping_annotation(workflow.GeometryOptimization.m_def, GEO_OPT_KEY, '@')


# workflow.geometry_optimization.GeometryOptimizationMethod
add_mapping_annotation(
    workflow.geometry_optimization.GeometryOptimizationMethod.m_def,
    GEO_OPT_KEY,
    '.@',
)
# TODO: Mapping annotations don't work for convergence targets because
# parser methods return fully-formed metainfo objects, not dictionaries.
# The mapper expects dict data. Convergence targets are now populated
# manually in the parser. Consider refactoring the mapping annotation
# system to support object instantiation or keep manual approach.
# (workflow.geometry_optimization.GeometryOptimizationMethod.convergence_targets,
#  GEO_OPT_KEY, ('get_geometry_convergence', ['.@'])),
# (workflow.geometry_optimization
#  .GeometryOptimizationMethod.single_point_convergence_targets,
#  GEO_OPT_KEY, ('get_single_point_convergence', ['.@'])),


# workflow.single_point.SinglePointMethod
add_mapping_annotation(workflow.single_point.SinglePointMethod.m_def, INFO_KEY, '.@')


# workflow.SinglePoint
add_mapping_annotation(workflow.SinglePoint.m_def, INFO_KEY, '.@')


try:
    m_package.__init_metainfo__()
except Exception:
    pass

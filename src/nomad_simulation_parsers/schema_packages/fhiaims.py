from typing import TYPE_CHECKING

if TYPE_CHECKING:
    pass


from nomad.metainfo import SchemaPackage
from nomad_simulations.schema_packages import (
    general,
    model_method,
    model_system,
    numerical_settings,
    outputs,
    properties,
    variables,
    workflow,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

m_package = SchemaPackage()

TEXT_KEY = 'fhiaims_text'
TEXT_DOS_KEY = 'fhiaims_text_dos'
TEXT_GW_KEY = 'fhiaims_text_gw'
SINGLE_POINT_KEY = 'fhiaims_single_point'
GEO_OPT_WORKFLOW_KEY = 'fhiaims_geo_opt_workflow'
MD_WORKFLOW_KEY = 'fhiaims_md_workflow'

# add_mapping_annotations(EntryArchive.m_def, TEXT_KEY, '@')
# add_mapping_annotations(EntryArchive.m_def, TEXT_DOS_KEY, '@')
# add_mapping_annotations(EntryArchive.m_def, TEXT_GW_KEY, '@')
# add_mapping_annotations(EntryArchive.m_def, SINGLE_POINT_KEY, '@')
# add_mapping_annotations(EntryArchive.m_def, GEO_OPT_WORKFLOW_KEY, '@')
# add_mapping_annotations(EntryArchive.m_def, MD_WORKFLOW_KEY, '@')

add_mapping_annotation(
    general.Simulation.m_def, [TEXT_KEY, TEXT_DOS_KEY, TEXT_GW_KEY], '@'
)
add_mapping_annotation(general.Simulation.program, TEXT_KEY, '.@')
add_mapping_annotation(general.Simulation.model_system, [TEXT_KEY, TEXT_GW_KEY], '@')


# model_method.DFT
# DFT method - only annotate DFT.m_def, not ModelMethod base class
add_mapping_annotation(model_method.DFT.m_def, TEXT_KEY, '.@')
# Materialize the `xc` subsection so its child `functional_key` mapper runs.
add_mapping_annotation(model_method.DFT.xc, TEXT_KEY, '.@')


# model_method.GW
# gw method
add_mapping_annotation(model_method.GW.m_def, TEXT_GW_KEY, '.@')
add_mapping_annotation(model_method.GW.type, TEXT_GW_KEY, ('get_gw_flag', ['.gw_flag']))


# outputs.Outputs
# electronic structure outputs
add_mapping_annotation(
    outputs.Outputs.m_def,
    TEXT_KEY,
    (
        'get_sections',
        ['.@'],
        dict(
            include=[
                'energy',
                'energy_components',
                'forces',
                'eigenvalues',
                'humo',
                'lumo',
                'self_consistency',
            ]
        ),
    ),
)
add_mapping_annotation(
    outputs.Outputs.m_def,
    TEXT_DOS_KEY,
    (
        'get_sections',
        ['.@'],
        dict(include=['total_dos_files', 'species_projected_dos_files']),
    ),
)
add_mapping_annotation(
    outputs.Outputs.total_energies, TEXT_KEY, ('get_energies', ['.@'])
)
add_mapping_annotation(outputs.Outputs.total_forces, TEXT_KEY, ('get_forces', ['.@']))
add_mapping_annotation(
    outputs.Outputs.model_system_ref_index, TEXT_KEY, '.configuration_index'
)
add_mapping_annotation(
    outputs.Outputs.electronic_eigenvalues,
    TEXT_KEY,
    ('get_eigenvalues', ['.eigenvalues', 'array_size_parameters']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_structures,
    TEXT_KEY,
    ('get_band_structures', ['.eigenvalues', 'array_size_parameters']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_dos,
    TEXT_DOS_KEY,
    (
        'get_dos',
        [
            '.total_dos_files',
            '.atom_projected_dos_files',
            '.species_projected_dos_files',
        ],
    ),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_gaps,
    TEXT_KEY,
    ('get_band_gaps', ['.eigenvalues', 'array_size_parameters']),
)
add_mapping_annotation(
    outputs.Outputs.scf_steps,
    TEXT_KEY,
    ('get_scf_steps', ['.@']),
)


# general.Program
add_mapping_annotation(general.Program.version, TEXT_KEY, '.version')


# numerical_settings.SelfConsistency
add_mapping_annotation(
    numerical_settings.SelfConsistency.threshold_change,
    TEXT_KEY,
    '.threshold_change',
)
add_mapping_annotation(numerical_settings.SelfConsistency.name, TEXT_KEY, '.name')

add_mapping_annotation(
    numerical_settings.SelfConsistency.n_max_iterations,
    TEXT_KEY,
    '.n_max_iterations',
)
add_mapping_annotation(
    numerical_settings.SelfConsistency.m_def,
    TEXT_KEY,
    ('get_all_criteria', ['.@']),
    update_mode='append',
)


# numerical_settings.KSpace
add_mapping_annotation(numerical_settings.KSpace.m_def, TEXT_KEY, '.@')
add_mapping_annotation(numerical_settings.KSpace.k_mesh, TEXT_KEY, '.@')


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.functional_key,
    TEXT_KEY,
    ('get_functional_key', ['.controlInOut_xc']),
)


# model_system.ModelSystem
# One system definition (the atoms do not change during a run), one configuration
# per printed structure.
add_mapping_annotation(
    model_system.ModelSystem.system_definitions,
    [TEXT_KEY, TEXT_GW_KEY],
    ('get_system_definitions', ['.@']),
)
add_mapping_annotation(
    model_system.ModelSystem.configurations,
    [TEXT_KEY, TEXT_GW_KEY],
    (
        'get_sections',
        ['.@'],
        dict(include=['lattice_vectors', 'structure', 'sub_structure']),
    ),
)
add_mapping_annotation(
    model_system.ModelSystem.representative_configuration_index,
    [TEXT_KEY, TEXT_GW_KEY],
    ('get_representative_configuration_index', ['.@']),
)


# model_system.SystemDefinition
add_mapping_annotation(
    model_system.SystemDefinition.periodic_boundary_conditions,
    [TEXT_KEY, TEXT_GW_KEY],
    ('get_periodic_boundary_conditions', ['.@']),
)
add_mapping_annotation(
    model_system.SystemDefinition.representative_configuration_index,
    [TEXT_KEY, TEXT_GW_KEY],
    '.representative_configuration_index',
)


# model_system.Configuration
add_mapping_annotation(
    model_system.Configuration.system_definition_index,
    [TEXT_KEY, TEXT_GW_KEY],
    '.@ && `0`',
)
add_mapping_annotation(
    model_system.Configuration.positions,
    [TEXT_KEY, TEXT_GW_KEY],
    '.structure.positions',
    unit='angstrom',
)
add_mapping_annotation(
    model_system.Configuration.velocities,
    TEXT_KEY,
    '.structure.velocities',
    unit='angstrom / femtosecond',
)
add_mapping_annotation(
    model_system.Configuration.lattice_vectors,
    [TEXT_KEY, TEXT_GW_KEY],
    '.lattice_vectors',
)


# model_system.AtomState
add_mapping_annotation(
    model_system.AtomState.m_def, [TEXT_KEY, TEXT_GW_KEY], '.structure.labels'
)
add_mapping_annotation(
    model_system.AtomState.chemical_symbol, [TEXT_KEY, TEXT_GW_KEY], '.@'
)


# outputs.SCFSteps
add_mapping_annotation(
    outputs.SCFSteps.delta_energies_total, TEXT_KEY, '.delta_energies_total'
)
add_mapping_annotation(outputs.SCFSteps.delta_charge_abs, TEXT_KEY, '.delta_charge_abs')
add_mapping_annotation(outputs.SCFSteps.durations, TEXT_KEY, '.durations')
add_mapping_annotation(
    outputs.SCFSteps.code_specific_quantities, TEXT_KEY, '.code_specific_quantities'
)


# properties.energies.TotalEnergy
add_mapping_annotation(properties.energies.TotalEnergy.value, TEXT_KEY, '.value')
add_mapping_annotation(
    properties.energies.TotalEnergy.contributions, TEXT_KEY, '.components'
)


# properties.energies.BaseEnergy
add_mapping_annotation(properties.energies.BaseEnergy.name, TEXT_KEY, '.name')


# properties.forces.TotalForce
add_mapping_annotation(properties.forces.TotalForce.value, TEXT_KEY, '.forces')


# `value`, `occupation` and `spin_channel` are inherited (shared Quantity objects)
# from `ElectronicEigenvalues`, so annotating them here also drives the
# `electronic_eigenvalues` sections. Both are populated from the same converged
# Kohn-Sham eigenvalues (`get_eigenvalues` / `get_band_structures`), which emit
# matching `value`/`occupation`/`spin_channel` keys.
# properties.ElectronicBandStructure
add_mapping_annotation(properties.ElectronicBandStructure.value, TEXT_KEY, '.value')
add_mapping_annotation(
    properties.ElectronicBandStructure.occupation, TEXT_KEY, '.occupation'
)
add_mapping_annotation(
    properties.ElectronicBandStructure.spin_channel, TEXT_KEY, '.spin_channel'
)


# properties.spectral_profile.DOSProfile
add_mapping_annotation(
    properties.spectral_profile.DOSProfile.value, TEXT_DOS_KEY, '.values'
)


# properties.spectral_profile.ElectronicDensityOfStates
add_mapping_annotation(
    properties.spectral_profile.ElectronicDensityOfStates.value,
    TEXT_DOS_KEY,
    '.values',
)
### projected dos
add_mapping_annotation(
    properties.spectral_profile.ElectronicDensityOfStates.projected_dos,
    TEXT_DOS_KEY,
    '.projected_dos',
)


# variables.Energy2
add_mapping_annotation(variables.Energy2.m_def, TEXT_DOS_KEY, '.@')
add_mapping_annotation(variables.Energy2.points, TEXT_DOS_KEY, '.energies', unit='eV')


# properties.ElectronicBandGap
add_mapping_annotation(properties.ElectronicBandGap.value, TEXT_KEY, '.value')
add_mapping_annotation(
    properties.ElectronicBandGap.spin_channel, TEXT_KEY, '.spin_channel'
)


# workflow.general.SimulationWorkflow
# workflow
# Map `tasks` to a non-existent `.tasks` so it resolves empty: the `.@` root
# mappers would otherwise recurse into `tasks` and nest the workflow in itself.
add_mapping_annotation(
    workflow.general.SimulationWorkflow.tasks,
    [GEO_OPT_WORKFLOW_KEY, MD_WORKFLOW_KEY],
    '.tasks',
)


# workflow.single_point.SinglePoint
# single point
add_mapping_annotation(workflow.single_point.SinglePoint.m_def, SINGLE_POINT_KEY, '.@')


# workflow.geometry_optimization.GeometryOptimization
# geometry optimization: `method` activated via its subsection edge;
# `optimization_method` is the only mapped quantity (`results` is normalizer-filled).
add_mapping_annotation(
    workflow.geometry_optimization.GeometryOptimization.m_def,
    GEO_OPT_WORKFLOW_KEY,
    '.@',
)
add_mapping_annotation(
    workflow.geometry_optimization.GeometryOptimization.method,
    GEO_OPT_WORKFLOW_KEY,
    '.@',
)


# workflow.geometry_optimization.GeometryOptimizationModel
add_mapping_annotation(
    workflow.geometry_optimization.GeometryOptimizationModel.optimization_method,
    GEO_OPT_WORKFLOW_KEY,
    '.geometry_relaxation_method',
)


# workflow.molecular_dynamics.MolecularDynamics
# molecular dynamics — `method` and `results` are activated via their subsection
# edges, as for geometry optimization.
add_mapping_annotation(
    workflow.molecular_dynamics.MolecularDynamics.m_def, MD_WORKFLOW_KEY, '.@'
)
add_mapping_annotation(
    workflow.molecular_dynamics.MolecularDynamics.method, MD_WORKFLOW_KEY, '.@'
)
add_mapping_annotation(
    workflow.molecular_dynamics.MolecularDynamics.results, MD_WORKFLOW_KEY, '.@'
)


# workflow.molecular_dynamics.MolecularDynamicsMethod
add_mapping_annotation(
    workflow.molecular_dynamics.MolecularDynamicsMethod.integration_timestep,
    MD_WORKFLOW_KEY,
    'controlInOut_MD_time_step',
)
add_mapping_annotation(
    workflow.molecular_dynamics.MolecularDynamicsMethod.n_steps,
    MD_WORKFLOW_KEY,
    'length(molecular_dynamics)',
)


# workflow.molecular_dynamics.MolecularDynamicsResults
add_mapping_annotation(
    workflow.molecular_dynamics.MolecularDynamicsResults.n_steps,
    MD_WORKFLOW_KEY,
    'length(molecular_dynamics)',
)


# `convergence_targets` / `single_point_convergence_targets` are polymorphic and
# share one global mapper slot, so they can't be annotated here — the parser
# assigns them after `convert()` (nomad-file-parser#19).


# numerical_settings.KMesh
add_mapping_annotation(numerical_settings.KMesh.grid, TEXT_KEY, '.k_grid')
add_mapping_annotation(
    numerical_settings.KMesh.points,
    TEXT_KEY,
    ('get_kpoints', ['.@']),
)
add_mapping_annotation(
    numerical_settings.KMesh.offset,
    TEXT_KEY,
    ('get_k_offset_with_default', ['.k_offset']),
)


try:
    m_package.__init_metainfo__()
except Exception:
    pass

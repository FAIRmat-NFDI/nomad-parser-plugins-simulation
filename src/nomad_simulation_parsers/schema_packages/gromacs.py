from nomad.metainfo import SchemaPackage
from nomad_simulations.schema_packages import (
    force_field,
    general,
    model_system,
    outputs,
    particle_state,
    properties,
)
from nomad_simulations.schema_packages.workflow import (
    general as workflow_general,
)
from nomad_simulations.schema_packages.workflow import (
    geometry_optimization,
    molecular_dynamics,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

m_package = SchemaPackage()


LOG_KEY = 'gromacs_log'
TPR_KEY = 'gromacs_tpr'
EDR_KEY = 'gromacs_edr'
XVG_KEY = 'gromacs_xvg'


# =============================================================================
# FORCE FIELD PARSING - TPR FILE EXTENSION ROADMAP
# =============================================================================
#
# CURRENT STATE:
# -------------
# - Bond topology (bond_list) is extracted from TPR via MDAnalysis
# - Force field parameters are read but not fully connected to topology
# - Contributions have particle_indices but lack parameter values
#
# TPR FILE CONTAINS:
# -----------------
# 1. Force field parameter sets (functypes array)
#    - Each set has type ID (F_BONDS, F_ANGLES, etc.) and parameter values
#    - Example: functype=F_BONDS, params=[k=500.0, r0=0.15]
#
# 2. Interaction lists (ilist section)
#    - Maps atom pairs/triplets/quadruplets to parameter set indices
#    - Example: bond 0-1 uses parameter set 3
#
# 3. Atom properties (charges, masses, atom types)
#
# FOR FULL IMPLEMENTATION:
# -----------------------
# 1. Extend MDAnalysis or implement custom TPR reader to access ilist
# 2. Create mapping: interaction -> parameter set -> actual values
# 3. Populate force_field.Potential subclasses:
#    - HarmonicBond: bond_constant, reference_bond_length
#    - MorseBond: dissociation_energy, width_parameter, reference_bond_length
#    - HarmonicAngle: angle_constant, reference_angle
#    - LennardJones: sigma, epsilon (or C6, C12)
#
# 4. Add schema annotations below to map TPR data to ForceField sections
#
# GROMACS TYPE -> NOMAD CLASS MAPPING:
# ------------------------------------
# F_BONDS (0) -> force_field.HarmonicBond
# F_G96BONDS (1) -> force_field.HarmonicBond (different units)
# F_MORSE (2) -> force_field.MorseBond
# F_ANGLES (10) -> force_field.HarmonicAngle
# F_PDIHS (19) -> force_field.ProperDihedral
# F_RBDIHS (27) -> force_field.RyckaertBellemansDihedral
# F_LJ (37) -> force_field.LennardJones
# F_LJ14 (45) -> force_field.LennardJones (1-4 interactions)
# F_SETTLE (64) -> force_field.Constraint (water geometry)
# F_CONSTR (62) -> force_field.Constraint
#
# Example annotations (for future implementation):
# ------------------------------------------------
# class ForceField(force_field.ForceField):
#     add_mapping_annotation(
#         force_field.ForceField.contributions,
#         TPR_KEY,
#         ('get_force_field_contributions_with_params', []),
#     )
#
# class HarmonicBond(force_field.HarmonicBond):
#     add_mapping_annotation(
#         force_field.HarmonicBond.bond_constant,
#         TPR_KEY,
#         '.bond_parameters.k'
#     )
#     add_mapping_annotation(
#         force_field.HarmonicBond.reference_bond_length,
#         TPR_KEY,
#         '.bond_parameters.r0'
#     )
# =============================================================================


# general.Program
add_mapping_annotation(general.Program.version, LOG_KEY, ('get_version', ['version']))


# model_system.ModelSystem
# One system definition per topology the reader provides, one configuration per
# stored trajectory frame.
add_mapping_annotation(
    model_system.ModelSystem.system_definitions,
    TPR_KEY,
    ('get_system_definitions', ['.topologies', '.frames']),
)
add_mapping_annotation(model_system.ModelSystem.configurations, TPR_KEY, '.frames')
add_mapping_annotation(
    model_system.ModelSystem.representative_configuration_index,
    TPR_KEY,
    ('get_representative_configuration_index', ['.frames']),
)


# model_system.SystemDefinition
# GROMACS model system with topology information extracted from TPR files.
#
# IMPLEMENTED:
# - bond_list: Bond topology (atom index pairs) extracted from MDAnalysis
# - particle_states: Atomic or coarse-grained particle identities
# - sub_systems: Hierarchical molecular structure (molecule groups → molecules →
# monomers)
add_mapping_annotation(
    model_system.SystemDefinition.periodic_boundary_conditions,
    LOG_KEY,
    ('get_periodic_boundary_conditions', ['.input_parameters.pbc']),
)
add_mapping_annotation(
    model_system.SystemDefinition.n_particles, TPR_KEY, '.n_particles'
)
add_mapping_annotation(
    model_system.SystemDefinition.bond_list,
    TPR_KEY,
    ('get_bond_list', ['.interactions']),
)
add_mapping_annotation(
    model_system.SystemDefinition.representative_configuration_index,
    TPR_KEY,
    '.representative_configuration_index',
)
# ROOT annotation: for the TPR pass, the dict of each (sub)system definition is its
# source root; for the log pass, which maps onto a definition directly (see
# `GromacsArchiveWriter._parse_data_section`), the log root is.
add_mapping_annotation(model_system.SystemDefinition.m_def, [LOG_KEY, TPR_KEY], '@')
add_mapping_annotation(
    model_system.SystemDefinition.sub_systems, TPR_KEY, '.sub_systems'
)
add_mapping_annotation(model_system.SystemDefinition.name, TPR_KEY, '.name')
add_mapping_annotation(
    model_system.SystemDefinition.composition_formula,
    TPR_KEY,
    '.composition_formula',
)
add_mapping_annotation(
    model_system.SystemDefinition.particle_indices, TPR_KEY, '.particle_indices'
)
add_mapping_annotation(
    model_system.SystemDefinition.branch_label, TPR_KEY, '.branch_label'
)


# model_system.Configuration
add_mapping_annotation(model_system.Configuration.step, TPR_KEY, '.step')
add_mapping_annotation(
    model_system.Configuration.system_definition_index, TPR_KEY, '.topology_index'
)
add_mapping_annotation(model_system.Configuration.positions, TPR_KEY, '.positions')
add_mapping_annotation(model_system.Configuration.velocities, TPR_KEY, '.velocities')
add_mapping_annotation(
    model_system.Configuration.lattice_vectors, TPR_KEY, '.lattice_vectors'
)


# particle_state.AtomState
# The system definition carries the topology's particle parameters. Map each
# concrete ParticleState separately so atoms and coarse-grained beads retain
# their appropriate schema types.
add_mapping_annotation(
    particle_state.AtomState.m_def,
    TPR_KEY,
    ('get_atomic_particle_parameters', ['.atoms_info']),
)
add_mapping_annotation(particle_state.AtomState.label, TPR_KEY, '.label')
add_mapping_annotation(
    particle_state.AtomState.chemical_symbol, TPR_KEY, '.chemical_symbol'
)
add_mapping_annotation(particle_state.AtomState.mass, TPR_KEY, '.mass')


# particle_state.CGBeadState
add_mapping_annotation(
    particle_state.CGBeadState.m_def,
    TPR_KEY,
    ('get_bead_particle_parameters', ['.atoms_info']),
)
add_mapping_annotation(particle_state.CGBeadState.label, TPR_KEY, '.label')
add_mapping_annotation(particle_state.CGBeadState.bead_symbol, TPR_KEY, '.bead_symbol')
add_mapping_annotation(particle_state.CGBeadState.mass, TPR_KEY, '.mass')


# outputs.TotalEnergy
add_mapping_annotation(outputs.TotalEnergy.name, [LOG_KEY, EDR_KEY], '.label')
add_mapping_annotation(outputs.TotalEnergy.value, [LOG_KEY, EDR_KEY], '.value')
add_mapping_annotation(
    outputs.TotalEnergy.contributions, [LOG_KEY, EDR_KEY], '.contributions'
)


# outputs.TotalForce
add_mapping_annotation(outputs.TotalForce.value, TPR_KEY, '.@')


# outputs.TrajectoryOutputs
add_mapping_annotation(outputs.TrajectoryOutputs.step, [LOG_KEY, EDR_KEY], '.step')
add_mapping_annotation(outputs.TrajectoryOutputs.time, [LOG_KEY, EDR_KEY], '.time')
add_mapping_annotation(
    outputs.TrajectoryOutputs.temperatures, [LOG_KEY, EDR_KEY], '.temperatures'
)
add_mapping_annotation(outputs.TrajectoryOutputs.m_def, LOG_KEY, ('get_outputs', []))
add_mapping_annotation(
    outputs.TrajectoryOutputs.m_def, TPR_KEY, ('get_outputs', ['.frames'])
)
add_mapping_annotation(
    outputs.TrajectoryOutputs.m_def, EDR_KEY, ('get_outputs', ['.@'])
)


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_energies, [LOG_KEY, EDR_KEY], '.energy')
add_mapping_annotation(outputs.Outputs.total_forces, TPR_KEY, '.forces')
add_mapping_annotation(
    outputs.Outputs.model_system_ref_index, TPR_KEY, '.model_system_ref_index'
)


# properties.Temperature
add_mapping_annotation(properties.Temperature.value, [LOG_KEY, EDR_KEY], '.value')
add_mapping_annotation(properties.Temperature.name, [LOG_KEY, EDR_KEY], '.name')


# general.Simulation
add_mapping_annotation(general.Simulation.program, LOG_KEY, '.header')
add_mapping_annotation(general.Simulation.model_system, TPR_KEY, '@')
add_mapping_annotation(general.Simulation.m_def, [LOG_KEY, TPR_KEY, EDR_KEY], '@')
# The LOG pass on archive.data creates ForceField in model_method via
# ModelMethod polymorphism. ForceField-specific TPR contributions are then
# applied by a dedicated pass in parser.py that targets model_method[0]
# directly; they do not come from the Simulation-level TPR pass here.


# geometry_optimization.GeometryOptimizationMethod
add_mapping_annotation(
    geometry_optimization.GeometryOptimizationMethod.optimization_method,
    LOG_KEY,
    ('get_integrator_type', ['.input_parameters.integrator']),
)
add_mapping_annotation(
    geometry_optimization.GeometryOptimizationMethod.n_steps_maximum,
    LOG_KEY,
    '.input_parameters.nsteps',
)
add_mapping_annotation(
    geometry_optimization.GeometryOptimizationMethod.m_def, LOG_KEY, '.@'
)


# geometry_optimization.GeometryOptimizationResults
add_mapping_annotation(
    geometry_optimization.GeometryOptimizationResults.energies,
    [LOG_KEY, EDR_KEY],
    ('get_energies', []),
)
add_mapping_annotation(
    geometry_optimization.GeometryOptimizationResults.final_force_maximum,
    LOG_KEY,
    'maximum_force',
    unit='kilojoule/avogadro_number/nanometer',
)
add_mapping_annotation(
    geometry_optimization.GeometryOptimizationResults.m_def, [LOG_KEY, EDR_KEY], '.@'
)


# molecular_dynamics.MolecularDynamicsMethod
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.integrator_type,
    LOG_KEY,
    ('get_integrator_type', ['.input_parameters.integrator']),
)
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.integration_timestep,
    LOG_KEY,
    '.input_parameters.dt',
    unit='picosecond',
)
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.n_steps,
    LOG_KEY,
    '.input_parameters.nsteps',
)

# Trajectory output frequencies
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.coordinate_save_frequency,
    LOG_KEY,
    ('get_coordinate_save_frequency', ['.input_parameters']),
)
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.velocity_save_frequency,
    LOG_KEY,
    '.input_parameters.nstvout',
)
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.force_save_frequency,
    LOG_KEY,
    '.input_parameters.nstfout',
)
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.thermodynamics_save_frequency,
    LOG_KEY,
    '.input_parameters.nstenergy',
)

# Thermodynamic ensemble
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.thermodynamic_ensemble,
    LOG_KEY,
    ('get_thermodynamic_ensemble', ['.input_parameters']),
)

# Thermostat subsection
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.thermostat_parameters,
    LOG_KEY,
    '@',
)

# Barostat subsection
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.barostat_parameters,
    LOG_KEY,
    '@',
)

# Free energy calculation subsection.
# Returns None when free-energy = no so the section is not instantiated.
add_mapping_annotation(
    molecular_dynamics.MolecularDynamicsMethod.free_energy_calculation_parameters,
    LOG_KEY,
    ('get_fep_params_if_active', ['.@']),
)
add_mapping_annotation(molecular_dynamics.MolecularDynamicsMethod.m_def, LOG_KEY, '.@')


## ThermostatParameters annotations


# molecular_dynamics.ThermostatParameters
add_mapping_annotation(
    molecular_dynamics.ThermostatParameters.thermostat_type,
    LOG_KEY,
    ('get_thermostat_type', ['.input_parameters.tcoupl']),
)

add_mapping_annotation(
    molecular_dynamics.ThermostatParameters.reference_temperature,
    LOG_KEY,
    ('get_reference_temperature', ['.input_parameters']),
    unit='kelvin',
)

add_mapping_annotation(
    molecular_dynamics.ThermostatParameters.coupling_constant,
    LOG_KEY,
    ('get_thermostat_coupling_constant', ['.input_parameters']),
    unit='picosecond',
)

## BarostatParameters annotations


# molecular_dynamics.BarostatParameters
add_mapping_annotation(
    molecular_dynamics.BarostatParameters.barostat_type,
    LOG_KEY,
    ('get_barostat_type', ['.input_parameters.pcoupl']),
)

add_mapping_annotation(
    molecular_dynamics.BarostatParameters.coupling_type,
    LOG_KEY,
    ('get_barostat_coupling_type', ['.input_parameters.pcoupltype']),
)

add_mapping_annotation(
    molecular_dynamics.BarostatParameters.reference_pressure,
    LOG_KEY,
    ('get_matrix_parameter', ['.input_parameters'], {'param_key': 'ref-p'}),
    unit='bar',
)

add_mapping_annotation(
    molecular_dynamics.BarostatParameters.coupling_constant,
    LOG_KEY,
    ('get_barostat_coupling_constant', ['.input_parameters']),
    unit='picosecond',
)

add_mapping_annotation(
    molecular_dynamics.BarostatParameters.compressibility,
    LOG_KEY,
    ('get_matrix_parameter', ['.input_parameters'], {'param_key': 'compressibility'}),
    unit='1/bar',
)


# molecular_dynamics.FreeEnergyCalculationParameters
# Free energy method annotations
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.calc_type,
    LOG_KEY,
    ('get_free_energy_calc_type', ['.input_parameters']),
)
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.current_lambdas,
    LOG_KEY,
    ('get_current_lambdas', ['.input_parameters']),
)
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.current_lambda_index,
    LOG_KEY,
    ('get_lambda_state_index', ['.input_parameters']),
)
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.lambdas,
    LOG_KEY,
    ('get_lambdas_schedule', ['.input_parameters']),
)
# XVG free-energy time-series annotations.
# Target: a FreeEnergyCalculationParameters instance set as data_object directly.
# from_dict would silently drop XVG data if the subsection at index 0 already
# holds an instance of a different type — quantities absent from that type are
# skipped by m_set, then the emptiness check removes the subsection entirely.
# Targeting the correct existing instance avoids the index collision.
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.m_def, XVG_KEY, '@'
)
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.n_frames,
    XVG_KEY,
    ('get_fep_xvg_data', [], {'field': 'n_frames'}),
)
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.n_states,
    XVG_KEY,
    ('get_fep_xvg_data', [], {'field': 'n_states'}),
)
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.times,
    XVG_KEY,
    ('get_fep_xvg_data', [], {'field': 'times'}),
)
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.energy_derivative,
    XVG_KEY,
    ('get_fep_xvg_data', [], {'field': 'value_total_energy_derivative'}),
)
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.energy_differences,
    XVG_KEY,
    ('get_fep_xvg_data', [], {'field': 'value_total_energy_differences'}),
)
add_mapping_annotation(
    molecular_dynamics.FreeEnergyCalculationParameters.pv_energy,
    XVG_KEY,
    ('get_fep_xvg_data', [], {'field': 'value_PV_energy'}),
)


# molecular_dynamics.Lambdas
add_mapping_annotation(molecular_dynamics.Lambdas.m_def, LOG_KEY, '@')
add_mapping_annotation(
    molecular_dynamics.Lambdas.interaction_type, LOG_KEY, '.interaction_type'
)
add_mapping_annotation(
    molecular_dynamics.Lambdas.lambda_values, LOG_KEY, '.lambda_values'
)
add_mapping_annotation(
    molecular_dynamics.Lambdas.softcore_enabled, LOG_KEY, '.softcore_enabled'
)
add_mapping_annotation(
    molecular_dynamics.Lambdas.softcore_alpha, LOG_KEY, '.softcore_alpha'
)
add_mapping_annotation(molecular_dynamics.Lambdas.softcore_p, LOG_KEY, '.softcore_p')
add_mapping_annotation(
    molecular_dynamics.Lambdas.softcore_sigma, LOG_KEY, '.softcore_sigma'
)


# molecular_dynamics.MolecularDynamicsResults
# TODO: XVG files can carry general thermodynamic time series beyond the
# free-energy dH/dλ data (which already routes to
# FreeEnergyCalculationParameters via XVG_KEY).  Add XVG_KEY annotations
# here once the relevant MolecularDynamicsResults quantities are defined in
# nomad-simulations (e.g. per-frame pressure, density, box dimensions).


# workflow_general.SimulationWorkflow
# Workflow
# Block Level 3 polymorphism on tasks: prevents GeometryOptimization/MolecularDynamics
# from being instantiated as sub-tasks via the MappingParser. Tasks are filled in by
# map_tasks() during normalization from outputs (same pattern as FHI-aims parser).
add_mapping_annotation(
    workflow_general.SimulationWorkflow.tasks, [LOG_KEY, EDR_KEY], '.tasks'
)


# geometry_optimization.GeometryOptimization
add_mapping_annotation(
    geometry_optimization.GeometryOptimization.m_def, [LOG_KEY, EDR_KEY], '@'
)


# molecular_dynamics.MolecularDynamics
add_mapping_annotation(molecular_dynamics.MolecularDynamics.m_def, LOG_KEY, '@')


# Force Field
# LOG pass on archive.data (Simulation):
# - ForceField.m_def has LOG_KEY '@': LOG pass creates ForceField in model_method
#   via ModelMethod polymorphism; ForceCalculations populated via numerical_settings
#   recursion (ForceCalculations.m_def has LOG_KEY '@').
# TPR contributions pass in parser.py:
# - After the Simulation-level TPR pass (model_system only), parser.py targets
#   model_method[0] (the existing ForceField instance) directly as data_object and
#   runs a dedicated convert with TPR_KEY. This mirrors the XVG/FEP pattern and
#   avoids depending on from_dict's in-place sub-section update behaviour.
# ParticleParametersContainer is populated through numerical_settings in the same
# direct TPR pass.
# force_field.ForceField
add_mapping_annotation(
    force_field.ForceField.contributions,
    TPR_KEY,
    ('get_force_field_contributions', []),
)


add_mapping_annotation(force_field.ForceField.m_def, [LOG_KEY, TPR_KEY], '@')


# force_field.ForceCalculations
add_mapping_annotation(
    force_field.ForceCalculations.vdw_cutoff,
    LOG_KEY,
    '.input_parameters.rvdw',
    unit='nanometer',
)
add_mapping_annotation(
    force_field.ForceCalculations.coulomb_cutoff,
    LOG_KEY,
    '.input_parameters.rcoulomb',
    unit='nanometer',
)
add_mapping_annotation(
    force_field.ForceCalculations.coulomb_type,
    LOG_KEY,
    ('get_coulomb_type', ['.input_parameters.coulombtype']),
)
add_mapping_annotation(
    force_field.ForceCalculations.neighbor_update_frequency,
    LOG_KEY,
    '.input_parameters.nstlist',
)
# NOTE: particle_labels is intentionally not annotated — it is a numpy array of
# strings; archive string quantities are treated as potential keywords, which
# triggers a numpy ambiguous-truth-value error on `if keyword:`.
add_mapping_annotation(force_field.ForceCalculations.m_def, LOG_KEY, '@')


# force_field.Potential
add_mapping_annotation(force_field.Potential.m_def, TPR_KEY, '@')
add_mapping_annotation(
    force_field.Potential.functional_form, TPR_KEY, '.functional_form'
)
add_mapping_annotation(
    force_field.Potential.particle_indices, TPR_KEY, '.particle_indices'
)


# force_field.ParticleParametersContainer
add_mapping_annotation(
    force_field.ParticleParametersContainer.m_def,
    TPR_KEY,
    '@',
    update_mode='append',
)
add_mapping_annotation(
    force_field.ParticleParametersContainer.particle_parameters,
    TPR_KEY,
    ('get_particle_parameters_by_type', []),
)


# force_field.ParticleParameters
add_mapping_annotation(force_field.ParticleParameters.m_def, TPR_KEY, '@')
add_mapping_annotation(
    force_field.ParticleParameters.particle_type,
    TPR_KEY,
    '.particle_type',
)
add_mapping_annotation(
    force_field.ParticleParameters.partial_charge,
    TPR_KEY,
    '.partial_charge',
    unit='elementary_charge',
)
add_mapping_annotation(
    force_field.ParticleParameters.effective_mass,
    TPR_KEY,
    '.effective_mass',
    unit='amu',
)


try:
    m_package.__init_metainfo__()
except Exception:
    pass

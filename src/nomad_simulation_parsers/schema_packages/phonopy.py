import numpy as np
from nomad.metainfo import Quantity, SchemaPackage, SubSection
from nomad_simulations.schema_packages import general, model_system, variables
from nomad_simulations.schema_packages.model_method import ModelMethod
from nomad_simulations.schema_packages.outputs import Outputs
from nomad_simulations.schema_packages.properties import (
    HeatCapacity,
    HelmholtzFreeEnergy,
    lattice_dynamics,
)
from nomad_simulations.schema_packages.variables import Temperature
from nomad_simulations.schema_packages.workflow.phonon import (
    FiniteDifferenceMethod,
    Phonon,
    PhononMethod,
    PhononResults,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

m_package = SchemaPackage()
PHONOPY_KEY = 'phonopy_yaml'


class PhonopyMethod(ModelMethod):
    """Parameters of the finite-displacement lattice-dynamics model."""

    displacement = Quantity(
        type=np.float64,
        unit='meter',
        description='Amplitude of the atomic displacement used for the supercell.',
    )
    add_mapping_annotation(displacement, PHONOPY_KEY, '.displacement')

    # TODO PhononMethod has no Cartesian symmetry tolerance.
    symmetry_tolerance = Quantity(
        type=np.float64,
        unit='meter',
        description='Cartesian tolerance used to determine crystal symmetry.',
    )
    add_mapping_annotation(symmetry_tolerance, PHONOPY_KEY, '.symmetry_tolerance')

    force_calculator = Quantity(
        type=str,
        description='Program used to calculate the displaced-supercell forces.',
    )
    add_mapping_annotation(force_calculator, PHONOPY_KEY, '.force_calculator')

    # TODO PhononMethod has no DOS sampling mesh density.
    mesh_density = Quantity(
        type=np.float64,
        unit='1 / meter ** 3',
        description='Density of the reciprocal-space mesh used by Phonopy.',
    )
    add_mapping_annotation(mesh_density, PHONOPY_KEY, '.mesh_density')

    # TODO PhononMethod has no flag for non-analytical corrections.
    with_non_analytic_correction = Quantity(
        type=bool,
        description='Whether non-analytical term corrections are applied.',
    )
    add_mapping_annotation(
        with_non_analytic_correction,
        PHONOPY_KEY,
        '.with_non_analytic_correction',
    )


add_mapping_annotation(PhonopyMethod.name, PHONOPY_KEY, '.name')
add_mapping_annotation(PhonopyMethod.type, PHONOPY_KEY, '.type')
add_mapping_annotation(PhonopyMethod.contributions, PHONOPY_KEY, '.contributions')


class PhonopyProgram(general.Program):
    add_mapping_annotation(general.Program.name, PHONOPY_KEY, '.name')
    add_mapping_annotation(general.Program.version, PHONOPY_KEY, '.version')


class PhonopyAtomsState(model_system.AtomsState):
    add_mapping_annotation(
        model_system.AtomsState.chemical_symbol, PHONOPY_KEY, '.chemical_symbol'
    )


class PhonopyRepresentation(model_system.AlternativeRepresentation):
    add_mapping_annotation(
        model_system.Representation.lattice_vectors, PHONOPY_KEY, '.lattice_vectors'
    )
    add_mapping_annotation(
        model_system.Representation.periodic_boundary_conditions,
        PHONOPY_KEY,
        '.periodic_boundary_conditions',
    )
    add_mapping_annotation(
        model_system.AlternativeRepresentation.supercell_matrix,
        PHONOPY_KEY,
        '.supercell_matrix',
    )


class PhonopyModelSystem(model_system.ModelSystem):
    add_mapping_annotation(
        model_system.ModelSystem.positions, PHONOPY_KEY, '.positions'
    )
    add_mapping_annotation(
        model_system.AtomsState.m_def, PHONOPY_KEY, '.particle_states'
    )
    add_mapping_annotation(
        model_system.AlternativeRepresentation.m_def, PHONOPY_KEY, '.representations'
    )


class ForceConstants(lattice_dynamics.InteratomicForceConstants):
    """Second derivatives with respect to pairs of atomic Cartesian coordinates."""

    # TODO the generalized value lacks the two atom-pair axes.
    value = Quantity(type=np.float64, unit='joule / meter ** 2', shape=['*', '*', 3, 3])


class PhononDensityOfStates(lattice_dynamics.PhononDensityOfStates):
    """Phonon density of states as a function of phonon mode energy."""

    # TODO the generalized DOS value lacks inverse-energy units.
    value = Quantity(type=np.float64, unit='1 / joule', shape=['*'])


class VibrationalFreeEnergy(HelmholtzFreeEnergy):
    """Constant-volume vibrational free energy over a temperature grid."""

    value = Quantity(type=np.float64, unit='joule', shape=['*'])
    add_mapping_annotation(value, PHONOPY_KEY, '.value')
    temperatures = SubSection(sub_section=Temperature.m_def)
    add_mapping_annotation(temperatures, PHONOPY_KEY, '.temperatures')


class VibrationalHeatCapacity(HeatCapacity):
    """Constant-volume vibrational heat capacity over a temperature grid."""

    # TODO HeatCapacity currently defines only a scalar value.
    value = Quantity(type=np.float64, unit='joule / kelvin', shape=['*'])
    temperatures = SubSection(sub_section=Temperature.m_def)


class PhonopyOutputs(Outputs):
    add_mapping_annotation(
        Outputs.model_system_ref,
        PHONOPY_KEY,
        ('get_model_ref', [], {'key': 'system'}),
    )
    add_mapping_annotation(
        Outputs.model_method_ref,
        PHONOPY_KEY,
        ('get_model_ref', [], {'key': 'method'}),
    )


class PhonopyWorkflowResults(PhononResults):
    """Phonon workflow results for a Phonopy analysis."""

    # TODO: Promote the temperature-dependent vibrational free energy and the
    # DOS-mesh imaginary-frequency count to nomad-simulations PhononResults.
    vibrational_free_energies = SubSection(
        sub_section=VibrationalFreeEnergy.m_def, repeats=True
    )
    add_mapping_annotation(
        vibrational_free_energies,
        PHONOPY_KEY,
        ('get_vibrational_thermodynamics', [], {'key': 'vibrational_free_energies'}),
    )

    n_imaginary_frequencies = Quantity(
        type=np.int32,
        description='Number of negative frequencies on the DOS sampling mesh.',
    )
    add_mapping_annotation(
        n_imaginary_frequencies, PHONOPY_KEY, ('get_imaginary_frequencies', [])
    )


class PhonopySimulation(general.Simulation):
    add_mapping_annotation(
        PhonopyMethod.m_def, PHONOPY_KEY, ('get_model_method', []), cache=True
    )
    add_mapping_annotation(PhonopyOutputs.m_def, PHONOPY_KEY, '.@')


add_mapping_annotation(PhonopySimulation.program, PHONOPY_KEY, ('get_program', []))
add_mapping_annotation(
    PhonopySimulation.model_system, PHONOPY_KEY, ('get_model_system', []), cache=True
)
add_mapping_annotation(PhonopySimulation.m_def, PHONOPY_KEY, '@')


add_mapping_annotation(Phonon.m_def, PHONOPY_KEY, '@')
add_mapping_annotation(Phonon.approach, PHONOPY_KEY, "'finite_differences'")
add_mapping_annotation(
    PhononMethod.m_def, PHONOPY_KEY, ('get_phonon_band_structure', []), cache=True
)
add_mapping_annotation(PhononMethod.program, PHONOPY_KEY, ('get_program', []))
add_mapping_annotation(
    PhononMethod.finite_differences_method, PHONOPY_KEY, ('get_model_method', [])
)
add_mapping_annotation(
    FiniteDifferenceMethod.supercell,
    PHONOPY_KEY,
    ('get_supercell', []),
)
add_mapping_annotation(
    FiniteDifferenceMethod.displacements, PHONOPY_KEY, '.displacement'
)
add_mapping_annotation(
    FiniteDifferenceMethod.force_calculator, PHONOPY_KEY, '.force_calculator_method'
)

add_mapping_annotation(
    PhonopyWorkflowResults.m_def,
    PHONOPY_KEY,
    ('get_phonon_band_structure', []),
    cache=True,
)
# Use the Phonopy specializations for the atom-pair axes, inverse-energy DOS
# and temperature grid until the general result types support them.
add_mapping_annotation(ForceConstants.m_def, PHONOPY_KEY, ('get_force_constants', []))
add_mapping_annotation(ForceConstants.value, PHONOPY_KEY, '.value')
add_mapping_annotation(PhononDensityOfStates.m_def, PHONOPY_KEY, ('get_phonon_dos', []))
add_mapping_annotation(PhononDensityOfStates.value, PHONOPY_KEY, '.value')
add_mapping_annotation(PhononDensityOfStates.frequencies, PHONOPY_KEY, '.frequencies')
add_mapping_annotation(variables.Energy2.points, PHONOPY_KEY, '.points')
add_mapping_annotation(
    VibrationalHeatCapacity.m_def,
    PHONOPY_KEY,
    ('get_vibrational_thermodynamics', [], {'key': 'vibrational_heat_capacities'}),
)
add_mapping_annotation(VibrationalHeatCapacity.value, PHONOPY_KEY, '.value')
add_mapping_annotation(
    VibrationalHeatCapacity.temperatures, PHONOPY_KEY, '.temperatures'
)
add_mapping_annotation(Temperature.points, PHONOPY_KEY, '.points')
# TODO the workflow band structure lacks path segment boundaries and endpoint labels.
add_mapping_annotation(PhononResults.band_structure, PHONOPY_KEY, '.band_structure')
add_mapping_annotation(
    lattice_dynamics.PhononBandStructure.n_bands, PHONOPY_KEY, '.n_bands'
)
add_mapping_annotation(
    lattice_dynamics.PhononBandStructure.value, PHONOPY_KEY, '.value'
)
add_mapping_annotation(PhononMethod.qpoints, PHONOPY_KEY, '.qpoints')
add_mapping_annotation(PhononMethod.n_qpoints, PHONOPY_KEY, '.n_qpoints')


m_package.__init_metainfo__()

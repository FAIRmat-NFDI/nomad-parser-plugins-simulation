from typing import TYPE_CHECKING

if TYPE_CHECKING:
    pass

from nomad.datamodel import ArchiveSection
from nomad.datamodel.hdf5 import HDF5Dataset
from nomad.metainfo import Quantity, SchemaPackage, SubSection
from nomad_simulations.schema_packages import (
    general,
    model_method,
    model_system,
    numerical_settings,
    outputs,
    properties,
    variables,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

m_package = SchemaPackage()

XML_KEY = 'vasp_xml'
XML2_KEY = 'vasp_xml2'
OUTCAR_KEY = 'vasp_outcar'
CHGCAR_KEY = 'vasp_chgcar'
DOSCAR_KEY = 'vasp_doscar'


add_mapping_annotation(general.Simulation.m_def, [XML_KEY, XML2_KEY], 'modeling')
add_mapping_annotation(
    general.Simulation.m_def, [OUTCAR_KEY, CHGCAR_KEY, DOSCAR_KEY], '@'
)


class ChargeDensity(ArchiveSection):
    value_h5_dataset = Quantity(type=HDF5Dataset)
    add_mapping_annotation(value_h5_dataset, CHGCAR_KEY, '.@')


class VASPOutputs(outputs.Outputs):
    charge_density = SubSection(sub_section=ChargeDensity.m_def, repeats=True)
    add_mapping_annotation(charge_density, CHGCAR_KEY, '.values')


class TrajectoryOutputs(VASPOutputs, outputs.TrajectoryOutputs):
    """Optimization output retaining VASP sidecar properties."""


for key in [XML_KEY, XML2_KEY, OUTCAR_KEY, CHGCAR_KEY, DOSCAR_KEY]:
    source = '.@' if key in [CHGCAR_KEY, DOSCAR_KEY] else '.calculation'
    for output_type, trajectory in [(VASPOutputs, False), (TrajectoryOutputs, True)]:
        add_mapping_annotation(
            output_type.m_def,
            key,
            ('get_output_records', [source], dict(trajectory=trajectory)),
            **(
                {'update_mode': 'merge@last'} if key in [CHGCAR_KEY, DOSCAR_KEY] else {}
            ),
        )
    if key in [XML_KEY, XML2_KEY, OUTCAR_KEY]:
        add_mapping_annotation(
            outputs.Outputs.model_system_ref, key, '.model_system_ref'
        )
        add_mapping_annotation(outputs.TrajectoryOutputs.step, key, '.source_step')
        add_mapping_annotation(model_system.ModelSystem.step, key, '.source_step')


add_mapping_annotation(general.Simulation.program, XML_KEY, '.generator')
add_mapping_annotation(general.Simulation.program, OUTCAR_KEY, '.header')


# model_method.DFT
# dft method
add_mapping_annotation(
    model_method.DFT.m_def,
    XML_KEY,
    '.parameters.separator[?"@name"==\'electronic\']',
)
add_mapping_annotation(model_method.DFT.m_def, OUTCAR_KEY, 'parameters')
add_mapping_annotation(model_method.DFT.xc, [XML_KEY, OUTCAR_KEY], '.@')


# general.Simulation
add_mapping_annotation(
    general.Simulation.model_system,
    [XML_KEY, OUTCAR_KEY],
    ('get_configurations', ['.calculation']),
)
# general.Program
add_mapping_annotation(
    general.Program.name, XML_KEY, '.i[?"@name"==\'program\'] | [0].__value'
)
add_mapping_annotation(
    general.Program.version, XML_KEY, '.i[?"@name"==\'version\'] | [0].__value'
)
add_mapping_annotation(general.Program.version, OUTCAR_KEY, ('get_version', ['.@']))
add_mapping_annotation(
    general.Program.compilation_host,
    XML_KEY,
    '.i[?"@name"==\'platform\'] | [0].__value',
)


# TODO: map hybrid exact-exchange mixing into `XCFunctional.global_exact_exchange`
# (formerly `DFT.exact_exchange_mixing_factor`). VASP exposes it via HFALPHA /
# LHFCALC, and `VasprunParser.mix_alpha` is the intended transformer. Deferred:
# needs a hybrid test fixture (AgAc_relax is PBE).
# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.functional_key,
    [XML_KEY, OUTCAR_KEY],
    ('get_functional_key', ['.@']),
)


# numerical_settings.KSpace
add_mapping_annotation(numerical_settings.KSpace.m_def, XML_KEY, 'modeling.kpoints')
add_mapping_annotation(
    numerical_settings.KSpace.m_def,
    OUTCAR_KEY,
    'kpoints',
)
add_mapping_annotation(numerical_settings.KSpace.k_mesh, XML_KEY, '.@')
add_mapping_annotation(
    numerical_settings.KSpace.k_mesh, OUTCAR_KEY, ('get_k_mesh', ['.@'])
)


# numerical_settings.SelfConsistency
add_mapping_annotation(
    numerical_settings.SelfConsistency.m_def,
    XML_KEY,
    'modeling.parameters.separator[?"@name"==\'electronic\'] | [0]',
)
add_mapping_annotation(
    numerical_settings.SelfConsistency.m_def, OUTCAR_KEY, 'parameters'
)


# numerical_settings.KMesh
add_mapping_annotation(
    numerical_settings.KMesh.grid,
    XML_KEY,
    '.generation.v[?"@name"==\'divisions\'] | [0].__value',
)
add_mapping_annotation(
    numerical_settings.KMesh.offset,
    XML_KEY,
    '.generation.v[?"@name"==\'shift\'] | [0].__value',
)
add_mapping_annotation(
    numerical_settings.KMesh.points,
    XML_KEY,
    (
        'reshape_array',
        ['.varray[?"@name"==\'kpointlist\'].v | [0]'],
        dict(shape_rest=(3,)),
    ),
)
add_mapping_annotation(
    numerical_settings.KMesh.weights,
    XML_KEY,
    (
        'reshape_array',
        ['.varray[?"@name"==\'weights\'].v | [0]'],
        dict(shape_rest=()),
    ),
)
add_mapping_annotation(numerical_settings.KMesh.points, OUTCAR_KEY, '.points')
add_mapping_annotation(numerical_settings.KMesh.weights, OUTCAR_KEY, '.weights')
add_mapping_annotation(
    numerical_settings.KMesh.multiplicities, OUTCAR_KEY, '.multiplicities'
)


# model_system.AtomState
add_mapping_annotation(
    model_system.AtomState.m_def,
    XML_KEY,
    ('get_atoms', ['modeling.atominfo.array', '.frame_index']),
)
add_mapping_annotation(
    model_system.AtomState.m_def,
    OUTCAR_KEY,
    ('get_atoms', ['ions_per_type', 'species', '.frame_index']),
)
add_mapping_annotation(
    model_system.AtomState.chemical_symbol, [XML_KEY, OUTCAR_KEY], '.label'
)


# model_system.ModelSystem
add_mapping_annotation(
    model_system.ModelSystem.positions,
    XML_KEY,
    (
        'get_positions',
        [
            '.structure.varray.v',
            '.structure.crystal.varray[?"@name"==\'basis\'] | [0].v',
        ],
    ),
    unit='angstrom',
)
add_mapping_annotation(
    model_system.ModelSystem.positions,
    OUTCAR_KEY,
    '.positions_forces',
    unit='angstrom',
    search='@ | [0]',
)
add_mapping_annotation(
    model_system.ModelSystem.lattice_vectors,
    XML_KEY,
    '.structure.crystal.varray[?"@name"==\'basis\'] | [0].v',
    unit='angstrom',
)
add_mapping_annotation(
    model_system.ModelSystem.lattice_vectors,
    OUTCAR_KEY,
    '.lattice_vectors',
    unit='angstrom',
    search='@ | [0]',
)
add_mapping_annotation(
    model_system.ModelSystem.periodic_boundary_conditions,
    [XML_KEY, OUTCAR_KEY],
    ('get_periodic_boundary_conditions', []),
)


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_energies, XML_KEY, '.energy')
add_mapping_annotation(outputs.Outputs.total_energies, OUTCAR_KEY, '.energies')
add_mapping_annotation(
    outputs.Outputs.total_forces, [XML_KEY, OUTCAR_KEY], ('get_forces', ['.@'])
)
add_mapping_annotation(
    outputs.Outputs.electronic_eigenvalues,
    [XML_KEY, XML2_KEY],
    ('get_eigenvalues', ['.eigenvalues']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_eigenvalues,
    OUTCAR_KEY,
    ('get_eigenvalues', ['.eigenvalues', 'parameters']),
)
add_mapping_annotation(
    outputs.Outputs.scf_steps,
    [XML_KEY, XML2_KEY, OUTCAR_KEY],
    ('get_scf_steps', ['.@']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_gaps,
    [XML_KEY, XML2_KEY],
    ('get_band_gaps', ['.eigenvalues']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_gaps,
    OUTCAR_KEY,
    ('get_band_gaps', ['.eigenvalues', 'parameters']),
)
add_mapping_annotation(
    outputs.Outputs.electronic_dos, [XML_KEY, XML2_KEY], ('get_total_dos', ['.dos'])
)
add_mapping_annotation(
    outputs.Outputs.electronic_dos,
    DOSCAR_KEY,
    ('get_dos', ['.total_dos', '.projected_dos']),
)


# outputs.SCFSteps
add_mapping_annotation(
    outputs.SCFSteps.energies_total, [XML_KEY, XML2_KEY, OUTCAR_KEY], '.energies_total'
)
add_mapping_annotation(
    outputs.SCFSteps.delta_energies_total,
    [XML_KEY, XML2_KEY, OUTCAR_KEY],
    '.delta_energies_total',
)
add_mapping_annotation(
    outputs.SCFSteps.durations, [XML_KEY, XML2_KEY, OUTCAR_KEY], '.durations'
)


# properties.energies.TotalEnergy
add_mapping_annotation(
    properties.energies.TotalEnergy.value,
    XML_KEY,
    (
        'get_value',
        ['.@'],
        dict(path='.i[?"@name"==\'e_fr_energy\'] | [0].__value'),
    ),
    unit='eV',
)
add_mapping_annotation(
    properties.energies.TotalEnergy.value,
    OUTCAR_KEY,
    ('get_value', ['.@'], dict(path='.energy_total')),
    unit='eV',
)
add_mapping_annotation(
    properties.energies.TotalEnergy.contributions,
    XML_KEY,
    (
        'get_energy_contributions',
        ['.i'],
        dict(exclude=['e_fr_energy']),
    ),
)
add_mapping_annotation(
    properties.energies.TotalEnergy.contributions,
    OUTCAR_KEY,
    (
        'get_energy_contributions',
        ['.@'],
        dict(exclude=['energy_total']),
    ),
)


# properties.energies.BaseEnergy
add_mapping_annotation(properties.energies.BaseEnergy.name, XML_KEY, '.@name')
add_mapping_annotation(properties.energies.BaseEnergy.name, OUTCAR_KEY, '.name')


# properties.forces.TotalForce
add_mapping_annotation(
    properties.forces.TotalForce.value,
    [XML_KEY, OUTCAR_KEY],
    '.forces',
    unit='eV/angstrom',
)


# TODO: check whether this section is k-dependent
# outputs.ElectronicEigenvalues
add_mapping_annotation(
    outputs.ElectronicEigenvalues.n_levels, [XML_KEY, XML2_KEY], '.n_levels'
)
add_mapping_annotation(
    outputs.ElectronicEigenvalues.value,
    [XML_KEY, XML2_KEY, OUTCAR_KEY],
    '.value',
    unit='eV',
)
add_mapping_annotation(
    outputs.ElectronicEigenvalues.occupation,
    [XML_KEY, XML2_KEY, OUTCAR_KEY],
    '.occupation',
)
add_mapping_annotation(
    outputs.ElectronicEigenvalues.spin_channel,
    [XML_KEY, XML2_KEY, OUTCAR_KEY],
    '.spin_channel',
)


# outputs.ElectronicBandGap
add_mapping_annotation(
    outputs.ElectronicBandGap.value,
    [XML_KEY, XML2_KEY, OUTCAR_KEY],
    '.value',
    unit='eV',
)
add_mapping_annotation(
    outputs.ElectronicBandGap.spin_channel,
    [XML_KEY, XML2_KEY, OUTCAR_KEY],
    '.spin_channel',
)


# variables.Energy2
add_mapping_annotation(
    variables.Energy2.points, [XML_KEY, XML2_KEY, DOSCAR_KEY], '.energies', unit='eV'
)
add_mapping_annotation(variables.Energy2.m_def, [XML_KEY, XML2_KEY], '.@')
add_mapping_annotation(variables.Energy2.m_def, DOSCAR_KEY, '@')


# outputs.ElectronicDensityOfStates
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.value, [XML_KEY, XML2_KEY], '.value', unit='1/eV'
)
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.spin_channel, [XML_KEY, XML2_KEY], '.spin_channel'
)
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.spin_channel, DOSCAR_KEY, '.spin'
)
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.energies_origin,
    [XML_KEY, XML2_KEY],
    '.energy_fermi',
    unit='eV',
)
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.energies_origin,
    DOSCAR_KEY,
    'e_fermi',
    unit='eV',
)
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.value, DOSCAR_KEY, '.dos', unit='1/eV'
)
add_mapping_annotation(
    outputs.ElectronicDensityOfStates.projected_dos, DOSCAR_KEY, '.projected'
)


try:
    m_package.__init_metainfo__()
except Exception:
    pass

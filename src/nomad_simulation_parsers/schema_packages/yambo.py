from nomad.metainfo import SchemaPackage
from nomad_simulations.schema_packages import (
    general,
    model_system,
    numerical_settings,
    outputs,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

OUT_KEY = 'yambo_out'
NETCDF_KEY = 'yambo_netcdf'

m_package = SchemaPackage()


# general.Program
add_mapping_annotation(general.Program.version, OUT_KEY, '.version')


# model_system.AtomsState
add_mapping_annotation(model_system.AtomsState.chemical_symbol, NETCDF_KEY, '.@')


# model_system.ModelSystem
add_mapping_annotation(
    model_system.ModelSystem.positions,
    NETCDF_KEY,
    ('get_positions', []),
    unit='bohr',
)
add_mapping_annotation(
    model_system.ModelSystem.lattice_vectors,
    NETCDF_KEY,
    ('get_lattice_vectors', []),
    unit='bohr',
)
add_mapping_annotation(model_system.AtomsState.m_def, NETCDF_KEY, ('get_labels', []))


# numerical_settings.KMesh
add_mapping_annotation(numerical_settings.KMesh.all_points, NETCDF_KEY, '.@')


# numerical_settings.KSpace
add_mapping_annotation(
    numerical_settings.KSpace.k_mesh, NETCDF_KEY, ('get_kpoints', [])
)


# model_method.ModelMethod
add_mapping_annotation(numerical_settings.KSpace.m_def, NETCDF_KEY, '.@')


# outputs.ElectronicEigenvalues
add_mapping_annotation(outputs.ElectronicEigenvalues.value, NETCDF_KEY, '.energies')
add_mapping_annotation(outputs.ElectronicEigenvalues.value, OUT_KEY, '.energies')


# outputs.ElectronicBandStructure
add_mapping_annotation(outputs.ElectronicBandStructure.value, NETCDF_KEY, '.energies')
add_mapping_annotation(outputs.ElectronicBandStructure.value, OUT_KEY, '.energies')
add_mapping_annotation(
    outputs.ElectronicBandStructure.highest_occupied,
    OUT_KEY,
    '.highest_occupied',
)


# outputs.ElectronicBandGap
add_mapping_annotation(outputs.ElectronicBandGap.value, OUT_KEY, '.value')
add_mapping_annotation(outputs.ElectronicBandGap.spin_channel, OUT_KEY, '.spin_channel')


# outputs.Outputs
add_mapping_annotation(
    outputs.Outputs.electronic_eigenvalues,
    NETCDF_KEY,
    ('get_eigenvalues', []),
    cache=True,
)
add_mapping_annotation(outputs.Outputs.electronic_eigenvalues, OUT_KEY, '.eigenvalues')
add_mapping_annotation(
    outputs.Outputs.electronic_band_structures,
    NETCDF_KEY,
    ('get_eigenvalues', []),
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_structures,
    OUT_KEY,
    '.eigenvalues',
)
add_mapping_annotation(
    outputs.Outputs.electronic_band_gaps,
    OUT_KEY,
    (
        'get_band_gaps',
        ['.valence_conduction', '.valence', '.conduction'],
    ),
)


# general.Simulation
add_mapping_annotation(
    general.Simulation.wall_start, OUT_KEY, ('get_wallstart', ['.date_start'])
)
add_mapping_annotation(general.Simulation.program, OUT_KEY, '.@')
add_mapping_annotation(general.Simulation.model_system, NETCDF_KEY, '.@')
add_mapping_annotation(general.Simulation.model_method, NETCDF_KEY, '.@')
add_mapping_annotation(general.Simulation.outputs, NETCDF_KEY, '.@')
add_mapping_annotation(
    general.Simulation.outputs,
    OUT_KEY,
    (
        'get_outputs',
        [
            '.core_variables_setup.energies_occupations',
            '.modules',
            '.transferred_momenta',
        ],
    ),
)


add_mapping_annotation(general.Simulation.m_def, OUT_KEY, '@')
add_mapping_annotation(general.Simulation.m_def, NETCDF_KEY, '@')


try:
    m_package.__init_metainfo__()
except Exception:
    # Metainfo initialization errors are intentionally ignored here to avoid
    # failing on import in environments where the NOMAD metainfo registry or
    # plugin infrastructure is not fully configured.
    pass

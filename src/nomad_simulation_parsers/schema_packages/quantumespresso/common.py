from nomad.metainfo import SchemaPackage
from nomad_simulations.schema_packages import (
    general,
    model_method,
    model_system,
    outputs,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation

m_package = SchemaPackage()

OUT_KEY = 'quantumespresso_out'
XML_KEY = 'quantumespresso_xml'

GIPAW_PROPERTIES_OUT_KEY = 'quantumespresso_gipaw_properties_out'
GIPAW_PROPERTIES_XML_KEY = 'quantumespresso_gipaw_properties_xml'
PWSCF_OUT_KEY = 'quantumespresso_pwscf_out'
PWSCF_XML_KEY = 'quantumespresso_pwscf_xml'

PWSCF_DOS_KEY = 'quantumespresso_pwscf_dos'
# necessary for mapping reference energy for dos
PWSCF_DOS_OUT_KEY = 'quantumespresso_pwscf_dos_out'


# general.Program
add_mapping_annotation(
    general.Program.version, OUT_KEY, ('get_version', ['.program_name_version'])
)
add_mapping_annotation(general.Program.version, XML_KEY, '.creator."@VERSION"')
add_mapping_annotation(
    general.Program.datetime, OUT_KEY, ('get_datetime', ['.start_date_time'])
)
add_mapping_annotation(
    general.Program.datetime,
    XML_KEY,
    ('get_datetime', ['.created."@DATE"', '.created."@TIME"']),
)


# model_method.DFT
add_mapping_annotation(model_method.DFT.xc, [OUT_KEY, XML_KEY], '.@')
add_mapping_annotation(model_method.DFT.m_def, OUT_KEY, '.header')
add_mapping_annotation(model_method.DFT.m_def, XML_KEY, '.input')


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.functional_key,
    OUT_KEY,
    ('get_functional_key', ['.xc_functional']),
)
add_mapping_annotation(
    model_method.XCFunctional.functional_key, XML_KEY, '.dft.functional'
)


# model_system.AtomState
add_mapping_annotation(model_system.AtomState.chemical_symbol, OUT_KEY, '.@')
add_mapping_annotation(model_system.AtomState.chemical_symbol, XML_KEY, '."@name"')
add_mapping_annotation(
    model_system.AtomState.m_def,
    OUT_KEY,
    (
        'get_topology_value',
        ['.structure'],
        dict(key='labels_positions.labels', units=''),
    ),
)
add_mapping_annotation(
    model_system.AtomState.m_def,
    XML_KEY,
    '.structure.atomic_structure.atomic_positions.atom',
)


# model_system.SystemDefinition
add_mapping_annotation(
    model_system.SystemDefinition.periodic_boundary_conditions,
    OUT_KEY,
    ('get_periodic_boundary_conditions', ['.structure']),
)
add_mapping_annotation(
    model_system.SystemDefinition.periodic_boundary_conditions,
    XML_KEY,
    ('get_periodic_boundary_conditions', ['.structure.atomic_structure.cell']),
)
add_mapping_annotation(
    model_system.SystemDefinition.representative_configuration_index,
    [OUT_KEY, XML_KEY],
    '.representative_configuration_index',
)


# model_system.Configuration
add_mapping_annotation(
    model_system.Configuration.lattice_vectors,
    OUT_KEY,
    ('get_value', ['.@'], dict(key='simulation_cell')),
)
add_mapping_annotation(
    model_system.Configuration.lattice_vectors,
    XML_KEY,
    ('apply_unit', ['.atomic_structure.cell.[a1, a2, a3]'], dict(name='length')),
)
add_mapping_annotation(
    model_system.Configuration.positions,
    OUT_KEY,
    ('get_value', ['.@'], dict(key='labels_positions.positions')),
)
add_mapping_annotation(
    model_system.Configuration.positions,
    XML_KEY,
    (
        'apply_unit',
        ['.atomic_structure.atomic_positions.atom[].__value'],
        dict(name='length'),
    ),
)
add_mapping_annotation(
    model_system.Configuration.system_definition_index, OUT_KEY, '.@ && `0`'
)
add_mapping_annotation(
    model_system.Configuration.system_definition_index,
    XML_KEY,
    '.system_definition_index',
)


# model_system.ModelSystem
add_mapping_annotation(
    model_system.ModelSystem.system_definitions,
    [OUT_KEY, XML_KEY],
    ('get_system_definitions', ['.@']),
)
add_mapping_annotation(
    model_system.ModelSystem.configurations,
    [OUT_KEY, XML_KEY],
    ('get_configurations', ['.@']),
    cache=True,
)
add_mapping_annotation(
    model_system.ModelSystem.representative_configuration_index,
    [OUT_KEY, XML_KEY],
    ('get_representative_configuration_index', ['.@']),
)


# outputs.TotalEnergy
add_mapping_annotation(
    outputs.TotalEnergy.value, OUT_KEY, '.value || .energy_total', unit='rydberg'
)
add_mapping_annotation(outputs.TotalEnergy.value, XML_KEY, '.value || .etot')
add_mapping_annotation(
    outputs.TotalEnergy.contributions,
    [OUT_KEY, XML_KEY],
    ('get_energy_contributions', ['.@']),
)
add_mapping_annotation(outputs.TotalEnergy.name, XML_KEY, '.name')


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_energies, OUT_KEY, '.energies')
add_mapping_annotation(outputs.Outputs.total_energies, XML_KEY, '.total_energy')
add_mapping_annotation(
    outputs.Outputs.model_system_ref_index, [OUT_KEY, XML_KEY], '.frame_index'
)


# general.Simulation
add_mapping_annotation(general.Simulation.program, OUT_KEY, '.header')
add_mapping_annotation(general.Simulation.program, XML_KEY, '.general_info')
add_mapping_annotation(general.Simulation.model_system, [OUT_KEY, XML_KEY], '@')
add_mapping_annotation(
    general.Simulation.outputs,
    [OUT_KEY, XML_KEY],
    ('get_configurations', ['.@']),
    cache=True,
)


add_mapping_annotation(general.Simulation.m_def, [OUT_KEY, XML_KEY, PWSCF_DOS_KEY], '@')


try:
    m_package.__init_metainfo__()
except Exception:
    pass

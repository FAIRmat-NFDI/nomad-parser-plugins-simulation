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
add_mapping_annotation(model_method.DFT.xc, OUT_KEY, '.@')
add_mapping_annotation(model_method.DFT.xc, XML_KEY, '.@')


# model_method.XCFunctional
add_mapping_annotation(
    model_method.XCFunctional.functional_key,
    OUT_KEY,
    ('get_functional_key', ['.xc_functional']),
)
add_mapping_annotation(
    model_method.XCFunctional.functional_key, XML_KEY, '.dft.functional'
)


# model_system.AtomsState
add_mapping_annotation(model_system.AtomsState.chemical_symbol, OUT_KEY, '.@')
add_mapping_annotation(model_system.AtomsState.chemical_symbol, XML_KEY, '."@name"')


# model_system.Representation
add_mapping_annotation(
    model_system.Representation.lattice_vectors,
    OUT_KEY,
    ('get_value', ['.@'], dict(key='simulation_cell')),
)
add_mapping_annotation(
    model_system.Representation.lattice_vectors,
    XML_KEY,
    ('apply_unit', ['.__value'], dict(name='length')),
)
add_mapping_annotation(
    model_system.Representation.periodic_boundary_conditions,
    OUT_KEY,
    ('get_periodic_boundary_conditions', ['.@']),
)
add_mapping_annotation(
    model_system.Representation.periodic_boundary_conditions,
    XML_KEY,
    ('get_periodic_boundary_conditions', ['.atomic_structure.cell']),
)


# model_system.ModelSystem
add_mapping_annotation(
    model_system.ModelSystem.positions,
    OUT_KEY,
    ('get_value', ['.@'], dict(key='labels_positions.positions')),
)
add_mapping_annotation(
    model_system.ModelSystem.positions,
    XML_KEY,
    (
        'apply_unit',
        ['.atomic_structure.atomic_positions.atom[].__value'],
        dict(name='length'),
    ),
)
add_mapping_annotation(
    model_system.AtomsState.m_def,
    OUT_KEY,
    (
        'get_topology_value',
        ['.@'],
        dict(key='labels_positions.labels', units=''),
    ),
)
add_mapping_annotation(
    model_system.Representation.m_def,
    OUT_KEY,
    ('get_value', ['.@'], dict(key='simulation_cell')),
)
add_mapping_annotation(
    model_system.Representation.m_def, XML_KEY, '.atomic_structure.cell'
)


# outputs.TotalEnergy
add_mapping_annotation(
    outputs.TotalEnergy.value, OUT_KEY, '.value || .energy_total', unit='rydberg'
)
add_mapping_annotation(outputs.TotalEnergy.value, XML_KEY, '.value || .etot')
add_mapping_annotation(
    outputs.TotalEnergy.contributions,
    OUT_KEY,
    ('get_energy_contributions', ['.@']),
)
add_mapping_annotation(
    outputs.TotalEnergy.contributions,
    XML_KEY,
    ('get_energy_contributions', ['.@']),
)
add_mapping_annotation(outputs.TotalEnergy.name, XML_KEY, '.name')


# outputs.Outputs
add_mapping_annotation(outputs.Outputs.total_energies, OUT_KEY, '.energies')
add_mapping_annotation(outputs.Outputs.total_energies, XML_KEY, '.total_energy')


# general.Simulation
add_mapping_annotation(general.Simulation.program, OUT_KEY, '.header')
add_mapping_annotation(general.Simulation.program, XML_KEY, '.general_info')
add_mapping_annotation(model_method.DFT.m_def, OUT_KEY, '.header')
add_mapping_annotation(model_method.DFT.m_def, XML_KEY, '.input')
add_mapping_annotation(
    general.Simulation.model_system,
    OUT_KEY,
    ('get_configurations', ['.@']),
    cache=True,
)
add_mapping_annotation(
    general.Simulation.model_system,
    XML_KEY,
    ('get_configurations', ['.@']),
    cache=True,
)
add_mapping_annotation(
    general.Simulation.outputs,
    OUT_KEY,
    ('get_configurations', ['.@']),
    cache=True,
)
add_mapping_annotation(
    general.Simulation.outputs,
    XML_KEY,
    ('get_configurations', ['.@']),
    cache=True,
)


add_mapping_annotation(general.Simulation.m_def, OUT_KEY, '@')
add_mapping_annotation(general.Simulation.m_def, XML_KEY, '@')
add_mapping_annotation(general.Simulation.m_def, PWSCF_DOS_KEY, '@')


try:
    m_package.__init_metainfo__()
except Exception:
    pass

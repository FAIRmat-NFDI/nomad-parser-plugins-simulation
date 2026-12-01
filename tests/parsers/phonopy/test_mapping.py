from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import phonopy
import pytest
from nomad.datamodel import EntryArchive
from nomad.units import ureg
from nomad_file_parser.mapping_parser import MetainfoParser
from phonopy.physical_units import get_physical_units
from phonopy.structure.atoms import PhonopyAtoms

from nomad_simulation_parsers.parsers.phonopy import parser as parser_module
from nomad_simulation_parsers.parsers.phonopy.parser import (
    PhonopyArchiveWriter,
    PhonopyYamlParser,
)
from nomad_simulation_parsers.schema_packages.phonopy import (
    PHONOPY_KEY,
    PhonopySimulation,
)


@pytest.fixture
def source_parser():
    unitcell = SimpleNamespace(
        cell=np.eye(3) * 2,
        positions=np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]]),
        symbols=['Si', 'Si'],
    )
    supercell = SimpleNamespace(
        cell=np.eye(3) * 4,
        positions=np.zeros((2, 3)),
        symbols=['Si', 'Si'],
    )
    phonopy_obj = SimpleNamespace(
        unitcell=unitcell,
        supercell=supercell,
        supercell_matrix=np.diag([2, 2, 2]),
        displacements=np.array([[[0.01, 0.0, 0.0], [0.0, 0.0, 0.0]]]),
        symmetry=SimpleNamespace(tolerance=1e-5),
        calculator='vasp',
        nac_params=None,
        force_constants=np.ones((2, 2, 3, 3)),
    )
    parser = PhonopyYamlParser(data_object=phonopy_obj)
    parser._phonon_properties = SimpleNamespace(
        mesh=[2, 2, 2],
        frequencies=np.array([-1.0, 0.0, 1.0]),
        phonopy_obj=SimpleNamespace(unitcell=[None] * 2, supercell=[None] * 2),
        get_bandstructure=lambda: (None, None, None),
        get_dos=lambda: (np.array([0.0, 1.0]), np.array([1.0, 1.0])),
        get_thermodynamical_properties=lambda: (
            np.array([300.0]),
            np.array([2.0]),
            None,
            np.array([3.0]),
        ),
    )
    return parser


@pytest.mark.unit
class TestPhonopyYamlMapping:
    def test_maps_program_systems_and_method(self, source_parser):
        assert source_parser.get_program() == {
            'name': 'Phonopy',
            'version': phonopy.__version__,
        }

        systems = source_parser.get_model_system()
        assert len(systems) == 2
        assert [
            state['chemical_symbol'] for state in systems[0]['particle_states']
        ] == [
            'Si',
            'Si',
        ]
        np.testing.assert_allclose(
            systems[0]['positions'].to('angstrom').magnitude,
            [[0, 0, 0], [1, 1, 1]],
        )
        np.testing.assert_allclose(
            systems[1]['representations'][0]['lattice_vectors']
            .to('angstrom')
            .magnitude,
            np.eye(3) * 4,
        )
        np.testing.assert_array_equal(
            systems[1]['representations'][0]['supercell_matrix'],
            np.diag([2, 2, 2]),
        )
        assert systems[0]['representations'][0]['periodic_boundary_conditions'] == [
            True,
            True,
            True,
        ]

        method = source_parser.get_model_method()[0]
        assert method['name'] == 'harmonic lattice dynamics'
        assert method['type'] == 'finite displacement'
        assert method['force_calculator'] == 'vasp'
        assert method['with_non_analytic_correction'] is False
        assert method['displacement'].to('angstrom').magnitude == pytest.approx(0.01)
        assert method['symmetry_tolerance'].to('angstrom').magnitude == pytest.approx(
            1e-5
        )
        assert method['mesh_density'].to(
            '1 / angstrom ** 3'
        ).magnitude == pytest.approx(1.0)

    def test_maps_force_constants_and_calculated_outputs(self, source_parser):
        properties = source_parser._phonon_properties
        properties.get_bandstructure = lambda: (
            np.array([[[1.0, 2.0]]]),
            np.array([[[0.0, 0.0, 0.0]]]),
            [['Γ', 'X']],
        )
        properties.get_dos = lambda: (
            np.array([1.0, 2.0]),
            np.array([3.0, 4.0]),
        )
        properties.get_thermodynamical_properties = lambda: (
            np.array([100.0, 300.0]),
            np.array([2.0, 4.0]),
            None,
            np.array([3.0, 5.0]),
        )
        joules_per_thz = (get_physical_units().THzToEv * ureg.eV).to('joule').magnitude
        joules_per_ev = (1 * ureg.eV).to('joule').magnitude

        force_constants = source_parser.get_force_constants()[0]['value']
        np.testing.assert_allclose(
            force_constants.to('eV / angstrom ** 2').magnitude,
            np.ones((2, 2, 3, 3)),
        )
        band_data = source_parser.get_phonon_band_structure()
        bands = band_data['band_structure']
        assert bands['n_bands'] == 2
        np.testing.assert_allclose(
            bands['value'].to('hertz').magnitude,
            [[1e12, 2e12]],
        )
        np.testing.assert_allclose(band_data['qpoints'], [[0, 0, 0]])
        dos = source_parser.get_phonon_dos()[0]
        np.testing.assert_allclose(
            dos['value'].to('1 / joule').magnitude,
            np.array([3, 4]) / joules_per_thz,
        )
        np.testing.assert_allclose(
            dos['frequencies']['points'].to('joule').magnitude,
            np.array([1, 2]) * joules_per_thz,
        )
        thermal = source_parser.get_vibrational_thermodynamics()
        np.testing.assert_allclose(
            thermal['vibrational_free_energies'][0]['value'].to('joule').magnitude,
            np.array([2, 4]) / 2 * joules_per_ev,
        )
        np.testing.assert_allclose(
            thermal['vibrational_heat_capacities'][0]['value']
            .to('joule / kelvin')
            .magnitude,
            np.array([3, 5]) * joules_per_ev,
        )
        np.testing.assert_allclose(
            thermal['vibrational_free_energies'][0]['temperatures']['points']
            .to('kelvin')
            .magnitude,
            [100, 300],
        )
        assert source_parser.get_vibrational_thermodynamics() is thermal
        assert source_parser.get_imaginary_frequencies() == 1

    def test_converts_calculator_native_force_constants(self, source_parser):
        source_parser.data_object.calculator = 'cp2k'

        force_constants = source_parser.get_force_constants()[0]['value']

        np.testing.assert_allclose(
            force_constants.to('eV / angstrom ** 2').magnitude,
            np.ones((2, 2, 3, 3)) * 51.422090462576755,
        )

    def test_annotations_convert_to_phonopy_simulation(self, source_parser):
        source_parser._phonon_properties.get_bandstructure = Mock(
            return_value=(
                np.array([[[1.0, -2.0]], [[3.0, 4.0]]]),
                np.array([[[0.0, 0.0, 0.0]], [[0.5, 0.0, 0.0]]]),
                [['Γ', 'X'], ['X', 'L']],
            )
        )
        target = MetainfoParser(data_object=PhonopySimulation())
        target.annotation_key = PHONOPY_KEY

        source_parser.convert(target)

        simulation = target.data_object
        assert simulation.program.name == 'Phonopy'
        assert len(simulation.model_system) == 2
        assert len(simulation.model_method) == 1
        assert simulation.model_method[0].name == 'harmonic lattice dynamics'
        assert simulation.model_method[0].displacement.to('angstrom').magnitude == (
            pytest.approx(0.01)
        )
        assert len(simulation.outputs) == 1
        assert 'force_constants' not in simulation.outputs[0].m_def.all_sub_sections
        assert (
            'phonon_band_structures' not in simulation.outputs[0].m_def.all_sub_sections
        )
        assert 'phonon_dos' not in simulation.outputs[0].m_def.all_sub_sections
        assert (
            'vibrational_heat_capacities'
            not in simulation.outputs[0].m_def.all_sub_sections
        )
        assert (
            'vibrational_free_energies'
            not in simulation.outputs[0].m_def.all_sub_sections
        )
        assert (
            'n_imaginary_frequencies' not in simulation.outputs[0].m_def.all_quantities
        )
        archive = EntryArchive()
        PhonopyArchiveWriter.write_simulation(source_parser, archive)
        workflow = archive.workflow2
        source_parser._phonon_properties.get_bandstructure.assert_called_once_with()
        assert workflow.approach == 'finite_differences'
        assert workflow.method.program.name == 'Phonopy'
        assert workflow.method.finite_differences_method.force_calculator.name == 'vasp'
        np.testing.assert_array_equal(
            workflow.method.finite_differences_method.supercell.supercell_matrix,
            np.diag([2, 2, 2]),
        )
        assert workflow.method.n_qpoints == 2
        np.testing.assert_allclose(workflow.method.qpoints, [[0, 0, 0], [0.5, 0, 0]])
        np.testing.assert_allclose(
            workflow.results.band_structure.value.magnitude,
            [[1e12, -2e12], [3e12, 4e12]],
        )
        force_constants = workflow.results.interatomic_force_constants.value
        np.testing.assert_allclose(
            force_constants.to('eV / angstrom ** 2').magnitude, np.ones((2, 2, 3, 3))
        )
        heat_capacity = workflow.results.heat_capacity
        np.testing.assert_allclose(
            heat_capacity.temperatures.points.to('kelvin').magnitude, [300]
        )
        np.testing.assert_allclose(heat_capacity.value.to('eV / kelvin').magnitude, [3])
        assert workflow.results.density_of_states.frequencies.points.size == 2

    def test_workflow_without_band_path(self, source_parser):
        archive = EntryArchive()
        PhonopyArchiveWriter.write_simulation(source_parser, archive)
        workflow = archive.workflow2
        assert workflow.method.qpoints is None
        assert workflow.results.band_structure is None
        assert workflow.method.program.name == 'Phonopy'
        assert workflow.results.heat_capacity.value is not None
        assert workflow.results.n_imaginary_frequencies == 1
        free_energy = workflow.results.vibrational_free_energies[0]
        assert free_energy.value.to('eV').magnitude == pytest.approx([1.0])
        assert free_energy.temperatures.points.to('kelvin').magnitude == pytest.approx(
            [300.0]
        )


@pytest.mark.unit
def test_mapping_writer_write_accepts_phonopy_object(source_parser, monkeypatch):
    phonopy_obj = phonopy.Phonopy(
        PhonopyAtoms(symbols=['Si'], cell=np.eye(3) * 2, scaled_positions=[[0, 0, 0]]),
        np.eye(3, dtype=int),
        calculator='vasp',
    )
    phonopy_obj.generate_displacements(distance=0.01)
    phonopy_obj.force_constants = np.ones((1, 1, 3, 3))
    properties = source_parser._phonon_properties
    properties.phonopy_obj = phonopy_obj
    monkeypatch.setattr(parser_module, 'PhononProperties', lambda *_: properties)
    archive = EntryArchive()

    PhonopyArchiveWriter().write(phonopy_obj, archive)

    assert archive.data.program.name == 'Phonopy'
    assert len(archive.data.model_system) == 2
    assert len(archive.data.model_method) == 1
    assert 'force_constants' not in archive.data.outputs[0].m_to_dict()
    assert archive.workflow2.m_def.name == 'Phonon'
    assert len(archive.workflow2.tasks) == 1
    assert archive.m_validate() == ([], [])

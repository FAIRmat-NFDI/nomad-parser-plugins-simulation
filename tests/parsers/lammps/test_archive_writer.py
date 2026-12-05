import pytest
from nomad_simulations.schema_packages.general import Simulation
from nomad_simulations.schema_packages.model_system import ModelSystem

from nomad_simulation_parsers.parsers.lammps.parser import LammpsArchiveWriter
from tests.parsers.common import approx


@pytest.mark.unit
class TestLammpsArchiveWriter:
    def test_archive_writer_converts_values_to_log_units(self):
        writer = LammpsArchiveWriter()
        writer._log_parser._units = {'distance': 1, 'energy': 1}

        assert writer.apply_unit(2, 'distance') == approx(2)
        assert writer.apply_unit(3, 'energy') == approx(3)

    @pytest.mark.parametrize('selected', [None, 0])
    def test_hierarchy_uses_the_shared_selection_convention(
        self, monkeypatch, selected
    ):
        writer = LammpsArchiveWriter()
        arrays = {
            'moltypes': ['water'],
            'molnums': [0],
            'resids': [0],
            'resnames': ['water'],
            'elements': ['O'],
            'types': ['O'],
        }
        monkeypatch.setattr(
            writer._mdanalysistraj_parser, 'get', lambda key, default=None: arrays
        )
        simulation = Simulation(
            model_system=[
                ModelSystem(is_representative=selected == 0),
                ModelSystem(),
            ]
        )
        writer._parse_molecular_hierarchy(simulation)
        expected = 1 if selected is None else selected
        assert simulation.model_system[expected].sub_systems
        assert not simulation.model_system[1 - expected].sub_systems

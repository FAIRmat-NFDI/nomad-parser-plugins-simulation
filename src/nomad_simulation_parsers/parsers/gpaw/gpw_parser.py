from typing import Any

import ase
import numpy as np
import pint
from ase.io.ulm import Reader
from nomad.units import ureg
from nomad_file_parser import DataTextParser, FileParser, TarParser, XMLParser


def _require_info(info: dict[str, Any] | None) -> dict[str, Any]:
    if info is None:
        raise ValueError('GPAW archive is missing info.xml')
    return info


class GPWTarParser(TarParser):
    def __init__(self) -> None:
        super().__init__()
        self._version_map = {6: '1.1.0', 5: '0.11.0', 3: '0.10.0'}
        self._info_map = {
            'energy_total': 'Epot',
            'energy_XC': 'Exc',
            'electronic_kinetic_energy': 'Ekin',
            'energy_correction_entropy': 'S',
            'atom_forces_free': 'CartesianForce',
            'atom_positions': 'CartesianPositions',
            'occupation': 'OccupationNumbers',
            'kpoints': 'IBZKPoints',
        }

    def reset(self) -> None:
        super().reset()
        self._info: dict[str, Any] | None = None

    @property
    def info(self) -> dict[str, Any] | None:
        if self._info is None:
            self._info = dict()
            xml_file = self.get('info.xml', None)
            if xml_file is None:
                return None
            self.xml_file = xml_file
            xml_parser = XMLParser(xml_file, logger=self.logger)

            def convert(val):
                if isinstance(val, list):
                    return [convert(v) for v in val]
                try:
                    if val in ['True', 'False']:
                        return val == 'True'
                    else:
                        val = float(val)
                        if val % 1.0 == 0.0:
                            val = int(val)
                        return val
                except Exception:
                    return val

            # parameters
            self._info['parameter'] = {
                'lengthunit': 'angstrom',
                'energyunit': 'eV',
                'timeunit': 'femtosecond',
            }
            self._info['parameter'].update(
                {
                    p['name'].lower(): convert(p['value'])
                    for p in xml_parser.get('parameter/', [])
                }
            )

            # array shapes, types, dimensions
            self._info['array'] = dict()
            dimension = dict()
            for arr in xml_parser.root.findall('./array'):
                name = arr.attrib.get('name', None)
                dtype = arr.attrib.get('type', None)
                if name is None or dtype is None:
                    continue
                shape = []
                for dim in arr.findall('./dimension'):
                    length = int(dim.attrib.get('length', 0))
                    shape.append(length)
                    dimension[dim.attrib.get('name')] = length
                self._info['array'][name.lower()] = dict(dtype=dtype, shape=shape)
            self._info['array_dimension'] = dimension

            self._info['bytesswap'] = (
                xml_parser.root.attrib['endianness'] == 'little'
            ) != np.little_endian

            xml_parser.close()

        return self._info or None

    def get_parameter(self, key: str, unit=None) -> Any:
        key = self._info_map.get(key, key)
        return _require_info(self.info)['parameter'].get(key.lower(), None)

    def get_array(self, key: str, unit=None) -> np.ndarray | None:
        key = self._info_map.get(key, key)
        file_object = self.get(key)
        if file_object is None:
            return None

        key = key.lower()
        info = _require_info(self.info)
        shape = info['array'].get(key, {}).get('shape', None)
        dtype = info['array'].get(key, {}).get('dtype', None)
        dtype = np.dtype({'int': 'int32'}.get(dtype, dtype))
        size = np.prod(shape) * dtype.itemsize

        file_object.seek(0)
        parser = DataTextParser(
            mainfile_contents=file_object.read(size), logger=self.logger, dtype=dtype
        )
        if parser.data is None:
            return None

        array = parser.data
        if info['bytesswap']:
            array = array.byteswap()
        if dtype == np.int32:
            array = np.asarray(array, int)
        array.shape = shape
        return array

    def get_array_dimension(self, key: str) -> int | list[int | None] | None:
        dimensions = _require_info(self.info)['array_dimension']
        if key == 'ngpts':
            return [dimensions.get(f'ngpts{axis}') for axis in ('x', 'y', 'z')]
        return dimensions.get(key)

    def get_program_version(self) -> str:
        return self._version_map.get(self.get_parameter('version'), '0.9.0')

    def get_smearing_width(self) -> float:
        return self.get_parameter('fermiwidth')


class GPW2FileParser(FileParser):
    def reset(self):
        super().reset()
        self._info = None

    @property
    def ulm(self):
        if self._file_handler is None:
            try:
                self._file_handler = Reader(self.mainfile)
            except Exception:
                pass
        return self._file_handler

    @property
    def info(self):
        if self._info is None:
            self._info = dict()
            self._info['parameter'] = {
                'mode': 'fd',
                'xc': 'LDA',
                'occupations': None,
                'poissonsolver': None,
                'h': None,
                'gpts': None,
                'kpts': [(0.0, 0.0, 0.0)],
                'nbands': None,
                'charge': 0,
                'setups': {},
                'basis': {},
                'spinpol': None,
                'fixdensity': False,
                'filter': None,
                'mixer': None,
                'eigensolver': None,
                'background_charge': None,
                'external': None,
                'random': False,
                'hund': False,
                'maxiter': 333,
                'idiotproof': True,
                'symmetry': {
                    'point_group': True,
                    'time_reversal': True,
                    'symmorphic': True,
                    'tolerance': 1e-7,
                },
                'convergence': {
                    'energy': 0.0005,
                    'density': 1.0e-4,
                    'eigenstates': 4.0e-8,
                    'bands': 'occupied',
                    'forces': np.inf,
                },
                'dtype': None,
                'width': None,
                'verbose': 0,
                'lengthunit': 'angstrom',
                'energyunit': 'eV',
                'timeunit': 'femtosecond',
            }
            if self.ulm is not None:
                try:
                    parameters = self.ulm.parameters.asdict()
                    if parameters:
                        self._info['parameter'].update(parameters)
                except Exception:
                    pass

        mode = self._info['parameter'].get('mode')
        self._info.update(
            {
                'planewavecutoff': mode.get('ecut') if isinstance(mode, dict) else None,
                'basisset': self._info['parameter'].get('basis'),
                'energyerror': self._info['parameter']
                .get('convergence', {})
                .get('energy', None),
                'xcfunctional': self._info['parameter'].get('xc'),
            }
        )

        for key, f in {
            'energy_total': lambda: self.ulm.hamiltonian.e_total_extrapolated,
            'energy_free': lambda: self.ulm.hamiltonian.e_total_free,
            'energy_XC': lambda: self.ulm.hamiltonian.e_xc,
            'electronic_kinetic_energy': lambda: self.ulm.hamiltonian.e_kinetic,
            'energy_correction_entropy': lambda: self.ulm.hamiltonian.e_entropy,
            'fermilevel': lambda: self.ulm.occupations.fermilevel,
            'split': lambda: self.ulm.occupations.split,
            'converged': lambda: self.ulm.scf.converged,
        }.items():
            try:
                self._info[key] = f()
            except Exception:
                pass

        return self._info

    def get_parameter(self, key: str) -> Any:
        return self.info.get(key, self.info['parameter'].get(key))

    def _get_band_paths(self) -> list[dict] | None:
        """Normalize ULM band-path payloads to a list of plain dicts."""
        paths = getattr(getattr(self.ulm, 'wave_functions', None), 'band_paths', None)
        if paths is None:
            return None
        if hasattr(paths, 'asdict'):
            paths = paths.asdict()
        if hasattr(paths, 'get'):
            paths = paths.get('band_paths', [paths])
        return [path.asdict() if hasattr(path, 'asdict') else path for path in paths]

    def get_array(self, key: str) -> np.ndarray | None:
        if self.ulm is None:
            return None
        values = {
            'unitcell': lambda: self.ulm.atoms.cell,
            'atomicnumbers': lambda: self.ulm.atoms.numbers,
            'atom_positions': lambda: self.ulm.atoms.positions,
            'boundaryconditions': lambda: self.ulm.atoms.pbc,
            # Accept both key variants used in parser code and source metadata.
            'boundary_conditions': lambda: self.ulm.atoms.pbc,
            'momenta': lambda: self.ulm.atoms.momenta,
            'atom_forces_free_raw': lambda: self.ulm.results.forces,
            'magneticmoments': lambda: self.ulm.results.magmoms,
            'eigenvalues': lambda: self.ulm.wave_functions.eigenvalues,
            'occupation': lambda: self.ulm.wave_functions.occupations,
            # TODO no koints data in ulm?
            'kpoints': lambda: self.ulm.IBZKPoints,
            'density': lambda: self.ulm.density.density,
            'potential_effective': lambda: self.ulm.hamiltonian.potential,
            # Not all GPAW files provide band path data (e.g., nowfs snapshots).
            'band_paths': self._get_band_paths,
        }
        try:
            if key in values:
                val = values.get(key)
                if callable(val):
                    val = val()
                if val is not None and hasattr(val, 'asdict'):
                    val = val.asdict()
            else:
                val = self.ulm.asdict().get(key, None)
        except Exception:
            val = None
        return val

    def get_array_dimension(self, key: str) -> list[int]:
        if key == 'ngpts':
            val = self.ulm.density.density.shape
        else:
            val = self.ulm.asdict().get(key, None)
        return val

    def get_program_version(self) -> str:
        return self.ulm.gpaw_version

    def get_smearing_width(self) -> float:
        if self.get_parameter('occupations') is None:
            return 0.0 if tuple(self.get_parameter('kpts')) == (1, 1, 1) else 0.1
        else:
            return self.get_parameter('occupations').get('width')

    def parse(self, quantity_key: str | None = None, **kwargs) -> None:
        pass


class GPWFileParser(FileParser):
    _units_map: dict[str, pint.Unit] = {
        'ev': ureg.eV,
        'hartree': ureg.hartree,
        'angstrom': ureg.angstrom,
        'bohr': ureg.bohr,
        'femtosecond': ureg.fs,
    }
    parser: GPWTarParser | GPW2FileParser = GPWTarParser()

    def apply_unit(
        self, val: np.ndarray | float | None, unit: str
    ) -> pint.Quantity | None:
        if val is None:
            return None

        p_unit = _require_info(self.parser.info)['parameter'].get(unit, '').lower()
        resolved_unit = self._units_map.get(p_unit)
        if resolved_unit is None:  # run only when the alias lookup misses
            resolved_unit = ureg.Unit(p_unit or unit)
        return val * resolved_unit

    def get_mode(self) -> str:
        mode = self.parser.get_parameter('mode')
        if isinstance(mode, dict):
            mode = mode.get('name')
        return mode

    def parse(self, quantity_key: str | None = None, **kwargs) -> None:
        self.parser = GPWTarParser()
        self.parser.mainfile = self.mainfile
        if self.parser.mainfile_obj is None:
            self.parser = GPW2FileParser()
            self.parser.mainfile = self.mainfile

        self._results = {'program_version': self.parser.get_program_version()}
        self._results['unitcell'] = self.apply_unit(
            self.parser.get_array('unitcell'), 'lengthunit'
        )
        self._results['atom_positions'] = self.apply_unit(
            self.parser.get_array('atom_positions'), 'lengthunit'
        )
        atomic_numbers = self.parser.get_array('atomicnumbers')
        self._results['labels'] = (
            [ase.data.chemical_symbols[z] for z in atomic_numbers]
            if atomic_numbers is not None
            else []
        )

        pbc = np.ones(3, bool) if self.get_mode() == 'pw' else np.zeros(3, bool)
        if self.parser.get_array('boundary_conditions') is not None:
            bc = np.array(self.parser.get_array('boundary_conditions'), bool)
            bc.shape = [bc.size]
            pbc[: bc.size] = bc
        self._results['boundary_conditions'] = pbc
        # GPAW records the standard functional name (e.g. 'PBE', 'revPBE');
        # the schema expands it into LibXC components and derives `jacobs_ladder`.
        self._results['xcfunctional'] = self.parser.get_parameter('xcfunctional')

from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    pass

import re

import numpy as np
from nomad.units import ureg
from nomad_file_parser import ArchiveWriter, Quantity, TextParser
from nomad_file_parser.mapping_parser import MetainfoParser, Path
from nomad_file_parser.mapping_parser import TextParser as MappingTextParser
from nomad_simulations.schema_packages.general import Program, Simulation
from nomad_simulations.schema_packages.workflow import (
    GeometryOptimization,
    MolecularDynamics,
    SinglePoint,
)
from nomad_simulations.schema_packages.workflow.general import (
    EnergyConvergenceTarget,
    ForceConvergenceTarget,
)
from nomad_simulations.schema_packages.workflow.geometry_optimization import (
    GeometryOptimizationMethod,
)
from nomad_simulations.schema_packages.workflow.single_point import SinglePointMethod

from nomad_simulation_parsers.parsers.utils.archive import require_archive_inputs
from nomad_simulation_parsers.parsers.utils.general import (
    calculate_band_gap_from_occupations,
    write_parsed_blocks,
)
from nomad_simulation_parsers.schema_packages import vasp

from .chgcar_parser import CHGCARParser
from .common import functional_key_from_params, source_records
from .doscar_parser import DOSCARParser

RE_N = r'[\n\r]'


def get_key_values(val_in: str) -> dict[str, Any]:
    val = [v for v in val_in.split('\n') if '=' in v]
    data = {}
    pattern = re.compile(r'([A-Z_]+)\s*=\s*(\.?[a-zA-Z]*[\d\-\.\+\sE]*\.?)')

    def convert(v):
        if isinstance(v, list):
            v = [convert(vi) for vi in v]
        elif isinstance(v, str):
            try:
                v = float(v) if '.' in v else int(v)
            except Exception:
                pass
        else:
            pass
        return v

    for v in val:
        res = pattern.findall(v)
        for resi in res:
            vi = resi[1].split()
            vi = vi[0] if len(vi) == 1 else vi
            if isinstance(vi, str):
                vi = vi.strip()
                vi_upper = vi.upper()
                if vi_upper in ['T', '.TRUE.', 'TRUE']:
                    vi = True
                elif vi_upper in ['F', '.FALSE.', 'FALSE']:
                    vi = False
            data[resi[0]] = convert(vi)
    return data


class VASPMetainfoParser(MetainfoParser):
    pass


class OutcarTextParser(TextParser):
    def __init__(self):
        self._chemical_symbols = None

        super().__init__(None)

    def init_quantities(self):
        def str_to_array(val_in):
            val = [
                re.findall(r'(\-?\d+\.[\dEe]+)', v)
                for v in val_in.strip().split('\n')
                if '--' not in v
            ]
            return [
                np.array([v[0:3] for v in val], float),
                np.array([v[3:6] for v in val], float),
            ]

        def str_to_stress(val_in):
            val = [float(v) for v in val_in.strip().split()]
            stress = np.zeros((3, 3))
            stress[0][0] = val[0]
            stress[1][1] = val[1]
            stress[2][2] = val[2]
            stress[0][1] = stress[1][0] = val[3]
            stress[1][2] = stress[2][1] = val[4]
            stress[0][2] = stress[2][0] = val[5]
            return stress

        def str_to_header(val_in):
            (
                version,
                build_date,
                build_type,
                platform,
                date,
                time,
                parallel,
            ) = val_in.split()
            parallel = 'parallel' if parallel == 'running' else parallel
            subversion = ' '.join([build_date, build_type, parallel])
            date = date.replace('.', ' ')
            return dict(
                version=version,
                subversion=subversion,
                platform=platform,
                date=date,
                time=time,
            )

        def str_to_positions(val_in):
            re_position = re.compile(
                r'\d*\s*(\-*\d+\.\d+)\s*(\-*\d+\.\d+)\s*(\-*\d+\.\d+)'
            )
            positions = []
            for val in val_in.strip().split('\n'):
                position = re_position.search(val)
                if position:
                    positions.append(position.groups())
            return np.array(positions, dtype=float)

        def str_to_eigenvalues(val_in):
            val = []
            for line in val_in.strip().splitlines():
                val.extend(['nan' if '*' in v else v for v in line.split()])
            return np.array(val, np.float64)

        scf_iteration = [
            Quantity(
                'energy_total',
                r'free energy\s*TOTEN\s*=\s*([\d\.\-]+)\s*eV',
                repeats=False,
                dtype=float,
            ),
            Quantity(
                'energy_entropy0',
                r'energy without entropy\s*=\s*([\d\.\-]+)',
                repeats=False,
                dtype=float,
            ),
            Quantity(
                'energy_T0',
                r'energy\(sigma\->0\)\s*=\s*([\d\.\-]+)',
                repeats=False,
                dtype=float,
            ),
            Quantity(
                'energy_components',
                r'Free energy of the ion-electron system \(eV\)\s*\-+([\s\S]+?)\-{10}',
                str_operation=get_key_values,
                convert=False,
            ),
            Quantity(
                'time',
                r'LOOP\: +cpu time +([\d\.]+)\: +real time +([\d\.]+)',
                dtype=np.dtype(np.float64),
            ),
        ]

        calculation_quantities = [
            Quantity('ionic_step', r'Iteration\s+(\d+)\(\s*1\s*\)', dtype=int),
            Quantity(
                'scf_iteration',
                r'Iteration\s*\d+\(\s*\d+\s*\)([\s\S]+?energy\(sigma\->0\)\s*=\s*.+)',
                repeats=True,
                sub_parser=TextParser(quantities=scf_iteration),
            ),
            Quantity(
                'energies',
                r'FREE ENERGIE OF THE ION-ELECTRON SYSTEM \(eV\)'
                r'\s*\-+\s*([\s\S]+?)\-{10}',
                sub_parser=TextParser(
                    quantities=[
                        Quantity(
                            'energy_total',
                            r'free\s*energy\s*TOTEN\s*=\s*([\-\d\.]+)',
                            repeats=False,
                            dtype=float,
                        ),
                        Quantity(
                            'energy_entropy0',
                            r'energy\s*without\s*entropy\s*=\s*([\-\d\.]+)',
                            repeats=False,
                            dtype=float,
                        ),
                        Quantity(
                            'energy_T0',
                            r'energy\(sigma\->0\)\s*=\s*([\-\d\.]+)',
                            repeats=False,
                            dtype=float,
                        ),
                    ]
                ),
            ),
            Quantity(
                'stress',
                r'in kB\s*(\-?\d+\.\d+)\s*(\-?\d+\.\d+)\s*(\-?\d+\.\d+)\s*'
                r'(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)',
                str_operation=str_to_stress,
                convert=False,
            ),
            Quantity(
                'positions_forces',
                r'POSITION\s*TOTAL\-FORCE \(eV/Angst\)\s*\-+\s*([\d\.\s\-E]+)',
                str_operation=str_to_array,
                convert=False,
            ),
            Quantity(
                'lattice_vectors',
                r'direct lattice vectors\s*reciprocal lattice vectors\s*'
                r'(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)'
                r'(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)'
                r'(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)',
                str_operation=str_to_array,
                convert=False,
            ),
            Quantity(
                'converged',
                r'aborting loop because (EDIFF is reached)',
                repeats=False,
                dtype=str,
                convert=False,
            ),
            Quantity(
                'fermi_energy', r'E\-fermi :\s*([\d\.]+)', dtype=str, repeats=False
            ),
            Quantity(
                'eigenvalues',
                r'band No\.\s*band energies\s*occupation\s*([\d\.\s\-\*]+?)'
                r'(?:k\-point|spin|\-{10})',
                repeats=True,
                dtype=float,
                str_operation=str_to_eigenvalues,
            ),
            Quantity('convergence', r'(aborting loop because EDIFF is reached)'),
            Quantity(
                'time',
                r'LOOP\+\: +cpu time +([\d\.]+)\: +real time +([\d\.]+)',
                dtype=np.dtype(np.float64),
            ),
        ]

        self._quantities = [
            Quantity(
                'calculation',
                r'(\-\-\s*Iteration\s*\d+\(\s*1\s*\)\s*[\s\S]+?)'
                r'((?:FREE ENERGIE OF THE ION\-ELECTRON SYSTEM \(eV\)[\s\S]+?'
                r'LOOP\+.+)|\Z)',
                repeats=True,
                sub_parser=TextParser(quantities=calculation_quantities),
            ),
            Quantity(
                'header',
                r'vasp\.([\d\.]+)\s*(\w+)\s*[\s\S]+?\)\s*([\w-]+)\s*'
                r'executed on\s*(\w+)\s*date\s*([\d\.]+)\s*([\d\:]+)\s*(\w+)',
                repeats=False,
                str_operation=str_to_header,
                convert=False,
            ),
            Quantity(
                'parameters',
                r'Startparameter for this run:([\s\S]+?)\-{100}',
                str_operation=get_key_values,
                repeats=False,
                convert=False,
            ),
            Quantity(
                'ions_per_type', r'ions per type =\s*([ \d]+)', dtype=int, repeats=False
            ),
            Quantity(
                'species',
                r'(\w+) +([A-Z][a-z]*).+?:\s*energy of atom +\d+',
                dtype=str,
                repeats=True,
            ),  # TODO: deprecate
            Quantity(
                'kpoints',
                r'Following reciprocal coordinates:[\s\S]+?\n([\d\.\s\-]+)',
                repeats=False,
                dtype=float,
            ),
            Quantity('nbands', r'NBANDS\s*=\s*(\d+)', dtype=int, repeats=False),
            Quantity(
                'lattice_vectors',
                r'direct lattice vectors\s*reciprocal lattice vectors\s*'
                r'(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)'
                r'(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)'
                r'(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)(\-?\d+\.\d+\s*)',
                str_operation=str_to_array,
                convert=False,
            ),
            Quantity(
                'positions',
                r'ion\s*position\s*nearest neighbor table([\s\S]+?)LATTYP',
                str_operation=str_to_positions,
                convert=False,
            ),
            # alternative format
            Quantity(
                'positions',
                r'position of ions in cartesian coordinates\s*\(Angst\):'
                r'([\s\S]+?)\n *\n',
                str_operation=str_to_positions,
                convert=False,
            ),
            Quantity(
                'response_functions',
                r'\s*Response functions by sum over occupied states\:'
                r'([\s\S]+?)(?:\-\-\-\-\-\-)',
                repeats=False,
                sub_parser=TextParser(
                    quantities=[
                        Quantity(
                            'input_parameters',
                            rf'{RE_N}* *(\w+) *\= *([\w\.\-]+) *.*',
                            repeats=True,
                        )
                    ]
                ),
            ),
        ]


class OutcarParser(MappingTextParser):
    def get_k_mesh(self, source: np.ndarray | None) -> dict[str, Any]:
        if source is None:
            header = self.data.get('header')
            if header is not None and 'gamma' in header.get('subversion', ''):
                return {
                    'points': [[0.0, 0.0, 0.0]],
                    'multiplicities': [1],
                    'weights': [1.0],
                }
            return {}

        if not isinstance(source, np.ndarray):
            return {}

        if source.size == 0 or source.size % 4:
            return {}
        source = source.reshape(-1, 4)
        k_mults = source[:, 3]
        return {
            'points': source[:, 0:3],
            'multiplicities': k_mults,
            'weights': k_mults / np.sum(k_mults),
        }

    def get_version(self, source: dict[str, Any]) -> str:
        return ' '.join(
            [
                source[key]
                for key in ['version', 'subversion', 'platform']
                if source.get(key)
            ]
        )

    def get_value(self, source: Any, **kwargs) -> Any:
        if isinstance(source, dict) and source.get('value') is not None:
            return source['value']
        path = kwargs.get('path')
        if path is None:
            return
        parser = Path(path=path)
        return parser.get_data(source)

    def get_forces(self, source: Any) -> dict[str, Any]:
        value = self.get_value(source, path='.positions_forces | [1]')
        if value is None:
            return {}
        return dict(forces=value, npoints=len(value), rank=[3])

    def get_energy_contributions(
        self, source: dict[str, Any], **kwargs
    ) -> list[dict[str, Any]]:
        exclude = kwargs.get('exclude', [])
        return [
            {'name': key, 'value': val}
            for key, val in source.items()
            if key not in exclude
        ]

    def get_eigenvalues(
        self, eigenvalues: np.ndarray, parameters: dict[str, Any]
    ) -> list[dict[str, Any]]:
        n_spin_channels = 2
        ispin = parameters.get('ISPIN', 1)
        n_kpts = len(eigenvalues) // ispin
        n_bands = len(eigenvalues[0]) // 3
        eigenvalues = np.reshape(eigenvalues, (ispin, n_kpts, n_bands, 3))
        data = []
        for nspin in range(ispin):
            eigs, occs = eigenvalues[nspin].T[1:3]
            entry = dict(
                value=eigs.T,
                occupation=occs.T,
                n_levels=n_bands,
            )
            if ispin == n_spin_channels:
                entry['spin_channel'] = nspin
            data.append(entry)
        return data

    def get_band_gaps(
        self, eigenvalues: np.ndarray, parameters: dict[str, Any]
    ) -> list[dict[str, Any]]:
        """Calculate band gaps from eigenvalues using common utility."""
        band_gaps = []
        for eig in self.get_eigenvalues(eigenvalues, parameters):
            values = eig.get('value')
            occupations = eig.get('occupation')
            spin_channel = eig.get('spin_channel')

            # Use common utility for band gap calculation
            gap_result = calculate_band_gap_from_occupations(
                values, occupations, spin_channel=spin_channel
            )
            if gap_result is not None:
                band_gaps.append(gap_result)

        return band_gaps

    def get_functional_key(self, parameters: dict[str, Any]) -> str | None:
        return functional_key_from_params(parameters)

    def get_scf_steps(self, source: dict[str, Any]) -> dict[str, Any]:
        scf_iterations = source.get('scf_iteration', [])
        if not scf_iterations:
            return {}

        energies_total = []
        durations = []
        for step in scf_iterations:
            energy = step.get('energy_total')
            if energy is not None:
                energies_total.append(energy * ureg.eV)
            time = step.get('time')
            if isinstance(time, np.ndarray | list | tuple):
                if len(time) > 1:
                    durations.append(float(time[1]))
                elif len(time) == 1:
                    durations.append(float(time[0]))
            elif isinstance(time, int | float):
                durations.append(float(time))

        if not energies_total:
            return {}

        scf_steps = {'energies_total': energies_total}
        if len(energies_total) > 1:
            delta_energies_total = []
            for idx in range(1, len(energies_total)):
                delta_energies_total.append(
                    abs(energies_total[idx] - energies_total[idx - 1])
                )
            scf_steps['delta_energies_total'] = delta_energies_total
        if len(durations) == len(energies_total):
            scf_steps['durations'] = durations
        return scf_steps

    def _source_records(self, calculations):
        parameters = self.data.get('parameters', {})
        ibrion = -1 if parameters.get('NSW') == 0 else parameters.get('IBRION', -1)
        optimization = ibrion not in [-1, 0]
        return source_records(
            calculations,
            geometry_keys=['positions_forces', 'lattice_vectors'],
            output_keys=[
                'energies',
                'positions_forces',
                'scf_iteration',
                'eigenvalues',
            ],
            optimization=optimization,
            step_key='ionic_step',
        )

    def get_configurations(self, calculations: Any = None) -> list[dict[str, Any]]:
        return [
            record
            for record in self._source_records(calculations)
            if record['_has_geometry']
        ]

    def get_output_records(self, source: Any, trajectory: bool = False) -> list:
        parameters = self.data.get('parameters', {})
        ibrion = -1 if parameters.get('NSW') == 0 else parameters.get('IBRION', -1)
        optimization = ibrion not in [-1, 0]
        if optimization != trajectory:
            return []
        return [
            record for record in self._source_records(source) if record['_has_output']
        ]

    def get_atoms(
        self, ions: Any = None, species: Any = None, frame_index: int = 0
    ) -> list[dict[str, str]]:
        # Particle identity is frame-independent (sourced from the global OUTCAR
        # header); attach it to the first (topology) frame only.
        # `get_configurations` stamps `frame_index`.
        if frame_index:
            return []
        if ions is None or species is None:
            return []
        if hasattr(ions, 'tolist'):
            ions = ions.tolist()
        if hasattr(species, 'tolist'):
            species = species.tolist()
        if len(ions) != len(species):
            return []
        atoms: list[dict[str, str]] = []
        for n_ions, species_info in zip(ions, species):
            if (
                not isinstance(species_info, str)
                and hasattr(species_info, '__len__')
                and len(species_info) > 1
            ):
                symbol = species_info[1]
            else:
                symbol = species_info
            symbol = str(symbol).strip()
            atoms.extend({'label': symbol} for _ in range(int(n_ions)))
        return atoms

    def get_periodic_boundary_conditions(self) -> list[bool]:
        return [True, True, True]


class OutcarArchiveWriter(ArchiveWriter):
    def _get_single_point_convergence(
        self, parameters: dict[str, Any]
    ) -> list[EnergyConvergenceTarget]:
        threshold = parameters.get('EDIFF')
        if threshold is None:
            return []
        return [
            EnergyConvergenceTarget(
                threshold=threshold * ureg.eV,
                threshold_type='absolute',
            )
        ]

    def _build_workflow(self, parameters: dict[str, Any]):
        workflow: GeometryOptimization | SinglePoint
        nsw = parameters.get('NSW')
        ibrion = -1 if nsw == 0 else parameters.get('IBRION', -1)

        if ibrion == -1:
            workflow = SinglePoint()
            workflow.method = SinglePointMethod()
            convergence = self._get_single_point_convergence(parameters)
            if convergence:
                workflow.method.convergence_targets = convergence
            return workflow
        if ibrion == 0:
            return MolecularDynamics()

        workflow = GeometryOptimization()
        workflow.method = GeometryOptimizationMethod()
        convergence_targets: list[EnergyConvergenceTarget | ForceConvergenceTarget] = []
        threshold = parameters.get('EDIFFG')
        if threshold is not None:
            if threshold > 0:
                convergence_targets.append(
                    EnergyConvergenceTarget(
                        threshold=threshold * ureg.eV,
                        threshold_type='absolute',
                    )
                )
            else:
                convergence_targets.append(
                    ForceConvergenceTarget(
                        threshold=abs(threshold) * ureg.eV / ureg.angstrom,
                        threshold_type='maximum',
                    )
                )
        if convergence_targets:
            workflow.method.convergence_targets = convergence_targets

        sp_convergence = self._get_single_point_convergence(parameters)
        if sp_convergence:
            workflow.method.single_point_convergence_targets = sp_convergence
        return workflow

    def write_to_archive(self) -> None:
        mainfile, archive = require_archive_inputs(self, 'VASP archive writing')

        # set up archive parser
        archive_data_parser = VASPMetainfoParser(logger=self.logger)
        archive_data = Simulation(program=Program(name='VASP'))

        # assign simulation section to archive data
        archive.data = archive_data

        archive_data_parser.data_object = archive_data
        archive_data_parser.annotation_key = vasp.OUTCAR_KEY

        # set up outcar parser
        source_parser = OutcarParser(logger=self.logger)
        source_parser.text_parser = OutcarTextParser()
        source_parser.filepath = mainfile

        # convert
        source_parser.convert(archive_data_parser)

        # assign simulation section to archive data
        archive.data = archive_data_parser.data_object
        archive.workflow2 = self._build_workflow(
            source_parser.data.get('parameters', {})
        )

        # parse CHGCAR
        archive_data_parser.annotation_key = vasp.CHGCAR_KEY
        chgcar_parser = CHGCARParser(
            logger=self.logger,
            output_kind='trajectory'
            if isinstance(self.archive.workflow2, GeometryOptimization)
            else 'static',
        )
        chgcar_parser.filepath = mainfile
        chgcar_parser.convert(archive_data_parser)

        # parse DOSCAR
        archive_data_parser.annotation_key = vasp.DOSCAR_KEY
        doscar_parser = DOSCARParser(
            logger=self.logger,
            output_kind='trajectory'
            if isinstance(self.archive.workflow2, GeometryOptimization)
            else 'static',
        )
        doscar_parser.filepath = mainfile
        doscar_parser.convert(archive_data_parser)

        write_parsed_blocks(archive, [source_parser.data_object])

        # close file handles
        archive_data_parser.close()
        source_parser.close()
        chgcar_parser.close()

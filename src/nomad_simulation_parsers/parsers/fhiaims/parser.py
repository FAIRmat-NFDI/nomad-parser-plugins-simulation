import os
import re
from collections.abc import Iterable
from typing import Any

import numpy as np
from ase import Atoms
from nomad.datamodel.datamodel import EntryArchive
from nomad.datamodel.metainfo.workflow import Link, TaskReference
from nomad.parsing import MatchingParser
from nomad.units import ureg
from nomad_file_parser import ArchiveWriter
from nomad_file_parser.mapping_parser import MetainfoParser
from nomad_file_parser.mapping_parser import TextParser as TextMappingParser
from nomad_simulations.schema_packages.general import Program, Simulation
from nomad_simulations.schema_packages.workflow import (
    DFTGWWorkflow,
    GeometryOptimization,
    MolecularDynamics,
    Phonon,
    SinglePoint,
)
from nomad_simulations.schema_packages.workflow.general import (
    EnergyConvergenceTarget,
    ForceConvergenceTarget,
    SimulationTaskReference,
)
from nomad_simulations.schema_packages.workflow.single_point import SinglePointMethod
from phonopy import Phonopy
from phonopy.structure.atoms import PhonopyAtoms
from structlog.stdlib import BoundLogger

from nomad_simulation_parsers.parsers.fhiaims.out_parser import (
    RE_GW_FLAG,
    FHIAimsOutFileParser,
    FHIAimsOutFileParserLine,
)
from nomad_simulation_parsers.parsers.legacy import LegacyParserRunner
from nomad_simulation_parsers.parsers.phonopy.parser import phonopy_obj_to_archive
from nomad_simulation_parsers.parsers.utils.archive import require_archive_inputs
from nomad_simulation_parsers.parsers.utils.general import (
    calculate_band_gap_from_occupations,
    search_files,
    write_parsed_blocks,
)
from nomad_simulation_parsers.parsers.utils.logging import as_structured_logger
from nomad_simulation_parsers.schema_packages import fhiaims

from .common import ControlParser, GeometryParser


class FHIAimsMetainfoParser(MetainfoParser):
    pass


class FHIAimsOutMappingParser(TextMappingParser):
    _gw_flag_map = {
        'gw': 'G0W0',
        'gw_expt': 'G0W0',
        'ev_scgw0': 'ev-scGW',
        'ev_scgw': 'ev-scGW',
        'scgw': 'scGW',
    }

    # FHI-aims XC control description -> standard functional name. The
    # `nomad-simulations` schema expands the name into LibXC components
    # (family/kind) and derives `jacobs_ladder`; the parser deliberately does
    # not resolve LibXC labels itself. Names normalize case-insensitively, so
    # the human-readable spelling used here resolves to the schema alias.
    _xc_name_map = {
        'Perdew-Wang parametrisation of Ceperley-Alder LDA': 'LDA',
        'Perdew-Zunger parametrisation of Ceperley-Alder LDA': 'PZ81',
        'VWN-LDA parametrisation of VWN5 form': 'VWN',
        'VWN-LDA parametrisation of VWN-RPA form': 'VWN-RPA',
        'AM05 gradient-corrected functionals': 'AM05',
        'BLYP functional': 'BLYP',
        'PBE gradient-corrected functionals': 'PBE',
        'PBEint gradient-corrected functional': 'PBEint',
        'PBEsol gradient-corrected functionals': 'PBEsol',
        'RPBE gradient-corrected functionals': 'RPBE',
        'revPBE gradient-corrected functionals': 'revPBE',
        'PW91 gradient-corrected functionals': 'PW91',
        'M06-L gradient-corrected functionals': 'M06-L',
        'M11-L gradient-corrected functionals': 'M11-L',
        'TPSS gradient-corrected functionals': 'TPSS',
        'TPSSloc gradient-corrected functionals': 'TPSSloc',
        'hybrid B3LYP functional': 'B3LYP',
        'HSE': 'HSE03',
        'HSE-functional': 'HSE06',
        'hybrid-PBE0 functionals': 'PBE0',
        'hybrid-PBEsol0 functionals': 'PBEsol0',
        'Hybrid M06 gradient-corrected functionals': 'M06',
        'Hybrid M06-2X gradient-corrected functionals': 'M06-2X',
        'Hybrid M06-HF gradient-corrected functionals': 'M06-HF',
        'Hybrid M08-HX gradient-corrected functionals': 'M08-HX',
        'Hybrid M08-SO gradient-corrected functionals': 'M08-SO',
        'Hybrid M11 gradient-corrected functionals': 'M11',
    }

    _section_names = ['full_scf', 'geometry_optimization', 'molecular_dynamics']

    def get_fhiaims_file(self, default: str) -> list[str]:
        maindir = os.path.dirname(self.filepath)
        base, *ext_parts = default.split('.')
        ext = '.'.join(ext_parts)
        base = base.lower()
        files = os.listdir(maindir)
        files = [os.path.basename(f) for f in files]
        files = [
            os.path.join(maindir, f)
            for f in files
            if base.lower() in f.lower() and f.endswith(ext)
        ]
        files.sort()
        return files

    def get_functional_key(self, xc: str) -> str | None:
        """Standard functional name for this FHI-aims XC control string. The
        schema expands the name into LibXC components (family/kind) and derives
        `jacobs_ladder`; returns `None` for an unmapped string."""
        return self._xc_name_map.get(xc)

    def get_periodic_boundary_conditions(self, source: dict[str, Any]) -> list[bool]:
        return [source.get('lattice_vectors') is not None] * 3

    def get_topology_labels(self, labels: Any = None, frame_index: int = 0) -> Any:
        # Particle identity is frame-independent; attach it (-> `particle_states`)
        # to the first (topology) frame only, so it is not duplicated across the
        # geometry-optimization / trajectory frames. `get_sections` stamps
        # `frame_index` on each frame (FAIRmat-NFDI/nomad-simulations#474).
        if frame_index:
            return None
        return labels

    def get_dos(
        self,
        total_dos_files: tuple[list[str], list[str]],
        atom_dos_files: tuple[list[str], list[str]],
        species_dos_files: tuple[list[str], list[str]],
    ) -> list[dict[str, Any]]:
        # TODO implement separate dos parser
        def load_dos(dos_file: str) -> list[dict[str, Any]]:
            dos_files = self.get_fhiaims_file(dos_file)
            if not dos_files:
                return []
            try:
                data = np.loadtxt(dos_files[0]).T
            except Exception:
                return []
            if not np.size(data):
                return []
            return [
                dict(
                    energies=data[0] * ureg.eV,
                    values=value * 1 / ureg.eV,
                    nenergies=len(data[0]),
                )
                for value in data[1:]
            ]

        def get_pdos(dos_files: list[str], dos_labels: list[str], *, dos_type=str):
            dos = []
            for dos_file in dos_files:
                labels = [label for label in dos_labels if label in dos_file]
                pdos = load_dos(dos_file)
                if not pdos:
                    continue
                for n, data in enumerate(pdos):
                    # TODO use these to link pdos to system
                    data['type'] = dos_type
                    data['label'] = labels[n % len(labels)]
                    data['spin'] = 1 if 'spin_dn' in dos_file else 0
                    data['orbital'] = n - 1 if n else None
                dos.extend(pdos)
            return dos

        projected_dos = []
        # atom-projected dos
        if atom_dos_files:
            projected_dos.extend(get_pdos(*atom_dos_files, dos_type='atom'))

        # species-projected dos
        if species_dos_files:
            projected_dos.extend(get_pdos(*species_dos_files, dos_type='species'))

        # total dos
        total_dos = []
        for dos_file in (
            total_dos_files[0] if total_dos_files else ['KS_DOS_total_raw.dat']
        ):
            dos = load_dos(dos_file)
            for n, data in enumerate(dos):
                data['spin'] = n
                pdata = data.setdefault('projected_dos', [])
                pdata.extend([d for d in projected_dos if d['spin'] == data['spin']])
            total_dos.extend(dos)

        return total_dos

    def get_eigenvalues(
        self, source: list[dict[str, Any]], params: dict[str, Any]
    ) -> list[dict[str, Any]]:
        n_spin = params.get('Number of spin channels', 1)
        for parameter in params.get('parameter', []):
            if value := parameter.get('Number of spin channels'):
                n_spin = value
                break
        eigenvalues = []
        # Only the last "Writing Kohn-Sham eigenvalues" block holds the converged
        # eigenvalues; earlier blocks are intermediate SCF snapshots.
        for data in (source or [])[-1:]:
            if data.get('kpoints') is None:
                continue
            kpts = data.get('kpoints', [np.zeros(3)] * n_spin)
            kpts = np.reshape(kpts, (len(kpts) // n_spin, n_spin, 3))
            kpts = np.transpose(kpts, axes=(1, 0, 2))[0]

            occs_eigs = data.get('occupation_eigenvalue')
            if occs_eigs is None:
                continue
            n_kpts = len(kpts)
            n_eigs = len(occs_eigs) // (n_kpts * n_spin)
            occs_eigs = np.transpose(
                np.reshape(occs_eigs, (n_kpts, n_spin, n_eigs, 2)), axes=(3, 1, 0, 2)
            )
            for spin in range(n_spin):
                eigenvalues.append(
                    dict(
                        nbands=n_eigs,
                        npoints=n_kpts,
                        points=kpts,
                        occupation=occs_eigs[0][spin],
                        value=occs_eigs[1][spin] * ureg.hartree,
                        spin_channel=spin if n_spin > 1 else None,
                    )
                )
        return eigenvalues

    def get_band_structures(
        self, source: list[dict[str, Any]], params: dict[str, Any]
    ) -> list[dict[str, Any]]:
        band_structures = []
        for eig in self.get_eigenvalues(source, params):
            values = eig.get('value')
            if values is None:
                continue
            band_structures.append(
                dict(
                    value=values,
                    occupation=eig.get('occupation'),
                    spin_channel=eig.get('spin_channel'),
                )
            )
        return band_structures

    def get_band_gaps(
        self, source: list[dict[str, Any]], params: dict[str, Any]
    ) -> list[dict[str, Any]]:
        """Calculate band gaps from the mapped eigenvalues and occupations."""
        band_gaps = []
        eigenvalues = self.get_eigenvalues(source or [], params or {})
        n_spin = len(eigenvalues)
        for eigenvalue_data in eigenvalues:
            gap = calculate_band_gap_from_occupations(
                eigenvalue_data.get('value'),
                eigenvalue_data.get('occupation'),
                spin_channel=(
                    eigenvalue_data.get('spin_channel') if n_spin > 1 else None
                ),
            )
            if gap is not None:
                band_gaps.append(gap)
        return band_gaps

    def get_energies(self, source: dict[str, Any]) -> dict[str, Any]:
        total_keys = ['Total energy uncorrected', 'Total energy']
        energies: dict[str, Any] = {}
        components = []
        if source is None:
            return energies
        for key, val in source.get('energy', {}).items():
            if key in total_keys:
                energies.setdefault('value', val)
            else:
                components.append({'name': key, 'value': val})
        energy_components = source.get('energy_components', {})
        if isinstance(energy_components, list):
            energy_components = energy_components[-1] if energy_components else {}
        for key, val in energy_components.items():
            components.append({'name': key, 'value': val})
        energies['components'] = components
        return energies

    def get_forces(self, source: dict[str, Any]) -> dict[str, Any]:
        return dict(
            forces=source.get('forces'), npoints=len(source.get('forces', [])), rank=[3]
        )

    def get_gw_flag(self, gw_flag: str):
        return self._gw_flag_map.get(gw_flag)

    def get_k_offset_with_default(self, k_offset: np.ndarray | None) -> np.ndarray:
        """
        Return k_offset or FHI-aims default [0,0,0] (Gamma-centered).

        FHI-aims uses Gamma-centered grids by default when k_offset
        is not specified in control.in.
        """
        if k_offset is None:
            return np.array([0.0, 0.0, 0.0])
        return k_offset

    def get_kpoints(self, source: dict[str, Any]) -> np.ndarray | None:
        """Return the unique k-points used for the converged eigenvalues."""
        for section_name in self._section_names:
            sections = source.get(section_name, [])
            if isinstance(sections, dict):
                sections = [sections]
            for section in sections:
                eigenvalues = self.get_eigenvalues(
                    section.get('eigenvalues', []),
                    source.get('array_size_parameters', {}),
                )
                if eigenvalues:
                    return eigenvalues[0].get('points')
        return None

    def get_all_criteria(self, source: dict[str, Any]) -> list[dict[str, Any]]:
        criteria = []
        for fcriteria in [
            self.get_scf_energy_criterion,
            self.get_scf_density_criterion,
            self.get_scf_eigenvalues_criterion,
        ]:
            data = fcriteria(source)
            if data:
                criteria.append(data)
        if not criteria:
            max_iterations = source.get('max_scf_iterations')
            if max_iterations is not None:
                criteria.append({'n_max_iterations': max_iterations})
        return criteria

    def get_scf_energy_criterion(self, source: dict[str, Any]) -> dict[str, Any]:
        """
        Extract energy convergence criterion for SCF.

        Returns:
            Dictionary representing energy SelfConsistency section, or empty dict.
        """
        conv_energy = source.get('convergence_energy')
        if conv_energy is None:
            return {}

        result = {
            'name': 'total_energy_change',
            'threshold_change': conv_energy,
        }

        max_iterations = source.get('max_scf_iterations')
        if max_iterations is not None:
            result['n_max_iterations'] = max_iterations

        return result

    def get_scf_density_criterion(self, source: dict[str, Any]) -> dict[str, Any]:
        """
        Extract density convergence criterion for SCF.

        Returns:
            Dictionary representing density SelfConsistency section, or empty dict.
        """
        conv_density = source.get('convergence_density')
        if conv_density is None:
            return {}

        result = {
            'name': 'charge_density_change',
            'threshold_change': conv_density,
            'threshold_change_unit': 'dimensionless',
        }

        max_iterations = source.get('max_scf_iterations')
        if max_iterations is not None:
            result['n_max_iterations'] = max_iterations

        return result

    def get_scf_eigenvalues_criterion(self, source: dict[str, Any]) -> dict[str, Any]:
        """
        Extract eigenvalues convergence criterion for SCF.

        Returns:
            Dictionary representing eigenvalues SelfConsistency section, or empty dict.
        """
        conv_eigenvalues = source.get('convergence_eigenvalues')
        if conv_eigenvalues is None:
            return {}

        result = {
            'name': 'sum_eigenvalues_change',
            'threshold_change': conv_eigenvalues,
        }

        max_iterations = source.get('max_scf_iterations')
        if max_iterations is not None:
            result['n_max_iterations'] = max_iterations

        return result

    def get_scf_steps(self, source: dict[str, Any]) -> dict[str, Any]:
        scf_iterations = source.get('self_consistency', [])
        if not scf_iterations:
            return {}

        delta_energies_total = []
        delta_charge_abs = []
        durations = []
        delta_sum_eigenvalues = []

        for iteration in scf_iterations:
            convergence = iteration.get('scf_convergence', {})
            delta_energy = convergence.get('Change of total energy')
            if delta_energy is not None:
                delta_energies_total.append(abs(delta_energy))

            delta_density = convergence.get('Change of charge density')
            if delta_density is not None:
                delta_charge_abs.append(
                    abs(float(delta_density)) * ureg.elementary_charge
                )

            delta_eig = convergence.get('Change of sum of eigenvalues')
            if delta_eig is not None:
                delta_sum_eigenvalues.append(delta_eig)

            duration = iteration.get('time_calculation')
            if duration is not None:
                durations.append(float(duration))

        scf_steps: dict[str, Any] = {}
        if delta_energies_total:
            scf_steps['delta_energies_total'] = delta_energies_total
        if delta_charge_abs:
            scf_steps['delta_charge_abs'] = delta_charge_abs
        if len(durations) == len(scf_iterations):
            scf_steps['durations'] = durations
        if delta_sum_eigenvalues:
            scf_steps['code_specific_quantities'] = {
                'delta_sum_eigenvalues': delta_sum_eigenvalues
            }
        return scf_steps

    def get_sections(self, source: dict[str, Any], **kwargs) -> list[dict[str, Any]]:
        result = []
        include = kwargs.get('include')
        for name in self._section_names:
            for data in source.get(name, []):
                res = {}
                for key in data.keys():
                    if include and key not in include:
                        continue
                    val = data.get(key, self.data.get(key))
                    if val is not None:
                        res[key] = val
                if res:
                    result.append(res)
        # Stamp each frame with its index so the identity transformer attaches
        # `particle_states` to the first (topology) frame only
        # (FAIRmat-NFDI/nomad-simulations#474).
        for index, res in enumerate(result):
            res['frame_index'] = index
        return result

    _ALIAS_MAP = {
        'x_fhi_aims_program_compilation_date': 'program_compilation_date',
        'x_fhi_aims_program_compilation_time': 'program_compilation_time',
        'x_fhi_aims_parallel_task_nr': 'parallel_task_nr',
        'x_fhi_aims_parallel_task_host': 'parallel_task_host',
        'x_fhi_aims_controlInOut_hse_unit': 'controlInOut_hse_unit',
        'x_fhi_aims_controlInOut_hybrid_xc_coeff': 'controlInOut_hybrid_xc_coeff',
        'x_fhi_aims_controlInOut_MD_time_step': 'controlInOut_MD_time_step',
        'x_fhi_aims_controlInOut_relativistic': 'controlInOut_relativistic',
        'x_fhi_aims_controlInOut_relativistic_threshold': (
            'controlInOut_relativistic_threshold'
        ),
        'x_fhi_aims_controlInOut_xc': 'controlInOut_xc',
    }

    def load_file(self) -> Any:
        if self.filepath and self.text_parser is not None:
            if getattr(self.text_parser, '_results', None) is None:
                self.text_parser.findlazy = True
                self.text_parser.mainfile = self.filepath
        return self.text_parser

    def to_dict(self, **kwargs) -> dict[str | int, Any]:
        if self.data_object:
            if hasattr(self.data_object, 'parse'):
                self.data_object.parse()
            if hasattr(self.data_object, 'to_dict'):
                res = self.data_object.to_dict()
            else:
                res = getattr(self.data_object, '_results', {})
            if res:
                for leg_k, map_k in self._ALIAS_MAP.items():
                    if leg_k in res and map_k not in res:
                        res[map_k] = res[leg_k]
                    elif map_k in res and leg_k not in res:
                        res[leg_k] = res[map_k]
            return res or {}
        return {}


def _extend_legacy_out_parser(legacy_out_parser: Any) -> None:
    """Extend the legacy out_parser with next-gen simulation quantities."""
    from nomad_simulation_parsers.parsers.fhiaims.out_parser import (  # noqa: PLC0415
        FHIAimsOutFileParser,
    )

    sim_out = FHIAimsOutFileParser()
    existing = {q.name for q in legacy_out_parser.quantities if hasattr(q, 'name')}
    for q in sim_out.quantities:
        if hasattr(q, 'name') and q.name not in existing:
            legacy_out_parser.quantities.append(q)

    # Also extend calculation quantities inside calculation sections.
    calc_sections = ['full_scf', 'geometry_optimization', 'molecular_dynamics']
    for q in sim_out.quantities:
        if getattr(q, 'name', None) in calc_sections and getattr(q, 'sub_parser', None):
            for leg_q in legacy_out_parser.quantities:
                if getattr(leg_q, 'name', None) == q.name and getattr(
                    leg_q, 'sub_parser', None
                ):
                    leg_sub_existing = {
                        sq.name
                        for sq in leg_q.sub_parser.quantities
                        if hasattr(sq, 'name')
                    }
                    for sq in q.sub_parser.quantities:
                        if hasattr(sq, 'name') and sq.name not in leg_sub_existing:
                            leg_q.sub_parser.quantities.append(sq)


class FHIAimsArchiveWriter(ArchiveWriter):
    annotation_key: str = fhiaims.TEXT_KEY
    line_parsing: bool = False
    geometry_parser = GeometryParser()
    control_parser = ControlParser()
    parsed_text_parser: Any | None = None

    def build_phonopy_object(  # noqa: PLR0915
        self, tolerance=1e-6
    ) -> tuple[Phonopy, dict[str, EntryArchive]]:
        """
        Generate Phonopy object from FHI-aims files, also returns the archives
        containing the force sets.
        """
        mainfile, main_archive = require_archive_inputs(self, 'Building phonon data')

        def is_equal(reference: Atoms, calculated: Atoms) -> bool:
            """
            Compare ase Atoms objects.
            """
            if len(reference) != len(calculated):
                return False
            if (
                reference.get_atomic_numbers() != calculated.get_atomic_numbers()
            ).any():
                return False
            if (abs(reference.get_cell() - calculated.get_cell()) > tolerance).any():
                return False
            # get normalized positions, wrapped to the bounding cell
            ref_pos = reference.get_scaled_positions() % 1.0
            cal_pos = calculated.get_scaled_positions() % 1.0
            # resolve coordinates at the boundary
            ref_pos = np.where(ref_pos != 1.0, ref_pos, 0.0)
            cal_pos = np.where(cal_pos != 1.0, cal_pos, 0.0)
            if (abs(ref_pos - cal_pos) > tolerance).any():
                return False
            return True

        def get_forces(
            mainfile: str, supercell: PhonopyAtoms, archive: EntryArchive | None = None
        ) -> tuple[EntryArchive, np.ndarray]:
            """
            Load archive in upload corresponding to mainfile.
            """
            if archive is None:
                archive = main_archive.m_context.resolve_archive(
                    f'../upload/archive/mainfile/{mainfile}'
                )
            # check if supercell match calculation cell
            calc_cell: Atoms = archive.data.model_system[-1].to_ase_atoms(
                logger=self.logger
            )
            supercell_atoms = Atoms(
                positions=supercell.positions,
                cell=supercell.cell,
                symbols=supercell.symbols,
                pbc=True,
            )

            if not is_equal(supercell_atoms, calc_cell):
                self.logger.error('Phonopy supercell does not match calculation.')

            forces = (
                archive.data.outputs[-1]
                .total_forces[-1]
                .value.to('eV/angstrom')
                .magnitude
            )

            return archive, forces

        maindir = os.path.dirname(os.path.dirname(mainfile))

        self.control_parser.mainfile = os.path.join(maindir, 'control.in')
        supercell_matrix = self.control_parser.get('supercell')
        displacement = self.control_parser.get('displacement', 0.001)
        sym = self.control_parser.get('symmetry_thresh', 1e-6)

        self.geometry_parser.mainfile = os.path.join(maindir, 'geometry.in')
        geometry = self.geometry_parser.get_atoms()
        unit_atoms = PhonopyAtoms(
            symbols=geometry.get_chemical_symbols(),
            cell=geometry.cell.array,
            scaled_positions=geometry.get_scaled_positions(),
            masses=geometry.get_masses(),
        )

        phonopy_obj = Phonopy(
            unit_atoms, supercell_matrix, symprec=sym, calculator='fhi-aims'
        )
        phonopy_obj.generate_displacements(distance=displacement)
        supercells = phonopy_obj.supercells_with_displacements
        if not supercells:
            raise RuntimeError(
                'Phonopy did not generate any FHI-aims displacement cells.'
            )

        force_sets = []
        n_pad = int(np.ceil(np.log10(len(supercells) + 1))) + 1
        force_archives: dict[str, EntryArchive] = {}
        supercell = supercells[0]
        for n in range(3):
            # for n, supercell in enumerate(supercells):
            calc_dir = f'phonopy-FHI-aims-displacement-{str(n + 1).zfill(n_pad)}'
            calc_file = search_files(
                '*out', os.path.join(maindir, calc_dir), re_pattern=f'{calc_dir}.out'
            )
            if not calc_file:
                self.logger.error('No FHI-aims phonon calculation file found.')
                break

            match = re.match(r'.+?/raw/(.+)', calc_file[0])
            if not match:
                break

            # TODO put a try here, wait until archive is processed
            archive, forces = get_forces(
                match.group(1), supercell, main_archive if n == 0 else None
            )
            force_archives[f'supercell {n}'] = archive
            force_sets.append(forces)

        try:
            phonopy_obj.forces = force_sets
            phonopy_obj.produce_force_constants()
        except Exception:
            self.logger.error('Error producing force constants.')

        return phonopy_obj, force_archives

    def write_to_archive(  # noqa: PLR0915, PLR0912
        self,
    ) -> None:
        mainfile, main_archive = require_archive_inputs(
            self, 'FHI-aims archive writing'
        )

        out_parser = FHIAimsOutMappingParser(logger=self.logger)
        if self.parsed_text_parser is not None:
            out_parser.text_parser = self.parsed_text_parser
            out_parser._filepath = mainfile
            out_parser._data_object = self.parsed_text_parser
        else:
            parser_class = (
                FHIAimsOutFileParserLine if self.line_parsing else FHIAimsOutFileParser
            )
            out_parser.text_parser = parser_class(logger=self.logger)
            out_parser.text_parser.line_parsing = self.line_parsing
            out_parser.text_parser.allow_overlap = self.line_parsing
            out_parser.filepath = mainfile
        text_parsers = [out_parser.data_object]

        archive_handler = FHIAimsMetainfoParser(logger=self.logger)
        archive_handler.annotation_key = self.annotation_key

        main_archive.data = Simulation(program=Program(name='FHI-aims'))
        archive_handler.data_object = main_archive.data

        out_parser.convert(archive_handler, remove=False)

        # separate parsing of dos due to a problem with mapping physical
        # property variables
        dos_keys = (
            'total_dos_files',
            'species_projected_dos_files',
            'atom_projected_dos_files',
        )
        has_dos = any(
            section.get(key)
            for name in FHIAimsOutMappingParser._section_names
            for section in (out_parser.data.get(name) or [])
            for key in dos_keys
        )
        if has_dos:
            archive_handler.annotation_key = fhiaims.TEXT_DOS_KEY
            out_parser.convert(archive_handler, remove=False)

        # workflow — polymorphic convergence targets are built here and assigned
        # after convert() (see below).
        force_threshold = out_parser.data.get('convergence_forces')
        energy_threshold = out_parser.data.get('convergence_energy')

        workflow_key = None
        convergence_targets = None
        single_point_convergence_targets = None
        if out_parser.data.get('geometry_optimization'):
            workflow_key = fhiaims.GEO_OPT_WORKFLOW_KEY
            main_archive.workflow2 = GeometryOptimization()
            # `method` is created + filled by convert() via the geo_opt annotations.
            if force_threshold is not None:
                convergence_targets = [
                    ForceConvergenceTarget(
                        threshold=force_threshold, threshold_type='maximum'
                    )
                ]
            if energy_threshold is not None:
                single_point_convergence_targets = [
                    EnergyConvergenceTarget(
                        threshold=energy_threshold, threshold_type='absolute'
                    )
                ]
        elif out_parser.data.get('molecular_dynamics'):
            workflow_key = fhiaims.MD_WORKFLOW_KEY
            main_archive.workflow2 = MolecularDynamics()
        else:
            # single point: populated manually, not via convert() (its `.@` root
            # mapper would clear the un-annotated `method`).
            main_archive.workflow2 = SinglePoint()
            main_archive.workflow2.method = SinglePointMethod()
            n_max_iterations = out_parser.data.get('max_scf_iterations')
            if n_max_iterations is not None:
                main_archive.workflow2.method.n_max_iterations = n_max_iterations
            if energy_threshold is not None:
                main_archive.workflow2.method.convergence_targets = [
                    EnergyConvergenceTarget(
                        threshold=energy_threshold, threshold_type='absolute'
                    )
                ]

        if workflow_key:
            archive_handler.data_object = main_archive.workflow2
            archive_handler.annotation_key = workflow_key
            out_parser.convert(archive_handler)

            # assign polymorphic targets after convert() (it rebuilds subsections
            # as their declared base type).
            if convergence_targets is not None:
                main_archive.workflow2.method.convergence_targets = convergence_targets
            if single_point_convergence_targets is not None:
                main_archive.workflow2.method.single_point_convergence_targets = (
                    single_point_convergence_targets
                )

        child_archives = self.child_archives or {}
        gw_archive = child_archives.get('GW')
        if gw_archive is not None:
            main_archive.workflow2.name = 'DFT'

            # GW single point
            parser = FHIAimsArchiveWriter()
            parser.annotation_key = fhiaims.TEXT_GW_KEY
            parser.parsed_text_parser = out_parser.text_parser
            parser.write(mainfile, gw_archive, self.logger)
            gw_archive.workflow2.name = 'GW'

            # DFT-GW workflow
            child_archives['GW_workflow'].workflow2 = DFTGWWorkflow(
                tasks=[
                    TaskReference(task=main_archive.workflow2),
                    TaskReference(task=gw_archive.workflow2),
                ]
            )

        write_parsed_blocks(main_archive, text_parsers)

        phonon_archive = child_archives.get('phonon')
        if phonon_archive is not None:
            # TODO generalize this to a parser/normalizer
            # create phonony object
            phonopy_obj, force_archives = self.build_phonopy_object()
            # run phonopy calculation and fill phonon archive
            try:
                phonopy_obj_to_archive(phonopy_obj, phonon_archive, self.logger)
            except Exception:
                self.logger.error('Failed to run phonopy.')
            # link calculations and phonon workflow
            phonon_workflow = Phonon(
                # unit cell
                inputs=[
                    Link(
                        name='Input system',
                        section=phonon_archive.data.model_system[0],
                    )
                ],
                tasks=[
                    # SimulationTask(name='Supercell generation'),
                    *[
                        SimulationTaskReference(
                            task=a.workflow2,
                        )
                        for k, a in force_archives.items()
                        if a.workflow2
                    ],
                    SimulationTaskReference(task=phonon_archive.workflow2),
                ],
            )
            child_archives['phonon_workflow'].workflow2 = phonon_workflow
            phonon_workflow.tasks[0].inputs.extend(phonon_workflow.inputs)
            for archive in force_archives.values():
                if not archive.workflow2:
                    continue
                archive.workflow2.normalize(archive, self.logger)
                phonon_workflow.tasks[0].outputs.extend(archive.workflow2.inputs)

        # close file contexts
        out_parser.close()
        archive_handler.close()


class FHIAimsParser(MatchingParser):
    """
    Main parser interface to NOMAD.
    """

    def __init__(self, **kwargs) -> None:
        line_parsing = kwargs.pop('line_parsing', False)
        super().__init__(**kwargs)
        self.archive_writer = FHIAimsArchiveWriter()
        self.archive_writer.line_parsing = line_parsing

    def is_mainfile(
        self,
        filename: str,
        mime: str,
        buffer: bytes,
        decoded_buffer: str,
        compression: str | None = None,
    ) -> bool | Iterable[str]:
        is_mainfile = super().is_mainfile(
            filename=filename,
            mime=mime,
            buffer=buffer,
            decoded_buffer=decoded_buffer,
            compression=compression,
        )
        children = []
        if is_mainfile:
            # gw calculation
            match = re.search(RE_GW_FLAG, decoded_buffer)
            if match:
                gw_flag = match[1]
            else:
                gw_flag = None
                with open(filename) as f:
                    while True:
                        line = f.readline()
                        match = re.match(RE_GW_FLAG, f'\n{line}')
                        if match:
                            gw_flag = match[1]
                            break
                        if not line:
                            break
            if gw_flag in FHIAimsOutMappingParser._gw_flag_map.keys():
                children = ['GW', 'GW_workflow']
            if not children:
                # phonon calculation
                match = re.search(r'.*/phonopy-FHI-aims-displacement-0+1/.*', filename)
                if match:
                    children = ['phonon', 'phonon_workflow']

        if children:
            # TODO not possible at the moment to redefine level
            # self.level = 1
            self.creates_children = True

        return children or is_mainfile

    def parse(
        self,
        mainfile: str,
        archive: EntryArchive,
        logger: BoundLogger | None = None,
        child_archives: dict[str, EntryArchive] | None = None,
    ) -> None:
        def prepare(legacy_parser):
            if hasattr(legacy_parser, 'out_parser'):
                _extend_legacy_out_parser(legacy_parser.out_parser)
            if child_archives is not None:
                legacy_parser._child_archives = child_archives

        legacy_parser = LegacyParserRunner(
            'electronicparsers.fhiaims.parser.FHIAimsParser'
        ).run(mainfile, archive, logger, prepare=prepare)
        writer = self.archive_writer
        writer.parsed_text_parser = getattr(legacy_parser, 'out_parser', None)
        try:
            writer.write(
                mainfile, archive, as_structured_logger(logger), child_archives
            )
        finally:
            writer.parsed_text_parser = None

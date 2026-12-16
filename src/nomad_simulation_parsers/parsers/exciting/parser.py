import os
from pathlib import Path
from typing import Any, NotRequired, TypedDict

import numpy as np
import pint
from nomad.datamodel.datamodel import EntryArchive
from nomad.parsing import MatchingParser
from nomad.units import ureg
from nomad_file_parser import ArchiveWriter
from nomad_file_parser.mapping_parser import (
    MetainfoParser,
    TextParser,
    XMLParser,
)
from nomad_simulations.schema_packages.basis_set import (
    BasisSetContainer,
    MuffinTinRegion,
)
from nomad_simulations.schema_packages.general import Program, Simulation
from nomad_simulations.schema_packages.workflow.general import (
    DensityConvergenceTarget,
    EnergyConvergenceTarget,
    ForceConvergenceTarget,
    PotentialConvergenceTarget,
    WorkflowConvergenceTarget,
)
from nomad_simulations.schema_packages.workflow.geometry_optimization import (
    GeometryOptimization,
    GeometryOptimizationMethod,
)
from nomad_simulations.schema_packages.workflow.single_point import (
    SinglePoint,
    SinglePointMethod,
)
from pint import Quantity
from structlog.stdlib import (
    BoundLogger,
)

from nomad_simulation_parsers.parsers.utils.archive import require_archive_inputs
from nomad_simulation_parsers.parsers.utils.general import (
    calculate_band_gap_from_occupations,
    resolve_model_system_links,
    search_files,
    write_parsed_blocks,
)
from nomad_simulation_parsers.parsers.utils.logging import as_structured_logger
from nomad_simulation_parsers.schema_packages import exciting

from .eigval_parser import EigvalFileParser
from .info_parser import InfoFileParser

ConvergenceThresholdMapping = TypedDict(
    'ConvergenceThresholdMapping',
    {
        'class': type[WorkflowConvergenceTarget],
        'threshold_type': str,
        'type': NotRequired[str],
    },
)

convergence_threshold_mapping: dict[str, ConvergenceThresholdMapping] = {
    'x_exciting_effective_potential_convergence': {
        'class': PotentialConvergenceTarget,
        'threshold_type': 'absolute',
    },
    'x_exciting_energy_convergence': {
        'class': EnergyConvergenceTarget,
        'threshold_type': 'absolute',
    },
    'x_exciting_charge_convergence': {
        'class': DensityConvergenceTarget,
        'threshold_type': 'absolute',
        'type': 'charge_abs',
    },
    'x_exciting_IBS_force_convergence': {
        'class': ForceConvergenceTarget,
        'threshold_type': 'absolute',
    },
}


class XCFunctionalMapping(TypedDict):
    key: str
    components: list[str]


XC_FUNCTIONAL_MAP: dict[int, XCFunctionalMapping] = {
    2: {
        'key': 'LDA_PZ',
        'components': ['LDA_C_PZ', 'LDA_X'],
    },
    3: {
        'key': 'LDA_PW',
        'components': ['LDA_C_PW', 'LDA_X'],
    },
    4: {
        'key': 'XALPHA',
        'components': ['LDA_C_XALPHA'],
    },
    5: {
        'key': 'VBH',
        'components': ['LDA_C_VBH'],
    },
    20: {
        'key': 'PBE',
        'components': ['GGA_C_PBE', 'GGA_X_PBE'],
    },
    21: {
        'key': 'PBE_R',
        'components': ['GGA_C_PBE', 'GGA_X_PBE_R'],
    },
    22: {
        'key': 'PBESOL',
        'components': ['GGA_C_PBE_SOL', 'GGA_X_PBE_SOL'],
    },
    26: {
        'key': 'WC',
        'components': ['GGA_C_PBE', 'GGA_X_WC'],
    },
    30: {
        'key': 'AM05',
        'components': ['GGA_C_AM05', 'GGA_X_AM05'],
    },
    300: {
        'key': 'AC_PBE',
        'components': ['GGA_C_BGCP', 'GGA_X_PBE'],
    },
    406: {
        'key': 'PBE0',
        'components': ['HYB_GGA_XC_PBEH'],
    },
    408: {
        'key': 'HSE06',
        'components': ['HYB_GGA_XC_HSE06'],
    },
}


class ExcitingMetainfoParser(MetainfoParser):
    pass


class InfoParser(TextParser):
    def get_xc_functional_key(self, xc_type: int) -> str | None:
        functional = XC_FUNCTIONAL_MAP.get(xc_type)
        return functional['key'] if functional else None

    def get_xc_functional_components(self, xc_type: int) -> list[dict[str, Any]]:
        functional = XC_FUNCTIONAL_MAP.get(xc_type)
        if functional is None:
            return []
        return [{'libxc': name} for name in functional['components']]

    def get_forces(self, source: dict[str, Any]) -> dict[str, Any]:
        return dict(
            forces=source.get('forces'),
            n_points=len(source.get('forces', [])),
            rank=[3],
        )

    def get_configurations(self, root: dict[str, Any]) -> list[dict[str, Any]]:
        configurations = [
            root[key] for key in ['groundstate', 'hybrids'] if root.get(key)
        ]
        optimization = root.get('structure_optimization')
        if optimization:
            configurations.extend(optimization.get('optimization_step', []))
            configurations.append(optimization)
        # set final to last scf iteration
        for config in configurations:
            if not config.get('final') and config.get('scf_iteration'):
                config['final'] = config.get('scf_iteration')[-1]

        mapped_configurations = [
            # TODO do we really want to assign the initial atomic positions?
            self.get_atoms(config.get('atomic_positions', {}))
            for config in configurations
        ]
        merged = []
        for n, config in enumerate(mapped_configurations):
            # Each block is one configuration and its outputs, which state its index.
            entry = {**config, **configurations[n], 'configuration_index': n}
            merged.append(entry)
        return merged

    def get_representative_configuration_index(
        self, root: dict[str, Any]
    ) -> int | None:
        """Index of the representative configuration: the last one for a structure
        optimization.

        Returns:
            The last index for a structure optimization, 0 for a single
            configuration, and `None` when there is no configuration or several
            without a structure optimization (e.g. ground state and hybrids).
        """
        n_configurations = len(self.get_configurations(root))
        if not n_configurations:
            return None
        if root.get('structure_optimization'):
            return n_configurations - 1
        if n_configurations == 1:
            return 0
        return None

    def get_system_definitions(self, root: dict[str, Any]) -> list[dict[str, Any]]:
        """The single system definition of the run, from the atoms of the first
        configuration: they do not change during a structure optimization.

        Returns:
            One definition with the atoms, the periodic boundary conditions and the
            index of the representative configuration, or an empty list when there
            is no configuration.
        """
        configurations = self.get_configurations(root)
        if not configurations:
            return []
        return [
            dict(
                atoms=configurations[0].get('atoms'),
                periodic_boundary_conditions=configurations[0].get(
                    'periodic_boundary_conditions'
                ),
                representative_configuration_index=(
                    self.get_representative_configuration_index(root)
                ),
            )
        ]

    @staticmethod
    def _get_species_atoms(species_list: list[dict]) -> list[dict]:
        atoms = []
        exclude = {'positions', 'positions_format', 'radial_points'}

        for species in species_list:
            positions = species.get('positions')
            if positions is None:
                continue

            atom = {k: v for k, v in species.items() if k not in exclude}
            atoms.extend([atom] * len(positions))

        return atoms

    def get_atoms(self, source: dict[str, Any]) -> dict[str, Any]:
        positions = source.get('positions')
        initial = self.data.get('initialization', {})
        lattice_vectors = initial.get('lattice_vectors')
        if positions is not None and source.get('positions_format') == 'lattice':
            positions = (
                np.dot(positions, lattice_vectors.magnitude) * lattice_vectors.units
            )
        if positions is None:
            positions = []
            for species in initial.get('species', []):
                positions_specie = species.get('positions')
                if species.get('positions_format') == 'lattice':
                    positions_specie = np.dot(
                        positions_specie, lattice_vectors.magnitude
                    )
                positions.extend(positions_specie)
            positions = positions * lattice_vectors.units
        atoms = self._get_species_atoms(initial.get('species', []))
        if not atoms:
            atoms = [dict(symbol=s) for s in source.get('symbols', [])]

        return dict(
            positions=(
                np.array(positions, dtype=np.float64) * ureg.bohr
                if not hasattr(positions, 'magnitude')
                else positions
            ),
            atoms=atoms,
            lattice_vectors=lattice_vectors,
            periodic_boundary_conditions=[True, True, True]
            if lattice_vectors is not None
            else None,
        )

    def get_muffin_tin_species_scope(
        self, species_file: str | None, species_list: list[dict] | None
    ) -> list[str]:
        """Resolve muffin-tin species references from the exciting species file."""
        if species_file is None or species_list is None:
            return []
        atoms = self._get_species_atoms(species_list)

        species_scope = [
            f'#/data/model_system/system_definitions/0/particle_states/{i}'
            for i, atom in enumerate(atoms)
            if atom.get('file') == species_file
        ]

        if not species_scope:
            self.logger.warning(
                'Could not find matching exciting species for file: %s',
                species_file,
            )

        return species_scope

    def get_geometry_convergence(
        self, source: dict[str, Any]
    ) -> list[ForceConvergenceTarget]:
        structure_optimization = source.get('structure_optimization')
        if structure_optimization is None:
            return []
        threshold = structure_optimization.get('force_target')
        if threshold is None:
            return []
        threshold = threshold.to('newton')
        convergence = [
            ForceConvergenceTarget(
                threshold=threshold,
                threshold_type='maximum',
            )
        ]
        # convergence.extend(self.get_single_point_convergence(source))
        return convergence

    def get_single_point_convergence(self, source: dict[str, Any]) -> list:
        groundstate = source.get('groundstate')
        if groundstate is None:
            return []
        scf_iterations = groundstate.get('scf_iteration', [])
        if not scf_iterations:
            return []
        last_iteration = scf_iterations[-1]

        convergence_targets = []
        for key_, info_ in convergence_threshold_mapping.items():
            quantity = last_iteration.get(key_, None)
            if quantity is None:
                continue
            # Keep pint quantity; metainfo handles conversion based on
            # target Quantity units.
            threshold_value = quantity[1]

            target_kwargs = {
                'threshold': threshold_value,
                'threshold_type': info_['threshold_type'],
            }
            if 'type' in info_:
                target_kwargs['type'] = info_['type']
            target = info_['class'](**target_kwargs)
            convergence_targets.append(target)
        return convergence_targets

    def get_scf_steps(self, source: dict[str, Any]) -> dict[str, Any]:
        scf_steps = source.get('groundstate', {}).get('scf_iteration', [])
        energies = []
        wall_times = []
        delta_energies: list[pint.Quantity] = []
        delta_potential: list[pint.Quantity] = []
        delta_charge: list[pint.Quantity] = []
        delta_force: list[pint.Quantity] = []

        def safe_append(source, value_name, unit_conversion, out):
            # Append values only if they exist for the current step
            value = source.get(value_name)
            if value is None:
                return
            out.append(value.to(unit_conversion)[0])

        for idx, step in enumerate(scf_steps):
            energies.append(step.get('energy_total').to('joule'))
            wall_times.append(step.get('time_physical').to('seconds').magnitude)
            safe_append(step, 'x_exciting_energy_convergence', 'joule', delta_energies)
            safe_append(
                step,
                'x_exciting_effective_potential_convergence',
                'joule',
                delta_potential,
            )
            safe_append(step, 'x_exciting_charge_convergence', 'coulomb', delta_charge)
            safe_append(step, 'x_exciting_IBS_force_convergence', 'newton', delta_force)
        durations = []
        # compute duration by subtracting previous step from cumulative time
        for idx, time in enumerate(wall_times):
            if idx == 0:
                duration = time
            else:
                duration = time - wall_times[idx - 1]
            durations.append(duration)
        out = {'energies_total': energies, 'durations': durations}
        for name, values in zip(
            [
                'delta_energies_total',
                'delta_potential_rms',
                'delta_charge_abs',
                'delta_force_abs',
            ],
            [delta_energies, delta_potential, delta_charge, delta_force],
        ):
            if len(values) > 0:
                out[name] = values
        return out

    def get_fermi_energy(self, source: dict[str, Any]) -> Any:
        """Resolve Fermi energy from INFO payload (legacy-equivalent source)."""
        if source is None:
            return None
        groundstate = source.get('groundstate') or {}

        # Prefer finalized value when available.
        final = groundstate.get('final') or {}
        fermi = final.get('x_exciting_fermi_energy')
        if fermi is not None:
            return fermi

        # Fallback to last SCF iteration.
        scf_iterations = groundstate.get('scf_iteration') or []
        if scf_iterations:
            fermi = scf_iterations[-1].get('x_exciting_fermi_energy')
            if fermi is not None:
                return fermi
        return None

    def get_is_spin_polarized(self, spin_treatment: str | None) -> bool | None:
        """
        Map the exciting spin treatment onto `ModelMethod.is_spin_polarized`.

        Returns:
            `True` or `False` for `'spin-polarised'` or `'spin-unpolarised'`.
            `None` without a warning when `spin_treatment` is absent.
            `None` with a warning when the `spin_treatment` is not recognised.
        """
        if spin_treatment is None:
            return None
        is_spin_polarized = {
            'spin-unpolarised': False,
            'spin-polarised': True,
        }.get(spin_treatment)
        if is_spin_polarized is None:
            self.logger.warning('Unknown exciting spin treatment: %s', spin_treatment)
        return is_spin_polarized

    def get_smearing_kind(
        self, smearing_kind: str | list[str | int] | None
    ) -> str | None:
        """
        Map the exciting smearing scheme onto `Smearing.kind`.

        Returns:
            The matching `Smearing.kind` value for a recognised scheme.
            `None` without a warning when the scheme is absent or empty.
            `None` with a warning when the scheme is not recognised.
        """
        # the reader returns a multi-word scheme as a list of tokens
        if isinstance(smearing_kind, list):
            smearing_kind = ' '.join(str(token) for token in smearing_kind)
        if not smearing_kind:
            return None
        smearing_kind = ' '.join(smearing_kind.split())
        kind = {
            'Fermi-Dirac': 'Fermi-Dirac',
            'Gaussian': 'Gaussian',
            'Methfessel-Paxton order 1, Phys. Rev. B 40, 3616 (1989)': (
                'Methfessel-Paxton 1'
            ),
            'Methfessel-Paxton order 2, Phys. Rev. B 40, 3616 (1989)': (
                'Methfessel-Paxton 2'
            ),
            'Extended linear tetrahedron method': 'Tetrahedra linear',
            'Square-wave impulse': 'Square-wave',
        }.get(smearing_kind)
        if kind is None:
            self.logger.warning('Unknown exciting smearing scheme: %s', smearing_kind)
        return kind

    def get_k_mesh(self, initialization: dict[str, Any]) -> list[dict[str, Any]]:
        """
        Map the exciting k-point grid onto `KSpace.k_mesh`.

        Returns:
            A one-element list with the `KMesh` `grid`, `n_total_points`,
            `n_reduced_points` and `dimensionality` when `initialization` holds a
            `kpoint_grid`; `n_reduced_points` is `None` when the reduced count is
            absent.
            A one-element list with only `n_reduced_points` when the grid is absent
            but the reduced count is present.
            An empty list, so that no `KMesh` is created, when both are absent.
            `n_reduced_points` awaits its `KMesh` quantity and is dropped until then.
        """
        grid = initialization.get('kpoint_grid')
        n_reduced_points = initialization.get('x_exciting_number_kpoints')
        if grid is None and n_reduced_points is None:
            return []
        k_mesh = {'n_reduced_points': n_reduced_points}
        if grid is not None:
            k_mesh.update(
                grid=grid,
                n_total_points=int(np.prod(grid)),
                dimensionality=len(grid),
            )
        return [k_mesh]


class InputXMLParser(XMLParser):
    def get_xc_functionals(self, xc_funcs: dict[str, str]) -> list[dict[str, str]]:
        return [dict(libxc=val, type=key) for key, val in xc_funcs.items()]


class BandstructureXMLParser(XMLParser):
    n_spin = 1

    def get_k_path(self, source: dict[str, Any]) -> dict[str, Any]:
        def as_list(value: Any) -> list[Any]:
            if value is None:
                return []
            if isinstance(value, list):
                return value
            return [value]

        def parse_coord(coord: Any) -> np.ndarray | None:
            if coord is None:
                return None
            if isinstance(coord, str):
                coord = coord.split()
            try:
                parsed = np.array(coord, dtype=float)
            except Exception:
                return None
            if parsed.shape != (3,):
                return None
            return parsed

        bandstructure = source.get('bandstructure', {})

        # Prefer explicit point coordinates from the first band.
        points: list[np.ndarray] = []
        bands = as_list(bandstructure.get('band'))
        if bands:
            band_points = as_list(bands[0].get('point'))
            for point in band_points:
                coord = parse_coord(point.get('@coord'))
                if coord is not None:
                    points.append(coord)

        k_path: dict[str, Any] = {}
        if points:
            k_path['n_line_points'] = len(points)
            k_path['points'] = np.array(points, dtype=float)

        # Capture high-symmetry labels and vertices when available.
        high_symmetry_names: list[str] = []
        high_symmetry_values: list[np.ndarray] = []
        for vertex in as_list(bandstructure.get('vertex')):
            label = vertex.get('@label')
            coord = parse_coord(vertex.get('@coord'))
            if label is None or coord is None:
                continue
            high_symmetry_names.append(label)
            high_symmetry_values.append(coord)

        if high_symmetry_names and high_symmetry_values:
            k_path['high_symmetry_path_names'] = high_symmetry_names
            k_path['high_symmetry_path_values'] = np.array(high_symmetry_values)

        return k_path

    def get_bandstructures(self, source: dict[str, Any]) -> list[dict[str, Any]]:
        # TODO determine format for spin pol case
        energy_values = [
            p['@eval'] for b in source['bandstructure']['band'] for p in b['point']
        ]
        n_spin = source.get('n_spin', self.n_spin)
        n_band = len(source['bandstructure']['band']) // n_spin
        n_kpoints = len(source['bandstructure']['band'][0]['point'])
        energies = np.array(energy_values, dtype=float).reshape(
            (n_spin, n_band, n_kpoints)
        )
        k_path = self.get_k_path(source)
        return [
            dict(
                energies=e.T * ureg.hartree,
                n_states=n_band,
                n_kpoints=n_kpoints,
                k_path=k_path,
            )
            for e in energies
        ]

    def reshape_coords(self, source: list[str]) -> np.ndarray:
        return np.array([v.split() for v in source], dtype=float)


class DosXMLParser(XMLParser):
    def to_float(self, source: list[str]) -> np.ndarray:
        return np.array(source, dtype=float)

    def get_dos(self, source: dict[str, Any]) -> dict[str, Any]:
        return dict(
            dos=np.array([p['@dos'] for p in source.get('point', [])], dtype=float),
            energy=np.array([p['@e'] for p in source.get('point', [])], dtype=float),
        )


class EigvalParser(TextParser):
    def get_eigenvalues(self, source: dict[str, Any]):
        eigs_occs = source.get('eigenvalues_occupancies')
        if not eigs_occs:
            return []
        eigs = np.array([v.get('eigenvalues') for v in eigs_occs])
        occs = np.array([v.get('occupancies') for v in eigs_occs])

        return [
            dict(
                eigenvalues=eigs[:, spin, :],
                occupancies=occs[:, spin, :],
                # n_states printed on file is actual n of states * n spin channels
                n_states=len(eigs[0][spin]),
            )
            for spin in range(len(eigs[0]))
        ]

    def get_band_gaps(self, source: dict[str, Any]) -> list[dict[str, Any]]:
        """Calculate band gaps across all k-points for each spin channel."""
        eigs_occs = source.get('eigenvalues_occupancies') or []
        if not eigs_occs:
            return []

        n_spin = len(eigs_occs[0].get('eigenvalues', []))
        if n_spin == 0:
            return []

        band_gaps = []
        for spin in range(n_spin):
            # Concatenate over k-points so the gap is computed globally.
            eigenvalues = []
            occupations = []
            for kpoint in eigs_occs:
                eigs = np.asarray(kpoint.get('eigenvalues'))
                occs = np.asarray(kpoint.get('occupancies'))
                if eigs.size == 0 or occs.size == 0:
                    continue
                if spin >= eigs.shape[0] or spin >= occs.shape[0]:
                    continue
                eigenvalues.append(eigs[spin])
                occupations.append(occs[spin])
            if not eigenvalues:
                continue

            gap = calculate_band_gap_from_occupations(
                np.concatenate(eigenvalues), np.concatenate(occupations)
            )
            if gap is None:
                continue
            if n_spin > 1:
                gap['spin_channel'] = spin
            band_gaps.append(gap)

        return band_gaps


class SpeciesXMLParser(XMLParser):
    lmaxapw: int | None

    @staticmethod
    def _expand_apw_plus_lo(apw: dict, l_value: int) -> list[dict]:
        """
        Expand an exciting `apw+lo` definition into an APW and a local orbital.

        The local orbital uses matching orders 0 and 1.

        Parameters
        ----------
        apw
            Parsed exciting `apw+lo` basis definition.
        l_value
            Angular-momentum channel index.

        Returns
        -------
        list[dict]
            Two orbital definitions: an APW and a local orbital.
        """
        orbitals = [
            {
                **apw,
                '@l': str(l_value),
                '@type': 'apw',
            }
        ]

        wf_parameters = {
            key: apw[key] for key in ('@trialEnergy', '@searchE') if key in apw
        }

        orbitals.append(
            {
                '@l': str(l_value),
                'wf': [
                    {
                        '@matchingOrder': str(order),
                        **wf_parameters,
                    }
                    for order in (0, 1)
                ],
            }
        )

        return orbitals

    def build_l_channels(self, basis: dict | None) -> list[dict]:
        """
        Build angular-momentum channels from an exciting basis definition.

        For each angular-momentum value from 0 through `lmaxapw`, create
        a channel using the custom basis definition, if available, or the
        default definition. Definitions of type `apw+lo` are expanded into
        APW and local orbitals. Additional local orbitals are included
        in their respective channels.

        Parameters
        ----------
        basis
            Parsed basis-set data containing the default, custom, and
            local-orbital basis definitions. If ``None`` or empty, no
            channels are returned.

        Returns
        -------
        list[dict]
            Basis-set channels indexed by angular-momentum value. Each
            channel contains its ``l`` value and the associated orbital
            definitions.
        """
        if not basis:
            return []
        l_max = getattr(self, 'lmaxapw', None)
        if l_max is None:
            self.logger.warning(
                'Cannot build exciting angular-momentum channels: missing lmaxapw.'
            )
            return []

        def as_list(value):
            if value is None:
                return []
            return value if isinstance(value, list) else [value]

        default = basis.get('default')

        customs = {
            int(item['@l']): item
            for item in as_list(basis.get('custom'))
            if item is not None and item.get('@l') is not None
        }

        local_orbitals: dict[int, list[dict[str, Any]]] = {}
        for lo in as_list(basis.get('lo')):
            if lo is None or lo.get('@l') is None:
                self.logger.warning(
                    'Skipping exciting local orbital: missing angular momentum l.'
                )
                continue

            l_value = int(lo['@l'])
            local_orbitals.setdefault(l_value, []).append(lo)

        channels = []

        for l_value in range(int(l_max) + 1):
            orbitals = []
            apw = customs.get(l_value, default)
            if apw is None:
                self.logger.warning(
                    'Missing exciting basis definition for l=%s: '
                    'neither default nor custom is available.',
                    l_value,
                )
            elif apw.get('@type') == 'apw+lo':
                orbitals.extend(self._expand_apw_plus_lo(apw, l_value))
            else:
                orbitals.append({**apw, '@l': str(l_value)})

            orbitals.extend(local_orbitals.get(l_value, []))
            channels.append(
                {
                    'name': l_value,
                    'orbitals': orbitals,
                }
            )
        return channels

    def _get_orbital_values(self, orbital: dict | None, key: str):
        if not orbital:
            return None

        if 'wf' in orbital:
            wf = orbital['wf']
            if isinstance(wf, dict):
                wf = [wf]
            return [item.get(key) for item in wf]

        orbital_type = orbital.get('@type')
        if orbital_type is None:
            return None

        n_terms = {
            'apw': 1,
            'lapw': 2,
        }.get(orbital_type)

        if n_terms is None:
            return None

        value = orbital.get(key)

        if value is None:
            return None

        return [value] * n_terms

    def get_orbital_energy_parameter(self, orbital: dict | None) -> Quantity | None:
        """Extract orbital energy parameters as an array with Hartree units."""
        energies = self._get_orbital_values(orbital, '@trialEnergy')

        if not energies or any(value is None for value in energies):
            return None

        return np.array([float(value) for value in energies]) * ureg.hartree

    def get_energy_status(self, orbital: dict | None) -> list[str] | None:
        """Extract orbital energy optimization statuses from exciting XML."""
        values = self._get_orbital_values(orbital, '@searchE')

        if not values:
            return None

        mapping = {
            'false': 'fixed',
            'true': 'initial',
        }
        normalized_values = [str(value).lower() for value in values]

        if any(value not in mapping for value in normalized_values):
            self.logger.warning(
                'Unknown exciting orbital energy search status: %s',
                values,
            )
            return None
        return [mapping[value] for value in normalized_values]

    def get_orbital_differential_order(self, orbital: dict | None) -> np.ndarray | None:
        """Extract orbital differential orders from an exciting XML definition."""
        if not orbital:
            return None

        if 'wf' in orbital:
            orders = self._get_orbital_values(orbital, '@matchingOrder')
        else:
            orbital_type = orbital.get('@type')
            if orbital_type is None:
                return None
            orders = {
                'apw': [0],
                'lapw': [0, 1],
            }.get(orbital_type)
            if orders is None:
                self.logger.warning(
                    'Unknown exciting orbital type: %s',
                    orbital_type,
                )

        if not orders or any(order is None for order in orders):
            return None

        return np.array(orders, dtype=np.int32)


class ExcitingArchiveWriter(ArchiveWriter):
    def write_to_archive(self) -> None:  # noqa: PLR0912, PLR0915
        mainfile, archive = require_archive_inputs(self, 'exciting archive writing')

        maindir = os.path.dirname(mainfile)
        mainbase = os.path.basename(mainfile)
        text_parsers = []

        # mainfile INFO.OUT parser
        info_parser = InfoParser(logger=self.logger, text_parser=InfoFileParser())
        info_parser.filepath = mainfile

        data_parser = ExcitingMetainfoParser(
            logger=self.logger, data_object=Simulation(program=Program(name='exciting'))
        )
        data_parser.annotation_key = exciting.INFO_KEY
        info_parser.convert(data_parser)
        text_parsers.append(info_parser.data_object)

        if not info_parser.data:
            info_out = os.path.join(maindir, 'INFO.OUT')

            if os.path.isfile(info_out) and os.path.abspath(
                info_out
            ) != os.path.abspath(mainfile):
                info_parser.filepath = info_out
                info_parser.convert(
                    data_parser,
                    update_mode='merge',
                )

        simulation = data_parser.data_object

        regions = [
            component
            for method in simulation.model_method or []
            for setting in method.numerical_settings or []
            if isinstance(setting, BasisSetContainer)
            for component in setting.basis_set_components or []
            if isinstance(component, MuffinTinRegion)
        ]

        initialization = info_parser.data.get('initialization', {})
        species_list = initialization.get('species', [])
        if len(regions) != len(species_list):
            self.logger.warning(
                'Mismatch between exciting muffin-tin regions (%s) and species (%s).',
                len(regions),
                len(species_list),
            )
        else:
            for species, region in zip(species_list, regions):
                filename = species.get('file')
                if not filename:
                    self.logger.warning(
                        'Missing exciting species XML filename: %s',
                        species.get('name'),
                    )
                    continue

                xml_path = Path(maindir) / filename.strip()

                if not xml_path.is_file():
                    self.logger.warning(
                        'Missing exciting species XML file: %s',
                        species.get('name'),
                    )
                    continue

                xml_parser = SpeciesXMLParser(filepath=str(xml_path))
                xml_parser.lmaxapw = region.l_max

                xml_target = ExcitingMetainfoParser(
                    logger=self.logger,
                    data_object=MuffinTinRegion(),
                )
                xml_target.annotation_key = exciting.SPECIES_XML_KEY

                try:
                    xml_parser.convert(xml_target, update_mode='merge')
                    new_channels = xml_target.data_object.l_channels

                    if not new_channels:
                        self.logger.warning(
                            'No angular-momentum channels parsed '
                            'from exciting species XML: %s',
                            xml_path,
                        )
                        continue
                    region.l_channels.clear()
                    region.l_channels.extend(xml_target.data_object.l_channels)
                finally:
                    xml_parser.close()
                    xml_target.close()

        # read xc functionals from input.xml only if INFO.OUT did not already
        # populate them
        input_xml_files = (
            search_files('input.xml', maindir, re_pattern=mainbase)
            if not archive.m_xpath('data.model_method[0].xc.components')
            else []
        )
        if input_xml_files:
            input_xml_parser = InputXMLParser(
                filepath=input_xml_files[0], logger=self.logger
            )
            data_parser.annotation_key = exciting.INPUT_XML_KEY
            data_parser.data_object = simulation
            input_xml_parser.convert(data_parser)
            input_xml_parser.close()

        eigval_files = search_files('EIGVAL.OUT', maindir, re_pattern=mainbase)
        if eigval_files:
            eigval_parser = EigvalParser(
                filepath=eigval_files[0],
                logger=self.logger,
                text_parser=EigvalFileParser(),
            )
            data_parser.annotation_key = exciting.EIGVAL_KEY
            data_parser.data_object = data_parser.data_object
            eigval_parser.convert(data_parser, update_mode='merge')
            text_parsers.append(eigval_parser.data_object)
            eigval_parser.close()

        # bandstructure from bandstructure.xml
        bandstructure_files = search_files(
            'bandstructure.xml', maindir, re_pattern=mainbase
        )
        if bandstructure_files:
            bandstructure_parser = BandstructureXMLParser(
                filepath=bandstructure_files[0], logger=self.logger
            )
            # TODO set n_spin from info
            data_parser.annotation_key = exciting.BANDSTRUCTURE_XML_KEY
            bandstructure_parser.convert(data_parser, update_mode='merge')
            bandstructure_parser.close()

        # dos from dos.xml
        dos_files = search_files('dos.xml', maindir, re_pattern=mainbase)
        if dos_files:
            dos_parser = DosXMLParser(filepath=dos_files[0], logger=self.logger)
            data_parser.annotation_key = exciting.DOS_XML_KEY
            dos_parser.convert(data_parser, update_mode='merge')
            dos_parser.close()

        archive.data = data_parser.data_object
        resolve_model_system_links(archive.data, self.logger)

        # Apply legacy-equivalent Fermi reference shift to electronic spectra.
        fermi_energy = info_parser.get_fermi_energy(info_parser.data)
        if fermi_energy is not None:
            for output in archive.data.outputs or []:
                for band_structure in output.electronic_band_structures or []:
                    if band_structure.value is not None:
                        band_structure.value = band_structure.value + fermi_energy
                    if band_structure.highest_occupied is None:
                        band_structure.highest_occupied = fermi_energy

                for dos in output.electronic_dos or []:
                    if dos.energies is not None and dos.energies.points is not None:
                        dos.energies.points = dos.energies.points + fermi_energy
                    if dos.energies_origin is None:
                        dos.energies_origin = fermi_energy

        # workflow section
        # populate geometry optimization if present
        workflow: GeometryOptimization | SinglePoint
        if info_parser.text_parser.has_geometry_optimization():
            workflow = GeometryOptimization()
            workflow.method = GeometryOptimizationMethod()

            # Populate method using GEO_OPT_KEY annotations
            data_parser.data_object = workflow.method
            data_parser.annotation_key = exciting.GEO_OPT_KEY
            info_parser.convert(data_parser)

            # TODO: Investigate if mapping annotations can handle object
            # instantiation.
            # Currently, convergence targets are populated manually because:
            # 1. The mapping annotation system expects dict data from parsed files
            # 2. Our get_geometry_convergence() returns fully-formed metainfo objects
            # 3. The mapper cannot directly assign these objects; it tries to map
            # their fields.
            # Options to explore:
            # - Modify mapper to detect and handle object instances
            # - Change parser methods to return dicts that mapper can transform
            # - Keep manual population (current approach - clearer and more explicit)
            #
            # Keep this after info_parser.convert(); see the
            # `add_mapping_annotation` docstring for why the ordering matters.
            source_data = info_parser.data
            if source_data:
                convergence_targets = info_parser.get_geometry_convergence(source_data)
                if convergence_targets:
                    workflow.method.convergence_targets = convergence_targets

                # Also get single point convergence targets
                sp_convergence = info_parser.get_single_point_convergence(source_data)
                if sp_convergence:
                    workflow.method.single_point_convergence_targets = sp_convergence

            # Set the workflow with populated method
            workflow.method = data_parser.data_object
            archive.workflow2 = workflow
        else:  # here should come more standard workflows - for now only single point
            workflow = SinglePoint()
            workflow.method = SinglePointMethod()

            # Populate method using INFO_KEY annotations
            data_parser.data_object = workflow.method
            data_parser.annotation_key = exciting.INFO_KEY
            info_parser.convert(data_parser)

            # TODO: Same as above - manually populate convergence targets
            source_data = info_parser.data
            if source_data:
                sp_convergence = info_parser.get_single_point_convergence(source_data)
                if sp_convergence:
                    workflow.method.convergence_targets = sp_convergence

            # Set the workflow with populated method
            workflow.method = data_parser.data_object
            archive.workflow2 = workflow

        write_parsed_blocks(archive, text_parsers)

        # close parsers
        info_parser.close()
        data_parser.close()


class ExcitingParser(MatchingParser):
    """
    Main parser interface to NOMAD.
    """

    archive_writer = ExcitingArchiveWriter()

    def parse(
        self,
        mainfile: str,
        archive: EntryArchive,
        logger: BoundLogger | None = None,
        child_archives: dict[str, EntryArchive] | None = None,
    ):
        self.archive_writer.write(
            mainfile, archive, as_structured_logger(logger), child_archives
        )

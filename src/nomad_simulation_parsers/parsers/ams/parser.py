import os
from typing import Any

import numpy as np
import pint
from nomad.datamodel import EntryArchive
from nomad.parsing.parser import MatchingParser
from nomad.units import ureg
from nomad_file_parser import ArchiveWriter
from nomad_file_parser.mapping_parser import MetainfoParser, TextParser
from nomad_simulations.schema_packages.general import Program, Simulation
from nomad_simulations.schema_packages.workflow.general import (
    EnergyConvergenceTarget,
    ForceConvergenceTarget,
)
from nomad_simulations.schema_packages.workflow.geometry_optimization import (
    GeometryOptimization,
    GeometryOptimizationMethod,
)
from nomad_simulations.schema_packages.workflow.molecular_dynamics import (
    MolecularDynamics,
)
from nomad_simulations.schema_packages.workflow.single_point import (
    SinglePoint,
    SinglePointMethod,
)
from structlog.stdlib import BoundLogger

from nomad_simulation_parsers.parsers.utils.general import (
    calculate_band_gap_from_occupations,
    resolve_model_system_links,
    search_files,
    write_parsed_blocks,
)
from nomad_simulation_parsers.parsers.utils.logging import as_structured_logger
from nomad_simulation_parsers.schema_packages import ams

from .file_parser import OutParser
from .file_parser import RKFParser as RKFTextParser

MIN_TUPLE_FIELDS = 3


class MainfileParser(TextParser):
    # AMS reports the active functional per rung ('LDA:', 'Gradient Corrections:',
    # 'Meta-GGA:'); the highest present rung is the functional in effect. Map the
    # AMS spelling to a standard functional name; the schema expands the name into
    # LibXC components and derives `jacobs_ladder`. Unmapped strings pass through
    # unchanged (a single token is usually already a standard name).
    _ams_name_map = {
        'Becke Perdew': 'BP86',
        'Becke LYP': 'BLYP',
        'BP': 'BP86',
        'M06L': 'M06-L',
        'M06-L': 'M06-L',
    }

    def get_configurations(
        self, source: Any = None, with_geometry: bool = False
    ) -> list[Any]:
        """The steps of the run, each stamped with the index of its configuration.

        A step with a printed geometry is one configuration, and its outputs state
        its index. A step without one (e.g. the final single point after a geometry
        optimization) has no configuration, and its outputs stay unlinked.

        Returns:
            All steps, or only those with a geometry when `with_geometry` is set;
            an empty list when there is no step.
        """
        if source is None:
            return []
        steps = source if isinstance(source, list) else [source]
        configurations: list[Any] = []
        for step in steps:
            if step.get('labels_positions') is None:
                continue
            if hasattr(step, '__setitem__'):
                step['configuration_index'] = len(configurations)
            configurations.append(step)
        return configurations if with_geometry else steps

    def get_representative_configuration_index(
        self,
        source: Any = None,
        geometry_optimization: Any = None,
        molecular_dynamics: Any = None,
    ) -> int | None:
        """Index of the representative configuration: the last one for a geometry
        optimization, the first one for molecular dynamics.

        Returns:
            The last index for a geometry optimization, 0 for molecular dynamics or
            a single configuration, and `None` when there is no configuration.
        """
        n_configurations = len(self.get_configurations(source, with_geometry=True))
        if not n_configurations:
            return None
        if geometry_optimization is not None:
            return n_configurations - 1
        if molecular_dynamics is not None or n_configurations == 1:
            return 0
        return None

    def get_system_definitions(
        self,
        source: Any = None,
        geometry_optimization: Any = None,
        molecular_dynamics: Any = None,
    ) -> list[dict[str, Any]]:
        """The single system definition of the run, from the atoms and the cell of
        the first configuration: they do not change during a geometry optimization
        or molecular dynamics.

        Returns:
            One definition with the labels, the cell and the index of the
            representative configuration, or an empty list when there is no
            configuration.
        """
        configurations = self.get_configurations(source, with_geometry=True)
        if not configurations:
            return []
        return [
            dict(
                labels_positions=configurations[0].get('labels_positions'),
                lattice_vectors=configurations[0].get('lattice_vectors'),
                representative_configuration_index=(
                    self.get_representative_configuration_index(
                        source, geometry_optimization, molecular_dynamics
                    )
                ),
            )
        ]

    def get_functional_key(self, source: dict[str, Any]) -> str | None:
        for rung in ('MGGA', 'GGA', 'LDA'):
            value = (source.get(rung) or '').strip()
            if not value:
                continue
            return self._ams_name_map.get(value, value)
        return None

    def get_periodic_boundary_conditions(
        self, source: dict[str, Any] | Any
    ) -> list[bool] | None:
        non_periodic = [False, False, False]
        lattice_vectors = (
            source.get('lattice_vectors') if isinstance(source, dict) else source
        )
        if lattice_vectors is None:
            return non_periodic
        if hasattr(lattice_vectors, 'magnitude'):
            lattice_vectors = lattice_vectors.magnitude

        vectors = np.asarray(lattice_vectors)
        if vectors.size == 0:
            return non_periodic

        if vectors.ndim == 1:
            # Accept flattened lattice payloads.
            n_vectors = min(vectors.shape[0] // 3, 3)
        else:
            n_vectors = min(vectors.shape[0], 3)

        return [idx < n_vectors for idx in range(3)]

    def get_contributions(self, source: dict[str, Any]) -> list[dict[str, Any]]:
        return [
            dict(name=key, value=val) for key, val in source.items() if val is not None
        ]

    def get_eigenvalues(
        self, source: dict[str, Any] | list[np.ndarray]
    ) -> list[dict[str, np.ndarray | pint.Quantity]]:
        if source is None:
            return []

        if isinstance(source, dict):
            energies = source.get('energies', [])
            occupations = source.get('occupations', [])
        else:
            if not isinstance(source, tuple | list) or len(source) < MIN_TUPLE_FIELDS:
                return []
            # ``band_energy_ranges`` contains minimum and maximum energies
            # grouped by spin channel, followed by occupations. Preserve both
            # ranges as the energy axis for the mapped eigenvalue sections.
            energy_min, energy_max = source[:2]
            energies = [
                np.asarray([energy_min[spin], energy_max[spin]]) * ureg.hartree
                for spin in range(min(len(energy_min), len(energy_max)))
            ]
            occupations = source[2]

        nspin = max(len(energies), len(occupations))
        eigenvalues: list[dict[str, np.ndarray | pint.Quantity]] = [
            {} for _ in range(nspin)
        ]
        for n, energy in enumerate(energies):
            eigenvalues[n]['eigenvalues'] = energy
        for n, occupations in enumerate(occupations):
            eigenvalues[n]['occupations'] = occupations
        return [eig for eig in eigenvalues if eig]

    def get_band_gaps(self, source: Any) -> list[dict[str, Any]]:  # noqa: PLR0912
        if source is None:
            return []

        if hasattr(source, 'get'):
            value = source.get('value')
            if value is None:
                homo = source.get('energy_highest_occupied')
                lumo = source.get('energy_lowest_unoccupied')
                if homo is not None and lumo is not None:
                    value = lumo - homo
            if value is None:
                return []

            if hasattr(value, 'magnitude'):
                if value.magnitude < 0:
                    value = 0 * value.units
            else:
                value = max(0.0, value)

            band_gap = {'value': value}
            spin_channel = source.get('spin_channel')
            if spin_channel is not None:
                band_gap['spin_channel'] = spin_channel
            return [band_gap]

        # Fallback for parsed tuple/list payload used by AMS band-energy ranges.
        # Expected form: (energies, ..., occupations) with spin channels separated.
        if not isinstance(source, tuple | list) or len(source) < MIN_TUPLE_FIELDS:
            return []

        energies_channels = source[0] if isinstance(source[0], list) else []
        occupations_channels = source[2] if isinstance(source[2], list) else []
        if not energies_channels or not occupations_channels:
            return []

        band_gaps = []
        for spin_channel, energies_entry in enumerate(energies_channels):
            if spin_channel >= len(occupations_channels):
                continue
            occupation_data = occupations_channels[spin_channel]
            if not isinstance(occupation_data, list) or not occupation_data:
                continue
            occupations = np.asarray(occupation_data[0], dtype=float)
            energies = np.asarray(energies_entry, dtype=float)
            if (
                energies.size == 0
                or occupations.size == 0
                or energies.shape != occupations.shape
            ):
                continue

            # Use common utility for band gap calculation
            gap = calculate_band_gap_from_occupations(energies, occupations)
            if gap is not None:
                # Override spin channel from utility with AMS channel index
                gap['spin_channel'] = spin_channel
                band_gaps.append(gap)
        return band_gaps

    def get_dos(self, source: dict[str, Any]) -> list[dict[str, Any]]:
        if source is None:
            return []
        dos = source.get('dos')
        if dos is None:
            return []

        dos_dimensions = 2
        minimum_dos_columns = 2
        dos = np.asarray(dos)
        if dos.ndim != dos_dimensions or dos.shape[1] < minimum_dos_columns:
            return []

        energies = dos[:, 0]
        return [
            dict(energies=energies, value=values, spin_channel=spin_channel)
            for spin_channel, values in enumerate(dos[:, 1:].T)
        ]

    def get_scf_steps(self, source: dict[str, Any]) -> dict[str, Any]:
        self_consistency = source.get('self_consistency', {})
        energy_change = self_consistency.get('energy_change')
        if energy_change is None:
            return {}

        delta_energies_total = [abs(value) for value in energy_change]
        scf_steps: dict[str, Any] = {'delta_energies_total': delta_energies_total}

        scf_options = source.get('scf_options')
        code_specific_quantities: dict[str, int | float] = {}
        if scf_options is not None:
            if not isinstance(scf_options, dict):
                return scf_steps

            n_scf_steps_max = scf_options.get('x_ams_ncyclx')
            convrg = scf_options.get('x_ams_convrg')
            if n_scf_steps_max is not None:
                code_specific_quantities['n_scf_steps_max'] = int(n_scf_steps_max)
            if convrg is not None:
                code_specific_quantities['convrg'] = float(convrg)

        if code_specific_quantities:
            scf_steps['code_specific_quantities'] = code_specific_quantities

        return scf_steps

    def _get_scf_energy_threshold(self, source: dict[str, Any]):
        scf_options = source.get('scf_options')
        if scf_options is None:
            return None
        convrg = (
            scf_options.get('x_ams_convrg') if hasattr(scf_options, 'get') else None
        )
        if convrg is None:
            return None
        return float(convrg) * ureg.hartree

    def build_workflow(self, source: dict[str, Any]):
        workflow: GeometryOptimization | SinglePoint
        if (geometry := source.get('geometry_optimization')) is not None:
            workflow = GeometryOptimization()
            workflow.method = GeometryOptimizationMethod()
            targets: list[EnergyConvergenceTarget | ForceConvergenceTarget] = []
            force_thr = geometry.get('convergence_tolerance_force_maximum')
            if force_thr is not None:
                targets.append(
                    ForceConvergenceTarget(
                        threshold=force_thr,
                        threshold_type='maximum',
                    )
                )
            energy_thr = geometry.get('convergence_tolerance_energy_difference')
            if energy_thr is not None:
                targets.append(
                    EnergyConvergenceTarget(
                        threshold=energy_thr,
                        threshold_type='absolute',
                    )
                )
            if targets:
                workflow.method.convergence_targets = targets

            scf_threshold = self._get_scf_energy_threshold(geometry)
            if scf_threshold is not None:
                workflow.method.single_point_convergence_targets = [
                    EnergyConvergenceTarget(
                        threshold=scf_threshold,
                        threshold_type='absolute',
                    )
                ]
            return workflow

        if source.get('molecular_dynamics') is not None:
            return MolecularDynamics()

        workflow = SinglePoint()
        workflow.method = SinglePointMethod()
        single_point = source.get('single_point', source)
        scf_threshold = self._get_scf_energy_threshold(single_point)
        if scf_threshold is not None:
            workflow.method.convergence_targets = [
                EnergyConvergenceTarget(
                    threshold=scf_threshold,
                    threshold_type='absolute',
                )
            ]
        return workflow


class RKFParser(MainfileParser):
    pass


class AMSMetainfoParser(MetainfoParser):
    pass


class AMSArchiveWriter(ArchiveWriter):
    mainfile_parser = MainfileParser(text_parser=OutParser())
    metainfo_parser = AMSMetainfoParser()
    rkf_parser = RKFParser(text_parser=RKFTextParser())

    def write_to_archive(self):
        self.mainfile_parser.logger = self.logger
        self.metainfo_parser.logger = self.logger
        self.rkf_parser.logger = self.logger
        self.metainfo_parser.annotation_key = ams.OUT_KEY
        self.archive.data = Simulation(program=Program(name='AMS'))
        self.metainfo_parser.data_object = self.archive.data

        rkf_files = search_files('ams.rkf', os.path.dirname(self.mainfile))
        self.parser = self.mainfile_parser
        self.parser.filepath = self.mainfile
        if rkf_files:
            if len(rkf_files) > 1:
                self.logger.warning('Multiple ams.rkf files found.')
            self.parser = self.rkf_parser
            self.parser.filepath = rkf_files[0]
            self.parser.data_object.parse()

        self.parser.convert(self.metainfo_parser)
        resolve_model_system_links(self.archive.data, self.logger)

        self.archive.workflow2 = self.parser.build_workflow(self.parser.data)
        if hasattr(self.parser.data_object, 'visualize'):
            write_parsed_blocks(self.archive, self.parser.data_object)


class AMSParser(MatchingParser):
    """
    Main parse interface to NOMAD.
    """

    archive_writer = AMSArchiveWriter()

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

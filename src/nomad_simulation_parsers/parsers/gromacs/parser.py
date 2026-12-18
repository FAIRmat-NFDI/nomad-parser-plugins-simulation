import os
from typing import Any

import numpy as np
from nomad.datamodel import EntryArchive
from nomad.parsing.parser import MatchingParser
from nomad.units import ureg
from nomad_file_parser.mapping_parser import (
    MappingParser,
    MetainfoParser,
    TextParser,
)
from nomad_simulations.schema_packages.general import Program, Simulation
from nomad_simulations.schema_packages.model_system import SystemDefinition
from nomad_simulations.schema_packages.workflow.geometry_optimization import (
    GeometryOptimization,
)
from nomad_simulations.schema_packages.workflow.molecular_dynamics import (
    MolecularDynamics,
)
from structlog.stdlib import BoundLogger

from nomad_simulation_parsers.parsers.utils.general import resolve_model_system_links
from nomad_simulation_parsers.parsers.utils.mdparserutils import MDParser
from nomad_simulation_parsers.schema_packages import gromacs

from .edr_parser import GromacsEDRParser as GromacsEDRFileParser
from .log_parser import GromacsLogParser as GromacsLogTextParser
from .mdanalysis_parser import GromacsMDAnalysisParser as GromacsMDAnalysisFileParser
from .mdp_parser import GromacsMdpParser as GromacsMDPTextParser
from .xvg_parser import GromacsXvgParser as GromacsXVGTextParser

ENERGY_UNIT = ureg.kilojoule / ureg.avogadro_number


class GromacsMetainfoParser(MetainfoParser):
    pass


class GromacsThermodynamicsParser(MappingParser):
    _thermodynamic_steps: list[int]

    def __init__(self, **kwargs: Any) -> None:
        self._thermodynamic_steps: list[int] = []
        super().__init__(**kwargs)

    _base_calc_unit_map = {
        'Temperature': ureg.kelvin,
        'Volume': ureg.nm**3,
        'Density': ureg.kilogram / ureg.m**3,
        'Pressure (bar)': ureg.bar,
        'Pressure': ureg.bar,
        'Enthalpy': ENERGY_UNIT,
    }
    _energy_label_map = {
        'Potential': 'potential',
        'Kinetic En.': 'kinetic',
        'Total Energy': 'total',
        'pV': 'pressure_volume_work',
    }

    def get_outputs(self, source: dict[str, Any] | None = None) -> list[dict[str, Any]]:
        def value_at(values: Any, index: int) -> Any:
            try:
                return values[index]
            except (IndexError, KeyError, TypeError):
                return None

        if not source:
            source = self.data
        times = source.get('Time', [])
        outputs: list[dict[str, Any]] = []
        for n, step in enumerate(self._thermodynamic_steps):
            time = value_at(times, n)
            data: dict[str, Any] = dict(
                step=step,
                time=time * ureg.picosecond if time is not None else None,
            )
            for key in source.keys():
                val_n = value_at(source.get(key), n)
                if val_n is None:
                    continue
                if key in self._energy_label_map:
                    val_n = val_n * ENERGY_UNIT
                    if key == 'Total Energy':
                        data.setdefault('energy', {})['value'] = val_n
                    else:
                        data.setdefault('energy', {}).setdefault(
                            'contributions', []
                        ).append(dict(value=val_n, label=self._energy_label_map[key]))
                elif key in self._base_calc_unit_map:
                    val_n = val_n * self._base_calc_unit_map[key]
                    if key == 'Temperature':
                        data['temperatures'] = [{'value': val_n, 'name': 'Temperature'}]
                    else:
                        data[key] = val_n
            outputs.append(data)
        return outputs

    def get_energies(self) -> list[float] | None:
        energies = []
        outputs = self.get_outputs()
        for output in outputs:
            energy = output.get('energy', {}).get('value')
            if energy is None:
                for contribution in output.get('energy', {}).get('contributions', []):
                    if contribution.get('label') == 'potential':
                        energy = contribution.get('value')
                        break
            if energy is not None:
                energies.append(energy)
        if len(energies) != len(self._thermodynamic_steps):
            return None
        return energies


class GromacsLogParser(TextParser, GromacsThermodynamicsParser):
    def __init__(self, **kwargs: Any) -> None:
        self._FREE_ENERGY_CALC_TYPE_MAP = {
            'yes': 'alchemical',
            'slow-growth': 'alchemical',
            'expanded': 'alchemical',
            'umbrella': 'umbrella_sampling',
        }
        # Maps GROMACS all-lambdas keys to Lambdas.interaction_type values.
        self._LAMBDA_INTERACTION_MAP = {
            'fep-lambdas': 'fep',
            'mass-lambdas': 'mass',
            'coul-lambdas': 'coulomb',
            'vdw-lambdas': 'vdw',
            'bonded-lambdas': 'bonded',
            'restraint-lambdas': 'restraint',
            'temperature-lambdas': 'temperature',
        }
        super().__init__(**kwargs)

    def load_file(self):
        data_object = super().load_file()

        def normalize(input_dict: dict[str, Any]) -> None:
            for key, val in input_dict.items():
                if isinstance(val, dict):
                    normalize(val)
                elif isinstance(val, str):
                    input_dict[key.replace('_', '-')] = val.lower()
                elif isinstance(val, float):
                    if abs(val) == np.inf:
                        input_dict[key] = 'inf' if val > 0 else '-inf'

        input_parameters = data_object.get('input_parameters') or {}
        normalize(input_parameters)

        # GROMACS log files may place top-level parameters inside named
        # subsection blocks (e.g. `qm-opts:`) due to indentation structure.
        # Lift any scalar values from nested subsections to the top level so
        # that transformer functions can access them via flat key lookup.
        # Existing top-level keys are never overwritten.
        def _hoist_nested(d: dict[str, Any]) -> None:
            for val in list(d.values()):
                if isinstance(val, dict):
                    _hoist_nested(val)
                    for k, v in val.items():
                        if not isinstance(v, dict) and k not in input_parameters:
                            input_parameters[k] = v

        _hoist_nested(input_parameters)
        data_object._results['input_parameters'] = input_parameters

        return data_object

    def get_version(self, source: str | float | None) -> str | None:
        result = None
        if source is not None:
            result = str(source).lstrip('VERSION').strip() or None
        return result

    def get_periodic_boundary_conditions(self, pbc: str | None) -> list[bool] | None:
        """Translate the `pbc` input parameter (e.g. `xyz`, `xy`, `no`) into flags.

        Returns:
            One flag per Cartesian direction, or None when the log states no `pbc`.
        """
        if pbc is None:
            return None
        return [direction in pbc for direction in 'xyz']

    def get_outputs(self, source: dict[str, Any] | None = None) -> list[dict[str, Any]]:
        if source is not None:
            return super().get_outputs(source)

        data: dict[str, list[float | None]] = {}
        steps = self.data.get('step', [])
        n_steps = len(self._thermodynamic_steps)
        for n, step in enumerate(steps):
            energies = step.get('energies')
            info = step.get('step_info')
            if energies is None or info is None:
                continue
            step_n = int(info.get('Step'))
            if step_n not in self._thermodynamic_steps:
                continue
            index = self._thermodynamic_steps.index(step_n)
            for key in energies.keys():
                data.setdefault(key, [None] * n_steps)
                data[key][index] = energies.get(key)
            data.setdefault('Time', [None] * n_steps)
            data['Time'][index] = info.get('Time', 1)
        outputs = super().get_outputs(data)
        return outputs

    def get_integrator_type(self, integrator: str) -> str | None:
        integrator = (integrator or 'md').lower()
        integrator_map = {
            'steep': 'steepest_descent',
            'cg': 'conjugant_gradient',
            'l-bfgs': 'low_memory_broyden_fletcher_goldfarb_shanno',
            'md': 'leap_frog',
            'md-vv': 'velocity_verlet',
            'sd': 'langevin_goga',
            'bd': 'brownian',
        }
        value = integrator_map.get(
            integrator,
            [val for key, val in integrator_map.items() if key in integrator],
        )
        return (
            value
            if not isinstance(value, list)
            else value[0]
            if len(value) != 0
            else None
        )

    def get_coulomb_type(self, coulombtype: str) -> str | None:
        normalized = coulombtype.lower().replace('_', '-') if coulombtype else None
        return self._map_enum(
            normalized,
            {
                'cut-off': 'cutoff',
                'cutoff': 'cutoff',
                'ewald': 'ewald',
                'pme': 'particle_mesh_ewald',
                'p3m-ad': 'particle_particle_particle_mesh',
                'reaction-field': 'reaction_field',
                'reaction-field-zero': 'reaction_field',
            },
        )

    def get_coordinate_save_frequency(self, input_params: dict[str, Any]) -> int | None:
        """Get coordinate save frequency, preferring compressed output."""
        result = None
        if not input_params:
            return result

        # Prefer nstxout-compressed over nstxout
        nstxout_compressed = input_params.get('nstxout-compressed')
        nstxout = input_params.get('nstxout')

        if nstxout_compressed is not None and nstxout_compressed > 0:
            result = nstxout_compressed
        elif nstxout is not None and nstxout > 0:
            result = nstxout

        return result

    def get_thermodynamic_ensemble(self, input_params: dict[str, Any]) -> str | None:
        """Determine thermodynamic ensemble from thermostat and barostat settings."""
        result = None
        if input_params is None:
            return result

        tcoupl = (input_params.get('tcoupl', '') or 'no').lower()
        pcoupl = (input_params.get('pcoupl', '') or 'no').lower()

        has_thermostat = tcoupl != 'no'
        has_barostat = pcoupl != 'no'

        if has_thermostat and has_barostat:
            result = 'NPT'
        elif has_thermostat:
            result = 'NVT'
        elif has_barostat:
            result = 'NPH'
        else:
            result = 'NVE'

        return result

    def get_thermostat_type(self, tcoupl: str) -> str | None:
        return self._map_enum(
            tcoupl,
            {
                'berendsen': 'berendsen',
                'nose-hoover': 'nose_hoover',
                'v-rescale': 'velocity_rescaling',
                'andersen': 'andersen',
                'andersen-massive': 'andersen_massive',
            },
            skip=frozenset({'no'}),
        )

    @staticmethod
    def _get_grpopts_scalar(input_params: dict[str, Any], key: str) -> Any:
        """Read a scalar from grpopts[key], falling back to input_params[key].

        Keys are stored with hyphens in grpopts and with underscores at the
        top level after log normalization. When the value is a list (multiple
        coupling groups), returns only the first element.
        """
        result = None
        if input_params:
            grpopts = input_params.get('grpopts') or {}
            val = grpopts.get(key) or input_params.get(key.replace('-', '_'))
            if val is not None:
                result = val[0] if isinstance(val, list) and len(val) > 0 else val
        return result

    def get_reference_temperature(self, input_params: dict[str, Any]) -> float | None:
        return self._get_grpopts_scalar(input_params, 'ref-t')

    def get_thermostat_coupling_constant(
        self, input_params: dict[str, Any]
    ) -> float | None:
        return self._get_grpopts_scalar(input_params, 'tau-t')

    @staticmethod
    def _map_enum(
        value: str | None,
        mapping: dict[str, str],
        skip: frozenset[str] = frozenset(),
    ) -> str | None:
        result = None
        if value:
            lowered = value.lower()
            if lowered not in skip:
                result = mapping.get(lowered)
        return result

    def get_barostat_type(self, pcoupl: str) -> str | None:
        return self._map_enum(
            pcoupl,
            {
                'berendsen': 'berendsen',
                'parrinello-rahman': 'parrinello_rahman',
                'mttk': 'mttk',
                'c-rescale': 'c_rescale',
            },
            skip=frozenset({'no'}),
        )

    def get_barostat_coupling_type(self, pcoupltype: str) -> str | None:
        return self._map_enum(
            pcoupltype,
            {
                'isotropic': 'isotropic',
                'semiisotropic': 'semi_isotropic',
                'anisotropic': 'anisotropic',
                'surface-tension': 'surface_tension',
            },
        )

    def get_matrix_parameter(
        self, input_params: dict[str, Any], param_key: str
    ) -> np.ndarray | None:
        """Extract a (3,3) matrix parameter (e.g. ref-p, compressibility)."""
        result = None
        if not input_params:
            return result
        params = input_params.get(param_key)
        if params is None:
            return result

        if isinstance(params, list):
            if not all(isinstance(row, list) for row in params):
                self.logger.warning('Not a matrix, not parsing', param_key=param_key)
                params = None
            else:
                params = np.array(params)
        elif not isinstance(params, np.ndarray):
            self.logger.warning(
                'Wrong type, expected np.ndarray',
                param_key=param_key,
                param_type=type(params),
            )
            params = None

        if params is not None and params.shape != (3, 3):
            self.logger.warning(
                'Wrong shape, expected (3, 3) matrix',
                param_key=param_key,
                actual_shape=params.shape,
            )
            params = None

        result = params

        return result

    def get_barostat_coupling_constant(
        self, input_params: dict[str, Any]
    ) -> float | None:
        """Extract barostat coupling constant from tau_p."""
        result = None
        if not input_params:
            return result

        tau_p = input_params.get('tau-p')
        if tau_p is not None:
            result = tau_p

        return result

    def get_free_energy_calc_type(
        self, input_params: dict[str, Any] | None
    ) -> str | None:
        result = None
        if not input_params:
            return result
        value = input_params.get('free-energy')
        if value is None:
            return result
        result = self._FREE_ENERGY_CALC_TYPE_MAP.get(str(value).lower())
        return result

    def get_fep_params_if_active(
        self, source: dict[str, Any] | None
    ) -> dict[str, Any] | None:
        """Return source dict when free-energy is active, None otherwise.

        Used as the mapper hook for free_energy_calculation_parameters so that
        the section is only instantiated for FEP runs. Lambda-related data is
        populated through the mapping transformer helpers (get_lambdas_schedule,
        get_current_lambdas, get_lambda_state_index, get_free_energy_calc_type)
        via LOG_KEY annotations on FreeEnergyCalculationParameters.
        """
        result = None
        if not source:
            return result
        input_params = source.get('input_parameters') or {}
        fe_value = input_params.get('free-energy')
        if fe_value is not None and str(fe_value).lower() in (
            self._FREE_ENERGY_CALC_TYPE_MAP
        ):
            result = source
        return result

    def get_lambdas_schedule(
        self, input_params: dict[str, Any] | None
    ) -> list[dict[str, Any]] | None:
        """
        Build one dict per non-zero interaction from the all-lambdas block.
        Skips rows where all values are zero (inactive interactions).
        """
        result = None
        if not input_params:
            return result
        all_lambdas = input_params.get('all-lambdas')
        if not all_lambdas:
            return result
        softcore_enabled = float(input_params.get('sc-alpha', 0.0)) != 0.0
        softcore = {
            'softcore_enabled': softcore_enabled,
            'softcore_alpha': input_params.get('sc-alpha'),
            'softcore_p': input_params.get('sc-power'),
            'softcore_sigma': input_params.get('sc-sigma'),
        }
        entries = []
        for key, interaction_type in self._LAMBDA_INTERACTION_MAP.items():
            raw = all_lambdas.get(key)
            if raw is None:
                continue
            try:
                values = np.array([float(v) for v in str(raw).split()])
            except (TypeError, ValueError):
                self.logger.warning(
                    'Could not parse lambda grid.', key=key, raw_string=raw
                )
                continue
            if not np.any(values != 0.0):
                continue
            entry: dict[str, Any] = {
                'interaction_type': interaction_type,
                'lambda_values': values,
            }
            entry.update(softcore)
            entries.append(entry)
        if entries:
            result = entries
        return result

    def get_current_lambdas(
        self, input_params: dict[str, Any] | None
    ) -> np.ndarray | None:
        """Per-interaction lambda values at the current state index."""
        result = None
        if not input_params:
            return result
        state_index = self.get_lambda_state_index(input_params)
        schedules = self.get_lambdas_schedule(input_params)
        if state_index is None or not schedules:
            return result
        try:
            result = np.array([s['lambda_values'][state_index] for s in schedules])
        except IndexError:
            self.logger.warning(
                'init-lambda-state is out of range for the lambda grids.',
                state_index=state_index,
            )
        return result

    def get_lambda_state_index(self, input_params: dict[str, Any] | None) -> int | None:
        result = None
        if not input_params:
            return result
        value = input_params.get('init-lambda-state')
        if value is None:
            return result
        try:
            idx = int(value)
            if idx >= 0:
                result = idx
        except (TypeError, ValueError):
            self.logger.warning('Could not parse init-lambda-state value.', value=value)
        return result


class GromacsMDPParser(TextParser):
    def load_file(self):
        data_object = super().load_file()

        def check_input_parameters_dict_recursive(input_dict: dict, key: str):
            if key in input_dict:
                return True
            for _, v in input_dict.items():
                if isinstance(v, dict):
                    if check_input_parameters_dict_recursive(v, key):
                        return True
            return False

        input_parameters = data_object.get('input_parameters') or {}
        # parameters that are unique to the mdp file
        input_parameters['mdp_unique_params'] = {}
        for key, param in input_parameters.items():
            new_key = key.replace('_', '-')
            if not check_input_parameters_dict_recursive(input_parameters, new_key):
                input_parameters['mdp_unique_params'][new_key] = (
                    param.lower() if isinstance(param, str) else param
                )

        if data_object._results is None:
            data_object._results = {}
        data_object._results['input_parameters'] = input_parameters
        return data_object


class GromacsEDRParser(GromacsThermodynamicsParser):
    # Fallback parser
    edr_parser: GromacsEDRFileParser | None = None

    def to_dict(self, **kwargs) -> dict[str | int, Any]:
        if self.data_object is not None:
            for key in self.data_object.keys():
                self.data_object.parse(key)
        return self.data_object._results

    def from_dict(self, dct: dict[str, Any]):
        raise NotImplementedError

    def load_file(self) -> Any:
        if self.edr_parser is not None and self.filepath:
            self.edr_parser.mainfile = self.filepath
        return self.edr_parser


class GromacsXVGParser(TextParser):
    def __init__(self, **kwargs: Any) -> None:
        # XVG free-energy column layout:
        #   time | E_total | dH/dlambda | ΔH[0..n_states-1] | PV
        # The 4 fixed columns are: time, E_total, dH/dlambda, PV.
        self._XVG_FIXED_COLUMNS = 4
        # Expected number of array dimensions in column_vals.
        self._XVG_EXPECTED_NDIM = 2
        # Offset within energy_cols (columns[:, 1:]) where ΔH differences start.
        self._XVG_DIFF_OFFSET = 2
        self._results_cache: dict[str, Any] | None = None
        self.input_parameters: dict[str, Any] = {}
        super().__init__(**kwargs)

    def to_dict(self, **kwargs) -> dict[str | int, Any]:
        if self.data_object is not None:
            self.data_object.parse()
            return self.data_object._results
        return {}

    def get_results(self) -> dict[str, Any]:
        title = self.data.get('title', '')
        # TODO incorporate x and y axis labels into the checks
        if not (r'dH/d\xl\f{}' in title and r'\xD\f{}H' in title):
            return {}
        results: dict[str, dict[str, Any]] = {}

        free_energy = results.setdefault('free_energy_calculations', {})
        columns = self.data.get('column_vals')
        if (
            columns is None
            or columns.ndim != self._XVG_EXPECTED_NDIM
            or columns.shape[1] < self._XVG_FIXED_COLUMNS
        ):
            return results
        # Column layout: time | E_total | dH/dlambda | ΔH[0..n-1] | PV
        n_states = columns.shape[1] - self._XVG_FIXED_COLUMNS
        free_energy['n_frames'] = len(columns)
        free_energy['value_unit'] = str(ENERGY_UNIT)
        free_energy['n_states'] = n_states
        xaxis = self.data.get('xaxis', '').lower()
        # The expected columns of the xvg file are:
        # time, Total Energy, dH/dlambda current lambda,
        # Delta H between each lambda and current lambda (n_states columns),
        # PV Energy
        if 'time' in xaxis:
            free_energy['times'] = columns[:, 0] * ureg.ps
            energy_cols = columns[:, 1:] * ENERGY_UNIT
            free_energy['value_total_energy'] = energy_cols[:, 0]
            free_energy['value_total_energy_derivative'] = energy_cols[:, 1]
            diff_start = self._XVG_DIFF_OFFSET
            free_energy['value_total_energy_differences'] = energy_cols[
                :, diff_start : diff_start + n_states
            ]
            free_energy['value_PV_energy'] = energy_cols[:, diff_start + n_states]

        return results

    def get_fep_xvg_data(self, field: str = '') -> Any:
        """Return one field from the parsed XVG free-energy block.

        Called as a zero-path transformer (paths=[]) by the MappingParser
        for each XVG_KEY annotation on FreeEnergyCalculationParameters.
        """
        if self._results_cache is None:
            self._results_cache = self.get_results()
        fec = self._results_cache.get('free_energy_calculations', {})
        val = fec.get(field)
        if val is None:
            return None
        return val.magnitude if hasattr(val, 'magnitude') else val


class GromacsMDAnalysisParser(MappingParser):
    aux_files: list[str]
    mdanalysis_parser: GromacsMDAnalysisFileParser | None
    _frame_indices: list[int]
    _thermodynamic_steps: list[int]
    _representative_is_last: bool

    def __init__(self, **kwargs: Any) -> None:
        self.aux_files: list[str] = []
        self.mdanalysis_parser = None
        self._frame_indices: list[int] = []
        self._thermodynamic_steps: list[int] = []
        self._representative_is_last: bool = False
        self._particle_state_payloads: list[dict[str, Any]] | None = None
        super().__init__(**kwargs)

    def to_dict(self, **kwargs) -> dict[str | int, Any]:
        """Return the parsed data together with what the reader provides on demand:
        the topologies (`topologies`) and the stored trajectory frames (`frames`).

        A topology holds the particle count, the per-particle data (`atoms_info`),
        the interactions and the molecular hierarchy (`sub_systems`). A GROMACS run
        reads one topology, from its `.tpr` file. Each frame holds the step the
        trajectory file records, positions, velocities, lattice vectors, forces, and
        the index of the topology it was read with (`topology_index`).
        """
        if self.data_object is None:
            return {}
        self.data_object.parse()
        results = self.data_object._results
        topology = {
            'n_particles': results.get('n_particles'),
            'atoms_info': results.get('atoms_info'),
            'interactions': self.data_object.get_interactions(),
            'sub_systems': self.get_sub_systems(),
        }
        return {**results, 'topologies': [topology], 'frames': self._read_frames()}

    def _read_frames(self) -> list[dict[str, Any]]:
        """Read the selected frames, retaining the latest optimization geometry."""
        indices = self._frame_indices
        trajectory_file = self.aux_files[0] if self.aux_files else None
        final_geometry = None
        final_geometry_index = None
        if self._representative_is_last and indices:
            last_index = indices[-1]
            for n in range(last_index, -1, -1):
                frame = self.data_object.get_frame_data(n)
                if frame['positions'] is not None:
                    final_geometry, final_geometry_index = frame, n
                    break
            if final_geometry_index != last_index:
                self.logger.warning(
                    'Could not read positions at the end of the GROMACS '
                    'optimization trajectory.',
                    trajectory_file=trajectory_file,
                    last_frame_index=last_index,
                    representative_frame_index=final_geometry_index,
                    representative_step=(
                        final_geometry['step'] if final_geometry is not None else None
                    ),
                )
            if final_geometry_index is None:
                return []
            # Use the slot reserved for the last frame, even if the replacement
            # was not one of the originally selected frames.
            indices = [n for n in indices if n < final_geometry_index]
            indices.append(final_geometry_index)

        frames = []
        for n in indices:
            frame = (
                final_geometry
                if final_geometry is not None and n == final_geometry_index
                else self.data_object.get_frame_data(n)
            )
            if all(value is None for value in frame.values()):
                self.logger.warning(
                    'Skipping unreadable GROMACS trajectory frame.',
                    trajectory_file=trajectory_file,
                    frame_index=n,
                )
                continue
            frame['forces'] = self.data_object.get_forces(n)
            frame['topology_index'] = 0
            frames.append(frame)
        return frames

    def from_dict(self, dct: dict[str, Any]):
        raise NotImplementedError

    def load_file(self) -> GromacsMDAnalysisFileParser | None:
        self._particle_state_payloads = None
        if self.mdanalysis_parser is None:
            return None
        if self.filepath:
            self.mdanalysis_parser.mainfile = self.filepath
            if self.aux_files:
                self.mdanalysis_parser.auxilliary_files = self.aux_files
        return self.mdanalysis_parser

    def get_particle_parameters(
        self, atoms_info: dict[str, Any] | None
    ) -> list[dict[str, Any]]:
        """Return per-particle topology parameters as a list of dicts.

        Each dict contains:
        - 'label' (str): raw force-field site name (e.g. 'OW', 'HW1', 'CA')
        - 'chemical_symbol' (str): source-provided chemical element symbol,
          absent for coarse-grained or unresolvable particles
        - 'mass' (float, amu): particle mass when the topology has one
        - 'charge' (float, elementary charge): partial charge when the topology has one

        Returns:
            One dict per particle, or an empty list when `atoms_info` is absent (e.g.
            for a subsystem, whose source carries no particle data).
        """
        if not atoms_info:
            return []
        raw_names = atoms_info.get('names') or []
        elements = (
            atoms_info.get('elements') or []
            if atoms_info.get('elements_are_explicit', True)
            else []
        )
        masses = atoms_info.get('masses')
        charges = atoms_info.get('charges')
        result: list[dict[str, Any]] = []
        for i in range(max(len(raw_names), len(elements))):
            label = raw_names[i] if i < len(raw_names) else None
            element = elements[i] if i < len(elements) else None
            entry: dict[str, Any] = {'label': label or element or 'CGX'}
            if element and element != 'CGX':
                entry['chemical_symbol'] = element
            if masses is not None:
                entry['mass'] = float(masses[i].to(ureg.amu).magnitude)
            if charges is not None:
                entry['charge'] = float(charges[i].to(ureg.elementary_charge).magnitude)
            result.append(entry)
        return result

    def _get_particle_state_payloads(
        self, atoms_info: dict[str, Any] | None
    ) -> list[dict[str, Any]]:
        """Create and cache indexed particle-state payloads for TPR mappings."""
        parameters = self.get_particle_parameters(atoms_info)
        if not parameters:
            return []

        if self._particle_state_payloads is None:
            self._particle_state_payloads = [
                {**payload, '__index': index}
                for index, payload in enumerate(
                    MDParser.particle_states_from_parameters(
                        parameters, return_type=dict
                    )
                )
            ]
        return self._particle_state_payloads

    def get_atomic_particle_parameters(
        self, atoms_info: dict[str, Any] | None
    ) -> list[dict[str, Any]]:
        """Select validated atomic particle payloads for the TPR mapping."""
        return [
            payload
            for payload in self._get_particle_state_payloads(atoms_info)
            if 'chemical_symbol' in payload
        ]

    def get_bead_particle_parameters(
        self, atoms_info: dict[str, Any] | None
    ) -> list[dict[str, Any]]:
        """Select validated coarse-grained particle payloads for the TPR mapping."""
        return [
            payload
            for payload in self._get_particle_state_payloads(atoms_info)
            if 'chemical_symbol' not in payload
        ]

    def get_particle_parameters_by_type(self) -> list[dict[str, Any]]:
        """Return per-type particle parameters grouped from per-particle data.

        Calls `get_particle_parameters()` and groups by particle-type label. Each unique
        label produces one dict with keys ``particle_type``, and optionally
        ``partial_charge`` (elementary charge) and ``effective_mass`` (amu),
        taken from the first particle of that type encountered.
        """
        per_particle = self.get_particle_parameters(self.data_object.get('atoms_info'))
        seen: dict[str, dict[str, Any]] = {}
        for entry in per_particle:
            atype = entry['label']
            if atype not in seen:
                type_entry: dict[str, Any] = {'particle_type': atype}
                if 'charge' in entry:
                    type_entry['partial_charge'] = entry['charge']
                if 'mass' in entry:
                    type_entry['effective_mass'] = entry['mass']
                seen[atype] = type_entry
        return list(seen.values())

    def get_outputs(self, frames: list[dict[str, Any]] | None) -> list[dict[str, Any]]:
        """Return the forces of the stored frames, one entry per thermodynamic step.

        The entries align by position with the outputs of the log and energy files,
        which are one per thermodynamic step. A step without a stored frame gets an
        empty entry.
        """
        forces = {frame['step']: frame['forces'] for frame in frames or []}
        return [
            dict(forces=forces[step]) if step in forces else {}
            for step in self._thermodynamic_steps
        ]

    def get_bond_list(
        self, interactions: list[dict[str, Any]] | None
    ) -> np.ndarray | None:
        """Return the bonds as particle-index pairs, shape (n_bonds, 2).

        Bonds are the interactions with exactly two particle indices; their `type`
        carries the topology-specific bond type (e.g. 'CT-CT'), not the literal
        'bond'.

        Returns:
            The index pairs, or None when there are no interactions or none of them
            is a bond.
        """
        n_bond_particles: int = 2
        bonds = [
            list(interaction['atom_indices'])
            for interaction in interactions or []
            if interaction.get('atom_indices') is not None
            and len(interaction['atom_indices']) == n_bond_particles
        ]
        return np.array(bonds, dtype=int) if bonds else None

    def get_representative_configuration_index(
        self, frames: list[dict[str, Any]] | None
    ) -> int | None:
        """Return the index of the representative configuration among the frames.

        For molecular dynamics, use the first stored frame. For an optimization,
        use the latest frame whose positions could be read.

        Returns:
            The index, or None when there is no usable representative.
        """
        if not frames:
            return None
        return len(frames) - 1 if self._representative_is_last else 0

    def get_system_definitions(
        self,
        topologies: list[dict[str, Any]] | None,
        frames: list[dict[str, Any]] | None,
    ) -> list[dict[str, Any]]:
        """Return one system definition per topology, each with the index of its
        representative configuration among the frames read with it (equal
        `topology_index`): the first for a molecular-dynamics run, the last for a
        geometry optimization.

        Returns:
            The topologies, each with `representative_configuration_index` added
            when a representative was read; an empty list without topologies.
        """
        definitions = []
        for index, topology in enumerate(topologies or []):
            own = [
                n
                for n, frame in enumerate(frames or [])
                if frame['topology_index'] == index
            ]
            definition = dict(topology)
            if own:
                definition['representative_configuration_index'] = (
                    own[-1] if self._representative_is_last else own[0]
                )
            definitions.append(definition)
        return definitions

    def get_force_field_contributions(self) -> list[dict[str, Any]]:
        """
        Transform MDAnalysis interactions into force field contributions.
        Groups interactions by type and creates one Potential per interaction type.

        CURRENT IMPLEMENTATION:
        ======================
        - Extracts topology (bond/angle/dihedral connectivity) from MDAnalysis
        - Groups by interaction type (e.g., all bonds together)
        - Provides particle_indices and particle_labels
        - Does NOT include force field parameters

        LIMITATION:
        ==========
        Force field parameters are stored separately in TPR files (see
        get_force_field_parameters() in mdanalysis_parser.py). Connecting them
        requires parsing the interaction lists (ilist) that map each bond/angle
        to its parameter set index.

        Example TPR structure (gromacs/src/gromacs/fileio/tpxio.cpp):
        - functypes = [F_BONDS, F_ANGLES, F_LJ, ...]  # parameter type IDs
        - parameters = [[k1, r01], [k2, r02], ...]     # parameter values
        - ilist[F_BONDS] = [[0, 1, 0], [1, 2, 1], ...]  # [atom_i, atom_j, param_idx]

        For full implementation:
        1. Parse ilist sections from TPR (requires custom reader or MDAnalysis
           extension)
        2. Match each interaction to parameter set: params[ilist[type][i][2]]
        3. Populate Potential.parameters with actual force constants
        4. Map GROMACS function types to NOMAD potential classes:
           - F_BONDS (harmonic) -> HarmonicBond
           - F_MORSE -> MorseBond
           - F_ANGLES -> HarmonicAngle
           - etc.

        NOMAD Schema Mapping:
        ====================
        ForceField.contributions should contain:
        - functional_form: 'harmonic_bond', 'morse_bond', etc.
        - particle_indices: [[i, j], [k, l], ...] for each bond/angle
        - particle_labels: [['O', 'H'], ...] (optional)
        - parameters: Subsection with actual values (e.g., HarmonicBond.bond_constant)

        Current output is suitable for topology visualization but lacks
        force field parameter details.
        """

        interactions = self.data_object.get_interactions()
        if not interactions:
            return []

        # Group interactions by type (bonds, angles, dihedrals, impropers)
        grouped: dict[str, list[dict[str, Any]]] = {}
        for interaction in interactions:
            int_type = interaction.get('type', 'unknown')
            if int_type not in grouped:
                grouped[int_type] = []
            grouped[int_type].append(interaction)

        # Create one Potential contribution per interaction type
        contributions = []
        for int_type, int_list in grouped.items():
            # Collect all indices and labels for this type
            all_indices = []
            all_labels = []
            for inter in int_list:
                particle_indices = inter.get('atom_indices')
                particle_labels = inter.get('atom_labels')
                if particle_indices is not None and len(particle_indices) > 0:
                    all_indices.append(list(particle_indices))
                if particle_labels is not None and len(particle_labels) > 0:
                    all_labels.append(list(particle_labels))

            if len(all_indices) == 0:
                continue

            contribution = {
                'functional_form': int_type,
                'particle_indices': all_indices,
            }
            if len(all_labels) > 0:
                contribution['particle_labels'] = all_labels

            contributions.append(contribution)

        return contributions

    def get_sub_systems(
        self, source: dict[str, Any] | None = None, **kwargs
    ) -> list[dict[str, Any]]:
        if self.mdanalysis_parser is None:
            return []
        particles_groups = self.mdanalysis_parser.parse_molecular_hierarchy()
        if particles_groups is None:
            self.logger.warning(
                'parse_molecular_hierarchy returned None; skipping system hierarchy'
            )
            return []
        return list(particles_groups.values())


class GromacsArchiveWriter(MDParser):
    _GEOMETRY_OPTIMIZATION_INTEGRATORS = ('l-bfgs', 'cg', 'steep')

    def __init__(self, **kwargs):
        self._simulation_parser = GromacsMetainfoParser()
        self._simulation_parser.max_nested_level = 10
        self._log_parser = GromacsLogParser(text_parser=GromacsLogTextParser())
        self._mdp_parser = GromacsMDPParser(text_parser=GromacsMDPTextParser())
        self._edr_parser = GromacsEDRParser(edr_parser=GromacsEDRFileParser())
        self._mdanalysis_parser = GromacsMDAnalysisParser(
            mdanalysis_parser=GromacsMDAnalysisFileParser()
        )
        self._xvg_parser = GromacsXVGParser(text_parser=GromacsXVGTextParser())
        self._mdp_ext = 'mdp'
        self._mdp_std_filename = 'mdout'
        self.input_parameters = {}
        super().__init__(**kwargs)

    def get_mdp_file(self):
        """
        Tries to find the mdp input parameters (ext = mdp) that match the mainfile
        calculation.
        Priority is as follows:
            1. output mdp file containing both the matching mainfile name and the
            standard gromacs name `mdout`
            2. file containing the standard gromacs name `mdout`
            3. input mdp file matching the mainfile name (as usual)
            4. any `.mdp` file within the directory (as usual)
        """
        files = [d for d in self._gromacs_files if d.endswith(self._mdp_ext)]

        if len(files) == 0:
            return ''

        if len(files) == 1:
            return os.path.join(self._maindir, files[0])

        for f in files:
            filename = f.rsplit('.', 1)[0]
            if self._basename in filename and self._mdp_std_filename in filename:
                return os.path.join(self._maindir, f)

        for f in files:
            filename = f.rsplit('.', 1)[0]
            if self._mdp_std_filename in filename:
                return os.path.join(self._maindir, f)

        return self.get_gromacs_file(self._mdp_ext)

    def get_gromacs_file(self, ext: str) -> str:
        files = [d for d in self._gromacs_files if d.endswith(ext)]

        if len(files) == 0:
            return ''

        if len(files) == 1:
            return os.path.join(self._maindir, files[0])

        basenames = [f.rsplit('.', 1)[0] for f in files]
        # we assume that the file has the same basename as the log file e.g.
        # out.log would correspond to out.tpr and out.trr and out.edr
        for n, basename in enumerate(basenames):
            if basename == self._basename:
                return os.path.join(self._maindir, files[n])

        for n, basename in enumerate(basenames):
            if basename.startswith(self._basename):
                return os.path.join(self._maindir, files[n])

        # if the files are all named differently, we guess that the one that does not
        # share the same basename would be file we are interested in
        # e.g. out.log someout.log out.tpr out.trr another.tpr file.trr
        # we guess that the out.* files belong together and the rest that does not share
        # a basename would be grouped together
        counts = []
        all_basenames = [f.rsplit('.', 1)[0] for f in self._gromacs_files]
        for n, basename in enumerate(basenames):
            count = 0
            for ref_basename in all_basenames:
                if basename == ref_basename:
                    count += 1
            if count == 1:
                return os.path.join(self._maindir, files[n])
            counts.append(count)

        return os.path.join(self._maindir, files[counts.index(min(counts))])

    def _parse_workflow_section(self):
        integrator = self.input_parameters.get('integrator', 'md').lower()
        workflow2 = None
        if integrator in self._GEOMETRY_OPTIMIZATION_INTEGRATORS:
            workflow2 = GeometryOptimization()
        else:
            workflow2 = MolecularDynamics()

        if workflow2 is None:
            return
        self._simulation_parser.data_object = workflow2

        # parse main log file
        self._simulation_parser.annotation_key = gromacs.LOG_KEY
        self._log_parser.convert(self._simulation_parser)

        # parse edr file
        self._simulation_parser.annotation_key = gromacs.EDR_KEY
        self._edr_parser.convert(self._simulation_parser)

        # XVG free-energy time-series: target the already-instantiated fep directly.
        # from_dict silently drops data when the existing subsection at index 0 is of
        # a different concrete type — quantities not present on that type are skipped
        # by m_set, leaving the subsection empty, which triggers removal. Targeting
        # the correct instance directly avoids the index collision entirely.
        # Reset _mapper so build_mapper() runs for FreeEnergyCalculationParameters
        # with XVG_KEY (mapper is cached per data_object type + annotation_key).
        if (
            isinstance(workflow2, MolecularDynamics)
            and workflow2.method is not None
            and workflow2.method.free_energy_calculation_parameters
        ):
            fep = workflow2.method.free_energy_calculation_parameters[0]
            self._simulation_parser.data_object = fep
            self._simulation_parser.annotation_key = gromacs.XVG_KEY
            self._simulation_parser.mapper = None
            self._xvg_parser.convert(self._simulation_parser)  # debug=True

        self.archive.workflow2 = workflow2

    def _parse_data_section(self):
        self.archive.data = Simulation(program=Program(name='GROMACS'))
        self._simulation_parser.data_object = self.archive.data

        # parse main log file
        self._simulation_parser.annotation_key = gromacs.LOG_KEY
        self._log_parser.convert(self._simulation_parser)

        # parse edr file
        self._simulation_parser.annotation_key = gromacs.EDR_KEY
        self._edr_parser.convert(self._simulation_parser)

        # parse mdanalysis trajectory files (model_system data only)
        # Use update_mode='replace' to avoid merging the old plain-key dicts that
        # LOG/EDR from_dict wrote into target.data back into the root. ForceField
        # contributions are handled by a dedicated pass below, not here.
        self._simulation_parser.annotation_key = gromacs.TPR_KEY
        self._mdanalysis_parser.convert(self._simulation_parser, update_mode='replace')

        # ForceField contributions: target model_method[0] directly, mirroring
        # the XVG/FEP pattern. This avoids depending on from_dict's in-place
        # sub-section update behaviour to preserve numerical_settings across passes.
        # The Simulation-level TPR pass above has no Simulation->model_method
        # mapping for TPR_KEY, so it does not traverse model_method; this pass
        # is authoritative for ForceField content.
        if self.archive.data.model_method:
            self._simulation_parser.data_object = self.archive.data.model_method[0]
            self._simulation_parser.annotation_key = gromacs.TPR_KEY
            self._simulation_parser.mapper = None
            self._mdanalysis_parser.convert(self._simulation_parser)
            self._simulation_parser.data_object = self.archive.data

        # The log states the periodic boundary conditions once, for every system
        # definition. A list merge between passes aligns by position and reaches only
        # the first definition, and a pass targeted at a populated definition replays
        # its content (duplicating `sub_systems`). So the log is mapped once onto an
        # empty definition, and every value it sets is copied onto each definition.
        if self.archive.data.model_system is not None:
            from_log = SystemDefinition()
            self._simulation_parser.data_object = from_log
            self._simulation_parser.annotation_key = gromacs.LOG_KEY
            self._simulation_parser.mapper = None
            self._log_parser.convert(self._simulation_parser)
            self._simulation_parser.data_object = self.archive.data
            for definition in self.archive.data.model_system.system_definitions:
                for quantity in from_log.m_def.all_quantities.values():
                    if from_log.m_is_set(quantity):
                        definition.m_set(quantity, from_log.m_get(quantity))

        resolve_model_system_links(self.archive.data, self.logger)

    def _sample_frame_indices(
        self, n_frames: int, particles_per_frame: int, keep_final: bool
    ) -> tuple[list[int], int]:
        """Return the zero-based frame indices to read and the sampling interval.

        The limit counts particle positions across all stored frames: ten frames
        with 1,000 particles each count as 10,000 positions. If even one frame
        exceeds the limit, select one frame instead of none.

        An interval of 3 selects every third frame (0, 3, 6, ...).
        If `keep_final` is true, include the last frame even if it would be skipped.
        """
        max_frames_to_store = max(
            1,
            self.cum_max_atoms // particles_per_frame
            if particles_per_frame
            else n_frames,
        )
        stride = max(1, -(-n_frames // max_frames_to_store))
        indices = list(range(0, n_frames, stride))
        if keep_final and indices and indices[-1] != n_frames - 1:
            if len(indices) == max_frames_to_store:
                indices[-1] = n_frames - 1
            else:
                indices.append(n_frames - 1)
        return indices, stride

    def _log_frame_sampling(self, n_frames: int, stride: int) -> None:
        reader = self._mdanalysis_parser
        if len(reader._frame_indices) == n_frames:
            return
        model_system = self.archive.data.model_system
        configurations = model_system.configurations if model_system is not None else []
        details = {}
        if reader._representative_is_last:
            details['last_source_frame_index'] = reader._frame_indices[-1]
            representative = (
                model_system.representative_configuration
                if model_system is not None
                else None
            )
            if representative is not None and representative.step is not None:
                details['representative_step'] = representative.step
        self.logger.info(
            'Sampled GROMACS trajectory frames.',
            source_frames=n_frames,
            retained_frames=len(configurations),
            particle_budget=self.cum_max_atoms,
            stride=stride,
            **details,
        )

    def write_to_archive(self):
        self._simulation_parser.logger = self.logger
        self._log_parser.logger = self.logger
        self._mdp_parser.logger = self.logger
        self._edr_parser.logger = self.logger
        self._mdanalysis_parser.logger = self.logger
        self._xvg_parser.logger = self.logger
        # intitialize variables
        self._maindir = os.path.dirname(self.mainfile)
        self._gromacs_files = os.listdir(self._maindir)
        self._basename = os.path.basename(self.mainfile).rsplit('.', 1)[0]

        # set up source parsers
        log_file = self.get_gromacs_file('log')
        mainfile_ext = os.path.splitext(self.mainfile)[1].lower()
        if mainfile_ext == '.log' or not log_file:
            log_file = self.mainfile
        self._log_parser.filepath = log_file
        self._edr_parser.filepath = self.get_gromacs_file('edr')
        self._mdanalysis_parser.filepath = self.get_gromacs_file('tpr')
        # TODO include input parameters read from mdp parser
        self._mdp_parser.filepath = self.get_mdp_file()
        self._xvg_parser.filepath = self.get_gromacs_file('xvg')
        # determine auxiliary file order: trr, xtc
        for ext in ['trr', 'xtc']:
            aux_file = self.get_gromacs_file(ext)
            if not aux_file:
                continue
            self._mdanalysis_parser.aux_files = [aux_file]
            # check if positions are parsed
            positions = self._mdanalysis_parser.data_object.get_positions(0)
            if positions is not None:
                break

        # build input parameters from log and mdp
        self.input_parameters = {
            **self._log_parser.data_object.get('input_parameters', {}),
            **self._mdp_parser.data_object.get('input_parameters', {}),
        }
        self._xvg_parser.input_parameters = self.input_parameters

        trajectory = self._mdanalysis_parser.data_object
        n_frames = trajectory.get('n_frames', 0)
        n_particles = trajectory.get('n_particles', 0)
        keep_final = (
            self.input_parameters.get('integrator', 'md').lower()
            in self._GEOMETRY_OPTIMIZATION_INTEGRATORS
        )
        frame_indices, stride = self._sample_frame_indices(
            n_frames, n_particles, keep_final
        )

        # determine sampled thermodynamic steps
        calculation_times = self._edr_parser.data.get('Time', [])
        time_step = self.input_parameters.get('dt')
        if time_step is None and len(calculation_times) > 1:
            time_step = calculation_times[1] - calculation_times[0]
        self.thermodynamics_steps = [
            int(time / time_step if time_step else 1) for time in calculation_times
        ]

        # pass sampled steps to parsers
        self._log_parser._thermodynamic_steps = self.thermodynamics_steps
        self._mdanalysis_parser._frame_indices = frame_indices
        self._mdanalysis_parser._representative_is_last = keep_final
        self._mdanalysis_parser._thermodynamic_steps = self.thermodynamics_steps
        self._edr_parser._thermodynamic_steps = self.thermodynamics_steps

        self._parse_data_section()
        self._log_frame_sampling(n_frames, stride)

        self._parse_workflow_section()

        for parser in [
            self._simulation_parser,
            self._log_parser,
            self._mdanalysis_parser,
            self._edr_parser,
            self._mdp_parser,
            self._xvg_parser,
        ]:
            parser.close()


class GromacsParser(MatchingParser):
    """
    Main parser interface to NOMAD.
    """

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.archive_writer = GromacsArchiveWriter()

    def parse(
        self,
        mainfile: str,
        archive: EntryArchive,
        logger: BoundLogger | None = None,
        child_archives: dict[str, EntryArchive] | None = None,
    ):
        self.archive_writer.write(mainfile, archive, logger, child_archives)

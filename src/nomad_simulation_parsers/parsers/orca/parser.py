import re
from importlib import reload
from typing import Any

import numpy as np
from nomad.datamodel.datamodel import EntryArchive
from nomad.datamodel.metainfo.workflow import Link, Task
from nomad.parsing import MatchingParser
from nomad.units import ureg
from nomad.utils import get_logger
from nomad_file_parser import ArchiveWriter, TextParser
from nomad_file_parser.logging import StructuredLogger
from nomad_file_parser.mapping_parser import MetainfoParser
from nomad_file_parser.mapping_parser import TextParser as MappingTextParser
from nomad_simulations.schema_packages.general import Program, Simulation
from nomad_simulations.schema_packages.model_method import (
    CC,
    HF,
    OrbitalLocalization,
    PerturbationMethod,
)
from nomad_simulations.schema_packages.workflow import (
    GeometryOptimization,
    SerialWorkflow,
    SimulationWorkflow,
)
from nomad_simulations.schema_packages.workflow.general import (
    EnergyConvergenceTarget,
    ForceConvergenceTarget,
)
from structlog.stdlib import BoundLogger

from nomad_simulation_parsers.parsers.utils.archive import require_archive_inputs
from nomad_simulation_parsers.parsers.utils.general import resolve_model_system_links
from nomad_simulation_parsers.parsers.utils.logging import as_structured_logger
from nomad_simulation_parsers.schema_packages import orca

from .text_parser import OutReader

CARTESIAN_COORDINATE_LENGTH = 3
CARTESIAN_COORDINATE_STRIDE = 4
ORBITAL_ENERGY_N_COLUMNS = 4
ORBITAL_ENERGY_N_DIMENSIONS = 2
ORBITAL_OCCUPATION_COLUMN = 1
ORBITAL_ENERGY_EV_COLUMN = 3
ORBITAL_RANGE_BOUNDS = 2
AO_ROW_RE = re.compile(r'\d+[A-Z][a-z]?$')


def empty_or_nones(x: list[Any]) -> bool:
    return len(x) == 0 or all(xi is None for xi in x)


def str_to_cartesian_coordinates(
    value: list[Any],
) -> tuple[list[str], np.ndarray | None]:
    cleaned = [
        item.replace('>', '') if isinstance(item, str) else item
        for item in value
        if item != '>'
    ]
    symbols = []
    coordinates = []
    for index in range(0, len(cleaned), CARTESIAN_COORDINATE_STRIDE):
        symbol = cleaned[index]
        coordinate = cleaned[index + 1 : index + CARTESIAN_COORDINATE_STRIDE]
        if isinstance(symbol, str) and len(coordinate) == CARTESIAN_COORDINATE_LENGTH:
            symbols.append(symbol)
            coordinates.append(coordinate)
    coordinates = np.asarray(coordinates, dtype=np.float64) * ureg.angstrom
    return symbols, (coordinates if len(coordinates) else None)


def str_to_mo_coefficients(value: str | list[str] | None) -> np.ndarray | None:
    if not value:
        return None

    if isinstance(value, list):
        return _token_list_to_mo_coefficients([str(token) for token in value])

    coefficients_by_mo: dict[int, list[float]] = {}
    mo_indices: list[int] = []
    for line in value.splitlines():
        parts = line.split()
        if not parts:
            continue

        if all(part.isdigit() for part in parts):
            mo_indices = [int(part) for part in parts]
            continue

        if (
            not mo_indices
            or not AO_ROW_RE.fullmatch(parts[0])
            or len(parts) < len(mo_indices) + 2
        ):
            continue

        row_values = [float(part) for part in parts[-len(mo_indices) :]]
        for mo_index, coefficient in zip(mo_indices, row_values):
            coefficients_by_mo.setdefault(mo_index, []).append(coefficient)

    return _coefficient_matrix(coefficients_by_mo)


def _token_list_to_mo_coefficients(tokens: list[str]) -> np.ndarray | None:
    coefficients_by_mo: dict[int, list[float]] = {}
    index = 0

    while index < len(tokens):
        # Keep this as a while loop: each MO block has a variable number of
        # columns and rows, so the start of the next block is only known
        # after the current block has been consumed.
        index = _find_next_mo_header(tokens, index)
        mo_indices, index = _read_mo_indices(tokens, index)
        if not mo_indices:
            break

        n_indices = len(mo_indices)
        index += n_indices * 2
        separator_tokens = tokens[index : index + n_indices]
        index += sum(1 for token in separator_tokens if token.startswith('-'))

        index = _read_coefficient_rows(tokens, index, mo_indices, coefficients_by_mo)

    return _coefficient_matrix(coefficients_by_mo)


def _find_next_mo_header(tokens: list[str], start: int) -> int:
    return next(
        (index for index, token in enumerate(tokens[start:], start) if token.isdigit()),
        len(tokens),
    )


def _read_mo_indices(tokens: list[str], start: int) -> tuple[list[int], int]:
    mo_indices: list[int] = []
    for index, token in enumerate(tokens[start:], start):
        if not token.isdigit():
            return mo_indices, index
        mo_indices.append(int(token))
    return mo_indices, len(tokens)


def _read_coefficient_rows(
    tokens: list[str],
    index: int,
    mo_indices: list[int],
    coefficients_by_mo: dict[int, list[float]],
) -> int:
    n_indices = len(mo_indices)
    row_stride = n_indices + 2
    for row_index in range(index, len(tokens), row_stride):
        if not AO_ROW_RE.fullmatch(tokens[row_index]):
            return row_index

        row_start = row_index + 2
        row_end = row_start + n_indices
        if row_end > len(tokens):
            return row_index

        try:
            row_values = [float(token) for token in tokens[row_start:row_end]]
        except ValueError:
            return row_index

        for mo_index, coefficient in zip(mo_indices, row_values):
            coefficients_by_mo.setdefault(mo_index, []).append(coefficient)

    return len(tokens)


def _coefficient_matrix(
    coefficients_by_mo: dict[int, list[float]],
) -> np.ndarray | None:
    if not coefficients_by_mo:
        return None

    coefficients = [coefficients_by_mo[index] for index in sorted(coefficients_by_mo)]
    if len({len(row) for row in coefficients}) != 1:
        return None

    return np.asarray(coefficients, dtype=np.float64)


class OutParser(MappingTextParser):
    _BASIS_SET_ROLES = {
        'main_basis_set': 'orbital',
        'auxj_basis_set': 'auxiliary_scf',
        'auxjk_basis_set': 'auxiliary_scf',
        'auxc_basis_set': 'auxiliary_post_hf',
    }
    _BASIS_SET_KEYS: dict[str | None, Any] = {
        **dict.fromkeys(
            ('HF', 'DFT', 'MultireferenceSCF', 'MultireferenceCI'),
            frozenset({'main_basis_set', 'auxj_basis_set', 'auxjk_basis_set'}),
        ),
        **dict.fromkeys(
            ('PerturbationMethod', 'CC', 'MultireferencePT'),
            frozenset({'main_basis_set', 'auxc_basis_set'}),
        ),
    }

    def __init__(self, logger=None, **kwargs) -> None:
        super().__init__(
            logger=logger or get_logger(__name__), text_parser=OutReader(), **kwargs
        )
        self._method: str | None = None
        self._geometry_optimization: bool | None = None
        self._single_points: list[dict[str, Any]] | None = None

    def load_file(self) -> OutReader:
        text_parser = super().load_file()
        text_parser.findlazy = False
        return text_parser

    @staticmethod
    def _parser_results(value: Any) -> dict[str, Any]:
        # Nested TextParser quantities expose parsed values through `_results`.
        return value._results if hasattr(value, '_results') else value or {}

    def _navigate(
        self, source: dict[str, Any] | TextParser, key: str, *keys: str
    ) -> dict[str, Any]:
        current = self._parser_results(source.get(key))
        for key_ in keys:
            current = self._parser_results(current.get(key_))
        return current

    @staticmethod
    def _to_scalar(value: Any) -> Any:
        if isinstance(value, np.ndarray):
            value = value.tolist()
        if isinstance(value, (list, tuple)):
            return value[0] if value else None
        return value

    def _get_charge_and_multiplicity(self, source: dict[str, Any]) -> dict[str, int]:
        scf_settings = self._navigate(source, 'self_consistent', 'scf_settings')
        result = {}
        total_charge = self._to_scalar(scf_settings.get('total_charge'))
        if total_charge is not None:
            result['total_charge'] = int(total_charge)
        multiplicity = self._to_scalar(scf_settings.get('multiplicity'))
        if multiplicity is not None:
            result['total_spin_multiplicity'] = int(multiplicity)
        return result

    def _get_system(
        self, src: dict[str, Any]
    ) -> tuple[list[str], np.ndarray | None, dict[str, int]]:
        xyz = src.get('cartesian_coordinates', [])
        symbols, coordinates = str_to_cartesian_coordinates(xyz)
        charge_mult = self._get_charge_and_multiplicity(src)
        return (symbols, coordinates, charge_mult)

    def _get_systems(
        self, source: dict[str, Any]
    ) -> list[tuple[list[str], np.ndarray | None, dict[str, int]]]:
        points = self.single_points
        if not any(points):
            return []
        return [self._get_system(point) for point in points]

    def get_model_system(self, src: dict[str, Any]) -> dict[str, Any] | None:
        """Return the model system of the single points: one configuration per
        single point with coordinates, in source order, and one system definition
        with the atoms of the first of them and the charge and multiplicity of the
        first single point that states them.

        The last configuration is representative, of the model system and of the
        definition: the final geometry of a geometry optimization, the only one of a
        single-point run.

        Returns:
            The model system, or None when no single point has coordinates.
        """
        systems = [system for system in self._get_systems(src) if system[1] is not None]
        if not systems:
            return None

        representative_index = len(systems) - 1
        definition = {
            'particle_states': [
                {'chemical_symbol': symbol} for symbol in systems[0][0]
            ],
            'representative_configuration_index': representative_index,
            **next((charge_mult for *_, charge_mult in systems if charge_mult), {}),
        }
        return {
            'system_definitions': [definition],
            'configurations': [
                {'positions': positions, 'system_definition_index': 0}
                for _, positions, _ in systems
            ],
            'representative_configuration_index': representative_index,
        }

    @staticmethod
    def _normalize_localization_method(value: Any) -> str | None:
        raw = OutParser._to_scalar(value)
        if not isinstance(raw, str):
            return None

        raw = raw.upper()
        for key, normalized in {
            'FOSTER-BOYS': 'Foster-Boys',
            'PIPEK-MEZEY': 'Pipek-Mezey',
            'EDMISTON-RUEDENBERG': 'Edmiston-Ruedenberg',
            'AIOPM-NBO': 'AIOPM-NBO',
            'IBO': 'IBO',
            'NBO': 'NBO',
        }.items():
            if key in raw:
                return normalized
        return None

    @staticmethod
    def _hf_reference_form(value: Any) -> str | None:
        reference = OutParser._to_scalar(value)
        if not isinstance(reference, str):
            return None
        reference = reference.upper()
        return reference if reference in {'RHF', 'UHF', 'ROHF'} else None

    @staticmethod
    def _dft_reference_form(value: Any) -> str | None:
        reference = OutParser._to_scalar(value)
        if not isinstance(reference, str):
            return None
        return {
            'RHF': 'RKS',
            'UHF': 'UKS',
            'ROHF': 'ROKS',
            'RKS': 'RKS',
            'UKS': 'UKS',
            'ROKS': 'ROKS',
        }.get(reference.upper())

    def _get_scf_settings(self) -> dict[str, Any]:
        points = self.single_points
        for point in points:
            if scf := self._navigate(point, 'self_consistent', 'scf_settings'):
                return scf
        return {}

    def _build_xc(self, scf_settings: dict[str, Any]) -> dict[str, Any]:
        xc = {}
        exchange = self._to_scalar(scf_settings.get('exchange_functional'))
        correlation = self._to_scalar(
            scf_settings.get('correlation_functional')
            or scf_settings.get('correl_functional')
        )
        functionals = [
            value
            for value in (exchange, correlation)
            if isinstance(value, str) and value
        ]
        functional_key = '+'.join(dict.fromkeys(functionals))
        if functional_key:
            xc['functional_key'] = functional_key
        hf_fraction = self._to_scalar(scf_settings.get('fraction_hf_exchange'))
        if hf_fraction is not None:
            xc['global_exact_exchange'] = hf_fraction
        return xc

    def get_dft(self, scf_settings: dict[str, Any]) -> dict[str, Any]:
        xc = self._build_xc(scf_settings)
        if not xc:
            return {}

        method: dict[str, str | dict[str, Any]] = {'xc': xc}
        reference_form = self._dft_reference_form(scf_settings.get('hf_type'))
        if reference_form:
            method['reference_form'] = reference_form
        return method

    def get_dft_methods(self, source: dict[str, Any]) -> list[dict[str, Any]]:
        # DFT stays root-anchored: `scf_settings` exists for every calculation, so a
        # dotted subtree path resolves universally and the mapping parser then
        # materializes a hollow DFT section inside e.g. a multireference method's
        # `contributions`. Navigating from the root avoids that (verified by the
        # old-vs-new archive snapshot diff on the CASSCF/CASCI fixtures).
        method = self.get_dft(self._get_scf_settings())
        if method:
            self._method = 'DFT'
        return [method] if method else []

    def _collect_state_data(self, casscf: dict[str, Any]) -> dict[str, Any]:
        state_multiplicities = []
        n_roots_per_multiplicity = []
        state_weights: list[float] = []
        for block in casscf.get('block') or []:
            block_data = self._parser_results(block)
            multiplicity = self._to_scalar(block_data.get('multiplicity'))
            weights = block_data.get('root_weights') or []
            if isinstance(weights, np.ndarray):
                weights = weights.tolist()
            n_roots = self._to_scalar(block_data.get('n_roots'))
            if multiplicity is not None:
                state_multiplicities.append(int(multiplicity))
                n_roots_per_multiplicity.append(len(weights) or int(n_roots or 0))
            state_weights.extend(float(weight) for weight in weights)
        return {
            'state_treatment': (
                'state_averaged' if len(state_weights) > 1 else 'state_specific'
            ),
            'n_state_groups': len(state_multiplicities) or None,
            'state_multiplicities': state_multiplicities or None,
            'n_roots_per_multiplicity': n_roots_per_multiplicity or None,
            'state_weights': state_weights or None,
        }

    def _is_casci(self, casscf: dict[str, Any], input_file: Any) -> bool:
        if isinstance(input_file, (list, tuple, np.ndarray)):
            input_file = ' '.join(str(item) for item in input_file)
        return 'MAXITER 1' in str(input_file or '').upper() or any(
            self._parser_results(block).get('casci_marker') is not None
            for block in casscf.get('block') or []
        )

    def _get_multireference_method_data(
        self,
        casscf: dict[str, Any],
        input_file: Any,
        method_type: str | None = None,
    ) -> dict[str, Any] | None:
        if not casscf:
            return None

        method = {
            'type': 'CASCI' if self._is_casci(casscf, input_file) else 'CASSCF',
            'active_space': {
                'n_active_electrons': self._to_scalar(casscf.get('n_active_electrons')),
                'n_active_orbitals': self._to_scalar(casscf.get('n_active_orbitals')),
                'orbital_space_type': 'CAS',
            },
            **self._collect_state_data(casscf),
        }

        if method_type is not None and method['type'] != method_type:
            return None

        return method

    def get_multireference_scf_methods(
        self, casscf: dict[str, Any], input_file: Any
    ) -> list[dict[str, Any]]:
        method = self._get_multireference_method_data(casscf, input_file, 'CASSCF')
        if method is None:
            return []
        self._method = 'MultireferenceSCF'
        return [method]

    def get_multireference_ci_methods(
        self, casscf: dict[str, Any], input_file: Any
    ) -> list[dict[str, Any]]:
        method = self._get_multireference_method_data(casscf, input_file, 'CASCI')
        if method is None:
            return []
        self._method = 'MultireferenceCI'
        return [method]

    def get_multireference_pt_methods(
        self, casscf: dict[str, Any], input_file: Any
    ) -> list[dict[str, Any]]:
        method = self._get_multireference_method_data(casscf, input_file)
        if method is None:
            return []

        hints = '\n'.join(
            str(value)
            for value in (
                self._to_scalar(casscf.get('pt_method')),
                self._to_scalar(casscf.get('qd_nevpt_type')),
                input_file,
            )
            if value
        ).upper()
        if 'NEVPT2' not in hints:
            return []

        name = '-'.join(
            part
            for part, present in (
                ('QD', 'QD' in hints),
                ('SC', 'SC_NEVPT2' in hints or 'SC-NEVPT2' in hints),
                ('NEVPT2', True),
            )
            if present
        )
        self._method = 'MultireferencePT'
        return [{**method, 'type': 'NEVPT', 'order': 2, 'name': name}]

    @staticmethod
    def _build_local_correlation_dict(local_type: str) -> dict[str, Any]:
        return {
            'type': local_type,
            'spaces': [
                {
                    'space_kind': 'local_virtual_space',
                    'virtual_space_type': 'LNO' if local_type == 'LNO' else 'PNO',
                    'excitation_order': 2,
                }
            ],
        }

    @staticmethod
    def _excitation_orders(cc_type: str | None) -> list[int] | None:
        if not cc_type or not cc_type.startswith('CC'):
            return None
        return [
            order
            for marker, order in (('S', 1), ('D', 2), ('T', 3), ('Q', 4))
            if marker in cc_type[2:]
        ] or None

    @staticmethod
    def _infer_local_correlation_type(
        input_file: Any, cc_data: dict[str, Any]
    ) -> str | None:
        kc_formation = OutParser._to_scalar(cc_data.get('kc_formation')) or ''
        hints = f'{input_file or ""}\n{kc_formation}'.upper()
        return next(
            (
                local_type
                for local_type in ('DLPNO', 'LPNO', 'LNO', 'PNO')
                if local_type in hints
            ),
            None,
        )

    @staticmethod
    def _local_thresholds(
        block: dict[str, Any], include_triples: bool = True
    ) -> list[dict[str, Any]]:
        mapping = [
            ('tCutPairs', 'TCutPairs', 'pair_screening'),
            ('tCutPNO', 'TCutPNO', 'local_virtual_space'),
            ('tCutPNOSingles', 'TCutPNOSingles', 'local_virtual_space'),
            ('tCutMP2Pairs', 'TCutMP2Pairs', 'pair_screening'),
            ('tCutMKN', 'TCutMKN', 'occupied_domain'),
            ('tCutPAO', 'TCutPAO', 'local_virtual_space'),
            ('tCutEN', 'TCutEN', 'occupied_domain'),
            ('paoOverlapThresh', 'PAOOverlapThresh', 'local_virtual_space'),
        ]
        if include_triples:
            mapping.extend(
                [
                    ('tCutTNO', 'TCutTNO', 'local_virtual_space'),
                    ('tCutDOStrong', 'TCutDOStrong', 'occupied_domain'),
                    ('tCutMKNStrong', 'TCutMKNStrong', 'occupied_domain'),
                    ('tCutMKNWeak', 'TCutMKNWeak', 'occupied_domain'),
                    ('tCutDOWeak', 'TCutDOWeak', 'occupied_domain'),
                ]
            )
        return [
            {
                'name': name,
                'value': OutParser._to_scalar(block[key]),
                'applies_to': target,
            }
            for key, name, target in mapping
            if block.get(key) is not None
        ]

    def get_orbital_localization_methods(self, loc_data: Any) -> list[dict[str, Any]]:
        blocks = (
            loc_data if isinstance(loc_data, (list, tuple, np.ndarray)) else [loc_data]
        )
        methods = []
        for block in blocks:
            loc = self._parser_results(block)
            method = self._normalize_localization_method(loc.get('type'))
            if not method:
                continue
            method_data: dict[str, str | int] = {'method': method}
            orbital_range = loc.get('orbital_range')
            if isinstance(orbital_range, np.ndarray):
                orbital_range = orbital_range.tolist()
            if (
                isinstance(orbital_range, (list, tuple))
                and len(orbital_range) >= ORBITAL_RANGE_BOUNDS
            ):
                start, end = map(int, orbital_range[:ORBITAL_RANGE_BOUNDS])
                if end >= start:
                    method_data['n_localized_orbitals'] = end - start + 1
            methods.append(method_data)
        if methods:
            self._method = 'OrbitalLocalization'
        return sorted(
            methods, key=lambda item: item.get('n_localized_orbitals', 0), reverse=True
        )[:1]

    def get_perturbation_methods(
        self, mdci_data: dict[str, Any], mp2_data: dict[str, Any], input_file: Any
    ) -> list[dict[str, Any]]:
        mdci_data = mdci_data or {}
        if not mdci_data and not mp2_data:
            return []

        local_type = self._infer_local_correlation_type(input_file, mdci_data)
        method: dict[str, Any] = {'type': 'MP', 'order': 2}
        scaling = self._to_scalar(mdci_data.get('spin_component_scaling'))
        if isinstance(scaling, str) and scaling.strip().upper() in {'SCS', 'SOS'}:
            method['spin_component_scaling'] = scaling.strip().upper()
        if local_type:
            method['local_correlation'] = self._build_local_correlation_dict(local_type)
        thresholds = self._local_thresholds(mdci_data, include_triples=False)
        if thresholds:
            method['numerical_settings'] = [{'screening_thresholds': thresholds}]
        self._method = 'PerturbationMethod'
        return [method]

    def get_coupled_cluster_methods(
        self, cc_data: dict[str, Any], input_file: Any
    ) -> list[dict[str, Any]]:
        cc_data = cc_data or {}
        cc_type = self._to_scalar(cc_data.get('coupled_cluster_type'))
        if not isinstance(cc_type, str) or not cc_type:
            return []

        method: dict[str, Any] = {
            'type': cc_type,
            'excitation_order': self._excitation_orders(cc_type),
        }
        if (
            str(
                self._to_scalar(cc_data.get('perturbative_triple_excitations_on_off'))
            ).upper()
            == 'ON'
        ):
            method.update(
                perturbative_correction='(T)', perturbative_correction_order=[3]
            )
        if str(self._to_scalar(cc_data.get('f12_correction_on_off'))).upper() == 'ON':
            method['explicit_correlation'] = 'F12'
        local_type = self._infer_local_correlation_type(input_file, cc_data)
        if local_type:
            method['local_correlation'] = self._build_local_correlation_dict(local_type)
        thresholds = self._local_thresholds(cc_data)
        if thresholds:
            method['numerical_settings'] = [{'screening_thresholds': thresholds}]
        self._method = 'CC'
        return [{key: value for key, value in method.items() if value is not None}]

    def get_hf_methods(self, cc_data: dict[str, Any]) -> list[dict[str, Any]]:
        cc_data = cc_data or {}
        reference_form = self._hf_reference_form(
            cc_data.get('cc_reference_wavefunction')
        )
        if reference_form:
            self._method = 'HF'
        return [{'reference_form': reference_form}] if reference_form else []

    def get_relativity_model(self, source: dict[str, Any]) -> dict[str, Any] | None:
        relativistic = self._parser_results(source.get('relativistic_hamiltonian'))
        scf_settings = self._get_scf_settings()

        raw_method = self._to_scalar(
            relativistic.get('method') or scf_settings.get('scalar_relativistic_method')
        )
        if not isinstance(raw_method, str):
            return None

        normalized = raw_method.upper()
        approximation = next(
            (
                approximation
                for marker, approximation in (
                    ('DOUGLAS-KROLL-HESS', 'DKH'),
                    ('DKH', 'DKH'),
                    ('ZORA', 'ZORA'),
                    ('FORA', 'FORA'),
                    ('IORA', 'IORA'),
                    ('X2C', 'X2C'),
                    ('BSS', 'BSS'),
                    ('NESC', 'NESC'),
                    ('PAULI', 'Pauli'),
                    ('SOMF', 'SOMF'),
                )
                if marker in normalized
            ),
            None,
        )
        if approximation is None:
            return None

        model: dict[str, str | int] = {
            'level': 'scalar',
            'approximation': approximation,
        }
        dkh_order = self._to_scalar(
            relativistic.get('dkh_order') or scf_settings.get('dkh_order')
        )
        if approximation == 'DKH' and dkh_order is not None:
            model['dkh_order'] = int(dkh_order)
        return model

    def get_basis_set_components(self, source: dict[str, Any]) -> list[dict[str, Any]]:
        if source is None:
            return []
        source = source.get('basis_set', self.data)
        if not source:
            return []
        names = self._parser_results(source.get('basis_set_name'))
        totals = self._parser_results(source.get('basis_set_total'))
        allowed_keys = self._BASIS_SET_KEYS.get(self._method, frozenset())
        if not allowed_keys:
            return []
        components = []
        for key, role in self._BASIS_SET_ROLES.items():
            if key not in allowed_keys:
                continue
            name = self._to_scalar(names.get(key))
            if not isinstance(name, str) or not name.strip():
                continue
            component: dict[str, str | int] = {
                'basis_set': name.strip(),
                'type': 'GTO',
                'role': role,
            }
            total = self._to_scalar(totals.get(key))
            if total is not None:
                component['n_total_basis_functions'] = int(total)
            components.append(component)

        return components

    def get_molecular_orbitals(
        self, single_point: dict[str, Any], src: dict[str, Any]
    ) -> list[dict[str, Any]]:

        # first check for CASSCF results, then for SCF results
        orbital_energies, coefficients = None, None
        casscf_results = self._navigate(single_point, 'casscf_results')
        orbital_energies = self._to_scalar(casscf_results.get('orbital_energies'))

        if orbital_energies is None:
            self_consistent = self._navigate(single_point, 'self_consistent')
            orbital_energies = self._to_scalar(self_consistent.get('orbital_energies'))
            coefficients = str_to_mo_coefficients(
                self_consistent.get('molecular_orbital_coefficients')
            )
        if orbital_energies is None and coefficients is None:
            return []

        table = None
        if orbital_energies is not None:
            table = np.asarray(orbital_energies, dtype=np.float64)
            if (
                table.ndim != ORBITAL_ENERGY_N_DIMENSIONS
                or table.shape[1] < ORBITAL_ENERGY_N_COLUMNS
            ):
                table = None

        basis_set_total = self._parser_results(src.get('basis_set_total'))
        n_ao = self._to_scalar(basis_set_total.get('main_basis_set'))
        molecular_orbitals: dict[str, Any] = {
            'n_mo': int(table.shape[0])
            if table is not None
            else int(coefficients.shape[0])
            if coefficients is not None
            else None,
            'n_ao': int(n_ao)
            if n_ao is not None
            else int(coefficients.shape[1])
            if coefficients is not None
            else int(table.shape[0])
            if table is not None
            else None,
            'kind': 'canonical',
        }
        if table is not None:
            molecular_orbitals.update(
                {
                    'occupations': table[:, ORBITAL_OCCUPATION_COLUMN],
                    'energies': table[:, ORBITAL_ENERGY_EV_COLUMN] * ureg.electron_volt,
                }
            )
        if coefficients is not None:
            molecular_orbitals['coefficients'] = coefficients

        return [molecular_orbitals]

    def _get_single_points(
        self, src: dict[str, Any] | TextParser
    ) -> list[dict[str, Any]]:
        if self._is_geometry_optimization:
            geometry_optimization = self._navigate(src, 'geometry_optimization')
            cycles = geometry_optimization.get('cycle', [])
            final = self._navigate(geometry_optimization, 'final_energy_evaluation')
            return cycles + [final] if final else cycles
        else:
            single_point = self._navigate(src, 'single_point')
            return [single_point] if single_point else []

    @property
    def single_points(self) -> list[dict[str, Any]]:
        if self._single_points is None:
            self._single_points = self._get_single_points(self.text_parser)
        return self._single_points

    def get_scf_iterations(
        self, point: dict[str, Any]
    ) -> dict[str, list[float | None]]:
        self_consistent = self._navigate(point, 'self_consistent')
        iterations: list[dict[str, Any] | TextParser] | None = self_consistent.get(
            'scf_iterations'
        )
        if not iterations:
            return {}

        # The order of the columns depends on ORCA version
        # and on the SCF stage/algorithm and can change during
        # each single point computation -> determine it dynamically.
        valid_keys_units = {
            'energy': ureg.hartree,
            'deltae': ureg.hartree,
            'maxdp': None,
            'rmsdp': None,
            'time': ureg.second,
        }

        iter_ret: dict[str, Any] = {}
        for key, unit in valid_keys_units.items():
            iter_ret[key] = []
            for iter_block in iterations:
                iter_header = iter_block.get('header', [])
                iter_values = iter_block.get('values', [])
                parsed_keys = [
                    key.replace('-', '').lower().replace('(sec)', '')
                    for key in iter_header
                    if not (key.startswith('(') and key.endswith(')'))
                ]
                ikey = parsed_keys.index(key) if key in parsed_keys else None
                for values in iter_values:
                    if ikey is not None and len(values) > ikey:
                        value = values[ikey]
                    else:
                        value = None
                    if value is not None and unit is not None:
                        value = value * unit
                    iter_ret[key].append(value)
            if empty_or_nones(iter_ret[key]):
                iter_ret.pop(key)

        return iter_ret

    def get_outputs(self, src: dict[str, Any]) -> list[dict[str, Any]]:
        points = self.single_points
        energies = [point.get('energy_total') if point else None for point in points]
        molecular_orbitals = [
            self.get_molecular_orbitals(point, src) if point else [] for point in points
        ]
        scf_steps = [
            self.get_scf_iterations(point) if point else [] for point in points
        ]

        if not any(molecular_orbitals) and not any(energies) and not any(scf_steps):
            return []

        # Each single point with coordinates has a configuration (see
        # `get_model_system`); its outputs state that configuration's index.
        has_configuration = [
            positions is not None for _, positions, _ in self._get_systems(src)
        ]
        configuration_indices = np.cumsum(has_configuration) - 1
        return [
            {
                **(
                    {'model_system_ref_index': int(configuration_indices[i])}
                    if has_configuration[i]
                    else {}
                ),
                'molecular_orbitals': molecular_orbitals_i,
                'total_energy': [{'value': energy}] if energy is not None else [],
                'scf_steps': scf_steps_i,
            }
            for i, (energy, molecular_orbitals_i, scf_steps_i) in enumerate(
                zip(energies, molecular_orbitals, scf_steps, strict=True)
            )
        ]

    @property
    def _is_geometry_optimization(self) -> bool:
        if self._geometry_optimization is None:
            geometry_optimization = self.text_parser.geometry_optimization
            self._geometry_optimization = geometry_optimization is not None
        return self._geometry_optimization

    def get_geometry_optimization_method(
        self, source: dict[str, Any]
    ) -> dict[str, Any]:
        geometry_optimization = self._navigate(source, 'geometry_optimization')
        update_method = geometry_optimization.get('update_method')
        result = {'optimization_type': 'atomic', 'sampling_frequency': 1}
        if isinstance(update_method, (list, tuple)) and len(update_method) > 1:
            result['optimization_method'] = update_method[1]
        elif isinstance(update_method, str):
            result['optimization_method'] = update_method
        return result

    def get_geometry_optimization_results(
        self, source: dict[str, Any]
    ) -> dict[str, Any]:
        geometry_optimization = self._navigate(source, 'geometry_optimization')
        cycles = geometry_optimization.get('cycle', [])
        last_cycle = cycles[-1] if cycles else {}
        n_steps = len(cycles)
        if geometry_optimization.get('is_converged'):
            converged = True
        elif geometry_optimization.get('is_not_converged'):
            converged = False
        else:
            converged = None
        return {
            'is_converged': converged,
            'n_steps': n_steps,
            'steps': list(range(n_steps)),
            'final_force_maximum': last_cycle.get('geom_opt_max_gradient'),
            'final_displacement_maximum': last_cycle.get('geom_opt_max_displacement'),
        }

    def _get_geometry_convergence_targets(self) -> list[ForceConvergenceTarget] | None:
        geometry_optimization = self.text_parser.geometry_optimization
        threshold = geometry_optimization.get('max_gradient_tol')
        if threshold is None:
            return None
        return [
            ForceConvergenceTarget(threshold=threshold, threshold_type='maximum'),
            # The normalizer checks against this.
            # We do not add `rms_gradient_tol` since the check will be wrong:
            # it will try to take RMS of `final_force_maximum` and complain.
        ]

    def _get_scf_convergence_targets(self) -> list[EnergyConvergenceTarget] | None:
        threshold = self._navigate(
            self.single_points[0],
            'self_consistent',
            'scf_settings',
            'energy_change_tolerance',
        )
        if threshold is None:
            return None
        return [
            EnergyConvergenceTarget(threshold=threshold, threshold_type='absolute'),
            # There are other thresholds and combinations thereof,
            # but the schema and normalizer support only this one.
        ]

    def build_workflow(
        self,
        archive: EntryArchive,
        logger: StructuredLogger,
        metainfo_parser: MetainfoParser,
    ) -> SimulationWorkflow | None:

        if self._is_geometry_optimization:
            archive.workflow2 = GeometryOptimization()
            metainfo_parser.data_object = archive.workflow2
            metainfo_parser.annotation_key = orca.GEOM_OPT_KEY
            self.convert(metainfo_parser)
            geom_conv_targets = self._get_geometry_convergence_targets()
            scf_conv_targets = self._get_scf_convergence_targets()
            archive.workflow2.method.convergence_targets = geom_conv_targets
            archive.workflow2.method.single_point_convergence_targets = scf_conv_targets

        else:
            simulation = archive.data
            methods = simulation.model_method or []
            if not any(isinstance(method, HF) for method in methods) or not any(
                isinstance(method, CC) for method in methods
            ):
                return None

            tasks = [Task(name='HF')]
            if any(isinstance(method, OrbitalLocalization) for method in methods):
                tasks.append(Task(name='Orbital localization'))
            if any(isinstance(method, PerturbationMethod) for method in methods):
                tasks.append(Task(name='Local MP2'))
            outputs = (
                [Link(name='Outputs', section=simulation.outputs[-1])]
                if simulation.outputs
                else []
            )
            cc = next(method for method in methods if isinstance(method, CC))
            tasks.append(
                Task(name='Local CC' if cc.local_correlation else 'CC', outputs=outputs)
            )
            archive.workflow2 = SerialWorkflow(tasks=tasks)
        archive.workflow2.normalize(archive, logger)
        return archive.workflow2


class OrcaArchiveWriter(ArchiveWriter):
    def write_to_archive(self) -> None:
        mainfile, archive = require_archive_inputs(self, 'ORCA archive writing')

        reload(orca)

        reader = OutParser(logger=self.logger)
        reader.filepath = mainfile
        archive.data = Simulation(program=Program(name='ORCA'))
        metainfo_parser = MetainfoParser(logger=self.logger, data_object=archive.data)
        metainfo_parser.annotation_key = orca.OUT_KEY
        metainfo_parser.max_nested_level = 3

        try:
            reader.convert(metainfo_parser)
            resolve_model_system_links(archive.data, self.logger)
            reader.build_workflow(archive, self.logger, metainfo_parser)
        finally:
            metainfo_parser.close()
            reader.close()


class OrcaParser(MatchingParser):
    archive_writer = OrcaArchiveWriter()

    def parse(
        self,
        mainfile: str,
        archive: EntryArchive,
        logger: StructuredLogger | BoundLogger | None = None,
        child_archives: dict[str, EntryArchive] | None = None,
    ) -> None:
        self.archive_writer.write(
            mainfile, archive, as_structured_logger(logger), child_archives
        )

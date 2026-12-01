import os
from datetime import datetime
from typing import Any

import numpy as np
from ase.data import chemical_symbols
from nomad.units import ureg
from nomad_file_parser import FileParser, Quantity, TextParser

from nomad_simulation_parsers.parsers.utils.general import search_files

from .rkf import rkf_to_dict

RE_FLOAT = r'[-+]?\d+\.\d*(?:[Ee][-+]\d+)?'
RE_N = r'[\n\r]'


class OutParser(TextParser):
    def __init__(self):
        super().__init__()

    def init_quantities(self):
        def str_to_labels_positions(val_in):
            val = [v.split() for v in val_in.strip().splitlines()]
            unit = val.pop(0)[0].lower()
            unit = ureg.bohr if unit.startswith('bohr') else ureg.angstrom
            val = np.transpose(val)
            return [
                list(val[1]),
                np.array(val[2:5].T, dtype=np.dtype(np.float64)) * unit,
            ]

        def str_to_lattice_vectors(val_in):
            val = [v.split()[-3:] for v in val_in.strip().splitlines()]
            unit = val.pop(0)[0].lower()
            unit = ureg.bohr if unit.startswith('bohr') else ureg.angstrom
            return np.array(val, dtype=np.dtype(np.float64)) * unit

        def str_to_forces(val_in):
            val = [v.split()[2:5] for v in val_in.strip().splitlines()]
            return np.array(val, dtype=np.dtype(np.float64)) * ureg.hartree / ureg.bohr

        def to_parameters(val_in):
            lines = [v.strip().rsplit(' ', 1) for v in val_in.strip().splitlines()]
            n_val = 2
            return {
                line[0].strip(): line[1].strip() for line in lines if len(line) == n_val
            }

        def to_run_config(val_in):
            lines = [v.strip().split('.  ') for v in val_in.strip().splitlines()]
            return {line[0].strip(): line[-1] == 'T' for line in lines}

        def to_mulliken_populations(val_in):
            lines = [v.strip().split() for v in val_in.strip().splitlines()]
            orbitals = np.transpose([line[0].split('/') for line in lines])
            return (
                orbitals[0],
                orbitals[1],
                orbitals[3],
                np.array([line[1:] for line in lines], np.float64),
            )

        def to_band_energy_ranges(val_in):
            columns = np.array(
                [v.strip().split() for v in val_in.strip().splitlines()], np.float64
            ).T[1:]
            nspin = len(columns) // 3
            emin = [columns[n * 3 + 0] for n in range(nspin)]
            emax = [columns[n * 3 + 1] for n in range(nspin)]
            occs = [[columns[n * 3 + 2]] for n in range(nspin)]
            return emin, emax, occs

        system_quantities = [
            Quantity(
                'labels_positions',
                rf'Index Symbol\s*x\s*\((.+?)\).+(\s+)'
                rf'((?:\d+ + [A-Z][a-z]* +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                convert=False,
                str_operation=str_to_labels_positions,
            ),
            Quantity(
                'lattice_vectors',
                r'Lattice vectors \((.+?)\)(\s+)'
                rf'((?:\d+  +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                convert=False,
                str_operation=str_to_lattice_vectors,
            ),
        ]

        method_quantities = [
            Quantity(
                'band_engine_input',
                r'Band Engine Input\s*\-+\s*([\s\S]+?)\n *\n',
                sub_parser=TextParser(
                    quantities=[Quantity('basis', r' Basis\s*Type\s*(.+)')]
                ),
            ),
            Quantity(
                'model_parameters',
                r'M O D E L   P A R A M E T E R S\s*\=+([\s\S]+?)\={10}',
                sub_parser=TextParser(
                    quantities=[
                        Quantity(
                            'dft_potential',
                            r'FUNCTIONAL POTENTIAL \(scf\)([\s\S]+?)DENSITY',
                            sub_parser=TextParser(
                                quantities=[
                                    Quantity('LDA', r'LDA\:\s*([\w ]+)', flatten=False),
                                    Quantity(
                                        'GGA',
                                        r'Gradient Corrections\:\s*([\w ]+)',
                                        flatten=False,
                                    ),
                                    Quantity(
                                        'MGGA', r'Meta-GGA\:\s*([\w ]+)', flatten=False
                                    ),
                                ]
                            ),
                        ),
                        Quantity(
                            'spin', r'(UNrestricted)', str_operation=lambda x: True
                        ),
                        Quantity(
                            'relativistic_corrections',
                            r'Relativistic Corrections\:\s*(.+?)  ',
                            dtype=str,
                            flatten=False,
                        ),
                        Quantity(
                            'x_ams_nuclear_charge_density_model',
                            rf'Nuclear Charge Density Model\:\s*(.+?){RE_N}',
                            str_operation=lambda x: x.strip(),
                            dtype=str,
                            flatten=False,
                        ),
                    ]
                ),
            ),
            Quantity(
                'confinement',
                r'C O N F I N E M E N T\s+\=+\s+([\s\S]+?)\={10}',
                sub_parser=TextParser(
                    quantities=[
                        Quantity(
                            'x_ams_basis_functions_confinement_radius',
                            rf'Basis functions confinement radius\s+({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity(
                            'x_ams_basis_functions_confinement_width',
                            rf'Width\s+({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                    ]
                ),
            ),
            Quantity(
                'radial_functions',
                r'(T Y P E +\d+\s+\-+[\s\S]+?NR\. OF RADIAL FIT FUNCTIONS.+)',
                repeats=True,
                sub_parser=TextParser(
                    quantities=[
                        Quantity(
                            'x_ams_radial_points',
                            r'RADIAL POINTS\s+(\d+)',
                            dtype=np.int32,
                        ),
                        Quantity('label', r'\*\*> +(\w+) +<\*\*', dtype=str),
                        Quantity(
                            'x_ams_nuclear_charge',
                            rf'NUCLEAR CHARGE\s+({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity(
                            'n_valence_electrons',
                            rf'VALENCE CHARGE\s+({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity(
                            'charge', rf'NET CHARGE\s+({RE_FLOAT})', dtype=np.float64
                        ),
                        Quantity(
                            'orbital_parameters',
                            rf'Orbital +Q.+\s*\-+\s+((?:\d+\w+ +{RE_FLOAT}.+\s+)+)',
                            str_operation=lambda x: np.transpose(
                                [v.strip().split() for v in x.strip().splitlines()]
                            ),
                        ),
                        Quantity(
                            'x_ams_energy_sum_eigenvalues',
                            rf'Sum \(energy eigenvalues\)\s+({RE_FLOAT})',
                            dtype=np.float64,
                            unit=ureg.hartree,
                        ),
                        Quantity(
                            'x_ams_energy_total_lda',
                            rf'Total energy LDA\s+({RE_FLOAT})',
                            dtype=np.float64,
                            unit=ureg.hartree,
                        ),
                        Quantity(
                            'x_ams_energy_kinetic',
                            rf'Kinetic energy\s+({RE_FLOAT})',
                            dtype=np.float64,
                            unit=ureg.hartree,
                        ),
                        Quantity(
                            'x_ams_energy_classical_electron_electron_repulsion',
                            rf'Classical e\-e repulsion\s+({RE_FLOAT})',
                            dtype=np.float64,
                            unit=ureg.hartree,
                        ),
                        Quantity(
                            'x_ams_energy_electron_nucleus_repulsion',
                            rf'Classical e\-e repulsion\s+({RE_FLOAT})',
                            dtype=np.float64,
                            unit=ureg.hartree,
                        ),
                        Quantity(
                            'x_ams_n_radial_valence_orbitals',
                            r'NR\. OF RADIAL VALENCE ORBITALS\s+(\d+)',
                            dtype=np.int32,
                        ),
                        Quantity(
                            'x_ams_n_radial_core_orbitals',
                            r'NR\. OF RADIAL CORE ORBITALS\s+(\d+)',
                            dtype=np.int32,
                        ),
                        Quantity(
                            'x_ams_n_radial_fit_functions',
                            r'NR\. OF RADIAL FIT FUNCTIONS\s+(\d+)',
                            dtype=np.int32,
                        ),
                    ]
                ),
            ),
            Quantity(
                'ranges_atomic_orbitals',
                r'R A N G E S    F O R    A T O M I C    O R B I T A L S'
                r'\s+\=+([\s\S]+?)\={10}',
                sub_parser=TextParser(
                    quantities=[
                        Quantity(
                            'type',
                            rf'Type +valence.+\s+\-+\s+((?:\w+ +{RE_FLOAT}.+\s+)+)',
                            str_operation=lambda x: [
                                v.strip().split() for v in x.strip().splitlines()
                            ],
                        ),
                        Quantity(
                            'cutoff',
                            rf'Cutoff +({RE_FLOAT}.+)',
                            dtype=np.dtype(np.float64),
                        ),
                    ]
                ),
            ),
            Quantity(
                'x_ams_run_config',
                r'R U N    C O N F I G\s+\=+\s+((?:\w.+\s+)+)',
                str_operation=to_run_config,
            ),
            Quantity(
                'k_space_sampling',
                r'(?:K \- S P A C E   S A M P L I N G|K\-space integration)'
                r'([\s\S]+?)\={5}',
                sub_parser=TextParser(
                    quantities=[
                        Quantity(
                            'x_ams_general_integration_parameter',
                            r'General integration parameter\s+(\d+)',
                            dtype=np.int32,
                        ),
                        Quantity(
                            'x_ams_bz_volume_total',
                            rf'Total volume\s+({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity(
                            'x_ams_bz_volume_irreducible',
                            rf'Irreducible.+\s+({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity(
                            'x_ams_bz_volume_numerical_integration',
                            rf'Numerical integration\s+({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity('n_points', r'Total nr\. of K\-points\s+(\d+)'),
                        Quantity(
                            'x_ams_n_points_unique',
                            r'Nr\. of symmetry unique points\s+(\d+)',
                            dtype=np.int32,
                        ),
                        Quantity(
                            'x_ams_n_simplices',
                            r'Nr\. of simplices\s+(\d+)',
                            dtype=np.int32,
                        ),
                        Quantity(
                            'x_ams_n_points_per_simplex',
                            r'Nr\. of points per simplex\s+(\d+)',
                            dtype=np.int32,
                        ),
                        Quantity(
                            'points',
                            rf'No\. +Sym\..+\s+\-+((?:\d+ +\d+ +{RE_FLOAT}.+\s+)+)',
                            str_operation=lambda x: (
                                np.transpose(
                                    np.array(
                                        [v.split() for v in x.strip().splitlines()],
                                        np.float64,
                                    )
                                )[2:5].T
                            ),
                        ),
                    ]
                ),
            ),
            Quantity(
                'scf_options',
                r'S\. C\. F\.   O P T I O N S([\s\S]+?)\*\*',
                sub_parser=TextParser(
                    quantities=[
                        Quantity(
                            'x_ams_diis_settings_dirac',
                            r'DIIS settings info for DIRAC'
                            r' +\*\s+((?:[\w ]+?  \w\S*\s+)+)',
                            str_operation=to_parameters,
                        ),
                        Quantity(
                            'x_ams_diis_settings_scf',
                            r'DIIS settings info for SCF'
                            r' +\*\s+((?:[\w ]+?  \w\S*\s+)+)',
                            str_operation=to_parameters,
                        ),
                        Quantity(
                            'x_ams_growth_factor',
                            rf'growth factor\s*({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity(
                            'x_ams_shrink_factor',
                            rf'shrink factor\s*({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity('x_ams_mix', rf'Mix\s*({RE_FLOAT})', dtype=np.float64),
                        Quantity(
                            'x_ams_degenerate',
                            r'Degenerate\s*(.)',
                            str_operation=lambda x: x == 'T',
                        ),
                        Quantity(
                            'x_ams_edegen', rf'Edegen\s*({RE_FLOAT})', dtype=np.float64
                        ),
                        Quantity(
                            'x_ams_scfrtx', rf'SCFRTX\s*({RE_FLOAT})', dtype=np.float64
                        ),
                        Quantity(
                            'x_ams_convrg', rf'Convrg\s*({RE_FLOAT})', dtype=np.float64
                        ),
                        Quantity('x_ams_ncyclx', r'Ncyclx\s*(\d+)', dtype=np.int32),
                        Quantity(
                            'x_ams_vsplit', rf'Vsplit\s*({RE_FLOAT})', dtype=np.float64
                        ),
                    ]
                ),
            ),
            Quantity(
                'x_ams_dftb_resources_dir',
                r'DFTB Resources dir\s*(.+)',
                dtype=str,
                flatten=False,
            ),
            Quantity(
                'x_ams_scc_convergence_enabled',
                r'SCC convergence (\w+)',
                str_operation=lambda x: x == 'enabled',
            ),
            Quantity(
                'x_ams_max_scc_cycles', r'Maximum SCC cycles \ſ*(\d+)', dtype=np.int32
            ),
            Quantity(
                'x_ams_scc_charge_convergence',
                rf'SCC charge convergence\s*({RE_FLOAT})',
                dtype=np.float64,
            ),
            Quantity(
                'x_ams_scc_charge_mixing',
                rf'SCC charge mixing\s*({RE_FLOAT})',
                dtype=np.float64,
            ),
            Quantity(
                'x_ams_diis_max_dimension',
                r'DIIS max dimension\s*(\d+)',
                dtype=np.int32,
            ),
            Quantity(
                'x_ams_diis_max_coeff',
                rf'DIIS maximum coeff\.\s*({RE_FLOAT})',
                dtype=np.float64,
            ),
            Quantity(
                'x_ams_adaptive_scc_charge_mixing',
                r'Adaptive SCC charge mixing\s*(.)',
                str_operation=lambda x: x == 'T',
            ),
            Quantity(
                'x_ams_adaptive_scc_mixing_strategy',
                r'Adaptive SCC mixing strategy\s*(\d+)',
                dtype=np.int32,
            ),
            Quantity(
                'x_ams_spin_polarization',
                r'Spin polarization\s*(.)',
                str_operation=lambda x: x == 'T',
            ),
            Quantity(
                'x_ams_orbital_dependent_scc',
                r'Orbital\-dependent SCC\s*(.)',
                str_operation=lambda x: x == 'T',
            ),
            Quantity(
                'x_ams_orbital_fill_strategy',
                r'Orbital fill strategy\s*(.+)',
                dtype=str,
                flatten=False,
            ),
            Quantity(
                'x_ams_fermi_temperature',
                rf'Fermi temperature \(kelvin\)\s*({RE_FLOAT})',
                dtype=np.float64,
                unit=ureg.kelvin,
            ),
            Quantity(
                'x_ams_use_symmetry',
                r'Use of symmetry\s*(.)',
                str_operation=lambda x: x == 'T',
            ),
            Quantity(
                'x_ams_radial_function_extrapolation_method',
                r'Radial function extrapolation method\s*(.+)',
                dtype=str,
                flatten=False,
            ),
            Quantity(
                'x_ams_grimme_d3_dispersion_correction',
                r'Settings for Grimme .+ dispersion correction\s+'
                r'((?:\w+ +\S+\s+)+)',
                str_operation=to_parameters,
            ),
            Quantity(
                'x_ams_other_parameters',
                r'Other \(technical\) parameters\s+' r'((?:\w+ +\S+\s+)+)',
                str_operation=to_parameters,
            ),
            Quantity(
                'x_ams_assume_insulator',
                r'Assume insulator\s*(.)',
                str_operation=lambda x: x == 'T',
            ),
            Quantity(
                'x_ams_ewald_tolerance',
                rf'Ewald tolerance\s*({RE_FLOAT})',
                dtype=np.float64,
            ),
            Quantity(
                'x_ams_ewald_range_factor',
                rf'Ewald range factor\s*({RE_FLOAT})',
                dtype=np.float64,
            ),
            Quantity(
                'x_ams_bzstruct_config',
                r'BZStruct config\s*\-+\s*((?:\w+ ))',
                str_operation=to_parameters,
            ),
        ]

        calculation_quantities = (
            system_quantities
            + method_quantities
            + [
                Quantity(
                    'total_charge',
                    rf'Total System Charge\s*({RE_FLOAT})',
                    dtype=float,
                    unit=ureg.elementary_charge,
                ),
                Quantity(
                    'atomic_charges',
                    rf'Index +Atom +Charge\s+((?:\d+ +\w+ +{RE_FLOAT}\s+)+)',
                    str_operation=lambda x: [
                        v.strip().split()[-1] for v in x.strip().splitlines()
                    ],
                ),
                Quantity(
                    'fermi_energy',
                    rf'Fermi Energy\:\s*({RE_FLOAT})\s*a\.u\.',
                    dtype=float,
                    unit=ureg.hartree,
                ),
                Quantity(
                    'energies',
                    r'E N E R G Y   A N A L Y S I S([\s\S]+?)\={90}',
                    sub_parser=TextParser(
                        quantities=[
                            Quantity(
                                'electronic_kinetic',
                                rf'Kinetic\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'xc',
                                rf'XC\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'electrostatic',
                                rf'Electrostatic\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'x_ams_v_atomic_def',
                                rf'V\(atomic\)\*def\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'x_ams_v_def_def',
                                rf'V\(def\)\*def\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'x_ams_dispersion',
                                rf'Dispersion\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'total',
                                rf'Final bond energy \(.+\)\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'x_ams_fit_error_correction',
                                rf'Fit error correction.+?\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                        ]
                    ),
                ),
                Quantity(
                    'energies',
                    r'(Energy Decomposition\s+\-+[\s\S]+?)\-{10}',
                    sub_parser=TextParser(
                        quantities=[
                            Quantity(
                                'total',
                                rf'Total Energy \(hartree\)\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'electronic',
                                rf'Electronic Energy \(hartree\)\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'electrostatic',
                                rf'Coulomb Energy \(hartree\)\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'nuclear_repulsion',
                                rf'Repulsion Energy \(hartree\)\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'x_ams_dispersion',
                                rf'Dispersion Energy \(hartree\)\s*({RE_FLOAT})',
                                dtype=float,
                                unit=ureg.hartree,
                            ),
                        ]
                    ),
                ),
                Quantity(
                    'forces',
                    rf'(E N E R G Y +G R A D I E N T S\s+\=+[\s\S]+?FINAL'
                    rf'[\s\S]+?){RE_N} *{RE_N}',
                    sub_parser=TextParser(
                        quantities=[
                            Quantity(
                                'p_matrix',
                                rf'P Matrix\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                            Quantity(
                                'electronic_kinetic',
                                rf'Kinetic energy\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                            Quantity(
                                'xc',
                                rf'XC energy\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                            Quantity(
                                'electrostatic',
                                rf'Electrostatic energy\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                            Quantity(
                                'pair_interactions',
                                rf'Pair interactions\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                            Quantity(
                                'dispersion',
                                rf'Dispersion\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                            Quantity(
                                'total',
                                rf'FINAL GRADIENTS\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                        ]
                    ),
                ),
                Quantity(
                    'forces',
                    r'Gradient Decomposition\s+\-+([\s\S]+?)\-{10}',
                    sub_parser=TextParser(
                        quantities=[
                            Quantity(
                                'total',
                                rf'Total Gradients \(hartree/bohr\)\s+'
                                rf'Index.+\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                            Quantity(
                                'electronic',
                                rf'Electronic Gradients \(hartree/bohr\)\s+'
                                rf'Index.+\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                            Quantity(
                                'electrostatic',
                                rf'Coulomb Gradients \(hartree/bohr\)\s+'
                                rf'Index.+\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                            Quantity(
                                'nuclear_repulsion',
                                rf'Repulsion Gradients \(hartree/bohr\)\s+'
                                rf'Index.+\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                            Quantity(
                                'dispersion',
                                rf'Dispersion Gradients \(hartree/bohr\)\s+'
                                rf'Index.+\s+((?:\d+ +[A-Z][a-z]*'
                                rf' +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                str_operation=str_to_forces,
                            ),
                        ]
                    ),
                ),
                Quantity(
                    'energy_total',
                    rf'Energy\s*\(hartree\)\s*({RE_FLOAT})',
                    dtype=float,
                    unit=ureg.hartree,
                ),
                Quantity(
                    'energy_total',
                    rf'current energy +({RE_FLOAT}) +Hartree',
                    dtype=float,
                    unit=ureg.hartree,
                ),
                Quantity(
                    'forces_total',
                    rf'Gradients \(hartree/bohr\)\s+'
                    rf'Index.+\s+'
                    rf'((?:\d+ +[A-Z][a-z]* +{RE_FLOAT} +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                    str_operation=str_to_forces,
                ),
                Quantity(
                    'self_consistency',
                    r'S C F   P R O C E D U R E\s*\*\s*\*+\s*'
                    r'([\s\S]+?Self consistent error.+)',
                    sub_parser=TextParser(
                        quantities=[
                            Quantity(
                                'energy_change',
                                rf'cyc\=\s*\d+\s*err\=\s*({RE_FLOAT})',
                                repeats=True,
                                dtype=float,
                                unit=ureg.hartree,
                            )
                        ]
                    ),
                ),
                Quantity(
                    'total_dos',
                    r'TOTALDOS([\s\S]+?)ENDINPUT',
                    sub_parser=TextParser(
                        quantities=[
                            Quantity(
                                'nspin_ne',
                                r'NSPIN,NE= *(\d+) +(\d+)',
                                dtype=np.dtype(np.int32),
                            ),
                            Quantity(
                                'dos',
                                rf'\n *({RE_FLOAT}) *({RE_FLOAT}) *({RE_FLOAT})*',
                                dtype=np.dtype(np.float64),
                                repeats=True,
                            ),
                        ]
                    ),
                ),
                Quantity(
                    'mulliken_populations',
                    r'M U L L I K E N   P O P U L A T I O N S\s+\=+([\s\S]+?)\={10}',
                    sub_parser=TextParser(
                        quantities=[
                            Quantity(
                                'orbital',
                                rf'(\d+/[A-Z].+?{RE_FLOAT}[\s\S]+?)\-\-',
                                repeats=True,
                                str_operation=to_mulliken_populations,
                            ),
                            Quantity(
                                'atom',
                                rf'Charge on atom\s+({RE_FLOAT}.+)',
                                repeats=True,
                                str_operation=lambda x: x.strip().split(),
                                dtype=np.dtype(np.float64),
                            ),
                        ]
                    ),
                ),
                Quantity(
                    'mulliken_populations',
                    r'(Mulliken Charges\s+\-+[\s\S]+?Total.+)',
                    sub_parser=TextParser(
                        quantities=[
                            Quantity(
                                'atom',
                                rf'Index +Atom +Charge.+\s+((?:\d+ +\w+'
                                rf' +{RE_FLOAT} +{RE_FLOAT}\s+)+)',
                                # shape should be (nspin, natoms)
                                str_operation=lambda x: np.array(
                                    [
                                        v.strip().split()[2:3]
                                        for v in x.strip().splitlines()
                                    ],
                                    np.float64,
                                ),
                                convert=False,
                            ),
                            Quantity(
                                'total',
                                rf'Total\s+({RE_FLOAT})',
                                dtype=np.float64,
                                unit=ureg.elementary_charge,
                            ),
                        ]
                    ),
                ),
                Quantity(
                    'atom_charge_analysis',
                    r'(Atomic Charge Analysis.*\s*\=+[\s\S]+?)\={10}',
                    repeats=True,
                    sub_parser=TextParser(
                        quantities=[
                            Quantity(
                                'spin',
                                r'(Spin Up \- Spin Down)',
                                str_operation=lambda x: True,
                            ),
                            Quantity(
                                'methods',
                                r'Atom +([\w ]+)',
                            ),
                            Quantity(
                                'atom_charges',
                                rf'((?:\d+ +\w+ +{RE_FLOAT}.+\s+)+)',
                                str_operation=lambda x: np.transpose(
                                    [v.strip().split() for v in x.strip().splitlines()]
                                )[2:],
                                dtype=np.dtype(np.float64),
                            ),
                            Quantity(
                                'total',
                                rf'Total: +({RE_FLOAT}.+)',
                                dtype=np.dtype(np.float64),
                            ),
                        ]
                    ),
                ),
                Quantity(
                    'dipole_moment',
                    rf'direction +dipole.+\s+\=+\s+((?:\w+ +{RE_FLOAT}.+\s+)+)',
                    str_operation=lambda x: (
                        (
                            [
                                float(v.strip().split()[2])
                                for v in x.strip().splitlines()
                            ]
                            * ureg.debye
                        )
                        .to('C * m')
                        .magnitude
                    ),
                ),
                Quantity(
                    'band_energy_ranges',
                    rf'\=+\s+band +min.+\s+\=+\s+((?:\d+ +{RE_FLOAT}.+\s+)+)',
                    str_operation=to_band_energy_ranges,
                ),
                Quantity(
                    'band_gap_info',
                    rf'Band gap information\s+\-([\s\S]+?){RE_N} *{RE_N}',
                    sub_parser=TextParser(
                        quantities=[
                            Quantity(
                                'x_ams_n_valence_electrons',
                                r'Number of valence electrons\s+(\d+)',
                                dtype=np.int32,
                            ),
                            Quantity(
                                'x_ams_valence_band_index',
                                r'Valence band index\s+(\d+)',
                                dtype=np.int32,
                            ),
                            Quantity(
                                'x_ams_valence_band_spin_index',
                                r'Valence band spin index\s+(\d+)',
                                dtype=np.int32,
                            ),
                            Quantity(
                                'x_ams_conduction_band_index',
                                r'Conduction band index\s+(\d+)',
                                dtype=np.int32,
                            ),
                            Quantity(
                                'x_ams_conduction_band_spin_index',
                                r'Conduction band spin index\s+(\d+)',
                                dtype=np.int32,
                            ),
                            Quantity(
                                'energy_highest_occupied',
                                rf'Top of valence band \(a\.u\.\)\s+({RE_FLOAT})',
                                dtype=np.float64,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'energy_lowest_unoccupied',
                                rf'Bottom of conduction band \(a\.u\.\)\s+({RE_FLOAT})',
                                dtype=np.float64,
                                unit=ureg.hartree,
                            ),
                            Quantity(
                                'value',
                                rf'Band gap \(a\.u\.\)\s+({RE_FLOAT})',
                                dtype=np.float64,
                                unit=ureg.hartree,
                            ),
                        ]
                    ),
                ),
            ]
        )

        self._quantities = [
            Quantity(
                'program_version', r'\*\s*r(\d+ \d{4}\-\d\d\-\d\d)', flatten=False
            ),
            Quantity(
                'time_start',
                r'RunTime\:\s*(\w{3}\d+\-\d{4}\s*\d+\:\d+\:\d+)',
                str_operation=lambda x: (
                    datetime.strptime(x, '%b%d-%Y %H:%M:%S') - datetime(1970, 1, 1)
                ).total_seconds(),
            ),
            Quantity(
                'single_point',
                r'SINGLE POINT CALCULATION \*([\s\S]+?)(:?Timing|\Z)',
                sub_parser=TextParser(quantities=calculation_quantities),
            ),
            Quantity(
                'geometry_optimization',
                r'GEOMETRY OPTIMIZATION\s*\*([\s\S]+?)'
                r'(:?Timing|Performing a single pooint|\Z)',
                sub_parser=TextParser(
                    quantities=system_quantities
                    + method_quantities
                    + [
                        Quantity(
                            'step',
                            r'Geometry Convergence after Step'
                            r'\s*([\s\S]+?(?:dE\(predicted\)\:.+|\Z))',
                            repeats=True,
                            sub_parser=TextParser(quantities=calculation_quantities),
                        ),
                        Quantity(
                            'method', r'Optimization Method\s*(.+)', flatten=False
                        ),
                        Quantity(
                            'x_ams_optimization_coordinates',
                            r'Optimization Coordinates +(.+)',
                            type=str,
                            flatten=False,
                        ),
                        Quantity(
                            'x_ams_optimize_lattice',
                            r'Optimize lattice +(.)',
                            str_operation=lambda x: x == 'T',
                        ),
                        Quantity(
                            'convergence_tolerance_force_maximum',
                            rf'Maximum gradient\s*({RE_FLOAT})',
                            dtype=float,
                            unit=ureg.hartree / ureg.bohr,
                        ),
                        Quantity(
                            'x_ams_maximum_rms_gradient',
                            rf'Maximum rms gradient\s*({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity(
                            'convergence_tolerance_energy_difference',
                            rf'Maximum energy change allowe\s*({RE_FLOAT})',
                            dtype=float,
                            unit=ureg.hartree,
                        ),
                        Quantity(
                            'convergence_tolerance_displacement_maximum',
                            rf'Maximum step allowed\s*({RE_FLOAT})',
                            dtype=float,
                            unit=ureg.bohr,
                        ),
                        Quantity(
                            'x_ams_maximum_rms_step_allowed',
                            rf'Maximum rms step allowed\s*({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity(
                            'x_ams_maximum_stress_energy_allowed',
                            rf'Maximum stress energy allowe\s*({RE_FLOAT})',
                            dtype=np.float64,
                        ),
                        Quantity(
                            'x_ams_initial_model_hessian',
                            r'Initial model Hessian\s*(.+)',
                            dtype=str,
                            flatten=False,
                        ),
                        Quantity(
                            'x_ams_hessian_update_method',
                            r'Hessian Update Method\s*(.+)',
                            dtype=str,
                            flatten=False,
                        ),
                        Quantity(
                            'optimization_steps_maximum',
                            r'Maximum number of steps\s*(\d+)',
                        ),
                        Quantity(
                            'x_ams_first_gdiis_cycle',
                            r'First GDIIS cycle\s*(\d+)',
                            dtype=np.int32,
                        ),
                        Quantity(
                            'x_ams_maximum_gdiis_vectors',
                            r'Maximum GDIIS vectors\s*(\d+)',
                            dtype=np.int32,
                        ),
                        Quantity(
                            'x_ams_trust_radius',
                            rf'Trust radius \(bohr\)\s*({RE_FLOAT})',
                            dtype=np.float64,
                            unit=ureg.bohr,
                        ),
                        Quantity(
                            'x_ams_trust_radius_varies',
                            r'Trust radius varies\s*(.)',
                            str_operation=lambda x: x == 'T',
                        ),
                        Quantity(
                            'x_ams_constraints_converged_at_all_steps',
                            r'Constraints converged at all steps\s*(.)',
                            str_operation=lambda x: x == 'T',
                        ),
                        Quantity(
                            'x_ams_use_projector',
                            r'Use projector\s*(.)',
                            str_operation=lambda x: x == 'T',
                        ),
                        Quantity(
                            'x_ams_symmetrize_steps',
                            r'Symmetrize steps\s*(.)',
                            str_operation=lambda x: x == 'T',
                        ),
                    ]
                ),
            ),
            Quantity(
                'calculation_results',
                r'(CALCULATION RESULTS[\s\S]+?)(?:finished|\Z)',
                sub_parser=TextParser(quantities=calculation_quantities + []),
            ),
            # TODO add other calculation types
        ]


class RKFParser(FileParser):
    def __init__(self, mainfile=None, logger=None, open=None):
        super().__init__(mainfile, logger, open)
        self._calc_type = None
        self._labels = []
        self._energies_map = {
            'Bond Energy': 'x_ams_bond',
            'Corr. due to Orthogonalization': 'x_ams_orthogonalization',
            'Dispersion Energy': 'x_ams_dispersion',
            'Ebond due to Efield': 'x_ams_bond_efield',
            'Electrostatic Energy': 'electrostatic',
            'Kinetic Energy': 'kinetic',
            'MP2 energy': 'x_ams_mp2',
            'Orb.Int. A': 'x_ams_orbital_interaction_a',
            'Orb.Int. Efield': 'x_ams_orbital_interaction_efield',
            'Orb.Int. FitCorrection': 'x_ams_orbital_interaction_fit_correction',
            'Orb.Int. TSCorrection (LDA)': ''
            'x_ams_orbital_interaction_ts_correction_lda',
            'Orb.Int. TSCorrection (NL)': 'x_ams_orbital_interaction_ts_correction_nl',
            'Orb.Int. Total': 'x_ams_orbital_interaction',
            'Pauli Coulomb': 'x_ams_pauli_coulomb',
            'Pauli Efield': 'x_ams_pauli_efield',
            'Pauli FitCorrection': 'x_ams_pauli_fit_correction',
            'Pauli Kinetic': 'x_ams_pauli_kinetic',
            'Pauli Kinetic+Coulomb': 'x_ams_pauli_kinetic_coulomb',
            'Pauli TS Correction (LDA)': 'x_ams_pauli_ts_correction_lda',
            'Pauli Total': 'x_ams_pauli',
            'RPA energy': 'x_ams_rpa',
            'SCF Bond Energy': 'x_ams_bond',
            'SumFragmentsSCF FitCorrection': 'x_ams_sum_fragments_scf_fit_correction',
            'XC Energy': 'xc',
            # 'XC energies': 'xc_values_per_atom'
        }
        # TODO verfiy list
        self._ldapot = {1: 'VWN', 2: 'Stoll', 3: 'PW92'}

    @property
    def data(self):
        if self._file_handler is None:
            try:
                self._file_handler = rkf_to_dict(self.mainfile)
            except Exception:
                self.logger.error('Error reading rkf file')
        return self._file_handler

    def _parse_md(self, calc_results) -> None:
        if (mdhistory := self.data.get('MDHistory')) is None:
            return

        self._calc_type = 'molecular_dynamics'

        n_entries = mdhistory.get('nEntries', 0)
        if len(calc_results.get('step', [])) != n_entries:
            self.logger.warning('Inconsistent number of entries in history.')
        else:
            block_size = mdhistory.get('blockSize', 1)
            for n in range(n_entries):
                calc_results['step'][n]['atomic_charges'] = mdhistory.get(
                    f'Charges({n + 1})'
                )
                energies = {}
                nblock = (n // block_size) + 1
                ndata = n % block_size
                if (total := mdhistory.get(f'TotalEnergy({nblock})')) is not None:
                    energies['total'] = (
                        total if isinstance(total, float) else total[ndata]
                    ) * ureg.hartree
                if (kinetic := mdhistory.get(f'KineticEnergy({nblock})')) is not None:
                    energies['total_kinetic'] = (
                        kinetic if isinstance(kinetic, float) else kinetic[ndata]
                    ) * ureg.hartree
                if (
                    potential := mdhistory.get(f'PotentialEnergy({nblock})')
                ) is not None:
                    energies['total_potential'] = (
                        potential if isinstance(potential, float) else potential[ndata]
                    ) * ureg.hartree
                calc_results['step'][n]['energies'] = energies
                if (step := mdhistory.get(f'Step({nblock})')) is not None:
                    calc_results['step'][n]['step'] = (
                        step if isinstance(step, int) else step[ndata]
                    )
                if (time := mdhistory.get(f'Time({nblock})')) is not None:
                    calc_results['step'][n]['time'] = (
                        time if isinstance(time, float) else time[ndata]
                    ) * ureg.fs
                if (temperature := mdhistory.get(f'Temperature({nblock})')) is not None:
                    calc_results['step'][n]['temperature'] = (
                        temperature
                        if isinstance(temperature, float)
                        else temperature[ndata]
                    ) * ureg.kelvin
                if (velocities := mdhistory.get(f'Velocities({n + 1})')) is not None:
                    calc_results['step'][n]['velocities'] = (
                        np.reshape(velocities, (len(self._labels), 3))
                        * ureg.bohr
                        / ureg.fs
                    )

    def _parse_geometry_optimization(self, calc_results) -> None:
        history = self.data.get('History', {})
        if history:
            self._calc_type = 'geometry_optimization'

        n_entries = history.get('nEntries', 0)
        calc_results['step'] = [None] * n_entries
        for n in range(n_entries):
            positions = history.get(f'Coords({n + 1})')
            if positions is not None:
                positions = np.reshape(positions, (len(self._labels), 3)) * ureg.bohr
            labels = self._labels if n == 0 else None
            calc_results['step'][n] = {'labels_positions': [labels, positions]}
            if (energy_total := history.get(f'Energy({n + 1})')) is not None:
                calc_results['step'][n]['energy_total'] = energy_total * ureg.hartree

        if (geoopt := self.data.get('GeoOpt')) is not None:
            if (gradients := geoopt.get('Gradients_CART')) is not None:
                self._results['forces_total'] = (
                    np.reshape(gradients, (len(self._labels), 3))
                    * ureg.hartree
                    / ureg.bohr
                )
            if (hessian := geoopt.get('Hessian_CART')) is not None:
                hessian = np.reshape(
                    hessian, (len(self._labels), 3, len(self._labels), 3)
                )
                self._results['hessian_matrix'] = (
                    (
                        np.transpose(hessian, axes=(0, 2, 1, 3))
                        * ureg.hartree
                        / ureg.bohr**2
                    )
                    .to('J / m ** 2')
                    .magnitude
                )

    def _parse_history(self, calc_results) -> None:  # noqa: PLR0912
        history = self.data.get('History', {})
        n_entries = history.get('nEntries', 0)

        engine_results = self.data.get('EngineResults', {})
        files = [val for key, val in engine_results.items() if key.startswith('Files')]
        warning = None
        for n, name in enumerate(files):
            rkf_files = search_files(name, os.path.dirname(self.mainfile))
            if not rkf_files:
                warning = 'rkf file not found in directory.'
                files[n] = None
                continue
            if len(rkf_files) > 1:
                warning = 'Multiple rkf files found in directory'
            files[n] = rkf_files[0]
        if warning:
            self.logger.warning(warning)

        if not history and files:
            if len(files) != 1:
                self.logger.warning('Inconsistent number of rkf files found.')
            self._calc_type = 'single_point'
            parser = RKFParser(mainfile=files[0] if files else None).parse()
            if parser is not None:
                calc_results.update(parser.results)

        elif history:
            # pass
            if len(files) == 1:
                parser = RKFParser(mainfile=files[0]).parse()
                if parser is not None:
                    if n_entries > 1:
                        parser.results.pop('labels_positions', None)
                    calc_results['step'][-1] = parser
            elif len(files) == n_entries:
                for n, name in enumerate(files):
                    parser = RKFParser(mainfile=name).parse()
                    if parser is not None:
                        if n:
                            parser.results.pop('labels_positions', None)
                        calc_results['step'][n] = parser
            else:
                self.logger.warning('Inconsistent number of rkf files found.')

    def parse_results(self) -> None:
        if (amsresults := self.data.get('AMSResults')) is not None:
            if (charges := amsresults.get('Charges')) is not None:
                self._results['atomic_charges'] = charges
            if (dipole := amsresults.get('DipoleMoment')) is not None:
                dipole = np.sqrt(np.sum(np.array(dipole) ** 2))
                self._results['dipole_moment'] = (
                    (np.array([dipole]) * ureg.elementary_charge * ureg.bohr)
                    .to('C * m')
                    .magnitude
                )
            if (energy := amsresults.get('Energy')) is not None:
                self._results['energy_total'] = energy * ureg.hartree
            if (gradients := amsresults.get('Gradients')) is not None:
                self._results['forces_total'] = (
                    np.reshape(gradients, (len(self._labels), 3))
                    * ureg.hartree
                    / ureg.bohr
                )
            if (hessian := amsresults.get('Hessian')) is not None:
                hessian = np.reshape(
                    hessian, (len(self._labels), 3, len(self._labels), 3)
                )
                self._results['hessian_matrix'] = (
                    (
                        np.transpose(hessian, axes=(0, 2, 1, 3))
                        * ureg.hartree
                        / ureg.bohr**2
                    )
                    .to('J / m ** 2')
                    .magnitude
                )

        calc_results: dict[str, list[Any]] = {}

        self._parse_geometry_optimization(calc_results)

        self._parse_md(calc_results)

        self._parse_history(calc_results)

        if self._calc_type is not None:
            self._results[self._calc_type] = calc_results

        if (energy := self.data.get('Energy')) is not None:
            self._results['energies'] = {}
            for ams_key, nomad_key in self._energies_map.items():
                val = energy.get(ams_key)
                if val is not None:
                    self._results['energies'][nomad_key] = val * ureg.hartree

        if (geometry := self.data.get('geometry')) is not None:
            if (lattice_vectors := geometry.get('standard_lattice')) is not None:
                self._results['lattice_vectors'] = (
                    np.reshape(lattice_vectors, (3, 3)) * ureg.bohr
                )

    def parse_properties(self) -> None:
        properties = self.data.get('Properties', {})

        nspin = self.data.get('General', {}).get('nspin', 1)

        mulliken = properties.get('AtomCharge Mulliken')
        if (mulliken := properties.get('AtomCharge Mulliken')) is not None:
            self._results['mulliken_populations'] = {
                'atom': np.reshape(mulliken, (len(mulliken) // nspin, nspin))
            }

        fermi = properties.get('FermiLevel')
        # if (fermi := properties.get('FermiLevel')) is not None:
        self._results['fermi_energy'] = fermi * ureg.hartree if fermi else fermi

        if (dipole := properties.get('Dipole')) is not None:
            dipole = np.sqrt(np.sum(np.array(dipole) ** 2))
            self._results['dipole_moment'] = (
                (np.array([dipole]) * ureg.elementary_charge * ureg.bohr)
                .to('C * m')
                .magnitude
            )

        self._results['band_gap'] = {}
        homo = properties.get('HOMO')
        self._results['band_gap']['energy_highest_occupied'] = (
            (homo * ureg.hartree) if homo else None
        )
        lumo = properties.get('LUMO')
        self._results['band_gap']['energy_lowest_unoccupied'] = (
            (lumo * ureg.hartree) if lumo else None
        )

        # TODO parse other quantities

        if (properties := self.data.get('Scalar Atomic Properties')) is not None:
            if (mulliken := properties.get('Mulliken Charges')) is not None:
                self._results['mulliken_populations'] = {
                    'atom': np.reshape(mulliken, (len(mulliken) // nspin, nspin))
                }

        if (dos := self.data.get('DOS')) is not None:
            if np.ndim(dos.get('Energies')) > 0:
                self._results['total_dos'] = {
                    'dos': np.transpose(
                        [
                            dos.get('Energies'),
                            *np.reshape(
                                dos.get('Total DOS', []),
                                (dos.get('nSpin', 0), dos.get('nEnergies', 0)),
                            ),
                        ]
                    )
                }

        eigensystem = self.data.get('eigensystem', {})
        eigenvalues = {}
        if (eigval := eigensystem.get('eigval')) is not None:
            nspin = eigensystem.get('nspin', 1)
            nband = eigensystem.get('nband', 0)
            # TODO check if shape is correct
            eigenvalues['energies'] = (
                np.reshape(eigval, (nspin, len(eigval) // (nband * nspin), nband))
                * ureg.hartree
            )
            occupations = eigensystem.get('occupationPerBandAndSpin')
            if occupations is not None:
                # TODO check if occ shape is correct
                eigenvalues['occupations'] = np.reshape(
                    occupations,
                    (nspin, np.size(occupations) // (nband * nspin), nband),
                )
            self._results['eigenvalues'] = eigenvalues

        band_structure = self.data.get('BandStructure', {})
        if (energy_ranges := band_structure.get('bandsEnergyRange')) is not None:
            # TODO check if shape is correct
            nband = band_structure.get('nBand')
            nspin = band_structure.get('nSpin')
            energy_ranges = np.transpose(np.reshape(energy_ranges, (nband, nspin, 2)))
            occupations = self._results.get('eigenvalues', {}).get('occupations')
            self._results['band_energy_ranges'] = [*energy_ranges, occupations]
        band_gap = {}
        value = band_structure.get('BandGap')
        band_gap['value'] = value * ureg.hartree if value is not None else None
        top_valence_band = band_structure.get('TopValenceBand')
        band_gap['energy_highest_occupied'] = (
            top_valence_band * ureg.hartree if top_valence_band is not None else None
        )
        bottom_conduction_band = band_structure.get('BottomConductionBand')
        band_gap['energy_lowest_unoccupied'] = (
            (bottom_conduction_band * ureg.hartree)
            if bottom_conduction_band is not None
            else None
        )
        self._results['band_gap'] = band_gap

    def parse(self, key=None):
        if self.data is None:
            return

        if self._results is None:
            self._results = {}

        general = self.data.get('General', {})
        # TODO determine if program version is same as release, formatting required
        # for compatibility with text output
        self._results['program_version'] = (
            general.get('release', '').replace('(', '').replace(')', '').split('r')[-1]
        )
        self._results['program_x_ams_name'] = general.get('program')
        self._results['program_x_ams_engine'] = general.get('engine')

        nspin = general.get('nspin', 1)
        xc_functional = {}
        if (ldapot := general.get('ldapot')) is not None:
            xc_functional['LDA'] = self._ldapot.get(ldapot, '')
        if ggapot := general.get('ggapot', '').strip():
            xc_functional['GGA'] = ggapot
        if mgga := general.get('MetaGGAConfig', {}).get('metagga', '').strip():
            xc_functional['MGGA'] = mgga
        # TODO parse hybrid, hf
        self._results['model_parameters'] = {
            'spin': nspin > 1,
            'dft_potential': xc_functional,
        }

        k_space_sampling = {}
        if (kspace := self.data.get('kspace')) is not None:
            k_space_sampling['x_ams_n_simplices'] = kspace.get('nsimpl')
            k_space_sampling['x_ams_n_points_unique'] = kspace.get('kuniqu')
            self._results['k_space_sampling'] = k_space_sampling

        if (kpoints_config := self.data.get('KPointsConfig')) is not None:
            k_space_sampling['x_ams_general_integration_parameter'] = (
                kpoints_config.get('interpolation')
            )
            k_space_sampling['grid'] = kpoints_config.get('parameters')

        labels = []
        if (molecule := self.data.get('Molecule')) is not None:
            labels = [chemical_symbols[n] for n in molecule.get('AtomicNumbers', [])]
            if not labels:
                labels = molecule.get('AtomSmbols').split()
            positions = molecule.get('Coords', [])
            try:
                positions = np.reshape(positions, (len(labels), 3)) * ureg.bohr
            except Exception:
                self.logger.warning('Cannot read atom positions.')
            self._results['labels_positions'] = [labels, positions]
            if (lattice_vectors := molecule.get('LatticeVectors')) is not None:
                self._results['lattice_vectors'] = (
                    np.reshape(lattice_vectors, (3, 3)) * ureg.bohr
                )

        self._labels = labels

        self.parse_results()

        self.parse_properties()

        # TODO parse Themodynamics, Vibrations, phonons

        self.close()
        return self

    def keys(self):
        return self.results.keys()

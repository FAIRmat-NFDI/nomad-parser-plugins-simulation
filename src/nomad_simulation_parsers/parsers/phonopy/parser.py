import os
from typing import Any

import numpy as np
import phonopy
from nomad.datamodel import EntryArchive
from nomad.parsing import MatchingParser
from nomad.units import ureg
from nomad.utils import get_logger
from nomad_file_parser import ArchiveWriter
from nomad_file_parser.logging import StructuredLogger
from nomad_simulations.schema_packages.general import Program, Simulation
from nomad_simulations.schema_packages.model_system import (
    AtomState,
    Configuration,
    ModelSystem,
    SystemDefinition,
)
from nomad_simulations.schema_packages.outputs import Outputs
from phonopy.physical_units import get_physical_units
from structlog.stdlib import BoundLogger

from nomad_simulation_parsers.parsers.utils.general import resolve_model_system_links
from nomad_simulation_parsers.parsers.utils.logging import as_structured_logger

from .calculator import PhononProperties

THzToEv = get_physical_units().THzToEv


def get_bandstructures(properties: PhononProperties) -> list[dict[str, Any]]:
    result = properties.get_bandstructure()
    if result is None:
        return []
    freqs, bands, bands_labels = result

    # convert THz to eV
    freqs = freqs * THzToEv

    # convert eV to J
    freqs = (freqs * ureg.eV).to('joules').magnitude
    return [
        dict(frequencies=freq, kpoints=bands[n], labels=bands_labels[n])
        for n, freq in enumerate(freqs)
    ]


def get_dos(properties: PhononProperties) -> list[dict[str, Any]]:
    result = properties.get_dos()
    if result is None:
        return []
    freq, dos = result

    # convert THz to eV to Joules
    freq = freq * THzToEv
    freq = (freq * ureg.eV).to('joules').magnitude
    return [dict(frequencies=freq, dos=dos)]


def get_thermodynamic_properties(properties: PhononProperties) -> list[dict[str, Any]]:
    result = properties.get_thermodynamical_properties()
    if result is None:
        return []
    temperatures, free_energies, _, heat_capacties = result
    n_atoms = len(properties.phonopy_obj.unitcell)
    n_atoms_supercell = len(properties.phonopy_obj.supercell)

    free_energies = free_energies / n_atoms

    # The thermodynamic properties are reported by phonopy for the base
    # system. Since the values in the metainfo are stored per the referenced
    # system, we need to multiple by the size factor between the base system
    # and the supersystem used in the calculations.
    heat_capacties = heat_capacties * (n_atoms_supercell / n_atoms)

    # convert to SI units
    free_energies = (free_energies * ureg.eV).to('joules').magnitude

    heat_capacties = (heat_capacties * ureg.eV / ureg.K).to('joules/K').magnitude
    return [
        dict(
            temperature=temperature,
            free_energy=free_energies[n],
            heat_capacity=heat_capacties[n],
        )
        for n, temperature in enumerate(temperatures)
    ]


def create_system(
    cell: np.ndarray,
    symbols: list[str],
    positions: np.ndarray,
) -> tuple[SystemDefinition, Configuration]:
    """Return the system definition (particles, periodicity) and the configuration
    (positions, cell) of one phonopy structure."""
    sec_definition = SystemDefinition()
    sec_definition.periodic_boundary_conditions = [True, True, True]
    for symbol in symbols:
        sec_definition.particle_states.append(AtomState(chemical_symbol=symbol))

    sec_system = Configuration()
    sec_system.positions = positions * ureg.angstrom
    sec_system.lattice_vectors = cell * ureg.angstrom
    # TODO: the supercell matrix (`phonopy_obj.supercell_matrix`) is not stored:
    # the split `ModelSystem` has no section for it yet
    # (FAIRmat-NFDI/nomad-simulations#600).
    return sec_definition, sec_system


def phonopy_obj_to_archive(
    phonopy_obj: phonopy.Phonopy,
    archive: EntryArchive | None = None,
    logger: BoundLogger | StructuredLogger | None = None,
    **kwargs,
):
    """
    Run phonopy with an input phonopy object and write the results on a nomad archive.
    """

    logger = logger if logger is not None else get_logger(__name__)
    archive = archive if archive is not None else EntryArchive()

    unit_cell = phonopy_obj.unitcell.cell
    unit_pos = phonopy_obj.unitcell.positions
    unit_sym = phonopy_obj.unitcell.symbols

    super_cell = phonopy_obj.supercell.cell
    super_pos = phonopy_obj.supercell.positions
    super_sym = phonopy_obj.supercell.symbols

    try:
        displacement = np.linalg.norm(phonopy_obj.displacements[0][1:])
        displacement = displacement * ureg.angstrom
    except Exception:
        displacement = None

    # sym_tol = phonopy_obj.symmetry.tolerance

    data = Simulation()
    archive.data = data

    data.program = Program(name='Phonopy', version=phonopy.__version__)

    # The unit cell and the supercell are distinct structures: each has its own
    # system definition with its only configuration as representative. The unit
    # cell, without displacements, represents the model system.
    data.model_system = ModelSystem(representative_configuration_index=0)
    for index, (cell, symbols, positions) in enumerate(
        [(unit_cell, unit_sym, unit_pos), (super_cell, super_sym, super_pos)]
    ):
        sec_definition, sec_system = create_system(cell, symbols, positions)
        sec_definition.representative_configuration_index = index
        sec_system.system_definition_index = index
        data.model_system.system_definitions.append(sec_definition)
        data.model_system.configurations.append(sec_system)
    resolve_model_system_links(data, logger)

    try:
        force_constants = phonopy_obj.force_constants
        force_constants = (
            (force_constants * ureg.eV / ureg.angstrom**2).to('J/(m**2)').magnitude
        )
    except Exception:
        logger.error('Error producing force constants.')
        return

    sec_outputs = Outputs()
    # The supercell configuration. The outputs are not added to the archive yet, so
    # the link resolver does not reach them.
    sec_outputs.model_system_ref = data.model_system.configurations[1]

    # run Phonopy
    # properties = PhononProperties(phonopy_obj, logger, **kwargs)
    # TODO write outputs

    return archive


def phonopy_obj_to_dict(
    phonopy_obj: phonopy.Phonopy, logger: BoundLogger | None = None, **kwargs
) -> dict[str, Any]:
    logger = logger if logger is not None else get_logger(__name__)

    system: list[dict[str, Any]] = []
    results: dict[str, Any] = dict(
        program=dict(name='Phonopy', version=phonopy.__version__),
        model_system=system,
    )

    for atoms in [phonopy_obj.unitcell, phonopy_obj.supercell]:
        system.append(
            dict(
                positions=atoms.positions * ureg.angstrom,
                cell=atoms.cell * ureg.angstrom,
                particle_states=[dict(chemical_symbol=sym) for sym in atoms.symbols],
            )
        )
    if system:
        system[-1]['supercell_matrix'] = phonopy_obj.supercell_matrix

    # run Phonopy
    properties = PhononProperties(phonopy_obj, logger, **kwargs)
    results['outputs'] = dict(
        dos=get_dos(properties),
        bandstructures=get_bandstructures(properties),
        thermodynamics=get_thermodynamic_properties(properties),
    )

    return results


class PhonopyArchiveWriter(ArchiveWriter):
    def write_to_archive(self):
        mainfile = os.path.abspath(self.mainfile)
        mainfile_dir = os.path.dirname(mainfile)
        cwd = os.getcwd()
        os.chdir(mainfile_dir)
        try:
            # ``phonopy.yaml`` commonly stores the structure and references a
            # neighbouring HDF5 force-constant file.  ``phonopy.load`` does
            # not discover that sidecar automatically, so make the parser's
            # public entry point behave like the usual phonopy directory
            # layout.
            force_constants_file = os.path.join(mainfile_dir, 'force_constants.hdf5')
            if os.path.isfile(force_constants_file):
                phonopy_obj = phonopy.load(
                    mainfile,
                    force_constants_filename=force_constants_file,
                )
            else:
                phonopy_obj = phonopy.load(mainfile)
        except Exception:
            self.logger.error('Error loading phonopy file.')
            phonopy_obj = None
        finally:
            os.chdir(cwd)

        if phonopy_obj is None:
            return

        phonopy_obj_to_archive(phonopy_obj, self.archive, self.logger)


class PhonopyParser(MatchingParser):
    archive_writer = PhonopyArchiveWriter()

    def parse(
        self,
        mainfile: str,
        archive: EntryArchive,
        logger: BoundLogger | None = None,
        child_archives: dict[str, EntryArchive] | None = None,
    ) -> None:
        self.archive_writer.write(
            mainfile, archive, as_structured_logger(logger), child_archives
        )

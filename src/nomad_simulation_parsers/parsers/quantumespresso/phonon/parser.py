from typing import Any

from nomad.datamodel import EntryArchive

from nomad_simulation_parsers.parsers.quantumespresso.parser import (
    QuantumEspressoArchiveWriter,
)
from nomad_simulation_parsers.schema_packages.quantumespresso import phonon

from ..parser import MainfileTextParser
from .file_parser import PhononFileParser


class PhononMainfileParser(MainfileTextParser):
    def get_configurations(self, source):
        configurations = source.get('calculation', [])
        for index, config in enumerate(configurations):
            config['frame_index'] = index
        return configurations

    def get_representative_configuration_index(self, source: dict[str, Any]) -> None:
        """Return no representative configuration.

        The calculations of a phonon run are no trajectory or optimization, so the
        rule for the representative does not apply.

        Args:
            source: Data of the program run.

        Returns:
            `None`, the representative is unknown.
        """
        return None


class PhononArchiveWriter(QuantumEspressoArchiveWriter):
    schema = phonon
    mainfile_parser = PhononMainfileParser(text_parser=PhononFileParser())

    def parse_program(self, archive: EntryArchive, index: int) -> None:
        super().parse_program(archive, index)

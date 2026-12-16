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

    def get_representative_configuration_index(
        self, source: dict[str, Any]
    ) -> int | None:
        """Return the index of the representative configuration.

        The first calculation of a phonon run is the undisplaced structure.

        Args:
            source: Data of the program run.

        Returns:
            `0`, or `None` when the run has no configuration.
        """
        return 0 if self.get_configurations(source) else None


class PhononArchiveWriter(QuantumEspressoArchiveWriter):
    schema = phonon
    mainfile_parser = PhononMainfileParser(text_parser=PhononFileParser())

    def parse_program(self, archive: EntryArchive, index: int) -> None:
        super().parse_program(archive, index)

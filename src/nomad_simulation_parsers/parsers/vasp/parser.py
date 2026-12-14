from nomad.datamodel import EntryArchive
from nomad.parsing import MatchingParser
from structlog.stdlib import BoundLogger

from nomad_simulation_parsers.parsers.legacy import LegacyParserRunner
from nomad_simulation_parsers.parsers.utils.logging import as_structured_logger

from .outcar_parser import OutcarArchiveWriter
from .xml_parser import XMLArchiveWriter


class VASPParser(MatchingParser):
    def parse(
        self,
        mainfile: str,
        archive: EntryArchive,
        logger: BoundLogger | None = None,
        child_archives: dict[str, EntryArchive] | None = None,
    ) -> None:
        archive_writer: OutcarArchiveWriter | XMLArchiveWriter
        if 'outcar' in mainfile.lower():
            archive_writer = OutcarArchiveWriter()
        else:
            archive_writer = XMLArchiveWriter()
        archive_writer.write(
            mainfile, archive, as_structured_logger(logger), child_archives
        )

        LegacyParserRunner('electronicparsers.vasp.parser.VASPParser').run(
            mainfile, archive, logger
        )

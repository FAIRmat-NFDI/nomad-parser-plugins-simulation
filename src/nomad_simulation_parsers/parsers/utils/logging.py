from typing import TYPE_CHECKING, cast

if TYPE_CHECKING:
    from nomad_file_parser.logging import StructuredLogger
    from structlog.stdlib import BoundLogger


def as_structured_logger(
    logger: 'BoundLogger | StructuredLogger | None',
) -> 'StructuredLogger | None':
    """Pass through loggers accepted by nomad-file-parser."""
    # ArchiveWriter accepts structlog, whose message type is narrower than
    # the object type declared by StructuredLogger.
    return cast('StructuredLogger | None', logger)

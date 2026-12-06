from nomad.datamodel import EntryArchive
from nomad_file_parser import ArchiveWriter


def require_archive(writer: ArchiveWriter, operation: str) -> EntryArchive:
    """Return the archive required by a writer operation."""
    archive = writer.archive
    if archive is None:
        msg = f'{operation} requires an archive'
        raise RuntimeError(msg)
    return archive


def require_archive_inputs(
    writer: ArchiveWriter, operation: str
) -> tuple[str, EntryArchive]:
    """Return the mainfile and archive required by a writer operation."""
    mainfile, archive = writer.mainfile, writer.archive
    if mainfile is None or archive is None:
        msg = f'{operation} requires a mainfile and archive'
        raise RuntimeError(msg)
    return mainfile, archive

from __future__ import annotations

import posixpath
import re
from collections.abc import Iterable
from pathlib import Path
from typing import TYPE_CHECKING

from nomad.datamodel import EntryArchive
from nomad.datamodel.metainfo.workflow import Link
from nomad_file_parser import ArchiveWriter
from nomad_simulations.schema_packages.workflow.general import (
    SerialWorkflow,
    SimulationTaskReference,
)

from .parser import PhonopyArchiveWriter

if TYPE_CHECKING:
    from phonopy import Phonopy


def find_phonopy_yaml(mainfile: str, calculator: str) -> Path | None:
    """Find a Phonopy result beside or above the first displaced calculation."""
    directory = Path(mainfile).parent
    yaml_file = directory / 'phonopy.yaml'
    if not yaml_file.is_file() and re.fullmatch(
        r'(?:disp(?:lacement)?|supercell|phonopy-.*-displacement)[-_]0*1',
        directory.name,
        re.IGNORECASE,
    ):
        yaml_file = directory.parent / 'phonopy.yaml'
    if not yaml_file.is_file():
        return None
    try:
        with yaml_file.open(encoding='utf-8') as stream:
            header = stream.read(4096)
    except OSError:
        return None
    match = re.search(r'^  calculator:\s*[\'"]?([\w-]+)', header, re.MULTILINE)
    # Older VASP Phonopy files omit the calculator field.
    yaml_calculator = match.group(1).lower() if match else 'vasp'
    return yaml_file if yaml_calculator == calculator.lower() else None


class PhononForceArchiveWriter(ArchiveWriter):
    """Write a force calculation and its uploaded or reconstructed phonon children."""

    def build_phonopy_object(self) -> tuple[Phonopy, dict[str, EntryArchive]]:
        """Build Phonopy and return the force archives used for its displacements."""
        raise NotImplementedError('This writer requires a Phonopy YAML archive.')

    def _resolve_phonopy_archive(self, yaml_key: str) -> EntryArchive | None:
        if not self.archive.m_context or not self.archive.metadata:
            self.logger.warning(
                'Cannot resolve the Phonopy archive without upload context.'
            )
            return None
        yaml_file = posixpath.normpath(
            posixpath.join(posixpath.dirname(self.archive.metadata.mainfile), yaml_key)
        )
        return self.archive.m_context.resolve_archive(
            f'../upload/archive/mainfile/{yaml_file}'
        )

    @staticmethod
    def _create_phonon_workflow(
        phonon_archive: EntryArchive, force_archives: Iterable[EntryArchive]
    ) -> SerialWorkflow:
        """Connect the force calculations to their Phonopy analysis."""
        force_tasks = []
        for archive in force_archives:
            if archive.workflow2 is None:
                continue
            task = SimulationTaskReference(task=archive.workflow2)
            if archive.data and archive.data.model_system:
                task.inputs.append(
                    Link(name='Displaced system', section=archive.data.model_system[0])
                )
            force_tasks.append(task)
        analysis = phonon_archive.workflow2
        analysis_task = SimulationTaskReference(
            name='Phonon calculation',
            task=analysis,
            inputs=[
                Link(name='Force calculation', section=step.task)
                for step in force_tasks
            ],
            outputs=[Link(name='Phonon results', section=analysis.results)],
        )
        return SerialWorkflow(
            name='Phonon workflow', tasks=[*force_tasks, analysis_task]
        )

    def write(self, mainfile, archive, logger=None, child_archives=None) -> None:
        super().write(mainfile, archive, logger, child_archives)
        for key, child in (child_archives or {}).items():
            force_archives = [archive]
            try:
                if key == 'phonon':
                    phonopy_obj, contributing_archives = self.build_phonopy_object()
                    phonon_archive = child
                    PhonopyArchiveWriter().write(
                        phonopy_obj, phonon_archive, self.logger
                    )
                    force_archives = list(contributing_archives.values()) or [archive]
                    workflow_archive = child_archives.get('phonon_workflow')
                elif key.startswith('phonon_workflow:'):
                    phonon_archive = self._resolve_phonopy_archive(
                        key.removeprefix('phonon_workflow:')
                    )
                    workflow_archive = child
                else:
                    continue

                if (
                    workflow_archive is not None
                    and phonon_archive is not None
                    and phonon_archive.workflow2 is not None
                ):
                    workflow_archive.workflow2 = self._create_phonon_workflow(
                        phonon_archive, force_archives
                    )
            except Exception:
                self.logger.exception(
                    'Failed to write Phonopy child archive.', child_key=key
                )

import numpy as np
from nomad_file_parser import FileParser
from pyedr.pyedr import EDRFile


class GromacsEDRParser(FileParser):
    @property
    def fileedr(self) -> dict[str, np.ndarray] | None:
        if self._file_handler is None and self.mainfile is not None:
            try:
                # The public pyedr helpers drop the frame-header step.
                edr = EDRFile(self.mainfile)
                names = ['Time', *(term.name for term in edr.nms)]
                rows = []
                steps = []
                for frame in edr:
                    if not frame.ener:
                        continue
                    rows.append([frame.t, *(term.e for term in frame.ener)])
                    steps.append(getattr(frame, 'step', None))
                values = np.asarray(rows, dtype=float).reshape((len(rows), len(names)))
                self._file_handler = dict(zip(names, values.T, strict=True))
                self._file_handler['Step'] = np.asarray(steps)
            except Exception:
                self.logger.error('Error reading edr file.')

        return self._file_handler

    def parse(self, quantity_key: str | None = None, **kwargs) -> None:
        fileedr = self.fileedr
        if fileedr is None:
            return

        if self._results is None:
            self._results = dict()

        keys = fileedr.keys() if quantity_key is None else (quantity_key,)
        for key in keys:
            values = fileedr.get(key)
            self._results[key] = np.asarray(values) if values is not None else None

    def keys(self) -> list[str]:
        return list(self.fileedr or {})

    @property
    def length(self) -> int:
        columns = self.fileedr
        return len(columns['Time']) if columns is not None else 0

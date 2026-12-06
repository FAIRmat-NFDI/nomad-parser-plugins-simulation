import numpy as np
import panedr
from nomad_file_parser import FileParser


class GromacsEDRParser(FileParser):
    @property
    def fileedr(self):
        if self._file_handler is None:
            try:
                self._file_handler = panedr.edr_to_df(self.mainfile)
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
        if self.fileedr is None:
            return []
        return list(self.fileedr.keys())

    @property
    def length(self) -> int:
        return self.fileedr.shape[0]

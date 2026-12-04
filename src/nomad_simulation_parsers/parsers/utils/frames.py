"""Selection metadata for source configurations before archive conversion."""

from collections.abc import Callable, Iterable, Mapping
from operator import index as integer_index
from types import MappingProxyType
from typing import Any


def representative_frames(
    frames: Iterable[Mapping[str, Any]],
    *,
    representative_index: int | None = -1,
    shared: Callable[[Mapping[str, Any]], Mapping[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Select a representative and construct its explicitly shared source data.

    Call after filtering and sampling. The default selects the last retained
    frame. Pass an explicit index for a source-specific choice or ``None`` when
    no frame is suitable. The chosen index determines the returned flags.

    ``shared`` receives a read-only view of the selected source frame and is
    called once, after selection. It returns new source fields for annotations
    or direct construction. Existing fields cannot be overwritten; per-frame
    identity/topology is preserved when the caller populates it normally.
    No invariance is inferred, and no existing payload is stripped or moved.

    Empty input returns immediately. The read-only view is shallow, so the
    factory must treat nested source data as read-only too.
    """
    result = [dict(frame) for frame in frames]
    if not result:
        return result

    if representative_index is not None:
        representative_index = integer_index(representative_index)
        if not -len(result) <= representative_index < len(result):
            raise IndexError('Representative index is outside the retained frames.')
        representative_index %= len(result)
    for index, frame in enumerate(result):
        frame['is_representative'] = index == representative_index

    if representative_index is not None and shared is not None:
        representative = result[representative_index]
        payload = shared(MappingProxyType(representative))
        if not isinstance(payload, Mapping):
            raise TypeError('Shared source data must be a mapping.')
        conflicts = representative.keys() & payload.keys()
        if conflicts:
            raise ValueError(
                'Shared source data would overwrite existing frame fields: '
                + ', '.join(sorted(conflicts))
            )
        representative.update(payload)
    return result

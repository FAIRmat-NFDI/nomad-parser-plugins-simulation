"""Selection metadata for source configurations before archive conversion."""

from collections.abc import Callable, Iterable, Mapping, Sequence
from operator import index as integer_index
from types import MappingProxyType
from typing import Any


def representative_frames(
    frames: Iterable[Mapping[str, Any]],
    *,
    representative: int
    | Callable[[Sequence[Mapping[str, Any]]], int | None]
    | None = None,
    shared: Callable[[Mapping[str, Any]], Mapping[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Select a representative and construct its explicitly shared source data.

    Call after geometry filtering/sampling. By default, honor one existing
    ``is_representative`` flag, otherwise select the last retained frame.
    Multiple flags require an explicit selection. ``representative`` can be a
    positive/negative index or a selector returning an index; a selector may
    return None when no frame is suitable. Explicit selection overrides flags.

    ``shared`` receives a read-only view of the selected source frame and is
    called once, after selection. It returns new source fields for annotations
    or direct construction. Existing fields cannot be overwritten; per-frame
    identity/topology is preserved when the caller populates it normally.
    No invariance is inferred, and no existing payload is stripped or moved.

    Empty input skips both callbacks. An explicit index into empty input is
    invalid. Views are shallow: source dictionaries and array objects retain
    their contents, and callbacks must not mutate nested source data.
    """
    result = [dict(frame) for frame in frames]
    if not result:
        if representative is not None and not callable(representative):
            raise IndexError('Representative index is outside the retained frames.')
        return result

    if callable(representative):
        selected = representative(tuple(MappingProxyType(frame) for frame in result))
    elif representative is not None:
        selected = representative
    else:
        flagged = [
            i for i, frame in enumerate(result) if frame.get('is_representative')
        ]
        if len(flagged) > 1:
            raise ValueError(
                'Multiple representative frames; provide an explicit selection.'
            )
        selected = flagged[0] if flagged else len(result) - 1

    if selected is not None:
        selected = integer_index(selected)
        if not -len(result) <= selected < len(result):
            raise IndexError('Representative index is outside the retained frames.')
        selected %= len(result)
    for index, frame in enumerate(result):
        frame['is_representative'] = index == selected

    if selected is not None and shared is not None:
        payload = shared(MappingProxyType(result[selected]))
        if not isinstance(payload, Mapping):
            raise TypeError('Shared source data must be a mapping.')
        conflicts = result[selected].keys() & payload.keys()
        if conflicts:
            raise ValueError(
                'Shared source data would overwrite existing frame fields: '
                + ', '.join(sorted(conflicts))
            )
        result[selected].update(payload)
    return result

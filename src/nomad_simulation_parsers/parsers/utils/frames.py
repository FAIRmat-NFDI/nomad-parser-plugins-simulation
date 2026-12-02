"""Selection metadata for source configurations before archive conversion."""

from collections.abc import Iterable
from typing import Any


def representative_frames(frames: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """Mark the last retained geometry as representative in independent views.

    Call after geometry filtering/sampling. Source dictionaries and frame order
    are preserved; annotations can use the flag to store shared topology once.
    Per-frame properties and output-to-system associations are not changed.
    """
    result = [dict(frame) for frame in frames]
    for index, frame in enumerate(result):
        frame['is_representative'] = index == len(result) - 1
    return result

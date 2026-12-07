"""Behaviour of `add_mapping_annotation(..., m_def=X)` on a toy schema.

Each test pins one row of the table in
`docs/reference/add_mapping_annotation.md`. The schema is local to this module,
so the annotations written here never reach the shared `nomad_simulations`
definitions.
"""

from typing import Any

import pytest
from nomad.datamodel.data import ArchiveSection
from nomad.metainfo import Quantity, SubSection
from nomad_file_parser.mapping_parser import (
    MAPPING_ANNOTATION_KEY,
    MappingParser,
    MetainfoParser,
)

from nomad_simulation_parsers.schema_packages.utils import add_mapping_annotation


class Base(ArchiveSection):
    name = Quantity(type=str)


class Sub(Base):
    x = Quantity(type=float)


class Unrelated(ArchiveSection):
    x = Quantity(type=float)


class Root(ArchiveSection):
    first = SubSection(sub_section=Base, repeats=True)
    second = SubSection(sub_section=Base, repeats=True)


DEFINITIONS = [
    Base.m_def,
    Sub.m_def,
    Sub.x,
    Unrelated.m_def,
    Root.m_def,
    Root.first,
    Root.second,
]


class SourceParser(MappingParser):
    """A parser over an in-memory source."""

    def from_dict(self, dct: dict[str, Any]) -> None:
        return super().from_dict(dct)  # type: ignore

    def load_file(self) -> Any:
        return super().load_file()

    def to_dict(self, **kwargs) -> dict[str | int, Any]:
        return super().to_dict(**kwargs)


@pytest.fixture(autouse=True)
def _reset_annotations():
    """Start every test from a schema without mapping annotations."""
    for definition in DEFINITIONS:
        definition.m_annotations.pop(MAPPING_ANNOTATION_KEY, None)
    yield
    for definition in DEFINITIONS:
        definition.m_annotations.pop(MAPPING_ANNOTATION_KEY, None)


def paths(definition) -> dict[str, Any]:
    """The source path of each key annotated on `definition`."""
    annotations = definition.m_annotations.get(MAPPING_ANNOTATION_KEY) or {}
    return {key: annotation.mapper for key, annotation in annotations.items()}


def test_annotation_moves_to_the_subclass():
    """`m_def=Sub` annotates `Sub` itself; the subsection stays without annotation."""
    add_mapping_annotation(Root.first, 'k', '.source', m_def=Sub.m_def)
    assert paths(Sub.m_def) == {'k': '.source'}
    assert paths(Root.first) == {}
    assert 'mapper_m_def' not in Root.first.more


def test_same_as_annotating_the_subclass():
    """`m_def=Sub` on a subsection writes the same as annotating `Sub.m_def`."""
    add_mapping_annotation(Root.first, 'k', '.source', m_def=Sub.m_def)
    via_m_def = paths(Sub.m_def)
    Sub.m_def.m_annotations.pop(MAPPING_ANNOTATION_KEY)
    add_mapping_annotation(Sub.m_def, 'k', '.source')
    assert paths(Sub.m_def) == via_m_def


def test_sibling_subsection_receives_the_subclass():
    """`m_def=Sub` on `first` also fills `second`, from the path meant for `first`."""
    add_mapping_annotation(Root.m_def, 'k', '@')
    add_mapping_annotation(Root.first, 'k', '.source_first', m_def=Sub.m_def)
    add_mapping_annotation(Sub.x, 'k', '.x')
    target = MetainfoParser(annotation_key='k', data_object=Root())
    SourceParser(data={'source_first': {'x': 1.0}}).convert(target)

    expected = [('Sub', 1.0)]
    assert [(type(s).__name__, s.x) for s in target.data_object.first] == expected
    assert [(type(s).__name__, s.x) for s in target.data_object.second] == expected


@pytest.mark.parametrize(
    'm_def',
    [
        pytest.param(Unrelated.m_def, id='outside-the-hierarchy'),
        pytest.param(Base.m_def, id='the-declared-base'),
    ],
)
def test_m_def_without_strict_subclass_is_ignored(m_def):
    """An `m_def` that is no strict subclass of the declared type is ignored."""
    add_mapping_annotation(Root.first, 'k', '.source', m_def=m_def)
    assert paths(Root.first) == {'k': '.source'}
    assert paths(m_def) == {}


def test_update_false_replaces_every_key_of_the_subclass():
    """`update=False` with `m_def=Sub` deletes the keys other parsers set on `Sub`."""
    add_mapping_annotation(Sub.m_def, 'other_parser', '.other')
    add_mapping_annotation(Root.first, 'k', '.source', update=False, m_def=Sub.m_def)
    assert paths(Sub.m_def) == {'k': '.source'}

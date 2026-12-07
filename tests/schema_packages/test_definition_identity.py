"""Which schema changes reach the serialized identity of a definition.

Each test pins one row of the tables in
`docs/reference/definition_identity.md`. Subclassing and extending a section
change it permanently, so every test defines its own sections.
"""

from nomad.datamodel import EntryArchive
from nomad.datamodel.data import EntryData
from nomad.datamodel.metainfo.annotations import Mapper
from nomad.metainfo import Quantity, Section, SubSection
from nomad_file_parser.mapping_parser import MAPPING_ANNOTATION_KEY


def make_base():
    class Base(EntryData):
        name = Quantity(type=str)

    return Base


def state(cls) -> tuple[int, str]:
    """The modification counter and the definition id of `cls`."""
    return cls.m_def.m_mod_count, cls.m_def.definition_id


def test_annotation_changes_neither():
    """Mapping annotations change neither `m_mod_count` nor `definition_id`."""
    Base = make_base()
    before = state(Base)
    Base.m_def.m_annotations[MAPPING_ANNOTATION_KEY] = {'k': Mapper(mapper='@')}
    Base.name.m_annotations[MAPPING_ANNOTATION_KEY] = {'k': Mapper(mapper='.name')}
    assert state(Base) == before


def test_subclass_changes_counter_only():
    """Defining a subclass raises `m_mod_count` of the base, not its `definition_id`."""
    Base = make_base()
    count, definition_id = state(Base)

    class Sub(Base):
        extra = Quantity(type=float)

    assert Base.m_def.m_mod_count > count
    assert Base.m_def.definition_id == definition_id


def test_extension_changes_counter_only():
    """`extends_base_section` adds a quantity without changing `definition_id`."""
    Base = make_base()
    count, definition_id = state(Base)

    class Extension(Base):
        m_def = Section(extends_base_section=True)
        injected = Quantity(type=float)

    assert 'injected' in Base.m_def.all_quantities
    assert 'injected' not in [q.name for q in Base.m_def.quantities]
    assert Base.m_def.m_mod_count > count
    assert Base.m_def.definition_id == definition_id


def test_added_quantity_changes_both():
    """A quantity added to the definition itself changes `definition_id`."""
    Base = make_base()
    count, definition_id = state(Base)
    Base.m_def.m_add_sub_section(Section.quantities, Quantity(name='late', type=float))
    assert Base.m_def.m_mod_count > count
    assert Base.m_def.definition_id != definition_id


def test_serialized_identity():
    """The root carries `m_def` and `m_def_id`; a nested section only when its type
    differs from the declared one."""
    Base = make_base()

    class Sub(Base):
        extra = Quantity(type=float)

    class Root(EntryData):
        items = SubSection(sub_section=Base, repeats=True)

    archive = EntryArchive(data=Root(items=[Sub(extra=1.0), Base(name='b')]))
    data = archive.m_to_dict(with_def_id=True)['data']

    assert data['m_def'] == Root.m_def.qualified_name()
    assert data['m_def_id'] == Root.m_def.definition_id
    subclass_item, declared_item = data['items']
    assert subclass_item['m_def'] == Sub.m_def.qualified_name()
    assert subclass_item['m_def_id'] == Sub.m_def.definition_id
    assert 'm_def' not in declared_item
    assert 'm_def_id' not in declared_item

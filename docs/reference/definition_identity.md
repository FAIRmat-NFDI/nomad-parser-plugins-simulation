# Definition identity in parsed archives

Every section definition carries two markers of its state.
`m_mod_count` is a counter that increases whenever the definition is modified in memory; it only invalidates cached values and is never serialized.
`definition_id` is a hash computed from the definition's name, package path, its own quantities, subsections and base sections, and their types, shapes, units and defaults.
It does not include annotations, the subclasses of the section, or extensions added with `extends_base_section`.

NOMAD writes archives with `m_to_dict(with_def_id=True)`, which serializes the hash as `m_def_id` next to `m_def`, and bundle exports use the combined form `qualified.Name@<definition_id>`.
Two archives produced with different parser setups can therefore differ in their serialized definitions in two ways: they contain instances of different classes, or the same class has a different structure in the two setups.

The first table shows how typical changes made by parser plugins affect the two markers of a section `Base`.

| Change | `m_mod_count` | `definition_id` |
|---|---|---|
| Mapping annotations on `Base` or its quantities | unchanged | unchanged |
| A subclass of `Base` is defined | increases | unchanged |
| A section with `extends_base_section=True` adds a quantity to `Base` | increases | unchanged, although the quantity appears in `Base.m_def.all_quantities` |
| A quantity is added to `Base.m_def.quantities` directly | increases | changes |

An extension therefore changes the content of a section without changing its identity: archives with the same `m_def_id` can stem from schemas that differ by the extensions loaded.

The second table shows what is serialized for a root section `Root` with a repeating subsection `items` declared as `Base`.

| Section | Serialized |
|---|---|
| The root `Root` | `m_def` (its qualified name) and `m_def_id` |
| An item of the declared type `Base` | neither `m_def` nor `m_def_id` |
| An item of a subclass `Sub` | `m_def` and `m_def_id` of `Sub` |

For the archives of a parser to carry only the definitions of the generic schema, the parser has to create instances of `nomad_simulations` classes only, which holds when it annotates the `nomad_simulations` definitions rather than subclasses of its own (see [The `m_def` option of `add_mapping_annotation`](add_mapping_annotation.md)).

The tables are checked by `tests/schema_packages/test_definition_identity.py`, one test per row.

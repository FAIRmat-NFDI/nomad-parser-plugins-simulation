# The `m_def` option of `add_mapping_annotation`

`add_mapping_annotation(property, key, mapper)` attaches a mapping annotation under the annotation key `key` to a section, quantity or subsection definition of the schema.
The mapping parser reads these annotations when it builds its mapper for that key.
Because the annotated definitions are usually those of `nomad_simulations`, an annotation is shared by every parser loaded in the same process, and parsers are kept apart only by their annotation keys.

The optional argument `m_def=X` is meant for a subsection whose declared type is a base section, with `X` the subclass that the parser should create.
It does not attach anything to the subsection.
If `X` is a strict subclass of the declared type, the annotation is written onto the section definition of `X` instead, so the call is equivalent to `add_mapping_annotation(X.m_def, key, mapper)`.
The mapping parser then finds `X` through its scan of the subclasses of an unannotated base, and that scan covers every subsection of that base type, not only the one passed to the call.

The table lists the resulting behaviour for a schema with a base section `Base`, its subclass `Sub`, a section `Unrelated` outside this hierarchy, and a root section with the two subsections `first` and `second`, both declared as `Base`.

| Call | Result |
|---|---|
| `add_mapping_annotation(Root.first, 'k', '.source', m_def=Sub.m_def)` | `Sub` carries the annotation `k: '.source'`; `Root.first` carries none. |
| The same, compared with `add_mapping_annotation(Sub.m_def, 'k', '.source')` | Both write the same annotation. |
| The same, converted with `Sub.x` mapped to `.x` | `first` and `second` both receive a `Sub` read from `.source`, the path given for `first`. |
| `m_def=Unrelated.m_def` or `m_def=Base.m_def` | `m_def` is ignored without a warning; the annotation is attached to `Root.first`, which is then filled with its declared type. |
| `update=False` together with `m_def=Sub.m_def` | All mapping annotations of `Sub` are replaced, including those other parsers registered under their own keys. |

Two practical rules follow.
To create a subclass in a subsection, annotate the subclass directly (`add_mapping_annotation(Sub.m_def, key, mapper)`) and make sure that no sibling subsection of the same base type is mapped under the same key.
Use `update=False` only on definitions that no other parser annotates.

The table is checked by `tests/schema_packages/test_add_mapping_annotation_m_def.py`, one test per row.

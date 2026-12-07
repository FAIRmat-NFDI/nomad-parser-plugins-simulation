# Classes in parser schema packages

Each parser in this plugin has a schema package, `nomad_simulation_parsers.schema_packages.<code>`, whose `add_mapping_annotation` calls tell the mapping parser where each quantity of the `nomad_simulations` schema is found in the files of that code.
An annotation is stored on the definition it is passed, wherever the call is written. A subclass that only carries annotations therefore leaves every archive unchanged, yet it still registers as a section of its own: it shows up in the schema browser and the new-entry dialog, and the mapping parser scans it. So the packages annotate the `nomad_simulations` definitions at module level, and define a subclass only for quantities of their own.

## Where an annotation lands

A class body runs once at import, so a call inside `class KMesh(numerical_settings.KMesh):` is the same as that call at module level.
Inherited quantities are not copied into a subclass: `KMesh.grid` is the very object `numerical_settings.KMesh.grid`.
An annotation on it is shared by the base section and all its subclasses, and only the annotation key keeps the parsers apart.

```python
class KMesh(numerical_settings.KMesh):
    # stored on numerical_settings.KMesh.grid; the class KMesh receives nothing
    add_mapping_annotation(numerical_settings.KMesh.grid, TEXT_KEY, '.k_grid')
```

## Which type ends up in the archive

The mapping parser creates, for every subsection, the type the schema declares for it, recorded as `m_def` in the archive.
For a subsection `S` with declared type `T`, it selects the type under the active annotation key as follows.

| Annotation found under the active key | Type created |
|---|---|
| on the subsection `S` | `T` |
| on the section `T` | `T` |
| on neither, but on the section definition of a subclass `X` | `X`, for every such subclass |
| nowhere | the subsection is not mapped |

Only `add_mapping_annotation(X.m_def, key, mapper)` makes the parser create `X`; annotations on quantities never select a type.
The root section is created by the parser itself, as `general.Simulation`.

## Wrapper classes and schema classes

A **wrapper class** subclasses a `nomad_simulations` section, declares nothing, and carries no annotation on its own section definition.
It is never created, so removing it changes no archive and no search result of parsed entries.
It is still a section definition: it is served with the metainfo, listed among the subclasses of its base (and so scanned by the mapping parser), and, if its base can be an entry, offered in the new-entry dialog under the same name as the generic section.
A single annotation on its own section definition turns it into a schema class.

A **schema class** declares quantities or subsections of its own, or is annotated on its own section definition.
Its instances record its own `m_def`, and its name is indexed in `section_defs.definition_qualified_name`, while filters on the generic name still match through the base sections.
Used as the class of `archive.data`, it changes the key of every search quantity of the entry (e.g. `data.model_method.numerical_settings.name#nomad_simulations.schema_packages.general.Simulation`), which is why `archive.data` stays a `general.Simulation`.

See also [The `m_def` option of `add_mapping_annotation`](../reference/add_mapping_annotation.md) and [Definition identity in parsed archives](../reference/definition_identity.md).

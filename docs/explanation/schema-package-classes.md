# Classes in parser schema packages

Each parser in this plugin has a schema package, `nomad_simulation_parsers.schema_packages.<code>`, that tells the mapping parser where every quantity of the `nomad_simulations` schema is found in the files of that code.
It does so with `add_mapping_annotation`, which writes a mapping annotation into the `m_annotations` of a definition.
The packages place these calls at module level and define a class only where the parser needs a section of its own.
This page explains why: wrapping the calls in a subclass of a `nomad_simulations` section produces the same archives, but not the same schema.

## Where an annotation lands

A mapping annotation is stored on the definition passed as the first argument of `add_mapping_annotation`, wherever the call is written.
A class body is ordinary Python that runs once when the module is imported, so a call inside `class KMesh(numerical_settings.KMesh):` is equivalent to the same call at module level.
In the following example, both annotations are stored on definitions of `nomad_simulations`, and the class `KMesh` itself receives none.

```python
class KMesh(numerical_settings.KMesh):
    add_mapping_annotation(numerical_settings.KMesh.grid, TEXT_KEY, '.k_grid')


class KSpace(numerical_settings.KSpace):
    add_mapping_annotation(numerical_settings.KSpace.k_mesh, TEXT_KEY, '.@')
```

Inherited quantities and subsections are not copied into a subclass: `KMesh.grid` of the subclass is the same object as `numerical_settings.KMesh.grid`, which is defined once on `numerical_settings.Mesh`.
An annotation on an inherited quantity is therefore shared by the base section and all its subclasses, and only the annotation key separates the parsers.

## Which type ends up in the archive

The type of a section in the archive is the class it was created from, recorded as its `m_def`.
The mapping parser creates, for every subsection, the type the schema declares for it, and creates a subclass instead only when that subclass is selected while the mapper is built.
For a subsection `S` with declared type `T`, the selection under the active annotation key follows this order.

| Annotation found under the active key | Type created |
|---|---|
| on the subsection `S` | `T` |
| on the section `T` | `T` |
| on neither, but on the section definition of a subclass `X` | `X`, for every such subclass |
| nowhere | the subsection is not mapped |

Only an annotation on the section definition of the subclass itself, written as `add_mapping_annotation(X.m_def, key, mapper)`, makes the mapping parser create `X`.
Annotations on quantities never select a type, and a class whose body only annotates definitions of `nomad_simulations` is never created.
The root section is not selected this way: the parser creates it itself, as `general.Simulation`, and hands it to the mapping parser to be filled.

## Two kinds of classes

The classes in the schema packages fall into two groups.

A **namespace class** subclasses a `nomad_simulations` section, declares no quantities, and carries no annotation on its own section definition.
It only groups the annotation calls of one section.
Removing it, or replacing it by module-level calls under a comment, leaves every parsed archive unchanged.

A **schema class** either declares quantities or subsections of its own, or carries an annotation on its own section definition, or both.
It changes the archive: its instances are recorded with its own `m_def`, and its quantities exist only for entries of that parser.

Although a namespace class never appears in an archive, it is a section definition like any other and has the following effects.

- It is served with the metainfo and appears in the schema browser, next to the generic section of the same name.
- If its base section can be created as an entry, as `general.Simulation`, `ModelSystem` or `AtomsState` can, it is also offered when a new entry is created from a schema, under the same name and without a description, so that it cannot be told apart from the generic section. An entry created from it records the parser-specific type.
- It is listed among the subclasses of its base section, so the mapping parser examines it whenever it scans that base for annotated subclasses.
- A single annotation on its section definition turns it into a schema class: archives then record the parser-specific type, and the search index lists it among the section definitions of the entry.

## How this affects search

Entries are indexed with the qualified names of all section definitions they contain, including base sections, and with search quantities keyed by the path and the class of `archive.data`, for example `data.model_method.numerical_settings.name#nomad_simulations.schema_packages.general.Simulation`.
A namespace class affects neither as long as the parser is the only source of entries, since the parser never creates it; entries created by users from a namespace class offered in the new-entry dialog are indexed under that class, like those of a schema class.
Which classes an entry contains can be checked in a search app by filtering on `section_defs.definition_qualified_name`, for example `?section_defs.definition_qualified_name=nomad_simulations.schema_packages.numerical_settings.KMesh` in the URL of the entries app; a namespace class never matches a parsed entry.
A schema class nested below `data` adds its own name to the indexed section definitions, while a filter on the generic name still finds the entry through the base sections.
A schema class used as the class of `archive.data` itself changes the key of every search quantity of the entry, so filters defined on `general.Simulation` do not match it.

## Guidelines for schema packages

Annotate the definitions of `nomad_simulations` at module level, grouped under a comment naming the annotated section, unless a subclass is needed.
Define a subclass only for quantities that do not belong in `nomad_simulations`, and annotate its section definition only where the parser has to create that subclass.
Keep `archive.data` an instance of `general.Simulation`.

See also [The `m_def` option of `add_mapping_annotation`](../reference/add_mapping_annotation.md) and [Definition identity in parsed archives](../reference/definition_identity.md).

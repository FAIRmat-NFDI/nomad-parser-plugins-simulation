# Contribute to This Plugin

Before opening a pull request, run the relevant tests and include any generated
files that are affected by your changes.

## Update the parser mapping report

The parser mapping report is a committed snapshot of the file-parser quantities
and their archive mappings. Its generation is part of CI. Whenever a pull
request contains source-code changes to be merged into `develop`, regenerate
the report and commit the resulting update as part of that pull request:

```sh
uv run nomad-sim-parser mapping-report \
  --override docs/reference/parser_mapping_report_overrides.yaml
```

This updates
`docs/reference/parser_mapping_report.md`. Review the generated diff, including
any intentionally unmapped quantities, before submitting the pull request.

## Parser authoring conventions

Follow these conventions when writing or changing a parser.

**Prefer stateless transformers over parser state.** Do not gate behaviour with
mutable flags on the parser instance — they have to be reset per parse and leak
across reused parser instances. Instead resolve the context a transformer needs
(for example a frame index) through the mapping annotation and pass it as an
explicit argument. For per-frame identity, the frame builder stamps a
`frame_index` on each frame, so the identity transformer can select one frame
without mutable parser flags.

**Keep transform logic in the transformer.** Derive values in annotated
transformer functions driven by source mappings. Select the last retained
geometry as representative before conversion, using the source-frame helper in
`parsers/utils/frames.py`. Keep frame order and physical output references intact.

**Store shared topology once.** When identity and topology are invariant across
a configuration series, map particle identities, hierarchy and invariant bonds
on its representative frame. Preserve genuine per-frame states or changing
topology where the source provides them. Other schema producers may select a
representative at another index. Avoid duplicating invariant particle records
across every frame; use `tests/parsers/common.py::assert_identity_populated_once`
in the relevant multi-frame tests.

**Consolidate test helpers.** Put shared test assertions in the existing suite
module (`tests/parsers/common.py`) rather than adding standalone helper files.

**Map forward references from source records.** Populate `Outputs.model_system_ref`
and `model_method_ref` with their source-proven targets. Outputs may reuse a
system/method and need no mirrored step/time coordinates or reverse links there.
Unmatched observations remain unlinked, even when output and structure counts
coincide. Choose the output section type through its mapping annotations and map
its step/reference quantities directly; do not rebuild scientific-property
sections to change output types after mapping. Optional `ModelSystem.step`/`time`
describe configuration provenance and structure-only chronology independently.

**Make varying behaviour configurable.** For behaviour that legitimately varies,
prefer a configuration setting consistent with the existing ones (such as the
trajectory-sampling rate) over a hard-coded policy.

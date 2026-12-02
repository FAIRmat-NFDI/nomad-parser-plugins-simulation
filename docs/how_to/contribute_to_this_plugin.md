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

These conventions come from recurring review feedback; follow them when writing
or changing a parser.

**Prefer stateless transformers over parser state.** Do not gate behaviour with
mutable flags on the parser instance — they have to be reset per parse and leak
across reused parser instances. Instead resolve the context a transformer needs
(for example a frame index) through the mapping annotation and pass it as an
explicit argument. For per-frame identity, the frame builder stamps a
`frame_index` on each frame, so the identity transformer can select one frame
without mutable parser flags.

**Keep transform logic in the transformer.** Derive values in the annotated
transformer functions driven by the mapping, not by imperatively
post-processing physical quantities in the `ArchiveWriter`. The shared
`SimulationArchiveWriter` performs only the suite-wide representative placement
policy after mapping: it selects the last frame and relocates an already shared
identity/hierarchy payload there, preserving references into that payload.
Use this base class for simulation archive writers; keep source transformations
and property/structure association in their mappings.

**Store per-particle identity once.** In a multi-frame `model_system` sequence —
an MD trajectory or a geometry-optimization step series — the per-particle
identity (`particle_states`) is frame-independent; store it once on the last
frame, alongside the representative hierarchy. This is the suite's explicit
representative convention; other schema producers may select a different
complete frame. The finalizer moves a payload only when it has a single carrier
and compatible particle counts; it retains distinct per-frame payloads. Geometry,
properties and output-to-structure links remain attached to their source records.
Duplicating shared identity scales
the archive and the Elasticsearch index document with `n_frames × n_particles`
and can push a single entry past the Elasticsearch payload limit, failing the
whole upload (see FAIRmat-NFDI/nomad-simulations#474). The convention is enforced
by `tests/parsers/common.py::assert_identity_populated_once`; wire it into a
parser's multi-frame test. Deviate only when identity genuinely changes between
frames (reactive or alchemical simulations).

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

The VASP native multipass mapping requires the polymorphic subsection preservation
fix from `nomad-file-parser` PR #60. Keep that framework change in its dependency;
refresh the normal dependency lock after it and the paired schema changes merge.
Sidecar conversion receives the owning calculation kind as explicit source
context and preserves source-step/reference metadata on the existing outputs.

**Make varying behaviour configurable.** For behaviour that legitimately varies,
prefer a configuration setting consistent with the existing ones (such as the
trajectory-sampling rate) over a hard-coded policy.

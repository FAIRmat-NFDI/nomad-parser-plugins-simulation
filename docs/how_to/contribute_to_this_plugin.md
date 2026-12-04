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
transformer functions driven by source mappings. Prepare geometry source views
with `representative_frames()` from `parsers/utils/frames.py` after filtering and
sampling. Its default selects the last retained geometry; one existing explicit
representative flag is honored. An index or selector can override that choice.
Frame order and physical output references stay intact.

**Construct shared topology once.** When identity or topology is invariant,
pass a `shared` factory to `representative_frames()`. It receives the selected
source frame and constructs the fields to populate there once:

```python
frames = representative_frames(
    source_frames,
    shared=lambda frame: {'labels': frame['source_labels']},
)
```

Annotations map the returned fields normally. Particle-state constructors,
hierarchy builders and invariant bond readers can be called within the factory
so they run only for the selected frame. Avoid constructing every frame's
identity and removing it afterward.

For source-specific selection, pass `representative=0`, another positive or
negative index, or a selector receiving the retained frames. A selector may
return `None` when no frame is suitable. Empty input does not run either
callback; invalid indices or multiple flags without an explicit choice raise
clear errors.

The producer declares invariance. Populate frame-dependent states or changing
topology normally and omit those fields from the shared factory. The helper
preserves existing payloads and rejects shared assignments that would overwrite
selected-frame fields. Source views are shallow and read-only within callbacks;
do not mutate nested arrays or dictionaries. Use
`tests/parsers/common.py::assert_identity_populated_once` for invariant-identity
multi-frame tests, and explicit per-frame assertions for changing identity.

**Consolidate test helpers.** Put shared test assertions in the existing suite
module (`tests/parsers/common.py`) rather than adding standalone helper files.

**Make varying behaviour configurable.** For behaviour that legitimately varies,
prefer a configuration setting consistent with the existing ones (such as the
trajectory-sampling rate) over a hard-coded policy.

## Release workflow

Package versions come from Git tags through `setuptools-scm`; no manual version
bump is needed. Before the first PyPI release, replace all Git URL dependencies,
including extras, with tested requirements for published upstream versions
([admin tracker](https://github.com/FAIRmat-NFDI/nomad-parser-plugins-simulation/issues/1)).

1. Ensure the parser CI gates pass for the selected commit from `develop`,
   including the [nightly/release tests](test_parsers.md).
2. Run **Actions → Build and Publish Python Package → Run workflow** on the
   candidate branch. This checks the package without uploading it.
3. Create a GitHub release at the validated commit with an unused version tag
   such as `v0.1.0`, or `v0.1.0rc1` for a release candidate.
4. Publish the release and approve the `pypi` deployment if required. The
   workflow checks and installs the built distributions before uploading them.
5. Verify the files on [PyPI](https://pypi.org/project/nomad-simulation-parsers/)
   and install the exact published version in a fresh environment.

GitHub prereleases also upload to real PyPI, so use a prerelease version in the
tag. Publishing uses the repository's `pypi` environment and
[PyPI Trusted Publishing](https://docs.pypi.org/trusted-publishers/).

# Publish this plugin to PyPI

Maintainers publish the distribution **`nomad-simulation-parsers`** from the
GitHub repository **`FAIRmat-NFDI/nomad-parser-plugins-simulation`**. The different
repository and distribution names are intentional. The workflow is
`.github/workflows/publish.yml` and uses PyPI Trusted Publishing.

## Prepare the dependencies

PyPI rejects distributions containing direct URL requirements, including those
in optional dependencies. Replace Git URLs in both `project.dependencies` and
`project.optional-dependencies` with tested package version requirements before
the first upload. Do not remove dependencies to make the upload succeed.

At setup on 2026-12-01, these prerequisites remain:

| Dependency | Required preparation |
| --- | --- |
| `nomad-simulations` | Select or publish a release containing the schema APIs used by the parsers. Public PyPI has `0.10.0`; its compatibility with current parsers must be verified. Replace the Git requirement in both the base dependencies and the `md` extra. |
| `nomad-nmr-schema` | Publish this distribution to public PyPI. The parser currently requests Git tag `v0.1.7`. The coordinated NMR publishing branch replaces its Git schema dependency with `nomad-simulations>=0.10.0`, validated by the NMR tests against public schema `0.10.0` and NOMAD `2.0.1`. |
| `nomad-file-parser` | Publish a version containing the mapping-parser APIs required here. There is no public PyPI distribution under this name at setup. |
| `nomad-lab` | Verify parser compatibility with a public PyPI release. A clean schema installation resolves `2.0.1` at setup, so the repository comment about public releases stopping at `1.4.2` is stale. The development lock uses the MPCDF registry for mapping-parser fixes; the existing numeric minimum alone does not establish compatibility with public releases. |

Release upstream dependencies first, then update the parser requirements and
lockfile and run the parser tests against those released versions. Development
Git overrides can live in `tool.uv.sources`; published `Requires-Dist` metadata
must use package names and version requirements. A downstream `pip` installation
does not inherit this repository's `tool.uv` index configuration.

The workflow checks built wheel metadata for every direct URL, then installs the
wheel and source distribution with the `md` extra in separate clean jobs using
public PyPI. It also checks dependency consistency and starts the parser CLI.
These packaging checks supplement the parser test suite.

## Publish in dependency order

| Stage | Publish | Gate before moving downstream |
| --- | --- | --- |
| 1 | `nomad-file-parser` and `nomad-simulations` | These are independent upstream packages in this cascade. Validate each release, confirm its PyPI files, and install its exact published version. |
| 2 | `nomad-nmr-schema` | Test with the chosen public `nomad-simulations` release and publish with a version requirement. |
| 3 | `nomad-simulation-parsers` | Replace all four Git URL requirements, including the `md` extra, with tested version requirements for the upstream releases. Update the lockfile and pass parser CI and packaging checks. |

Keep a record of the exact four published versions and the NOMAD version used
for compatibility tests. Each publishing workflow handles only its own
repository; maintainers move to the next stage after verifying the upstream
release. Configuring all publishers in advance is fine and does not upload
anything by itself.

## Configure the existing schema project on PyPI

Keep the existing `nomad-simulations` project, its ownership, name, releases,
and URL. Add publishing authorization for the GitHub workflow:

1. Sign in to the PyPI account that owns `nomad-simulations`.
2. Open **Your projects**, find `nomad-simulations`, and select **Manage**.
3. In the project's sidebar, select **Publishing**. You can also open
   [its publishing settings directly](https://pypi.org/manage/project/nomad-simulations/settings/publishing/).
4. Choose the **GitHub** form for adding a publisher and enter:

   | Field | Value |
   | --- | --- |
   | Owner | `FAIRmat-NFDI` |
   | Repository name | `nomad-simulations` |
   | Workflow name | `publish.yml` |
   | Environment name | `pypi` |

5. Save the form and confirm the new publisher lists that repository, workflow,
   and environment. The owner here is the GitHub organization, not your PyPI
   username. The workflow field takes a filename, not its display title or path.

The token-based workflow can continue until the new workflow is merged. After
the first successful Trusted Publishing upload, remove the old GitHub
`PYPI_API_TOKEN` secret and revoke its PyPI token once its owner confirms it is
not needed by any other workflow. Adding a publisher does not revoke tokens.

## Register the three new PyPI projects

1. While signed in, open
   [account publishing settings](https://pypi.org/manage/account/publishing/).
   This is under your account because these projects do not exist yet.
2. Use the **GitHub** pending-publisher form three times, once for each row:

   | PyPI project name | Repository name |
   | --- | --- |
   | `nomad-file-parser` | `nomad-file-parser` |
   | `nomad-nmr-schema` | `nomad-schema-plugin-nmr` |
   | `nomad-simulation-parsers` | `nomad-parser-plugins-simulation` |

   For every row, set owner to **`FAIRmat-NFDI`**, workflow name to
   **`publish.yml`**, and environment name to **`pypi`**.
3. Save each form and check that all three entries appear in the pending list.
   Match project names to `project.name` in each `pyproject.toml`; repository
   names come from GitHub and can differ.

The first successful upload creates each PyPI project and activates its
publisher. It does not need a preliminary manual upload or an API token. A
pending publisher does not reserve a project name. After creation, add the
intended project collaborators separately from the workflow authorization.

If any project already exists when doing this, its PyPI owner must configure
the publisher through that project's Publishing settings instead.

## Configure GitHub once

In each of the four GitHub repositories:

1. Open **Settings → Environments** and create an environment named **`pypi`**.
2. Configure required reviewers according to the maintainers' release policy.
3. Under deployment branch/tag restrictions, allow the intended release tags,
   for example a tag rule matching `v*`. Choose a tag rule for tag-triggered
   releases; a branch-only rule will not match those deployments.

The environment field in the PyPI publisher and the environment name in GitHub
must match exactly. Each upload job uses that environment and has
`id-token: write`; build and installation jobs have read-only repository
permissions. Manual validation jobs do not deploy to this environment.

Merge each publishing workflow into its repository's default branch (`main`
for NMR and `develop` for the other three). No PyPI API token or repository
secret is needed. Dependabot checks pinned actions weekly; review and merge
those updates as part of maintenance.

## Validate and release

1. Resolve the dependency prerequisites above and ensure the parser CI gates
   pass for the exact commit selected for release, including the documented
   [nightly/release tests](test_parsers.md). The publishing workflow does not
   replace those scientific tests.
2. In **Actions → Build and Publish Python Package → Run workflow**, select the
   candidate branch and run validation. Manual runs build, check metadata, and
   test installation without uploading. The distribution artifact is saved
   before the direct-URL check so it can also be inspected while resolving
   publishing blockers.
3. Create a GitHub release at the validated commit with a PEP 440 version tag,
   for example `v0.1.0rc1` for an initial candidate or `v0.1.0` for a stable
   release. Version numbers here are examples; choose the appropriate unused
   version. `setuptools-scm` derives the package version from the tag.
4. Publish the release and approve the `pypi` environment deployment if required.
   The workflow rebuilds, verifies the version against the tag, repeats the
   installation checks, and uploads the same artifacts it checked. Publishing
   a GitHub prerelease also uploads to **real PyPI**; use a prerelease version
   in the tag. A draft release does not upload.
5. Verify the files and provenance on the
   [PyPI project page](https://pypi.org/project/nomad-simulation-parsers/), then
   test installation of the exact published version in a fresh environment.

If authentication fails, compare the owner, repository, workflow filename, and
environment against the PyPI publisher. If installation fails, resolve the
dependency or packaging problem before releasing. Published PyPI files cannot
be overwritten; use a new version for a changed release.

## References

- [PyPI: create a project with a pending publisher](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/)
- [PyPI: add a publisher to an existing project](https://docs.pypi.org/trusted-publishers/adding-a-publisher/)
- [Setuptools: direct URL dependency restriction](https://setuptools.pypa.io/en/latest/userguide/dependency_management.html#direct-url-dependencies)
- [FAIRmat plugin template publishing workflow](https://github.com/FAIRmat-NFDI/cookiecutter-nomad-plugin/blob/main/%7B%7Bcookiecutter.plugin_name%7D%7D/.github/workflows/publish.yml)
- [nomad-measurements publishing workflow](https://github.com/FAIRmat-NFDI/nomad-measurements/blob/develop/.github/workflows/python-publish.yml)
- [pynxtools publishing workflow](https://github.com/FAIRmat-NFDI/pynxtools/blob/develop/.github/workflows/publish.yml)

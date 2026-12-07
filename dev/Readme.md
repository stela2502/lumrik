# Development workflow — shared Makefile

The shared Makefile automates everyday development, source exports, version management, Rust releases and Lumrik/Norn deployment.

## Setup

Keep the repositories next to each other:

```text
~/git_Projects/
├── Makefile
├── lumrik/
│   └── dev/Makefile
├── norn/
└── other Rust projects/
```

Install or update the shared Makefile from its tracked copy:

```bash
cd ~/git_Projects/lumrik
cp dev/Makefile ../Makefile
```

Run commands from the repository you are working on using `make -C ../`. The Makefile infers the project from the calling directory. From `~/git_Projects` itself, specify `PROJECT=lumrik` (or the relevant repository) for generic project targets.

## Quick reference

| Command (from a project directory) | Purpose |
| --- | --- |
| `make -C ../ source_tar` | Export current source, including uncommitted changes |
| `make -C ../ bump-patch` | Increment patch version |
| `make -C ../ bump-minor` | Increment minor version |
| `make -C ../ bump-major` | Increment major version |
| `make -C ../ bump-version VERSION=1.2.0` | Set an explicit Cargo version |
| `make -C ../ rust-release` | Commit, build, test, tag and push the current Cargo version |
| `make -C ../ rust-install` | Install the root Rust package into the home directory |
| `make -C ../ install-musl-bins` | Build and copy MUSL binaries into `~/bin` |
| `make -C ../ lumrik-release-image` | Release Lumrik and retrieve its runtime container |
| `make -C ../ lumrik-image` | Retrieve the image for an already published Lumrik tag |
| `make -C ../ norn-release` | Update Norn to the Lumrik image, test, tag and push |

## 1. Everyday development and testing

Work normally in the repository. For Lumrik:

```bash
cd ~/git_Projects/lumrik
cargo build --release
cargo test --release --workspace
```

Test individual binaries directly from `target/release/` before publishing a release. For Norn:

```bash
cd ~/git_Projects/norn
nf-test test
```

## 2. Export source for review or patch development

```bash
cd ~/git_Projects/lumrik
make -C ../ source_tar
```

Creates `~/git_Projects/lumrik-source.tar.gz`. The generic target excludes the root build directory, Git metadata and common large research-data formats. It includes local source modifications and untracked source files.

For Norn, prefer the specialized export, which also excludes Nextflow work directories, results and runtime images:

```bash
cd ~/git_Projects/norn
make -C ../ norn_tar_file
```

The specialized `lumrik_tar_file` target also excludes additional Lumrik-specific temporary outputs. Inspect archive contents before sharing: exclusions are not a guarantee that every sensitive or large file has been removed.

## 3. Release a Rust project

Choose the version increment once:

```bash
cd ~/git_Projects/lumrik
make -C ../ bump-minor
```

Use `bump-patch` for fixes, `bump-minor` for new capabilities, or `bump-major` for breaking releases. Alternatively use `bump-version VERSION=1.2.0` to set the exact version.

Version changes update Cargo metadata and the workspace lockfile without committing or tagging. Review the changes, then release:

```bash
make -C ../ rust-release
```

The release target reads the version from Cargo.toml, prompts to commit all pending changes, builds and tests the workspace in release mode, creates the `vX.Y.Z` tag and atomically pushes the branch and tag to origin. It checks for a clean tree and refuses to replace a published tag with a different commit.

If a build or test fails, fix the problem and retry with the same version. Do not bump again merely to retry. The commit may already exist even if the build failed.

For a generic Rust release that also requires a MUSL build, use `make -C ../ rust-release RELEASE_MUSL=1`.

## 4. Release Lumrik and its container

This is the normal release path when deploying Nelrune, ClonoMap or other Lumrik changes through Norn:

```bash
cd ~/git_Projects/lumrik
make -C ../ bump-minor
make -C ../ lumrik-release-image
```

If the version was already bumped, run only the second command.

`lumrik-release-image` calls `rust-release` with the MUSL build enabled, then calls `lumrik-image`. The latter checks that the tag exists remotely, waits for the GitHub Actions runtime-container workflow, and pulls the image with Apptainer into:

```text
~/containers/ghcr.io-stela2502-lumrik-vX.Y.Z.img
```

The container is published by GitHub Actions, not built by the local Makefile.

If the image workflow or download fails after the tag was published, retry only:

```bash
make -C ../ lumrik-image
```

To retrieve a specific published version instead of the current Cargo version:

```bash
make -C ../ lumrik-image VERSION=1.2.0
```

## 5. Update and release Norn

After Lumrik's container is available:

```bash
cd ~/git_Projects/norn
git status
nf-test test
```

Commit any pending Norn workflow and test changes before invoking the release target:

```bash
git add -A
git commit
make -C ../ norn-release
```

Skip the add/commit commands if the working tree is already clean.

`norn-release` reads the version from the neighbouring Lumrik Cargo.toml, updates the Lumrik image reference in `nextflow.config`, runs `nf-test test`, commits the configuration change if necessary and pushes the current branch. An explicit `VERSION=1.2.0` selects the Lumrik image version instead.

After successful tests, the target creates an annotated Norn tag matching the selected Lumrik version (for example `v1.2.0`) and atomically pushes the branch and tag. Existing tags are never moved. If the push fails after creating the local tag, resolve the push failure and retry the push explicitly.

```bash
nextflow run stela2502/norn -r v1.2.0 --help
```

The shared version convention deliberately ties each tagged Norn release to its Lumrik image version.

## 6. Deploy on Indigo

On Indigo, refresh the cached workflow:

```bash
nextflow pull stela2502/norn
nextflow run stela2502/norn --help
```

For reproducible runs, add `-r <Norn-tag>` to the existing Nextflow invocation. Keep the existing Indigo Condor configuration and reference paths. The local image download on Jesse does not itself transfer the image to Indigo.

For iterative VDJ development, the new Norn intermediate-reuse options allow the following additions to the existing run command:

```bash
--reuse_prepared true \
--skip_quant true \
--run_vdj true \
--skip_sc_analyse true
```

This reuses prepared FASTQs and reruns STAR, VDJ and ClonoMap without expression quantification. Add `--reuse_bam true` when STAR does not need to be rerun. Use `--reuse_from` with a separate `--outdir` to preserve previous results. These options require the updated Norn workflow.

## 7. Local installation and maintenance

- `rust-install`: runs `cargo install --path . --root "$HOME" --locked`; requires an installable root package, not just a virtual workspace.
- `install-musl-bins`: builds for `x86_64-unknown-linux-musl` and copies changed executables to `~/bin`.
- `install-local`: scans projects for already-built MUSL executables and installs changed binaries into `/usr/local/bin` using sudo.
- `clean`: runs `cargo clean` across neighbouring Rust projects. Use deliberately; it is not restricted to the current project.
- `rust-setup`: scans projects, sets the Rust workflow badge in their READMEs and copies `rust_cli.yml` into repositories missing the Rust CI workflow.

Release targets require Git remote access, Cargo and Python with `tomllib` (Python 3.11+). Container retrieval additionally requires authenticated GitHub CLI access, Apptainer and the configured GitHub Actions workflow. MUSL builds require the corresponding Rust target and native build tools. Norn releases require nf-test and Nextflow.

## Remember

**Bump once → release Lumrik → update Norn → pull on Indigo.**

Use the Makefile rather than manually repeating the build, test, commit and container workflow. Version bumps and publication are deliberately separate operations.

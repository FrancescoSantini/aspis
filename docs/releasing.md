# ASPIS release procedure

This procedure creates an immutable, citable ASPIS software release. Execute
it from a clean checkout of the default branch.

## 1. Prepare the release candidate

1. Pull the current `main` branch and confirm that the worktree is clean.
2. Update `VERSION`, `CITATION.cff`, `.zenodo.json`, `CHANGELOG.md`, and the
   matching file under `docs/releases/`.
3. Replace `forthcoming` in `CHANGELOG.md` with the release date.
4. Confirm that creator names, ORCID identifiers, affiliations, license,
   repository URL and version agree across the metadata files.
5. Confirm that `envs/aspis-snakemake.yaml` still describes the tested
   environment and that the supported Snakemake version is documented.

## 2. Validate the candidate

Activate the ASPIS environment and run at minimum:

```bash
python3 tests/validate_release_metadata.py
python3 tests/validate_synthetic_project.py
python3 tests/validate_benchmark_helpers.py
python3 tests/validate_dexseq_count_logging.py
python3 tests/validate_environment_retry_contract.py
python3 tests/validate_scaled_synthetic_fixture.py
git diff --check
```

Run the applicable smoke tests when workflow behavior or dependencies have
changed:

```bash
bash tests/run_local_smokes.sh
```

Record the tested commit, environment and test results with the release
materials. The tag must point to that exact commit.

## 3. Prepare Zenodo

1. Link the Zenodo account to GitHub.
2. Enable `FrancescoSantini/aspis` in the Zenodo GitHub integration.
3. Do not create the GitHub release until Zenodo shows the repository as
   enabled.

Zenodo uses `.zenodo.json` when both `.zenodo.json` and `CITATION.cff` are
present. The files must therefore remain consistent. `CITATION.cff` is retained
for GitHub's citation display and other citation tools.

## 4. Tag and publish

After the release commit has passed validation:

```bash
git tag -a v1.0.0 -m "ASPIS v1.0.0"
git push origin main
git push origin v1.0.0
```

Create the GitHub release from the pushed tag, using
`docs/releases/v1.0.0.md` as the release notes. Do not mark the first stable
release as a pre-release.

## 5. Verify archival

1. Wait for Zenodo to finish processing the GitHub release.
2. Verify the creator, ORCID, affiliations, version, license and uploaded
   source archive on the Zenodo record.
3. Record both the version DOI and the concept DOI.
4. Add the DOI badge and citation link to `README.md` in a follow-up commit.
5. Add the final DOI to the software manuscript and code-availability text.
6. Confirm that the release and archive are accessible in a logged-out browser.

Published release files are immutable. Corrections to archived files require a
new software version rather than replacement of the v1.0.0 archive.

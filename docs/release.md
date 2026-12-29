# Build and review a local release

The release script has no upload, tagging or publishing step. Work from a local Git checkout on Windows using Python 3.13. Use the [testing guide](testing.md) before packaging. Include only shareable synthetic data in the checkout.

## Check or regenerate documentation

The application reads the manuals from `docs/`. Source pages are [manual.html](manual.html) and [guide.html](guide.html). To refresh the synthetic screenshots, run `python -B -X utf8 tests/ui/ui_smoke.py --screenshots docs` from an activated GSAS-II environment. With Edge and the [documentation dependencies](../requirements-docs.txt) installed, run `python -B -X utf8 tools/build_manual.py`. Inspect the PDF outlines, internal links, Chinese text, units and page breaks. Regeneration is optional for an unchanged checkout.

Run `python -B -X utf8 tests/ui/manual_ui_check.py --screenshots output/dialog` for the manual editor. Copy the editor, occupancy and ties images to `docs/` after checking the labels.

Run `python -B -X utf8 tests/ui/joint_ui_check.py --screenshots output/joint` for the joint editor. Use the synthetic default and P2 views in the manual. The paired result figure comes from the main desktop check.

## Package

1. Update `project.VERSION`, the launcher assembly version, [citation](../CITATION.cff), [reference](synthetic-reference.json), manuals and [release notes](../RELEASE_NOTES.md) for the release. Run tests, inspect the staged file list and commit approved changes locally.
2. Run the command below. The default output is a new ignored `dist/Kailong-PDF-1.0.0` directory. A custom `--out` must also be new.
3. The script takes files from tracked HEAD, checks the [manifest](../pyproject.toml), excludes project history, compiles the desktop launcher using the .NET Framework C# compiler, checks ZIP entries and writes checksums. A source-only build can use `--source-only`.

```powershell
python -B -X utf8 tools/build_release.py
```

## Test the deliverables

For local builds from `tools/build_release.py`, compare the ZIP hashes with `SHA256SUMS.txt`. Unpack into a new path, preferably one containing spaces and non-ASCII characters. Run `.\kailong.cmd --doctor`, `--test`, `--verify` and `--ui-test` from the unpacked directory. Launch `Kailong.exe`, then open a saved `.klproj` in the desktop. Inspect [the operator manual](Kailong-Manual-zh-CN.pdf). Scope optional tests and machine-specific results separately.

## Review before sharing

Check the sender's rights and attribution decisions against [LICENSE](../LICENSE) and [AUTHORS.md](../AUTHORS.md). Confirm the intended project visibility. Review [third-party software](../THIRD_PARTY.md), release notes and the list of archive entries. Use the repository root for GitHub so that `.github/` stays at the top level. On GitHub, `.github/workflows/numerics.yml` runs numerical and packaging checks, while `.github/workflows/windows-release.yml` builds and verifies `Kailong-PDF-<version>-windows-x64.zip` on PRs and attaches that single Windows ZIP asset automatically when a Release is published (source archives use GitHub's built-in Source code links, without a separate `SHA256SUMS.txt` or `-source.zip` asset).

# Releasing Itinera

One version goes to four places. Publishing the GitHub release starts two of
them automatically; the QGIS upload is manual.

| Target | Artifact | How |
|---|---|---|
| [GitHub releases](https://github.com/leiverkus/itinera/releases) | plugin zip | `gh release create` |
| [PyPI](https://pypi.org/project/itinera/) | `itinera` library (wheel, sdist) | automatic, `.github/workflows/publish.yml` |
| [Zenodo](https://doi.org/10.5281/zenodo.20716730) | source archive with a version DOI | automatic |
| [QGIS plugin repository](https://plugins.qgis.org/plugins/itinera/) | plugin zip | manual upload |

The examples use `vX.Y.Z` for the new version. Run all commands from the
repository root.

## 1. Set the version

`metadata.txt` is the single source of truth: the zip name and the PyPI
version are read from it. Update in the same commit:

- [ ] `metadata.txt`: `version=` and a new `X.Y.Z - …` entry at the top of
      `changelog=` (write a percent sign as `%%`). Check `description`, `about`
      and `tags` for new features.
- [ ] `CHANGELOG.md`: turn `[Unreleased]` into `[X.Y.Z] - YYYY-MM-DD`, add a new
      empty `[Unreleased]`, and update the compare links at the end of the file.
- [ ] `README.md`: release badge and the heading *Notes & limits (vX.Y.Z)*.
- [ ] `CITATION.cff`: `version` and `date-released`. The version DOI follows in
      step 6.

If features changed, also check `README-pypi.md` (shown on PyPI),
`docs/MANUAL.md`, `docs/REFERENCES.md`, `.zenodo.json` and the description and
keywords in `pyproject.toml`.

## 2. Check

With the development environment active (`pip install -r requirements-dev.txt`;
not the Python that runs QGIS):

```bash
pytest
flake8 .
python3 -m py_compile *.py core/*.py algorithms/*.py gui/*.py
```

Build the PyPI package once locally. If `twine check` rejects the metadata
version, update `twine` and `packaging`:

```bash
rm -rf dist
python -m build
twine check dist/*
```

Run the plugin tests in QGIS (needs Docker; the CI does the same). They run every
tool, the map tool and its settings dialog in QGIS 3.28, the long-term release and
the current release:

```bash
scripts/test-qgis.sh final-3_28_15
scripts/test-qgis.sh ltr
scripts/test-qgis.sh stable
```

Then open the dialogs of new or changed tools once by hand. The tests do not see how
a dialog looks. Do not start QGIS with an empty profile folder for this: on macOS it
can overwrite the master password in the keychain.

## 3. Commit and tag

```bash
git commit -am "Release vX.Y.Z"
git push origin main
```

Wait until the *tests* workflow is green, then tag:

```bash
git tag -a vX.Y.Z -m "Itinera vX.Y.Z"
git push origin vX.Y.Z
```

Check `git status` first: `commit -a` takes every changed tracked file. Push
the one tag rather than `--tags`, which would send all local tags.

## 4. Build the plugin zip

```bash
scripts/package-plugin.sh vX.Y.Z
unzip -l itinera-X.Y.Z.zip
```

The script packages the **committed** files at that tag into one top-level
folder `itinera/`, as the QGIS validator requires, and strips the development
files (the list is in the script). Untracked files cannot get in. Do not zip
the working directory by hand. Install the zip once in QGIS via *Install from
ZIP*.

## 5. Publish the GitHub release

Take the notes from the changelog section:

```bash
awk '/^## \[X\.Y\.Z\]/{f=1;next} /^## \[/{f=0} f' CHANGELOG.md > dist/notes.md
gh release create vX.Y.Z itinera-X.Y.Z.zip --verify-tag \
    --title "vX.Y.Z" --notes-file dist/notes.md
```

This cannot be taken back cleanly: PyPI never accepts the same version twice,
and Zenodo keeps the archived version. A mistake needs a new patch release.

Publishing the release starts:

- **PyPI**: the *publish to PyPI* workflow builds and smoke-tests the wheel and
  uploads it by Trusted Publishing (no API token). Check the run, then the
  version on PyPI.
- **Zenodo**: archives the release and assigns a version DOI, using the
  metadata in `.zenodo.json`.

## 6. Record the version DOI

Once Zenodo shows the new version, add its DOI to `identifiers` in
`CITATION.cff` (*Version DOI of Itinera vX.Y.Z on Zenodo*), then commit and
push. The top-level `doi` stays the concept DOI.

## 7. Upload to the QGIS plugin repository

1. Sign in at <https://plugins.qgis.org> with the OSGeo ID.
2. Upload the zip from step 4 at <https://plugins.qgis.org/plugins/add/>.
3. Check that the [plugin page](https://plugins.qgis.org/plugins/itinera/)
   shows the new version.

While `experimental=True` is set in `metadata.txt`, users see the plugin only
with *Show also experimental plugins* ticked in the QGIS Plugin Manager.

## One-time setup (done)

- **OSGeo ID** for plugins.qgis.org: <https://id.osgeo.org/ldap/create>.
- **PyPI Trusted Publisher** for the project `itinera`: repository
  `leiverkus/itinera`, workflow `publish.yml`, environment `pypi`.
- **Zenodo** connected to the GitHub repository, so each release is archived.

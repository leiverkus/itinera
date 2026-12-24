# Contributing to Itinera

Questions, bug reports and suggestions are welcome, from archaeologists as much as
from programmers.

## Getting help

Open an [issue](https://github.com/leiverkus/itinera/issues). Itinera is maintained by
one person alongside other work, so an answer can take some days. The
[user manual](docs/MANUAL.md) explains every tool and which method suits which question.

## Reporting a bug

Please include:

- the version of Itinera and of QGIS (*Help → About*), or of Python, numpy and scipy if
  you use the library, and your operating system
- the tool and its settings. In QGIS, copy the text of the *Log* tab
- what you expected and what you got
- if possible, a small cut-out of the elevation model with which it happens. Do not post
  the location of sites that are not public

A result that looks wrong is a bug report too, even without an error message.

## Suggesting a method or a cost function

Please name the publication with the formula or the algorithm. A new cost function needs a
source for its form and its parameters, and the unit in which it counts cost.

## Changing the code

```bash
git clone https://github.com/leiverkus/itinera && cd itinera
python3 -m venv .venv && source .venv/bin/activate   # not the Python of QGIS
pip install -r requirements-dev.txt
pytest          # the numerics, without QGIS
flake8 .
```

Four rules hold everywhere:

1. The plugin needs nothing beyond what QGIS brings along: numpy, scipy, GDAL and QGIS.
2. `core/` holds the numerics and does not import QGIS, GDAL or Qt (only
   `core/raster_io.py` uses GDAL). It is also published as the Python library.
3. Costs depend on the direction of travel. The cost matrix is never made symmetric.
4. A computation is written once, in `core/`. The tools and the map tool call it.

A change needs a test in `tests/` that fails without it. If it touches the QGIS side, run
the tests in `tests_qgis/` as well. They need [Docker](https://www.docker.com/), not QGIS:

```bash
scripts/test-qgis.sh ltr      # or stable, or final-3_28_15 for the oldest version
```

Please do not test by starting QGIS with an empty profile folder on macOS: it can
overwrite the master password for your saved logins.

Open a pull request against `main` with an entry under *Unreleased* in
[CHANGELOG.md](CHANGELOG.md). Names in `itinera.__all__` and their arguments are the public
interface. `tests/test_public_api.py` lists them, and changing them breaks other people's
scripts.

## Licence

By contributing you agree that your code is published under the licences of the project:
MIT for `core/`, GPL-3.0-only for the rest of the plugin (see [README](README.md)).

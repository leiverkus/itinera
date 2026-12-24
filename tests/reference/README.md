# Comparison with leastcostpath and movecost

`tests/test_r_packages.py` checks that Itinera gives the same costs and the same paths as
the two R packages for least-cost analysis in archaeology:

- [`leastcostpath`](https://cran.r-project.org/package=leastcostpath) 2.0.13 (Joseph Lewis)
- [`movecost`](https://cran.r-project.org/package=movecost) 3.1.1 (Gianmarco Alberti)

The results of the R packages are stored here, so the test needs no R.

| File | Content |
|---|---|
| `dem.csv` | artificial landscape, 30 × 40 cells of 25 m, written by `make_dem.py` |
| `compare.R` | computes everything below with the R packages |
| `costs.csv` | cost from one cell to 140 others, one column per run: `package/function/neighbours` |
| `paths.csv` | the least-cost path there (`AB`) and back (`BA`), as cell numbers |
| `metrics.csv` | two measures for comparing lines |
| `versions.txt` | versions of R and the packages |

## Result

Compared are 41 cost surfaces and 80 paths: Tobler on and off the path, Irmischer and
Clarke, Minetti, Herzog, Llobera and Sluckin, Pandolf, Herzog's vehicle function, a
maximum slope and a corridor, the main functions with 4, 8 and 16 neighbours. The costs
agree to at least eight digits. The paths are the same cell by cell.

## Where the programs differ

Three functions have another formula. With the formula of the R package Itinera gives the
same results, and the test checks this as well.

- **Irmischer and Clarke, Minetti in `leastcostpath`** take the absolute slope, so a
  descent costs as much as the ascent. Itinera and `movecost` (since 3.1.1) use the signed
  slope as in the publications.
- **Pandolf on descents in `movecost`** ends the downhill correction with 25 − V²
  (Yokota et al. 2004). Itinera uses 25 V² (Looney et al. 2018, who call the other form a
  misprint).

Not compared, because the programs do different things:

- **Naismith.** `leastcostpath` adds Langmuir's corrections for descents, Itinera has the
  classic rule.
- **Minetti beyond 45 % downhill.** The publication has no measurements there. `movecost`
  keeps the cost at 45 %, Itinera lets it grow with the slope.
- **Moves with 16 neighbours past impassable cells.** Itinera checks the two cells that a
  long move crosses. The R packages check only its ends.
- **A step of exactly the maximum slope** is open in Itinera and closed in
  `leastcostpath`.
- **Path Deviation Index.** `PDI_validation()` draws the area between the lines twice, the
  second time with the modelled path reversed, and returns the smaller value. If the
  reversed outline crosses itself, the value is too small. The test has an example
  (72 instead of 128).

## Renewing the results

Needs Docker. Run from this folder:

```bash
docker build -t itinera-rcompare .
docker run --rm -v "$PWD:/work" -w /work itinera-rcompare Rscript compare.R
```

This installs the current versions of the packages. If results change, find out why
before committing them, and update this page.

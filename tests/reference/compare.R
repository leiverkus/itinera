# Reference results of the R packages leastcostpath and movecost for Itinera.
# Reads dem.csv and writes costs.csv, paths.csv, metrics.csv and versions.txt.
# See README.md for how to run it.

suppressPackageStartupMessages({
  library(leastcostpath); library(movecost); library(terra); library(sf)
})

CELL <- 25
CRS <- "EPSG:32637"
z <- as.matrix(read.csv("dem.csv", header = FALSE))
nr <- nrow(z); nc <- ncol(z)
dem <- rast(z, extent = ext(0, nc * CELL, 0, nr * CELL), crs = CRS)

# Cells as (row, col), counted from 0 as in Itinera.
point <- function(row, col) {
  st_as_sf(data.frame(x = (col + 0.5) * CELL, y = (nr - row - 0.5) * CELL),
           coords = c("x", "y"), crs = CRS)
}
node <- function(row, col) row * nc + col          # Itinera's number, from 0
A <- c(3, 2); B <- c(26, 37)
pA <- point(A[1], A[2]); pB <- point(B[1], B[2])

# Costs from A to every third cell in both directions.
tr <- rep(seq(0, nr - 1, 3), each = length(seq(0, nc - 1, 3)))
tc <- rep(seq(0, nc - 1, 3), times = length(seq(0, nr - 1, 3)))
costs <- data.frame(node = node(tr, tc))
paths <- list()
sample_cells <- function(r) values(r, mat = FALSE)[costs$node + 1]
add_path <- function(name, line) {
  xy <- st_coordinates(line)[, 1:2]
  nodes <- node(round(nr - xy[, 2] / CELL - 0.5), round(xy[, 1] / CELL - 0.5))
  paths[[name]] <<- paste(nodes, collapse = " ")
}

# --- leastcostpath ----------------------------------------------------------
lcp_run <- function(name, fn, nb, ...) {
  cs <- suppressMessages(create_slope_cs(dem, cost_function = fn, neighbours = nb, ...))
  name <- paste("leastcostpath", name, nb, sep = "/")
  costs[[name]] <<- sample_cells(create_accum_cost(cs, pA))
  add_path(paste0(name, "/AB"), create_lcp(cs, pA, pB))
  add_path(paste0(name, "/BA"), create_lcp(cs, pB, pA))
}
for (nb in c(4, 8, 16)) {
  lcp_run("tobler", "tobler", nb)
  lcp_run("tobler offpath", "tobler offpath", nb)
  lcp_run("herzog", "herzog", nb)
  lcp_run("llobera-sluckin", "llobera-sluckin", nb)
  lcp_run("wheeled transport", "wheeled transport", nb, crit_slope = 12)
}
# These two take the absolute slope in leastcostpath 2.0.13.
lcp_run("irmischer-clarke male", "irmischer-clarke male", 8)
lcp_run("minetti", "minetti", 8)
# A step of exactly max_slope is closed here and open in Itinera. No step has 19.9 %.
lcp_run("tobler max_slope 19.9", "tobler", 8, max_slope = 19.9)

# --- movecost ---------------------------------------------------------------
mc_run <- function(funct, nb, name = funct, ...) {
  s <- suppressMessages(mc_surface(dem, funct = funct, move = nb, ...))
  name <- paste("movecost", name, nb, sep = "/")
  # Time in minutes instead of hours keeps more digits.
  costs[[name]] <<- sample_cells(mc_accum(s, pA, time = "m")$accum)
  p <- mc_paths(s, pA, pB, return.base = TRUE)
  add_path(paste0(name, "/AB"), p$paths)
  add_path(paste0(name, "/BA"), p$paths.back)
  s
}
for (nb in c(4, 8, 16)) {
  for (f in c("t", "tofp", "icmonp", "m", "hrz", "ls")) s <- mc_run(f, nb)
  s <- mc_run("wcs", nb, sl.crit = 12)
}
s <- mc_run("pcf", 8, W = 70, L = 10, V = 1.2)

# A corridor of movements from A to B.
s <- suppressMessages(mc_surface(dem, funct = "t", move = 8))
costs[["movecost/corridor through/8"]] <-
  sample_cells(mc_corridor(s, pA, pB, method = "through", time = "m")$corridor)

# --- comparing two lines ----------------------------------------------------
line <- function(...) st_sf(geometry = st_sfc(st_linestring(rbind(...)), crs = CRS))
model <- line(c(0, 0), c(300, 160), c(700, 120), c(1000, 0))
known <- line(c(0, 0), c(400, -60), c(1000, 0))
d <- c(50, 100, 150)
# PDI_validation() of leastcostpath 2.0.13 also draws the area with the model reversed
# and returns the smaller one, which is too small if the reversed outline crosses
# itself. It does not for these two lines.
model2 <- line(c(0, 0), c(500, 100), c(1000, 0))
known2 <- line(c(0, 0), c(500, -300), c(1000, 0))
metrics <- rbind(
  data.frame(metric = "pdi", distance = NA, value = PDI_validation(model2, known2)$pdi),
  data.frame(metric = "buffer", distance = d,
             value = buffer_validation(model, known, d)$similarity))

write.csv(format(costs, digits = 12, trim = TRUE), "costs.csv",
          row.names = FALSE, quote = FALSE)
write.csv(data.frame(run = names(paths), nodes = unlist(paths)), "paths.csv",
          row.names = FALSE, quote = FALSE)
write.csv(format(metrics, digits = 12, trim = TRUE), "metrics.csv",
          row.names = FALSE, quote = FALSE)
writeLines(c(R.version.string, sapply(
  c("leastcostpath", "movecost", "terra", "sf", "igraph"),
  function(p) paste(p, packageVersion(p)))), "versions.txt")

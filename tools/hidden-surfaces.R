# Draws the figure in docs/hidden-surfaces.md: one small window of two
# superposed strands at each step geom_backbone() takes to paint them.
#   Rscript tools/hidden-surfaces.R <out dir>
devtools::load_all(quiet = TRUE)
library(ggplot2)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ex <- function(f) system.file("extdata", f, package = "ggprotein3d")

# p53's DNA-binding domain twice: the crystal's chain A and the AlphaFold
# model laid on it, as in docs/mapping.md
tup <- read_structure(ex("1TUP.cif.gz"))
af <- read_structure(ex("AF-P04637-F1.cif.gz"))
plot <- ggprotein(list(`1TUP` = tup, AlphaFold = superpose(af, tup)), view = protein_view(chains = "A")) +
  geom_backbone(aes(colour = structure), data = ~ subset(.x, chain == "A" & residue %in% 94:292)) +
  scale_colour_manual(values = c(`1TUP` = "#5b9bd5", AlphaFold = "#e69f00"))
d <- layer_data(plot, 1)
d <- d[order(d$piece), ]

# The scene as a figure 2 mm to the angstrom would build it, and the image
# that figure's 0.1 mm pixels make of it. The strands and tube are wider than
# geom_backbone()'s defaults, so that the two strands cross inside the window
mm <- 2
sampling <- 0.1
d$ra <- d$rb <- 0.3
scene <- cartoon_scene(d, 1.4, 0.25, outline = 0.2 / mm, crease = 0.1 / mm, strips = 6)
plane <- polygon_planes(scene$len, scene$x, scene$y, scene$z)
p <- c(list(len = scene$len, x = scene$x, y = scene$y), plane,
  list(surface = cumsum(c(TRUE, diff(d$piece) != 1))[scene$row], along = d$piece[scene$row]))
h <- sampling / mm
shown <- visible_order(p, h, scene$first, scene$then, reach = 30)

# each polygon's color: its structure's, darker where it turns from the light
fill <- mix_colour(d$colour[scene$row], "black", 0.5 * (1 - scene$bright))
fill[scene$ink == 2] <- mix_colour(fill[scene$ink == 2], "grey15", 0.55)
fill[scene$ink == 1] <- "grey15"

# the window: 4 angstroms of the sheet, where a strand of the model passes
# through the crystal's
window <- list(x = c(-2.2, 1.8), y = c(-3.3, 0.7))

polygons <- function(len, x, y, col, border = NULL, lwd = 0.5) {
  grid::polygonGrob(x, y, id.lengths = len, default.units = "native",
    gp = grid::gpar(fill = col, col = border %||% col, lwd = lwd, linejoin = "round"))
}
# the polygons of a list that reach into the window
inside <- function(len, x, y) {
  id <- rep(seq_along(len), len)
  hit <- tapply(x, id, max) >= window$x[1] & tapply(x, id, min) <= window$x[2] &
    tapply(y, id, max) >= window$y[1] & tapply(y, id, min) <= window$y[2]
  which(hit)
}
panel_of <- function(k) {
  all <- list(len = k$len, x = k$x, y = k$y)
  keep <- inside(k$len, k$x, k$y)
  q <- take_polygons(all, keep)
  polygons(q$len, q$x, q$y, k$col[keep], k$border, k$lwd %||% 0.5)
}

# A: every polygon, painted in order of its middle's depth
by_depth <- order(pmin(pmax(p$z0 + p$gx * p$xm + p$gy * p$ym, p$zmin), p$zmax))
sorted <- take_polygons(p, by_depth)
a <- panel_of(c(sorted, list(col = fill[by_depth])))

# B: the image, each pixel in the color of the polygon nearest the viewer at
# its centre
x0 <- min(p$x) - h
y0 <- min(p$y) - h
s <- sort_samples(raster_samples(p, h, x0, y0))
top <- which(s$first)
px <- (s$col[top] + 0.5) * h + x0
py <- (s$row[top] + 0.5) * h + y0
seen <- px > window$x[1] - h & px < window$x[2] + h & py > window$y[1] - h & py < window$y[2] + h
b <- grid::rectGrob(px[seen], py[seen], width = h, height = h, default.units = "native",
  gp = grid::gpar(fill = fill[s$prim[top][seen]], col = NA))

# C: the polygons that show, cut where two pass through each other, with
# their edges drawn; D: the same as geom_backbone() paints them
c_panel <- panel_of(c(shown, list(col = fill[shown$from], border = "white", lwd = 0.35)))
d_panel <- panel_of(c(shown, list(col = fill[shown$from])))

titles <- c(
  "A  sorted by depth alone",
  sprintf("B  the ray-cast image, %.1f mm pixels", sampling),
  "C  what shows, cut where two meet",
  "D  painted in the image's order"
)
side <- 2.3
grDevices::png(file.path(out, "hidden-surfaces.png"), width = 4 * side + 0.5, height = side + 0.45,
  units = "in", res = 220, bg = "white")
grid::grid.newpage()
grobs <- list(a, b, c_panel, d_panel)
for (k in 1:4) {
  grid::pushViewport(grid::viewport(
    x = grid::unit(0.1 + (k - 1) * (side + 0.1), "in"), y = grid::unit(0.05, "in"),
    width = grid::unit(side, "in"), height = grid::unit(side, "in"), just = c("left", "bottom"),
    xscale = window$x, yscale = window$y, clip = "on"))
  grid::grid.draw(grobs[[k]])
  grid::popViewport()
  grid::grid.text(titles[k], x = grid::unit(0.1 + (k - 1) * (side + 0.1), "in"),
    y = grid::unit(side + 0.22, "in"), just = "left", gp = grid::gpar(fontsize = 9.5))
}
invisible(grDevices::dev.off())
parts <- shown$from %in% shown$from[duplicated(shown$from)]
message(sprintf("the scene: %d polygons, sampled at %d pixels; %d painted, %d of them parts of a cut polygon",
  length(p$len), length(s$prim), length(shown$len), sum(parts)))

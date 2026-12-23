# Fixtures for the tests of what a scene's polygons show

# Which of the points lie in polygon `i` of a scene, whose vertices start at
# `start`
inside_polygon <- function(p, start, i, px, py) {
  v <- start[i] + seq_len(p$len[i]) - 1
  x <- p$x[v]
  y <- p$y[v]
  near <- which(px >= min(x) - 1e-9 & px <= max(x) + 1e-9 & py >= min(y) - 1e-9 & py <= max(y) + 1e-9)
  if (!length(near)) return(near)
  nxt <- c(2:length(v), 1)
  # inside a convex polygon: on one side of every edge
  side <- outer(px[near], x, "-") * rep(y[nxt] - y, each = length(near)) -
    outer(py[near], y, "-") * rep(x[nxt] - x, each = length(near))
  near[rowSums(side <= 1e-9) == length(v) | rowSums(side >= -1e-9) == length(v)]
}

# Which polygon of a painted list shows at each point: the last one painted
# that holds it, NA where none does
shows_at <- function(shown, px, py) {
  start <- polygon_starts(shown$len)
  top <- rep(NA_integer_, length(px))
  for (i in seq_along(shown$len)) top[inside_polygon(shown, start, i, px, py)] <- i
  top
}

# The polygon of a scene nearest the viewer at each point
nearest_at <- function(p, px, py) {
  start <- polygon_starts(p$len)
  best <- rep(NA_integer_, length(px))
  depth <- rep(-Inf, length(px))
  for (i in seq_along(p$len)) {
    k <- inside_polygon(p, start, i, px, py)
    z <- p$z0[i] + p$gx[i] * px[k] + p$gy[i] * py[k]
    if (!is.null(p$ball) && !is.na(p$ball[i])) {
      z <- z + sqrt(pmax(p$ball[i]^2 - (px[k] - p$xm[i])^2 - (py[k] - p$ym[i])^2, 0))
    }
    nearer <- z > depth[k]
    best[k[nearer]] <- i
    depth[k[nearer]] <- z[nearer]
  }
  best
}

# Painted in order, the polygons show what a ray cast from each point sees
expect_painted_as_seen <- function(p, shown, n = 4000, agree = 0.995) {
  set.seed(1)
  px <- stats::runif(n, min(p$x), max(p$x))
  py <- stats::runif(n, min(p$y), max(p$y))
  seen <- nearest_at(p, px, py)
  painted <- shown$from[shows_at(shown, px, py)]
  # but for a point within a hair of an edge
  expect_lt(mean(is.na(painted) != is.na(seen)), 1 - agree)
  expect_gt(mean(painted == seen, na.rm = TRUE), agree)
}

# A ggplot drawn on a device, which is when geom_backbone() builds its
# cartoon
drawn <- function(p) {
  grDevices::pdf(NULL, width = 7, height = 5)
  on.exit(grDevices::dev.off())
  grid::grid.force(ggplot2::ggplotGrob(p))
}

# The run a straight stretch of `n` residues along x makes, for run_pieces()
straight_run <- function(n, colour = "grey") {
  p <- cbind(3.3 * seq_len(n), 0, 0)
  list(p = p, run = data.frame(x = p[, 1], y = 0, depth = 0, colour = colour, seq = seq_len(n)))
}

# Pieces as cartoon_scene() takes them: StatBackbone's, with the tube's
# radius at each end
with_radius <- function(pieces, r = 0.3) {
  pieces$ra <- pieces$rb <- r
  if (is.null(pieces$rung)) pieces$rung <- FALSE
  if (is.null(pieces$linewidth)) pieces$linewidth <- NA
  if (is.null(pieces$alpha)) pieces$alpha <- NA
  if (is.null(pieces$cue)) pieces$cue <- 1
  pieces
}

# The grobs of a plot's cartoons, one a panel, from its grob drawn or not
cartoon_grobs <- function(g) {
  found <- list()
  walk <- function(g) {
    if (inherits(g, "backbone_cartoon")) found[[length(found) + 1]] <<- g
    # a gtable's grobs are its children once it is forced
    for (k in if (length(g$children)) g$children else g$grobs) walk(k)
  }
  walk(g)
  found
}

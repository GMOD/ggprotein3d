# Fixtures for the tests of what a scene's polygons show

# Which polygon of a painted list shows at each point: the last one painted
# that holds it, NA where none does
shows_at <- function(shown, px, py) {
  start <- polygon_starts(shown$len)
  top <- rep(NA_integer_, length(px))
  for (i in seq_along(shown$len)) {
    v <- start[i] + seq_len(shown$len[i]) - 1
    x <- shown$x[v]
    y <- shown$y[v]
    nxt <- c(2:length(v), 1)
    # inside a convex polygon: on one side of every edge
    side <- outer(px, x, "-") * rep(y[nxt] - y, each = length(px)) -
      outer(py, y, "-") * rep(x[nxt] - x, each = length(px))
    inside <- rowSums(side <= 1e-9) == length(v) | rowSums(side >= -1e-9) == length(v)
    top[inside] <- i
  }
  top
}

# The polygon of a scene nearest the viewer at each point
nearest_at <- function(p, px, py) {
  whole <- list(len = p$len, x = p$x, y = p$y)
  best <- rep(NA_integer_, length(px))
  depth <- rep(-Inf, length(px))
  for (i in seq_along(p$len)) {
    one <- take_polygons(whole, i)
    inside <- !is.na(shows_at(one, px, py))
    z <- p$z0[i] + p$gx[i] * px + p$gy[i] * py
    nearer <- inside & z > depth
    best[nearer] <- i
    depth[nearer] <- z[nearer]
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

# A flat scene of visibility's, with spheres after its polygons
with_spheres <- function(p, ...) {
  s <- rbind(...)
  s <- data.frame(x = s[, 1], y = s[, 2], depth = s[, 3], r = s[, 4], opaque = TRUE)
  n <- length(p$len)
  p <- c(p, list(opaque = rep(TRUE, n), ball = rep(NA_real_, n), fill = rep("grey", n),
    stroke = rep("grey", n), sphere = rep(NA_integer_, n), first = integer(), then = integer()))
  b <- sphere_surfaces(s, 1)
  b$surface <- b$surface + n
  Map(c, p, b[names(p)])
}

flat <- function(size, z0 = 0, gx = 0, gy = 0) {
  x <- c(0, size, size, 0)
  y <- c(0, 0, size, size)
  z <- z0 + gx * x + gy * y
  c(list(len = 4L, x = x, y = y), polygon_planes(4L, x, y, z), list(surface = 1, along = 0))
}

test_that("a polygon through a sphere is cut on the circle they meet in", {
  # a level sheet 0.6 above the middle of a sphere of radius 1: a circle of
  # radius 0.8
  p <- with_spheres(flat(4, z0 = 0.6), c(2, 2, 0, 1))
  cut <- cut_at_spheres(p)
  part <- is.na(cut$ball)
  expect_gt(sum(part), 4)
  # what is inside the sphere is gone, and the rest is all of it
  expect_equal(sum(abs(polygon_area(cut$len, cut$x, cut$y))[part]), 16 - pi * 0.8^2, tolerance = 0.005)
  id <- rep(seq_along(cut$len), cut$len)
  from <- sqrt((cut$x - 2)^2 + (cut$y - 2)^2)[part[id]]
  expect_gt(min(from), 0.8 - ROUND_WITHIN)
  # and is in front of the sphere, where it touches it
  expect_true(all(cut$side[part] %in% c(1L, NA)))
  expect_true(any(cut$side[part] %in% 1L))
  # a sheet that misses the sphere, or meets only its back, is left whole
  expect_length(cut_at_spheres(with_spheres(flat(4, z0 = 1.2), c(2, 2, 0, 1)))$len, 2)
  expect_length(cut_at_spheres(with_spheres(flat(4, z0 = -0.6), c(2, 2, 0, 1)))$len, 2)
})

test_that("a sheet at a slant shows up to its circle and behind the sphere's outline", {
  for (tilt in list(c(0.8, 0), c(-0.5, 1.5), c(0.1, 0.05))) {
    p <- with_spheres(flat(4, z0 = -2 * sum(tilt), gx = tilt[1], gy = tilt[2]), c(2, 2, 0.1, 1))
    cut <- cut_at_spheres(p)
    shown <- visible_order(cut, 0.05, cut$first, cut$then)
    set.seed(1)
    px <- runif(4000, 0.8, 3.2)
    py <- runif(4000, 0.8, 3.2)
    seen <- !is.na(p$ball[nearest_at(p, px, py)])
    painted <- !is.na(cut$ball[shown$from[shows_at(shown, px, py)]])
    expect_gt(mean(seen), 0.2)
    expect_gt(mean(painted == seen), 0.99)
  }
})

test_that("a sheet through two spheres that overlap is cut at both", {
  # circles of radius 0.8 about (1.5, 2) and (2.5, 2)
  p <- with_spheres(flat(4, z0 = 0.6), c(1.5, 2, 0, 1), c(2.5, 2, 0, 1))
  cut <- cut_at_spheres(p)
  part <- is.na(cut$ball)
  lens <- 2 * 0.8^2 * acos(0.5 / 0.8) - 0.5 * sqrt(4 * 0.8^2 - 1)
  expect_equal(sum(abs(polygon_area(cut$len, cut$x, cut$y))[part]), 16 - (2 * pi * 0.8^2 - lens), tolerance = 0.005)
  expect_true(all(cut$beside[part] %in% c(NA, which(!part))))
})

test_that("the pairs of a polygon cut at a sphere hold between its parts", {
  p <- with_spheres(flat(4, z0 = 0.6), c(2, 2, 0, 1))
  p$first <- 1L
  p$then <- 2L
  cut <- cut_at_spheres(p)
  expect_setequal(cut$first, which(is.na(cut$ball)))
  expect_equal(unique(cut$then), which(!is.na(cut$ball)))
})

test_that("a structure's spheres show where a ray cast of it sees them", {
  marks <- data.frame(chain = "B", residue = seq(98, 286, by = 7))
  p <- ggprotein(tup(), view = protein_view(turn = 30, tilt = 50)) +
    geom_backbone(smooth = 4, data = ~ subset(.x, chain == "B")) + geom_residue(data = marks, size = 5)
  g <- cartoon_grobs(drawn(p))[[1]]
  expect_equal(nrow(g$spheres), nrow(marks))
  mm <- 3
  # what is nearest, of a scene no sphere has cut
  scene <- panel_scene(g$cartoons, mm, g$spheres)
  shown <- scene_polygons(g$cartoons, mm, g$spheres)
  set.seed(1)
  k <- rep(seq_len(nrow(marks)), each = 100)
  r <- g$spheres$r[k] / mm * sqrt(runif(length(k)))
  a <- runif(length(k), 0, 2 * pi)
  px <- g$spheres$x[k] + r * cos(a)
  py <- g$spheres$y[k] + r * sin(a)
  seen <- scene$sphere[nearest_at(scene, px, py)]
  painted <- shown$sphere[shows_at(shown, px, py)]
  # some of each: spheres in sight, hidden, and hidden in part
  share <- tapply(!is.na(seen), k, mean)
  expect_true(any(share > 0.95) && any(share < 0.05) && any(share > 0.3 & share < 0.7))
  expect_gt(mean(ifelse(is.na(seen), 0, seen) == ifelse(is.na(painted), 0, painted)), 0.98)
})

test_that("the cartoon's grob draws its panel's spheres, whatever the coord and facets", {
  marks <- data.frame(residue = c(175, 248, 273), half = c("a", "b", "b"))
  p <- ggprotein(af()) + geom_backbone(smooth = 2, data = ~ subset(.x, residue %in% 94:292))
  with_marks <- p + geom_residue(data = marks)
  spheres_of <- function(p) vapply(cartoon_grobs(ggplot2::ggplotGrob(p)), function(g) NROW(g$spheres), 1L)
  expect_equal(spheres_of(p), 0)
  expect_equal(spheres_of(with_marks), 3)
  expect_equal(spheres_of(with_marks + ggplot2::facet_wrap(~half)), c(1, 2))
  expect_equal(spheres_of(suppressMessages(with_marks + ggplot2::coord_flip())), 3)
  expect_equal(spheres_of(suppressMessages(with_marks + ggplot2::coord_fixed(xlim = c(-10, 10)))), 3)
  # the layers' order does not matter, and each layer's spheres keep their shine
  g <- cartoon_grobs(ggplot2::ggplotGrob(ggprotein(af()) + geom_residue(data = marks[1, ], shine = 0) +
    geom_backbone(smooth = 2) + geom_residue(data = marks[2:3, ])))[[1]]
  expect_equal(g$spheres$shine, c(0, 0.6, 0.6))
  # on top, they are no part of it
  expect_equal(spheres_of(p + geom_residue(data = marks, on_top = TRUE)), 0)
  # and with no cartoon, or one of no residues, they draw themselves
  alone <- drawn(ggprotein(af()) + geom_residue(data = marks))
  expect_length(cartoon_grobs(alone), 0)
  circles <- function(g) sum(grepl("circle", grid::grid.ls(g, print = FALSE)$name))
  expect_gt(circles(alone), 0)
  expect_gt(circles(drawn(ggprotein(af()) + geom_backbone(data = ~ subset(.x, chain == "Z")) +
    geom_residue(data = marks))), 0)
})

test_that("a plot drawn twice from one build draws its spheres once", {
  p <- ggprotein(af()) + geom_backbone(smooth = 2) + geom_residue(data = data.frame(residue = 175))
  built <- ggplot2::ggplot_build(p)
  for (i in 1:2) {
    g <- cartoon_grobs(ggplot2::ggplot_gtable(built))
    expect_length(g, 1)
    expect_equal(nrow(g[[1]]$spheres), 1)
  }
})

test_that("a translucent cartoon shows the spheres behind it, and a translucent sphere the cartoon", {
  f <- straight_run(6)
  pieces <- with_radius(run_pieces(f$run, f$p, rep("C", 6), 4))
  cartoon <- function(a) list(list(pieces = transform(pieces, alpha = a), look = cartoon_look(tube_radius = 1.5)))
  ball <- function(opaque) data.frame(x = 10, y = 0, depth = -4, r = 2, opaque = opaque)
  expect_false(any(!is.na(scene_polygons(cartoon(1), 2, ball(TRUE))$sphere)))
  expect_true(any(!is.na(scene_polygons(cartoon(0.4), 2, ball(TRUE))$sphere)))
  # in front of it, and of glass
  near <- transform(ball(FALSE), depth = 4)
  expect_gt(length(scene_polygons(cartoon(1), 2, near)$len), length(scene_polygons(cartoon(1), 2, transform(near, opaque = TRUE))$len))
})

test_that("backbone layers are sorted by depth, and one drawn again lies over the first", {
  at <- function(depth, colour) {
    f <- straight_run(8, colour)
    pieces <- run_pieces(transform(f$run, depth = depth), sweep(f$p, 2, c(0, 0, depth), "+"), rep("C", 8), 4)
    list(pieces = with_radius(pieces), look = cartoon_look(shade = 0, fog = 0, outline = NA))
  }
  top <- function(...) {
    shown <- scene_polygons(list(...), 4)
    unique(shown$fill[shows_at(shown, seq(8, 20, by = 0.5), rep(0.02, 25))])
  }
  red <- "#FF0000FF"
  expect_equal(top(at(3, "red"), at(0, "blue")), red)
  expect_equal(top(at(0, "blue"), at(3, "red")), red)
  expect_equal(top(at(0, "blue"), at(0, "red")), red)
})

# A scene of polygons, each a matrix of its corners' x, y and z, and one
# sphere: how much of the sphere's disc shows what a ray cast does
sphere_agrees <- function(corners, sphere, opaque = TRUE, first = integer(), then = integer()) {
  len <- vapply(corners, nrow, 1L)
  v <- do.call(rbind, corners)
  p <- with_spheres(c(list(len = len, x = v[, 1], y = v[, 2]), polygon_planes(len, v[, 1], v[, 2], v[, 3]),
    list(surface = seq_along(len), along = rep(0, length(len)))), sphere)
  p$opaque[length(p$len)] <- opaque
  p$first <- first
  p$then <- then
  p$id <- seq_along(p$len)
  cut <- cut_at_spheres(p)
  shown <- visible_order(cut[setdiff(names(cut), c("first", "then", "id"))], 0.02, cut$first, cut$then)
  set.seed(1)
  # short of the outline, which is a polygon's of SPHERE_SIDES
  r <- 0.98 * sphere[4] * sqrt(runif(3000))
  a <- runif(3000, 0, 2 * pi)
  px <- sphere[1] + r * cos(a)
  py <- sphere[2] + r * sin(a)
  mean(cut$id[shown$from[shows_at(shown, px, py)]] == nearest_at(p, px, py))
}

test_that("a polygon's far end does not say which side of a sphere it is on", {
  steep <- cbind(c(1.45, -2.3, -0.89, 0.93), c(-0.27, 1.74, -0.38, -1.91), c(-2.81, 1.32, 3.02, 2.36))
  expect_gt(sphere_agrees(list(steep), c(-0.62, -0.3, 0.13, 0.31)), 0.98)
})

test_that("a sphere that is not opaque tints all that is inside and behind it", {
  # two halves of one slanted sheet, the first told to be painted before the other
  half <- function(y) cbind(c(-2, 2, 2, -2), y, c(-2, 2, 2, -2))
  expect_gt(sphere_agrees(list(half(c(0, 0, 2, 2)), half(c(-2, -2, 0, 0))), c(0, 0, 0, 1),
    opaque = FALSE, first = 1L, then = 2L), 0.98)
})

test_that("a polygon through many spheres is cut at each", {
  at <- expand.grid(x = seq(1.5, by = 2.5, length.out = 4), y = seq(1.5, by = 2.5, length.out = 4))
  p <- do.call(with_spheres, c(list(flat(11, z0 = 0.6)), lapply(seq_len(16), function(i) c(at$x[i], at$y[i], 0, 1))))
  cut <- cut_at_spheres(p)
  part <- is.na(cut$ball)
  expect_equal(sum(abs(polygon_area(cut$len, cut$x, cut$y))[part]), 121 - 16 * pi * 0.8^2, tolerance = 0.005)
})

test_that("spheres that meet are each painted where a ray cast sees them", {
  set.seed(3)
  n <- 60
  # crowded, of unlike sizes, some inside others
  s <- data.frame(x = runif(n, 0, 12), y = runif(n, 0, 12), depth = runif(n, 0, 6), r = runif(n, 0.8, 3.5),
    fill = "red", edge = "black", opaque = TRUE, shine = 0)
  mm <- 1.5
  cut <- cut_spheres(s, mm)
  expect_gt(length(cut$cut), 20)
  at <- expand.grid(x = seq(0.05, 12, by = 0.1), y = seq(0.05, 12, by = 0.1))
  reach <- function(i) (s$r[i] / mm)^2 - (at$x - s$x[i])^2 - (at$y - s$y[i])^2
  z <- vapply(seq_len(n), function(i) ifelse(reach(i) > 0, s$depth[i] + sqrt(pmax(reach(i), 0)), -Inf), at$x)
  nearest <- ifelse(apply(z, 1, max) > -Inf, max.col(z), 0)
  # painted in order of depth, the farthest first
  painted <- integer(nrow(at))
  start <- polygon_starts(cut$len)
  for (i in order(s$depth)) {
    inside <- if (i %in% cut$cut) {
      k <- which(cut$sphere == i)
      if (!length(k)) next
      v <- seq(start[k], length.out = cut$len[k])
      px <- cut$x[v]
      py <- cut$y[v]
      nxt <- c(seq_along(v)[-1], 1)
      Reduce(`&`, lapply(seq_along(v), function(e) {
        (px[nxt[e]] - px[e]) * (at$y - py[e]) - (py[nxt[e]] - py[e]) * (at$x - px[e]) >= 0
      }))
    } else {
      reach(i) > 0
    }
    painted[inside] <- i
  }
  # all but the pixels an edge runs through
  expect_lt(mean(painted != nearest), 0.01)
  # where painting each whole gets many wrong
  whole <- integer(nrow(at))
  for (i in order(s$depth)) whole[reach(i) > 0] <- i
  expect_gt(mean(whole != nearest), 0.05)
})

test_that("the cartoon's scene paints the farther of two spheres that meet first", {
  s <- data.frame(x = c(0, 1), y = 0, depth = c(1, 0), r = 1, fill = "red", edge = "black", opaque = TRUE, shine = 0.6)
  meets <- meeting_spheres(s, 1)
  expect_equal(c(meets$behind, meets$front), c(2, 1))
  far <- s
  far$x[2] <- 3
  expect_length(meeting_spheres(far, 1)$front, 0)
  # what is behind one that is not opaque shows through it
  s$opaque[2] <- FALSE
  expect_length(cut_spheres(s, 1)$cut, 0)
})

library(ggplot2)

# The polygons of a scene of one kind of ink, as a list to index
of_ink <- function(scene, ink) {
  start <- polygon_starts(scene$len)
  k <- which(scene$ink == ink)
  v <- sequence(scene$len[k], from = start[k])
  list(n = length(k), x = scene$x[v], y = scene$y[v], z = scene$z[v], row = scene$row[k])
}

test_that("a tube is the half of it turned to the viewer, in strips, with a fin down each side", {
  f <- straight_run(6)
  pieces <- with_radius(run_pieces(f$run, f$p, rep("C", 6), 4), 0.3)
  scene <- cartoon_scene(pieces, 1.4, 0.25, outline = 0.1, strips = 6)
  tube <- of_ink(scene, 0)
  # six strips a piece and a disc at each end, as wide on the page as the
  # tube, and nowhere behind its middle but the discs
  expect_equal(tube$n, nrow(pieces) * 6 + 2)
  expect_equal(range(tube$y), c(-0.3, 0.3))
  expect_equal(max(tube$z), 0.3)
  expect_gte(min(tube$z), -FIN_BEHIND - 1e-9)
  # the strips' outer edges are its outline, and the fins lie out from them
  lines <- of_ink(scene, 1)
  expect_equal(lines$n, nrow(pieces) * 2 + 2)
  expect_equal(range(lines$y), c(-0.4, 0.4))
  # each fin is painted before the strip it runs along
  expect_true(all(scene$ink[scene$first] == 1))
  expect_true(all(scene$ink[scene$then] == 0))
  # strips nearer the viewer are lit more than those turned to the side
  mid <- scene$bright[scene$ink == 0 & scene$row == 5]
  expect_gt(max(mid[3:4]), max(mid[c(1, 6)]))
  # with no outline, no fins
  expect_equal(of_ink(cartoon_scene(pieces, 1.4, 0.25, strips = 6), 1)$n, 0)
})

test_that("a tube seen end-on is the disc that rounds off its end", {
  n <- 6
  p <- cbind(0, 0, 3.3 * seq_len(n))
  run <- data.frame(x = 0, y = 0, depth = p[, 3], colour = "grey", seq = seq_len(n))
  scene <- cartoon_scene(with_radius(run_pieces(run, p, rep("C", n), 4), 0.3), 1.4, 0.25, outline = 0.1)
  # a disc of fourteen sides, drawn inside the tube's round
  tube <- of_ink(scene, 0)
  expect_equal(range(tube$x), c(-0.3, 0.3), tolerance = 0.03)
  expect_equal(range(tube$y), c(-0.3, 0.3), tolerance = 0.03)
  expect_lte(max(abs(tube$y)), 0.3)
  expect_equal(range(of_ink(scene, 1)$x), c(-0.4, 0.4), tolerance = 0.03)
})

test_that("a strand is a box that shows the faces turned to the viewer", {
  f <- straight_run(8)
  strand <- function(guide) {
    pieces <- with_radius(run_pieces(f$run, f$p, rep("E", 8), 4, guide = sweep(f$p, 2, guide, "+")))
    cartoon_scene(pieces, 1.4, 0.25, outline = 0.1, crease = 0.05)
  }
  # flat on the page: its upper face, which is four triangles a piece, the
  # arrowhead's last piece three, and a line down each long edge. Its sides
  # are edge-on and do not show, so there is no crease to draw
  flat <- strand(c(1.65, 2, 0))
  face <- of_ink(flat, 0)
  pieces <- 7 * 4
  expect_equal(face$n, pieces * 4 - 1)
  expect_equal(unique(flat$len[flat$ink == 0]), 3)
  expect_equal(range(face$z), c(0.25, 0.25))
  # as wide as the ribbon, and the arrowhead half as wide again
  body <- face$x < 20
  expect_equal(range(face$y[body]), c(-1.4, 1.4))
  expect_equal(range(face$y), c(-2.1, 2.1))
  expect_equal(of_ink(flat, 2)$n, 0)
  expect_gt(of_ink(flat, 1)$n, 2 * pieces)
  # tilted about its length, it shows a side as well, and the crease
  # between the two
  tilted <- strand(c(1.65, 2, 1))
  expect_equal(sort(unique(tilted$len[tilted$ink == 0])), c(3, 4))
  expect_gt(of_ink(tilted, 2)$n, pieces / 2)
  # seen from behind, its lower face
  expect_equal(range(of_ink(strand(c(1.65, -2, 0)), 0)$z), c(0.25, 0.25))
})

test_that("a helix swells from the tube's round into an oval as wide as the ribbon", {
  n <- 9
  bend <- seq_len(n) * 20 * pi / 180
  p <- cbind(10 * sin(bend), 0, 10 * cos(bend))
  run <- data.frame(x = p[, 1], y = 0, depth = p[, 3], colour = "grey", seq = seq_len(n))
  ss <- c("C", "C", "H", "H", "H", "H", "C", "C", "C")
  pieces <- with_radius(run_pieces(run, p, ss, 4), 0.3)
  scene <- cartoon_scene(pieces, 1.4, 0.25)
  wide <- function(piece) {
    k <- which(scene$ink == 0 & scene$row == piece & scene$len == 4)
    v <- sequence(scene$len[k], from = polygon_starts(scene$len)[k])
    diff(range(scene$y[v]))
  }
  # the ribbon lies across the page here; coil is as wide as the tube, and
  # the helix's middle as its ribbon
  expect_equal(wide(2), 0.6)
  expect_equal(wide(14), 2.8)
  expect_gt(wide(8), 0.6)
  expect_lt(wide(8), 2.8)
})

test_that("a round piece is cut shorter where the half that shows turns", {
  # an ideal helix across the page, whose ribbon passes edge-on twice a turn
  turn <- (1:14) * 100 * pi / 180
  p <- cbind(1.5 * (1:14), 2.3 * cos(turn), 2.3 * sin(turn))
  run <- data.frame(x = p[, 1], y = p[, 2], depth = p[, 3], colour = "grey", seq = 1:14)
  pieces <- with_radius(run_pieces(run, p, rep("H", 14), 4))
  scene <- cartoon_scene(pieces, 1.4, 0.25, strips = 6)
  parts <- table(scene$row[scene$ink == 0 & scene$len == 4]) / 6
  expect_gt(max(parts), 1)
  expect_lte(max(parts), ROUND_PARTS)
  # and a straight tube not at all
  f <- straight_run(6)
  straight <- cartoon_scene(with_radius(run_pieces(f$run, f$p, rep("C", 6), 4)), 1.4, 0.25, strips = 6)
  expect_true(all(table(straight$row[straight$ink == 0 & straight$len == 4]) == 6))
})

test_that("what is painted of a structure is what a ray cast of it sees", {
  b <- layer_data(ggprotein(tup(), view = protein_view(chains = "B", turn = 40, tilt = 10)) +
    geom_backbone(smooth = 4, data = ~ subset(.x, chain == "B")))
  b <- with_radius(b[order(b$piece), ])
  scene <- cartoon_scene(b, 1.4, 0.25, outline = 0.1, crease = 0.05, strips = 4)
  p <- c(list(len = scene$len, x = scene$x, y = scene$y),
    polygon_planes(scene$len, scene$x, scene$y, scene$z),
    list(surface = cumsum(c(TRUE, diff(b$piece) != 1))[scene$row], along = b$piece[scene$row]))
  shown <- visible_order(p, 0.05, scene$first, scene$then, reach = 12)
  # fewer polygons than the scene holds, the hidden ones left out
  expect_lt(length(shown$len), 0.9 * length(p$len))
  expect_painted_as_seen(p, shown, n = 1500, agree = 0.97)
})

test_that("the least of a cartoon still draws", {
  b <- layer_data(ggprotein(tup()) + geom_backbone())
  b$linewidth <- NA
  # one piece of each kind alone
  for (kind in c("C", "H", "E")) {
    one <- cartoon_polygons(b[b$kind == kind, ][1, ], 2)
    expect_gt(length(one$len), 0)
  }
  # a ribbon with no direction across it, two residues in a strand with no
  # carbonyls to go by: it lies across the page
  two <- data.frame(x = c(0, 3.3), y = 0, depth = 0, chain = "A", seq = 1:2, ss = "E", colour = "grey")
  pieces <- StatBackbone$compute_panel(two, NULL, smooth = 4)
  pieces$linewidth <- NA
  pieces$alpha <- NA
  flat <- cartoon_polygons(pieces, 2, outline = NA)
  expect_gt(length(flat$len), 0)
  expect_equal(max(abs(flat$y)), 1.5 * 1)
  # a tube of no width, and a ribbon of none
  expect_silent(drawn(ggprotein(tup()) + geom_backbone(linewidth = 0)))
  expect_silent(drawn(ggprotein(tup()) + geom_backbone(tube_radius = 0, ribbon_width = 0, strand_width = 0)))
  # an image of one pixel
  expect_gt(length(cartoon_polygons(b, 1, sampling = 500)$len), 0)
})

test_that("the cartoon lies where the coord puts it, flipped or not", {
  # the cartoon's corners on the panel, 0 to 1 each way
  on_panel <- function(p) {
    grDevices::pdf(NULL, width = 7, height = 5)
    on.exit(grDevices::dev.off())
    made <- grid::makeContent(layer_grob(p, 1)[[1]])$children[[1]]
    list(x = range(as.numeric(made$x)), y = range(as.numeric(made$y)))
  }
  p <- ggprotein(tup()) + geom_backbone()
  upright <- on_panel(p)
  expect_gte(upright$x[1], 0)
  expect_lte(upright$x[2], 1)
  expect_gt(diff(upright$x), 0.8)
  # coord_flip() draws the page's x up the panel and its y across
  flipped <- on_panel(suppressMessages(p + coord_flip()))
  expect_gte(min(flipped$x, flipped$y), 0)
  expect_lte(max(flipped$x, flipped$y), 1)
  expect_gt(diff(flipped$y), 0.8)
})

test_that("a cartoon drawn with alpha shows what is behind it", {
  b <- layer_data(ggprotein(tup(), view = protein_view(chains = "B")) +
    geom_backbone(smooth = 4, data = ~ subset(.x, chain == "B")))
  b <- b[order(b$piece), ]
  b$linewidth <- NA
  solid <- cartoon_polygons(b, 2)
  b$alpha <- 0.4
  glass <- cartoon_polygons(b, 2)
  # nothing is hidden behind it, and no polygon is stroked, which would
  # darken every edge
  expect_gt(length(glass$len), 1.1 * length(solid$len))
  expect_true(all(is.na(glass$stroke)))
  expect_false(anyNA(solid$stroke))
  expect_true(all(grDevices::col2rgb(glass$fill, alpha = TRUE)[4, ] == 102))
  # glass over part of the structure only
  b$alpha <- ifelse(b$kind == "E", NA, 0.4)
  mixed <- cartoon_polygons(b, 2)
  expect_gt(length(mixed$len), length(solid$len))
  expect_lt(length(mixed$len), length(glass$len))
})

test_that("a small panel's outline is whole", {
  # at 0.3 mm to the angstrom, a 0.1 mm pixel is as wide as the tube's radius
  b <- layer_data(ggprotein(tup(), view = protein_view(chains = "B")) +
    geom_backbone(smooth = 4, data = ~ subset(.x, chain == "B")))
  b$linewidth <- NA
  area <- function(p) sum(abs(polygon_area(p$len, p$x, p$y))[p$fill == "#262626FF" | p$fill == "#262626"])
  ink <- function(...) area(cartoon_polygons(b, 0.3, fog = 0, ...))
  expect_gt(ink(), 0.97 * ink(sampling = 0.01))
})

test_that("a strand's outline is drawn beside a tube of no width", {
  b <- layer_data(ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "B")))
  b$linewidth <- NA
  strand <- b[b$kind == "E", ]
  dark <- function(p) sum(grDevices::col2rgb(p$fill)[1, ] < 60)
  expect_gt(dark(cartoon_polygons(b, 2, tube_radius = 0, fog = 0)), dark(cartoon_polygons(strand, 2, fog = 0)) / 2)
})

test_that("a corner's disc does not show over the strand it rounds", {
  # a strand turned so its faces slope away steeply
  f <- straight_run(6)
  for (up in list(c(1.65, 2, 1.6), c(1.65, 1, 2), c(1.65, -2, 1))) {
    guide <- f$p + rep(up, each = 6)
    pieces <- with_radius(run_pieces(f$run, f$p, rep("E", 6), 4, guide = guide))
    scene <- cartoon_scene(pieces, 1.4, 0.25, outline = 0.1)
    p <- c(scene[c("len", "x", "y")], polygon_planes(scene$len, scene$x, scene$y, scene$z),
      list(surface = rep(1L, length(scene$len)), along = scene$row))
    shown <- visible_order(p, 0.02, scene$first, scene$then)
    disc <- scene$len == JOIN_SIDES & scene$ink == 1
    expect_gt(sum(disc), 0)
    # over the discs, the strand's faces show wherever they reach
    v <- sequence(scene$len[disc], from = polygon_starts(scene$len)[disc])
    spread <- rep(c(0.3, 0.6, 0.9), each = length(v))
    middle <- function(m) rep(m[disc], each = JOIN_SIDES)
    px <- middle(p$xm) + spread * (scene$x[v] - middle(p$xm))
    py <- middle(p$ym) + spread * (scene$y[v] - middle(p$ym))
    faces <- take_polygons(scene, which(scene$ink == 0))
    on_face <- !is.na(shows_at(faces, px, py))
    expect_false(any(disc[shown$from[shows_at(shown, px, py)[on_face]]]))
  }
})

test_that("a translucent strand has no discs at its corners, nor a coil where it meets one", {
  d <- ggplot2::layer_data(ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "B")))
  d$ra <- d$rb <- 0.2
  scene <- function(clear) {
    d$clear <- clear
    cartoon_scene(d, 1.35, 0.25, outline = 0.1, strips = 2)
  }
  joins <- function(s) sum(s$len == JOIN_SIDES & s$ink == 1)
  caps <- function(s) sum(s$len == CAP_SIDES & s$ink == 0)
  expect_gt(joins(scene(FALSE)), 0)
  expect_equal(joins(scene(TRUE)), 0)
  expect_equal(caps(scene(TRUE)), 2 * length(unique(cumsum(c(TRUE, diff(sort(d$piece)) != 1)))) -
    sum(d$kind[c(TRUE, diff(d$piece) != 1)] == "E") - sum(d$kind[c(diff(d$piece) != 1, TRUE)] == "E"))
})

test_that("a base's plate shows its face from above and only its sides edge-on", {
  hexagon <- cbind(1.4 * cos(seq(0, 5) * pi / 3), 1.4 * sin(seq(0, 5) * pi / 3), 0)
  plate <- function(ring, outline = 0) {
    d <- data.frame(kind = "B", piece = 1, ra = 0.2, rb = 0.2, clear = FALSE)
    d$ring <- list(ring)
    s <- new_scene()
    base_plates(s, d, 1L, outline)
    s$polygons()
  }
  above <- plate(hexagon)
  expect_equal(above$len, 6)
  expect_equal(polygon_area(above$len, above$x, above$y), 1.5 * sqrt(3) * 1.4^2)
  # turned over, it is the same plate
  expect_equal(plate(hexagon[6:1, ])$bright, above$bright)
  edge_on <- plate(hexagon[, c(1, 3, 2)])
  expect_true(all(edge_on$len == 4))
  tall <- diff(range(edge_on$y))
  expect_equal(tall, 2 * PLATE_HALF)
  # an outline down each of its edges
  expect_gte(sum(plate(hexagon, 0.1)$ink == 1), 6)
})

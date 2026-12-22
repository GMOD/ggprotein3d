# A scene of flat polygons, each a list of its corners' x and y and the
# plane its depth lies on: z0 + gx * x + gy * y
scene_of <- function(...) {
  polys <- list(...)
  len <- vapply(polys, function(p) length(p$x), 1L)
  x <- unlist(lapply(polys, `[[`, "x"))
  y <- unlist(lapply(polys, `[[`, "y"))
  plane <- function(f) vapply(polys, function(p) p[[f]] %||% 0, 0)
  id <- rep(seq_along(polys), len)
  z <- plane("z0")[id] + plane("gx")[id] * x + plane("gy")[id] * y
  c(list(len = len, x = x, y = y), polygon_planes(len, x, y, z),
    list(surface = seq_along(polys), along = rep(0, length(polys))))
}

square <- function(x0, y0, size, z0 = 0, gx = 0, gy = 0) {
  list(x = x0 + c(0, size, size, 0), y = y0 + c(0, 0, size, size), z0 = z0, gx = gx, gy = gy)
}

test_that("a polygon is painted after every one it hides, and a hidden one not at all", {
  p <- scene_of(square(0, 0, 4, z0 = 1), square(1, 1, 4, z0 = 3), square(2, 2, 4, z0 = 2),
    square(1.5, 1.5, 1, z0 = 0))
  shown <- visible_order(p, 0.05)
  # the fourth lies wholly under the first, and the rest are painted from
  # the back
  expect_equal(shown$from, c(1, 3, 2))
  expect_equal(shown$len, c(4L, 4L, 4L))
  expect_painted_as_seen(p, shown)
})

test_that("depth alone does not order polygons of different sizes, and the image does", {
  # a long sloping polygon whose middle is nearer than a small one that lies
  # over its far end
  long <- list(x = c(0, 10, 10, 0), y = c(0, 0, 1, 1), z0 = 0, gx = 1, gy = 0)
  small <- square(0.2, 0.2, 0.6, z0 = 2)
  p <- scene_of(long, small)
  expect_gt(p$z0[1] + p$gx[1] * p$xm[1], 2)
  shown <- visible_order(p, 0.05)
  expect_equal(shown$from, c(1, 2))
  expect_painted_as_seen(p, shown)
})

test_that("two polygons passing through each other are cut along the line they meet on", {
  # two squares over the same ground, tilted opposite ways about x = 2
  p <- scene_of(square(0, 0, 4, z0 = -2, gx = 1), square(0, 0, 4, z0 = 2, gx = -1))
  shown <- visible_order(p, 0.05)
  # each shows on the side it is nearer on, and its other half is hidden
  expect_setequal(shown$from, c(1, 2))
  expect_length(shown$len, 2)
  start <- polygon_starts(shown$len)
  for (i in 1:2) {
    x <- shown$x[start[i] + 0:(shown$len[i] - 1)]
    if (shown$from[i] == 1) expect_equal(range(x), c(2, 4)) else expect_equal(range(x), c(0, 2))
  }
  expect_painted_as_seen(p, shown)
  # crossing at a slant, and three at once
  p <- scene_of(square(0, 0, 4, z0 = -1, gx = 0.5, gy = 0.2), square(0, 0, 4, z0 = 1.5, gx = -0.4, gy = 0.1),
    square(1, 1, 4, z0 = 0.4, gy = -0.3))
  expect_painted_as_seen(p, visible_order(p, 0.04))
})

test_that("polygons of one surface are not cut where their planes cross by a hair", {
  # two pieces of one ribbon, a step apart, meeting at a shallow angle
  p <- scene_of(square(0, 0, 2, z0 = 0, gx = 0.01), square(1, 0, 2, z0 = 0.035, gx = -0.01))
  p$surface <- c(1, 1)
  p$along <- c(1, 2)
  expect_length(visible_order(p, 0.05)$len, 2)
  p$surface <- c(1, 2)
  expect_gt(length(visible_order(p, 0.05)$len), 2)
})

test_that("a pixel centre on an edge two polygons share belongs to one of them", {
  p <- scene_of(square(0, 0, 1), square(1, 0, 1), square(0, 1, 1), square(1, 1, 1))
  # pixel centres fall on the shared edges at this size
  s <- raster_samples(p, 0.1, -0.05, -0.05)
  expect_false(anyDuplicated(cbind(s$col, s$row)) > 0)
  expect_equal(length(s$prim), 400)
  expect_equal(as.vector(table(s$prim)), rep(100, 4))
})

test_that("a polygon too thin to hold a pixel's centre is still seen", {
  sliver <- list(x = c(0, 4, 4, 0), y = 0.512 + c(0, 0, 0.01, 0.01), z0 = 5)
  p <- scene_of(square(0, 0, 4), sliver)
  expect_true(2 %in% raster_samples(p, 0.1, 0, 0)$prim)
  expect_equal(visible_order(p, 0.1)$from, c(1, 2))
  # and so is a whole scene smaller than one pixel
  expect_equal(visible_order(scene_of(square(0, 0, 1)), 5)$from, 1)
})

test_that("the caller orders polygons the image cannot", {
  # side by side, with no pixel in common
  p <- scene_of(square(0, 0, 1, z0 = 0), square(1, 0, 1, z0 = 1))
  expect_equal(visible_order(p, 0.05)$from, c(1, 2))
  expect_equal(visible_order(p, 0.05, first = 2L, then = 1L)$from, c(2, 1))
})

test_that("three polygons each over the next are all painted", {
  # a ring no order satisfies: each slopes up along the edge it lies over
  # the next on
  a <- list(x = c(0, 3, 3, 0), y = c(0, 0, 1, 1), z0 = 0, gx = 1)
  b <- list(x = c(2, 3, 3, 2), y = c(0, 0, 3, 3), z0 = 0.5, gy = 1)
  c3 <- list(x = c(0, 3, 0), y = c(2.5, 2.5, 0.2), z0 = 4, gx = -0.2, gy = -1.2)
  shown <- visible_order(scene_of(a, b, c3), 0.05)
  expect_setequal(shown$from, 1:3)
})

test_that("a plane is fitted through a polygon's corners", {
  # a flat one exactly, and one seen edge-on at its mean depth
  x <- c(0, 2, 2, 0)
  y <- c(0, 0, 1, 1)
  plane <- polygon_planes(4L, x, y, 3 + 0.5 * x - 2 * y)
  expect_equal(c(plane$z0, plane$gx, plane$gy), c(3, 0.5, -2))
  expect_equal(c(plane$zmin, plane$zmax), c(1, 4))
  edge_on <- polygon_planes(4L, c(0, 1, 1, 0), c(0, 0, 0, 0), c(0, 0, 2, 2))
  expect_equal(c(edge_on$z0, edge_on$gx, edge_on$gy), c(1, 0, 0))
  expect_equal(polygon_area(c(4L, 3L), c(x, 0, 1, 0), c(y, 0, 0, 1)), c(2, 0.5))
})

test_that("a polygon that is not opaque hides nothing, and is painted over what shows through it", {
  # three squares, one over the next, the nearest and the farthest of glass
  p <- scene_of(square(0, 0, 4, z0 = 1), square(0.5, 0.5, 3, z0 = 2), square(1, 1, 2, z0 = 3))
  p$opaque <- c(FALSE, TRUE, FALSE)
  expect_equal(visible_order(p, 0.05)$from, c(1, 2, 3))
  # under an opaque square nothing shows, glass or not; under glass, all does
  p$opaque <- c(FALSE, FALSE, TRUE)
  p$x[1:4] <- c(1.2, 1.8, 1.8, 1.2)
  p$y[1:4] <- c(1.2, 1.2, 1.8, 1.8)
  expect_equal(visible_order(p, 0.05)$from, c(2, 3))
  p$opaque <- c(TRUE, FALSE, FALSE)
  expect_equal(visible_order(p, 0.05)$from, c(1, 2, 3))
  # two sheets of glass through each other are cut where they meet, as
  # opaque ones are, and each part painted in order of depth
  p <- scene_of(square(0, 0, 4, z0 = -2, gx = 1), square(0, 0, 4, z0 = 2, gx = -1))
  p$opaque <- c(FALSE, FALSE)
  shown <- visible_order(p, 0.05)
  expect_length(shown$len, 4)
  near <- function(k) {
    v <- polygon_starts(shown$len)[k] + 0:(shown$len[k] - 1)
    x <- mean(shown$x[v])
    if (shown$from[k] == 1) x - 2 else 2 - x
  }
  # of the two parts either side of the cut, the farther is painted first
  depth <- vapply(seq_along(shown$len), near, 0)
  left <- vapply(seq_along(shown$len), function(k) mean(shown$x[polygon_starts(shown$len)[k] + 0:2]) < 2, NA)
  expect_true(all(diff(depth[left]) > 0))
  expect_true(all(diff(depth[!left]) > 0))
})

test_that("a ring of polygons puts none outside it out of place", {
  # three that each hide the next, then a plain run of nine from the third
  before <- c(1, 2, 3, 3:11)
  after <- c(2, 3, 1, 4:12)
  pixels <- c(9, 1, 9, rep(5, 9))
  left <- ring_breaks(rep(0, 12), before, after, pixels)
  # the pair that matters least
  expect_equal(left, 2)
  key <- paint_keys(rep(0, 12), before[-left], after[-left])
  expect_true(all(key[before[-left]] < key[after[-left]]))
  # and pairs in no ring are all kept, however long their run
  before <- 1:999
  expect_length(ring_breaks(-(1:1000), before, before + 1, rep(1, 999)), 0)
  expect_true(all(diff(paint_keys(-(1:1000), before, before + 1)) > 0))
})

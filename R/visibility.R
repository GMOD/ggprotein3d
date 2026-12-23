# Which of a scene's polygons show, and the order to paint them in.
#
# A page has no depth buffer: of the polygons that cover a point, the one
# painted last shows. Sorting whole polygons by depth paints most of a scene
# correctly. It fails for two ribbons that pass through each other, where
# each shows in part, on its side of the line they meet on.
#
# visible_order() ray-casts the scene into a coarse image first, and reads
# from it which polygon is nearest at each pixel, after the occlusion graph
# of Eisemann, Paris and Durand (2009), "A visibility algorithm for
# converting 3D meshes into editable 2D vector graphics":
# - a polygon that is nearest at no pixel is hidden, and is left out
# - a polygon nearest at a pixel is painted after every other polygon that
#   covers the pixel
# - a polygon that is not opaque hides nothing, and is painted after
#   whatever shows through it
# - two polygons, each nearest at a pixel the other covers, pass through
#   each other. Each is cut along the line they meet on, which is straight
#   because both are flat
# The polygons painted are the scene's own, so their edges are exact at any
# size. The image decides their order and where to cut.
#
# Polygons are convex and flat, and are held in long form: `len` vertices
# each, in `x` and `y`, the page's; the depth of polygon i at a point is
# z0[i] + gx[i] * x + gy[i] * y, toward the viewer.
#
# A sphere is one item among them, painted whole: its outline on the page is
# the polygon, and `ball` its radius, NA for a flat polygon. Its depth at each
# pixel is the sphere's own. Nothing is cut along a sphere here: cut_at_spheres()
# has cut the polygons that pass through one already.

polygon_starts <- function(len) cumsum(c(1L, len[-length(len)]))

# The vertex after each, round its own polygon
next_vertex <- function(len) {
  start <- polygon_starts(len)
  nxt <- seq_len(sum(len)) + 1L
  nxt[start + len - 1L] <- start
  nxt
}

# The sum of `v` over each polygon's vertices, which lie together in the
# order of the polygons: the running total at each one's last vertex, less
# that at the one before's
sum_by <- function(v, len) {
  total <- cumsum(v)[cumsum(len)]
  total - c(0, total[-length(total)])
}

# Each polygon's area on the page, above 0 where its vertices run
# anticlockwise
polygon_area <- function(len, x, y) {
  nxt <- next_vertex(len)
  sum_by(x * y[nxt] - x[nxt] * y, len) / 2
}

# The plane through each polygon's vertices, by least squares, since the four
# corners of a piece of twisting ribbon are not quite flat. One seen edge-on
# has no slope to fit and takes its mean depth.
polygon_planes <- function(len, x, y, z) {
  n <- length(len)
  id <- rep.int(seq_len(n), len)
  xm <- sum_by(x, len) / len
  ym <- sum_by(y, len) / len
  zm <- sum_by(z, len) / len
  dx <- x - xm[id]
  dy <- y - ym[id]
  dz <- z - zm[id]
  sxx <- sum_by(dx * dx, len)
  sxy <- sum_by(dx * dy, len)
  syy <- sum_by(dy * dy, len)
  sxz <- sum_by(dx * dz, len)
  syz <- sum_by(dy * dz, len)
  det <- sxx * syy - sxy^2
  flat <- det > 1e-9 * (sxx + syy)^2 & det > 0
  gx <- ifelse(flat, (sxz * syy - syz * sxy) / det, 0)
  gy <- ifelse(flat, (syz * sxx - sxz * sxy) / det, 0)
  # its farthest and nearest corners, the first and last of its own in
  # order of depth
  o <- order(id, z)
  ends <- cumsum(len)
  list(
    z0 = zm - gx * xm - gy * ym, gx = gx, gy = gy, xm = xm, ym = ym,
    zmin = z[o][ends - len + 1L], zmax = z[o][ends]
  )
}

# How far from a sphere's surface a polygon known to be on one side of it is
# kept, more than SAME_DEPTH
BESIDE <- 1e-4

# The pixels each polygon covers, in an image whose pixels are `h` wide and
# whose pixel (0, 0) has its corner at (x0, y0): one row for every pixel
# centre inside a polygon, with the polygon's depth there. A centre on an
# edge two polygons share belongs to one of them, by the same rule on both
# sides: a polygon owns its lower and left edges and not its upper and right
# ones. A polygon too thin to hold any centre takes the pixel its middle
# falls in, so that none goes unseen.
raster_samples <- function(p, h, x0, y0) {
  n <- length(p$len)
  id <- rep.int(seq_len(n), p$len)
  u <- (p$x - x0) / h - 0.5
  v <- (p$y - y0) / h - 0.5
  nxt <- next_vertex(p$len)
  # each edge from its lower end to its upper, so the two polygons either
  # side of it cross a row at the same place to the last bit
  down <- v[nxt] < v
  lo <- seq_along(u)
  hi <- nxt
  lo[down] <- nxt[down]
  hi[down] <- which(down)
  ulo <- u[lo]
  vlo <- v[lo]
  uhi <- u[hi]
  vhi <- v[hi]
  r0 <- ceiling(vlo)
  rows <- pmax(ceiling(vhi) - r0, 0)
  e <- rep.int(seq_along(u), rows)
  row <- sequence(rows, from = r0)
  at <- ulo[e] + (row - vlo[e]) * (uhi[e] - ulo[e]) / (vhi[e] - vlo[e])
  poly <- id[e]
  # a row crosses a polygon's outline an even number of times: in, then out
  o <- order(poly, row, at, method = "radix")
  k <- seq.int(1L, by = 2L, length.out = length(o) %/% 2L)
  left <- at[o[k]]
  right <- at[o[k + 1L]]
  c0 <- ceiling(left)
  cols <- pmax(ceiling(right) - c0, 0)
  s <- rep.int(k, cols)
  col <- sequence(cols, from = c0)
  prim <- poly[o[s]]
  row <- row[o[s]]
  # and its middle's pixel, for a polygon that holds no centre
  lone <- which(tabulate(prim, n) == 0L)
  if (length(lone)) {
    prim <- c(prim, lone)
    col <- c(col, round((p$xm[lone] - x0) / h - 0.5))
    row <- c(row, round((p$ym[lone] - y0) / h - 0.5))
  }
  z <- p$z0[prim] + p$gx[prim] * ((col + 0.5) * h + x0) + p$gy[prim] * ((row + 0.5) * h + y0)
  # a steep polygon's plane, read off its own middle, stays within its depths
  z <- pmin(pmax(z, p$zmin[prim]), p$zmax[prim])
  # how far short of a sphere's outline each sample is, squared, below 0 past it
  within <- function(k, i) {
    p$ball[i]^2 - ((col[k] + 0.5) * h + x0 - p$xm[i])^2 - ((row[k] + 0.5) * h + y0 - p$ym[i])^2
  }
  if (!is.null(p$ball)) {
    k <- which(!is.na(p$ball[prim]))
    i <- prim[k]
    z[k] <- p$z0[i] + sqrt(pmax(within(k, i), 0))
  }
  # what is known to be in front of a sphere, or behind it, is so at every
  # pixel the two share
  if (!is.null(p$beside)) {
    k <- which(!is.na(p$beside[prim]))
    i <- p$beside[prim[k]]
    deep <- within(k, i)
    k <- k[deep > 0]
    i <- i[deep > 0]
    surface <- p$z0[i] + sqrt(deep[deep > 0])
    z[k] <- ifelse(p$side[prim[k]] > 0, pmax(z[k], surface + BESIDE), pmin(z[k], surface - BESIDE))
  }
  list(prim = prim, col = col, row = row, z = z)
}

# The samples in pixel order, nearest first within a pixel
sort_samples <- function(s) {
  width <- diff(range(s$col)) + 1
  pix <- (s$row - min(s$row)) * width + (s$col - min(s$col))
  o <- order(pix, -s$z, method = "radix")
  pix <- pix[o]
  first <- c(TRUE, pix[-1] != pix[-length(pix)])
  top <- which(first)
  list(
    prim = s$prim[o], col = s$col[o], row = s$row[o], z = s$z[o],
    first = first, top = top[cumsum(first)]
  )
}

# A polygon within this much of the nearest at a pixel shows there too: the
# pieces of one surface meet edge to edge, and neither hides the other
SHOWS_WITHIN <- 0.02
# and two this close at a pixel are not told apart there
SAME_DEPTH <- 1e-7

# Which samples hide which, for occlusions() to name the polygons of. A cut
# renames samples and moves none, so this is worked out once.
#
# At each pixel the nearest opaque polygon, the wall, hides everything behind
# it, and is painted after each polygon it hides there. A polygon that is not
# `opaque` hides nothing: it and everything down to the wall show, and each of
# them is painted after the one next behind it.
image_walls <- function(s, opaque) {
  rows <- seq_along(s$prim)
  last <- c(which(s$first)[-1] - 1L, length(rows))[cumsum(s$first)]
  wall <- rows
  wall[!opaque[s$prim]] <- length(rows) + 1L
  wall <- rev(cummin(rev(wall)))[s$top]
  walled <- wall <= last
  gap <- rep(-Inf, length(rows))
  gap[walled] <- s$z[wall[walled]] - s$z[walled]
  hidden <- which(walled & rows > wall & gap > SAME_DEPTH)
  end <- last
  end[walled] <- wall[walled]
  over <- which(rows < end)
  list(
    seen = which(gap <= SHOWS_WITHIN), hidden = hidden, by = wall[hidden],
    over = over[s$z[over] - s$z[over + 1L] > SAME_DEPTH]
  )
}

# What the image says of `n` polygons: which show, and for each pair where
# one must be painted before the other at some pixel, how many pixels it
# must at. `before` is painted before `after`.
occlusions <- function(s, n, walls) {
  shows <- logical(n)
  shows[s$prim[walls$seen]] <- TRUE
  behind <- c(s$prim[walls$hidden], s$prim[walls$over + 1L])
  front <- c(s$prim[walls$by], s$prim[walls$over])
  k <- behind != front & shows[behind]
  key <- sort((behind[k] - 1) * n + (front[k] - 1), method = "radix")
  if (!length(key)) {
    return(list(shows = shows, before = integer(), after = integer(), pixels = integer()))
  }
  r <- rle(key)
  list(
    shows = shows, before = as.integer(r$values %/% n) + 1L,
    after = as.integer(r$values %% n) + 1L, pixels = r$lengths
  )
}

# The polygons either side of a line, a x + b y + c = 0 for each: those of
# its vertices on the `keep` side, and the points its edges cross the line at
clip_polygons <- function(len, x, y, a, b, c, positive) {
  n <- length(len)
  id <- rep.int(seq_len(n), len)
  nxt <- next_vertex(len)
  s <- a[id] * x + b[id] * y + c[id]
  keep <- if (positive) s >= 0 else s < 0
  crosses <- keep != keep[nxt]
  t <- ifelse(crosses, s / (s - s[nxt]), 0)
  sel <- which(rbind(keep, crosses))
  list(
    len = tabulate(rep(id, each = 2)[sel], n),
    x = rbind(x, x + t * (x[nxt] - x))[sel],
    y = rbind(y, y + t * (y[nxt] - y))[sel]
  )
}

# The polygons `i` of a scene, as a scene of their own vertices
take_polygons <- function(p, i) {
  start <- polygon_starts(p$len)
  v <- sequence(p$len[i], from = start[i])
  list(len = p$len[i], x = p$x[v], y = p$y[v])
}

# The pairs `first`, `then` of `n0` polygons, between every part of each:
# `from` is the polygon each part is of
part_pairs <- function(from, n0, first, then) {
  parts <- tabulate(from, n0)
  part <- integer(n0)
  part[from] <- seq_along(from)
  whole <- parts[first] == 1 & parts[then] == 1
  i <- part[first[whole]]
  j <- part[then[whole]]
  if (!all(whole)) {
    by_from <- split(seq_along(from), factor(from, levels = seq_len(n0)))
    cut <- which(!whole)
    i <- c(i, unlist(lapply(cut, function(k) rep(by_from[[first[k]]], times = parts[then[k]]))))
    j <- c(j, unlist(lapply(cut, function(k) rep(by_from[[then[k]]], each = parts[first[k]]))))
  }
  list(first = i, then = j)
}

# Two polygons that pass through each other are cut where they meet if each
# hides the other at this many pixels or more. One pixel is within the
# image's sampling error, and of such a pair the polygon hidden at more
# pixels is painted first
CUT_PIXELS <- 2
# The cut polygons are compared again up to this many times, since a polygon
# cut along one line may still cross another polygon
CUT_ROUNDS <- 4

# Polygons of one surface a few pieces apart are not cut: they meet edge to
# edge, and the planes fitted to two of them cross only by a hair
SAME_SURFACE_REACH <- 30

#' The polygons of a scene that show, in the order to paint them
#'
#' @param p Polygons in long form: `len`, `x`, `y`, and for each polygon the
#'   plane `z0`, `gx`, `gy` with its `xm`, `ym`, `zmin`, `zmax`; `surface`,
#'   the surface each is a piece of, and `along`, how far along it; and
#'   optionally `opaque`, FALSE for a polygon that shows what is behind it, and
#'   `ball`, the radius of a sphere, whose middle is `xm`, `ym`, `z0`, and
#'   `beside` and `side`, as cut_at_spheres() gives them.
#' @param h Width of the image's pixels, in the polygons' units.
#' @param first,then Polygon `first[k]` is painted before `then[k]`: pairs
#'   that share an edge without overlapping, which the image cannot order.
#' @param reach Two polygons of one surface are cut only where they are
#'   farther than this apart `along` it.
#' @return `len`, `x`, `y` of the polygons to paint, in order, and `from`,
#'   the polygon of `p` each is, or is a part of.
#' @noRd
visible_order <- function(p, h, first = integer(), then = integer(), reach = SAME_SURFACE_REACH) {
  n0 <- length(p$len)
  if (!n0) return(list(len = integer(), x = numeric(), y = numeric(), from = integer()))
  p$from <- seq_len(n0)
  if (is.null(p$opaque)) p$opaque <- rep(TRUE, n0)
  if (is.null(p$ball)) p$ball <- rep(NA_real_, n0)
  x0 <- min(p$x) - h
  y0 <- min(p$y) - h
  s <- sort_samples(raster_samples(p, h, x0, y0))
  walls <- image_walls(s, p$opaque)
  for (round in seq_len(CUT_ROUNDS + 1)) {
    n <- length(p$len)
    occ <- occlusions(s, n, walls)
    # pairs that hide each other
    m <- match((occ$after - 1) * n + (occ$before - 1), (occ$before - 1) * n + (occ$after - 1))
    both <- which(!is.na(m))
    if (!length(both) || round > CUT_ROUNDS) break
    a <- occ$before[both]
    b <- occ$after[both]
    apart <- p$surface[a] != p$surface[b] | abs(p$along[a] - p$along[b]) > reach
    score <- pmin(occ$pixels[both], occ$pixels[m[both]])
    ok <- which(apart & score >= CUT_PIXELS & is.na(p$ball[a]) & is.na(p$ball[b]))
    if (!length(ok)) break
    # each polygon is cut along the one it crosses over the most pixels
    ok <- ok[order(a[ok], -score[ok])]
    ok <- ok[!duplicated(a[ok])]
    cut <- a[ok]
    by <- b[ok]
    # where polygon `cut` is in front of `by`: above 0
    la <- p$gx[cut] - p$gx[by]
    lb <- p$gy[cut] - p$gy[by]
    lc <- p$z0[cut] - p$z0[by]
    crossing <- la^2 + lb^2 > 1e-12
    cut <- cut[crossing]
    if (!length(cut)) break
    la <- la[crossing]
    lb <- lb[crossing]
    lc <- lc[crossing]
    whole <- take_polygons(p, cut)
    front <- clip_polygons(whole$len, whole$x, whole$y, la, lb, lc, TRUE)
    back <- clip_polygons(whole$len, whole$x, whole$y, la, lb, lc, FALSE)
    real <- front$len >= 3 & back$len >= 3
    if (!any(real)) break
    pick <- function(q, i) {
      v <- rep.int(i, q$len)
      list(len = q$len[i], x = q$x[v], y = q$y[v])
    }
    front <- pick(front, real)
    back <- pick(back, real)
    cut <- cut[real]
    la <- la[real]
    lb <- lb[real]
    lc <- lc[real]
    # the scene again: the polygons left whole, then each cut one's front
    # part under its old place in the list, then its back part
    stay <- setdiff(seq_len(n), cut)
    kept <- take_polygons(p, stay)
    renumber <- integer(n)
    renumber[stay] <- seq_along(stay)
    renumber[cut] <- length(stay) + seq_along(cut)
    line <- integer(n)
    line[cut] <- seq_along(cut)
    behind <- line[s$prim] > 0
    k <- line[s$prim[behind]]
    side <- la[k] * ((s$col[behind] + 0.5) * h + x0) + lb[k] * ((s$row[behind] + 0.5) * h + y0) + lc[k]
    s$prim <- renumber[s$prim]
    s$prim[behind][side < 0] <- s$prim[behind][side < 0] + length(cut)
    each <- c(stay, cut, cut)
    for (f in setdiff(names(p), c("len", "x", "y", "xm", "ym"))) p[[f]] <- p[[f]][each]
    p$len <- c(kept$len, front$len, back$len)
    p$x <- c(kept$x, front$x, back$x)
    p$y <- c(kept$y, front$y, back$y)
    p$xm <- sum_by(p$x, p$len) / p$len
    p$ym <- sum_by(p$y, p$len) / p$len
  }
  n <- length(p$len)
  before <- occ$before
  after <- occ$after
  pixels <- occ$pixels
  # of two that still hide each other, the one hidden at more pixels is
  # painted first
  if (length(both)) {
    fewer <- occ$pixels[both] < occ$pixels[m[both]] |
      (occ$pixels[both] == occ$pixels[m[both]] & before[both] > after[both])
    before <- before[-both[fewer]]
    after <- after[-both[fewer]]
    pixels <- pixels[-both[fewer]]
  }
  # the pairs the caller orders, between every part of each
  if (length(first)) {
    pairs <- part_pairs(p$from, n0, first, then)
    i <- pairs$first
    j <- pairs$then
    told <- occ$shows[i] & occ$shows[j]
    i <- i[told]
    j <- j[told]
    # the two share an edge, and a pixel centre on it can put them in the
    # image's order the other way
    drop <- ((after - 1) * n + (before - 1)) %in% ((i - 1) * n + (j - 1))
    before <- c(before[!drop], i)
    after <- c(after[!drop], j)
    pixels <- c(pixels[!drop], rep(Inf, length(i)))
  }
  # Painted by depth, farthest first, but for each pair after the one it
  # hides: a polygon's place is no nearer the front than any it must follow
  key <- p$z0 + p$gx * p$xm + p$gy * p$ym
  key <- pmin(pmax(key, p$zmin), p$zmax)
  ring <- ring_breaks(key, before, after, pixels)
  if (length(ring)) {
    before <- before[-ring]
    after <- after[-ring]
  }
  key <- paint_keys(key, before, after)
  paint <- which(occ$shows)
  paint <- paint[order(key[paint])]
  out <- take_polygons(p, paint)
  out$from <- p$from[paint]
  out
}

# The pairs to leave out so that no polygon must follow itself. Polygons that
# each hide the next, round a ring, have no order that paints them all right:
# the pair that matters at the fewest pixels is left out of each ring, among
# those the depth order goes against. A ring left in would put every polygon
# that follows it out of place too. After the first RINGS_APART rings, which
# only many marks that are not opaque make, more than one pair goes at a time
RINGS_APART <- 100
ring_breaks <- function(key, before, after, pixels) {
  n <- length(key)
  live <- seq_along(before)
  broken <- integer()
  repeat {
    # a polygon that follows none, or that none follows, is on no ring
    repeat {
      follows <- leads <- logical(n)
      follows[after[live]] <- TRUE
      leads[before[live]] <- TRUE
      on <- follows[before[live]] & leads[after[live]]
      if (all(on)) break
      live <- live[on]
    }
    if (!length(live)) return(broken)
    against <- live[key[before[live]] >= key[after[live]]]
    least <- if (length(broken) < RINGS_APART) {
      against[which.min(pixels[against])]
    } else {
      utils::head(against[order(pixels[against])], length(broken) %/% (RINGS_APART / 2))
    }
    broken <- c(broken, least)
    live <- live[!live %in% least]
  }
}

# Each polygon's place in the order they are painted in: its depth, moved
# nearer the front until it follows every polygon `before` says it must.
# Most are in place by depth alone. Each pass moves a polygon that is not
# to just past the one it follows, and the next pass checks the pairs the
# moved polygons lead. The pairs hold no ring (ring_breaks()), so the passes
# end.
PAINT_STEP <- 1e-6
paint_keys <- function(key, before, after) {
  if (!length(before)) return(key)
  o <- order(before)
  before <- before[o]
  after <- after[o]
  n <- length(key)
  leads <- tabulate(before, n)
  from <- cumsum(c(1L, leads))[seq_len(n)]
  look <- seq_along(before)
  repeat {
    late <- look[key[before[look]] >= key[after[look]]]
    if (!length(late)) return(key)
    k <- key[before[late]] + PAINT_STEP
    by_place <- order(k)
    moved <- after[late][by_place]
    key[moved] <- k[by_place]
    moved <- unique(moved)
    look <- sequence(leads[moved], from = from[moved])
  }
}

# geom_residue()'s spheres in the cartoon's scene. A sphere is painted whole,
# as the circles sphere_grob() draws, between the polygons behind it and those
# in front. A polygon that passes through it is first cut on the circle the
# two meet in: the part inside the sphere is hidden, and the part outside is
# all behind the sphere or all in front.

# Two spheres that touch meet in a circle, and each shows on its own side of it.
# The one whose middle is farther is painted first, and of the nearer is painted
# what lies outside the other (meeting_spheres()). That part is convex, so each of
# its discs is cut to it along the chords of the circle's front.

# Sides of the polygon that stands for a sphere in visible_order()'s image
SPHERE_SIDES <- 40
# How far a cut may lie from the circle it follows, in angstroms
ROUND_WITHIN <- 0.02
# Rounds of cuts at most for each sphere a polygon meets. Each halves what the
# polygon spans of the circle, until a line follows the arc it is left with
SPHERE_ROUNDS <- 12

# Spheres as items of a scene, `above` nearer the viewer than their depth
sphere_surfaces <- function(s, mm, above = 0) {
  n <- nrow(s)
  r <- s$r / mm
  z <- s$depth + above
  meets <- meeting_spheres(s, mm)
  around <- seq(0, 2 * pi, length.out = SPHERE_SIDES + 1)[-1]
  list(
    len = rep(SPHERE_SIDES, n), x = as.vector(t(s$x + outer(r, cos(around)))),
    y = as.vector(t(s$y + outer(r, sin(around)))),
    z0 = z, gx = rep(0, n), gy = rep(0, n), xm = s$x, ym = s$y, zmin = z, zmax = z + r,
    surface = seq_len(n), along = rep(0, n), opaque = s$opaque, ball = r,
    fill = rep(NA_character_, n), stroke = rep(NA_character_, n), sphere = seq_len(n),
    first = meets$behind, then = meets$front
  )
}

# The pairs of spheres whose surfaces meet, by number: `behind`, whose middle is
# the farther from the viewer, and `front`. One wholly inside another does not
# meet it
meeting_spheres <- function(s, mm) {
  r <- s$r / mm
  order_x <- order(s$x)
  x <- s$x[order_x]
  # those after each in x, near enough along it to touch
  to <- findInterval(x + r[order_x] + max(r, 0), x)
  n <- pmax(to - seq_along(x), 0)
  i <- order_x[rep.int(seq_along(x), n)]
  j <- order_x[sequence(n, from = seq_along(x) + 1L)]
  apart <- sqrt((s$x[i] - s$x[j])^2 + (s$y[i] - s$y[j])^2 + (s$depth[i] - s$depth[j])^2)
  touch <- which(apart < r[i] + r[j] & apart > abs(r[i] - r[j]) & apart > 1e-6)
  i <- i[touch]
  j <- j[touch]
  swap <- s$depth[i] > s$depth[j] | (s$depth[i] == s$depth[j] & i > j)
  list(behind = ifelse(swap, j, i), front = ifelse(swap, i, j))
}

# Sides of a disc that is cut, and chords the front of a circle two spheres meet in
# is cut along
DISC_SIDES <- 72
MEET_CHORDS <- 24

#' The discs of the spheres that another one behind them shows through
#'
#' @param s Spheres, as scene_polygons() takes them.
#' @param mm Millimetres an angstrom is drawn as.
#' @return Polygons, `len`, `x` and `y`, in angstroms, in the order each sphere's
#'   are painted: the `sphere` each is of, its `fill`, and its `edge`, NA for
#'   all but the sphere's outline.
#' @noRd
cut_spheres <- function(s, mm) {
  meets <- meeting_spheres(s, mm)
  # what is behind one that is not opaque shows through it, and is not cut
  use <- s$opaque[meets$behind]
  front <- meets$front[use]
  behind <- meets$behind[use]
  r <- s$r / mm
  # the circle each pair meets in, from the front one's middle: `h` toward the
  # other's, and `rho` its radius; `flat` and `nz` are that way's length across the
  # page and its depth, 0 or below
  dx <- s$x[behind] - s$x[front]
  dy <- s$y[behind] - s$y[front]
  dz <- s$depth[behind] - s$depth[front]
  apart <- sqrt(dx^2 + dy^2 + dz^2)
  h <- (apart^2 + r[front]^2 - r[behind]^2) / (2 * apart)
  rho <- sqrt(pmax(r[front]^2 - h^2, 0))
  flat <- sqrt(dx^2 + dy^2)
  mx <- ifelse(flat > 1e-9, dx / flat, 1)
  my <- ifelse(flat > 1e-9, dy / flat, 0)
  flat <- flat / apart
  nz <- dz / apart
  # how far round the circle, either way from its nearest point, it is in front of
  # the sphere's outline: none of it, and the sphere shows whole
  level <- ifelse(rho * flat > 1e-9, -h * nz / (rho * flat), ifelse(h > 0, 1, -1))
  seen <- level < 1
  round_to <- acos(pmin(pmax(level, -1), 1))
  # its points on the page, `k` of the way from one end of that to the other
  on_circle <- function(k) {
    at <- (2 * k - 1) * round_to
    along <- h * flat - rho * cos(at) * nz
    across <- rho * sin(at)
    list(x = s$x[front] + along * mx - across * my, y = s$y[front] + along * my + across * mx)
  }
  cut <- unique(front[seen])
  if (!length(cut)) {
    return(list(len = integer(), x = numeric(), y = numeric(), sphere = integer(), fill = character(), edge = character()))
  }
  # the cut spheres' discs, whole
  look <- lapply(split(cut, s$shine[cut]), function(i) {
    discs <- sphere_discs(s$fill[i], s$shine[i[1]])
    do.call(rbind, lapply(seq_along(discs), function(k) {
      d <- discs[[k]]
      data.frame(sphere = i, disc = k, x = s$x[i] + r[i] * d$centre[1], y = s$y[i] + r[i] * d$centre[2],
        r = r[i] * d$size, fill = d$fill, edge = if (k == 1) s$edge[i] else NA_character_)
    }))
  })
  look <- do.call(rbind, look)
  look <- look[order(look$sphere, look$disc), ]
  around <- seq(0, 2 * pi, length.out = DISC_SIDES + 1)[-1]
  p <- list(len = rep(DISC_SIDES, nrow(look)), x = as.vector(t(look$x + outer(look$r, cos(around)))),
    y = as.vector(t(look$y + outer(look$r, sin(around)))))
  of <- seq_len(nrow(look))
  # each by its sphere's first circle, then its second, all spheres' at once
  turn <- stats::ave(seq_along(front)[seen], front[seen], FUN = seq_along)
  for (t in seq_len(max(turn))) {
    pair <- integer(nrow(s))
    here <- which(seen)[turn == t]
    pair[front[here]] <- here
    for (k in seq_len(MEET_CHORDS)) {
      a <- on_circle((k - 1) / MEET_CHORDS)
      b <- on_circle(k / MEET_CHORDS)
      q <- pair[look$sphere[of]]
      on <- q > 0
      q[!on] <- 1L
      # above 0 on the side of the circle's own middle
      la <- a$y[q] - b$y[q]
      lb <- b$x[q] - a$x[q]
      lc <- -la * a$x[q] - lb * a$y[q]
      inner <- la * (s$x[front] + h * flat * mx)[q] + lb * (s$y[front] + h * flat * my)[q] + lc
      flip <- ifelse(inner < 0, -1, 1)
      p <- clip_polygons(p$len, p$x, p$y, ifelse(on, la * flip, 0), ifelse(on, lb * flip, 0), ifelse(on, lc * flip, 1), TRUE)
      whole <- which(p$len >= 3)
      p <- take_polygons(p, whole)
      of <- of[whole]
      if (!length(of)) break
    }
    if (!length(of)) break
  }
  c(p, list(sphere = look$sphere[of], fill = look$fill[of], edge = look$edge[of], cut = cut))
}

# The grobs of the spheres `i` of `s`, in the order to paint them: circles, and
# polygons for those `cut`, cut_spheres(). `page_x` and `page_y` place a point
sphere_grobs <- function(s, i, cut, page_x, page_y) {
  is_cut <- i %in% cut$cut
  shine <- s$shine[i]
  runs <- cumsum(c(TRUE, is_cut[-1] != is_cut[-length(i)] | shine[-1] != shine[-length(i)]))
  start <- polygon_starts(cut$len)
  lapply(unname(split(seq_along(i), runs)), function(k) {
    j <- i[k]
    if (!is_cut[k[1]]) {
      return(sphere_grob(page_x(s$x[j], s$y[j]), page_y(s$x[j], s$y[j]), grid::unit(s$r[j], "mm"), s$fill[j], s$edge[j],
        shine[k[1]]))
    }
    # one with no part left, all inside the others, draws nothing
    q <- unlist(lapply(j, function(one) which(cut$sphere == one)))
    if (!length(q)) return(grid::nullGrob())
    v <- sequence(cut$len[q], from = start[q])
    grid::polygonGrob(page_x(cut$x[v], cut$y[v]), page_y(cut$x[v], cut$y[v]), id.lengths = cut$len[q],
      gp = grid::gpar(fill = cut$fill[q], col = cut$edge[q], lwd = 0.6, linejoin = "round"))
  })
}

# The polygons `i` and spheres `by` of a scene, pair by pair: the circle each
# polygon's plane meets the sphere in, and how the polygon lies to it
sphere_meets <- function(p, i, by) {
  gx <- p$gx[i]
  gy <- p$gy[i]
  steep <- 1 + gx^2 + gy^2
  # the plane's depth over the sphere's middle, and the circle's middle,
  # straight out from there to the plane, all from the sphere's middle
  over <- p$z0[i] + gx * p$xm[by] + gy * p$ym[by] - p$z0[by]
  mz <- over / steep
  mx <- p$xm[by] - gx * mz
  my <- p$ym[by] - gy * mz
  corner <- take_polygons(p, i)
  id <- rep.int(seq_along(i), corner$len)
  nxt <- next_vertex(corner$len)
  # each corner from the circle's middle, along the plane
  x <- corner$x - mx[id]
  y <- corner$y - my[id]
  z <- gx[id] * x + gy[id] * y
  # and the nearest each edge comes to it
  ex <- x[nxt] - x
  ey <- y[nxt] - y
  ez <- z[nxt] - z
  long <- ex^2 + ey^2 + ez^2
  t <- ifelse(long > 0, pmin(pmax(-(x * ex + y * ey + z * ez) / long, 0), 1), 0)
  edge <- sqrt((x + t * ex)^2 + (y + t * ey)^2 + (z + t * ez)^2)
  side <- ex * y - ey * x
  around <- least(side, id) >= 0 | least(-side, id) >= 0
  list(
    corner = corner, id = id, x = x, y = y, z = z, mx = mx, my = my,
    # its farthest and nearest corners from the viewer, from the sphere's middle
    back = least(z, id) + mz, front = mz - least(-z, id), level = over - gx * p$xm[by] - gy * p$ym[by],
    radius = sqrt(pmax(p$ball[by]^2 - over^2 / steep, 0)),
    near = ifelse(around, 0, least(edge, id)), far = -least(-sqrt(x^2 + y^2 + z^2), id)
  )
}

# The least of `v` over each polygon's vertices
least <- function(v, id) v[order(id, v)][cumsum(c(1L, tabulate(id)[-max(id)]))]

# Whether each polygon has a part farther than the sphere's middle, and one
# nearer. Outside the sphere, the first is behind it and the second in front
straddles <- function(m) m$back < -ROUND_WITHIN & m$front > ROUND_WITHIN

# The lines, a x + b y + c = 0, to cut polygons along where they cross the
# circles `m`, sphere_meets(). One that straddles the sphere's middle depth is
# cut there first. Of the rest, a polygon that spans so little of its circle
# that a line keeps to the arc is cut on that line, above 0 outside the sphere.
# One that spans more is halved, by a line from the circle's middle through its
# own, and its halves are cut in turn.
sphere_cuts <- function(m, gx, gy) {
  len <- m$corner$len
  ux <- sum_by(m$x, len)
  uy <- sum_by(m$y, len)
  # any way will do from the circle's middle to a polygon's that lies on it
  here <- ux^2 + uy^2 < 1e-12
  ux[here] <- 1
  uy[here] <- 0
  uz <- gx * ux + gy * uy
  long <- sqrt(ux^2 + uy^2 + uz^2)
  ux <- ux / long
  uy <- uy / long
  uz <- uz / long
  # the cosine of the widest angle a corner makes with that way
  far <- sqrt(m$x^2 + m$y^2 + m$z^2)
  span <- least(ifelse(far > 1e-9, (m$x * ux[m$id] + m$y * uy[m$id] + m$z * uz[m$id]) / far, 1), m$id)
  halve <- m$radius * (1 - span) > 2 * ROUND_WITHIN
  a <- ifelse(halve, -uy, ux + gx * uz)
  b <- ifelse(halve, ux, uy + gy * uz)
  c <- -a * m$mx - b * m$my - ifelse(halve, 0, m$radius * (1 + span) / 2)
  level <- straddles(m)
  list(a = ifelse(level, gx, a), b = ifelse(level, gy, b), c = ifelse(level, m$level, c))
}

# The pairs of a scene's polygons and spheres near enough on the page to
# touch, the polygon not all behind the sphere's middle, where the sphere's
# front hides it and no cut would show
sphere_pairs <- function(p) {
  ball <- which(!is.na(p$ball))
  flat <- which(is.na(p$ball))
  if (!length(ball) || !length(flat)) return(list(i = integer(), by = integer()))
  id <- rep.int(seq_along(p$len), p$len)
  reach <- sqrt(-least(-((p$x - p$xm[id])^2 + (p$y - p$ym[id])^2), id))
  flat <- flat[order(p$xm[flat])]
  from <- findInterval(p$xm[ball] - p$ball[ball] - max(reach[flat]), p$xm[flat]) + 1L
  to <- findInterval(p$xm[ball] + p$ball[ball] + max(reach[flat]), p$xm[flat])
  i <- flat[sequence(to - from + 1L, from = from)]
  by <- rep.int(ball, to - from + 1L)
  touch <- (p$xm[i] - p$xm[by])^2 + (p$ym[i] - p$ym[by])^2 < (reach[i] + p$ball[by])^2 &
    p$zmax[i] > p$z0[by] & p$zmin[i] < p$zmax[by]
  list(i = i[touch], by = by[touch])
}

#' A scene with the polygons that pass through its spheres cut at them
#'
#' @param p A scene, as visible_order() takes one, with its pairs `first` and
#'   `then`; any other field of it goes with each polygon's parts.
#' @return The scene, without the parts inside an opaque sphere. A part outside
#'   one, against it, has the sphere's number as `beside` and 1 as `side` where it
#'   is in front of the sphere, -1 where it is behind: the two are as deep where
#'   they meet, which the image is too coarse to tell.
#' @noRd
cut_at_spheres <- function(p) {
  n0 <- length(p$len)
  pairs <- sphere_pairs(p)
  if (!length(pairs$i)) return(p)
  first <- p$first
  then <- p$then
  p$first <- p$then <- NULL
  p$from <- seq_len(n0)
  fields <- setdiff(names(p), c("len", "x", "y"))
  # the polygons that cross a sphere are taken out to be cut, and their parts
  # put after the rest; `part` is a scene of them, and `k` and `by` are
  # the pairs, by the polygon's place in it
  touched <- unique(pairs$i)
  part <- c(take_polygons(p, touched), lapply(p[fields], `[`, touched))
  k <- match(pairs$i, touched)
  by <- pairs$by
  ball <- c("ball", "xm", "ym", "z0")
  spheres <- p[ball]
  # a scene of the parts and, after them, the spheres' middles, by number
  meets <- function(k, by) {
    n <- length(part$len)
    q <- c(part[c("len", "x", "y", "gx", "gy")], Map(c, part[ball], spheres))
    sphere_meets(q, k, by + n)
  }
  for (round in seq_len(SPHERE_ROUNDS * max(tabulate(k)))) {
    m <- meets(k, by)
    crosses <- which(m$near < m$radius - 1.5 * ROUND_WITHIN & m$far > m$radius + 1.5 * ROUND_WITHIN &
      m$front > ROUND_WITHIN)
    # a polygon that crosses two spheres is cut by one in each round
    crosses <- crosses[!duplicated(k[crosses])]
    if (!length(crosses)) break
    cut <- k[crosses]
    line <- sphere_cuts(meets(cut, by[crosses]), part$gx[cut], part$gy[cut])
    whole <- take_polygons(part, cut)
    sides <- lapply(c(TRUE, FALSE), function(positive) {
      clip_polygons(whole$len, whole$x, whole$y, line$a, line$b, line$c, positive)
    })
    # both sides of each go after the polygons left whole
    n <- length(part$len)
    stay <- setdiff(seq_len(n), cut)
    each <- c(stay, cut, cut)
    kept <- take_polygons(part, stay)
    now <- lapply(part[fields], `[`, each)
    part <- c(Map(c, kept, sides[[1]], sides[[2]])[c("len", "x", "y")], now)
    place <- split(seq_along(each), factor(each, levels = seq_len(n)))
    by <- rep.int(by, lengths(place)[k])
    k <- unlist(place[k], use.names = FALSE)
    # a side with no corners, where the line only touches the polygon
    real <- part$len >= 3
    if (!all(real)) {
      ok <- which(real)
      part <- c(take_polygons(part, ok), lapply(part[fields], `[`, ok))
      left <- real[k]
      by <- by[left]
      k <- match(k[left], ok)
    }
    part$xm <- sum_by(part$x, part$len) / part$len
    part$ym <- sum_by(part$y, part$len) / part$len
  }
  m <- meets(k, by)
  inside <- m$far < m$radius + 2 * ROUND_WITHIN & p$opaque[by]
  # one that still crosses it lies along its middle's depth, behind its front
  against <- which(!inside & abs(m$near - m$radius) < 2 * ROUND_WITHIN)
  drop <- unique(k[inside])
  # the scene again: the polygons no sphere touches, then the parts
  stay <- setdiff(seq_len(n0), touched)
  keep <- setdiff(seq_along(part$len), drop)
  out <- c(
    Map(c, take_polygons(p, stay), take_polygons(part, keep)),
    Map(c, lapply(p[fields], `[`, stay), lapply(part[fields], `[`, keep))
  )
  told <- part_pairs(out$from, n0, first, then)
  out$from <- NULL
  out$beside <- out$side <- rep(NA_integer_, length(out$len))
  # but for a part that is inside another sphere
  against <- against[k[against] %in% keep]
  at <- length(stay) + match(k[against], keep)
  out$beside[at] <- match(by[against], stay)
  out$side[at] <- ifelse(over_middle(part, k[against], p, by[against]) > 0, 1L, -1L)
  # Two parts in front of a sphere, behind it or inside one that is not opaque
  # share no edge with each other, and an order between them could go round a
  # ring with the sphere
  inner <- which(m$far < m$radius + 2 * ROUND_WITHIN & !p$opaque[by] & k %in% keep)
  sphere <- out$beside
  side <- out$side
  sphere[length(stay) + match(k[inner], keep)] <- match(by[inner], stay)
  side[length(stay) + match(k[inner], keep)] <- 0L
  apart <- (sphere[told$first] == sphere[told$then] & side[told$first] != side[told$then]) %in% TRUE
  out$first <- told$first[!apart]
  out$then <- told$then[!apart]
  out
}

# How far in front of the middle of sphere `by` of a scene `p` polygon `k` of
# `part` is, where it comes nearest to it on the page. A polygon outside a
# sphere is all in front of it or all behind over the sphere's outline, and
# may be either past that
over_middle <- function(part, k, p, by) {
  if (!length(k)) return(numeric())
  corner <- take_polygons(part, k)
  id <- rep.int(seq_along(k), corner$len)
  nxt <- next_vertex(corner$len)
  x <- corner$x - p$xm[by][id]
  y <- corner$y - p$ym[by][id]
  ex <- x[nxt] - x
  ey <- y[nxt] - y
  long <- ex^2 + ey^2
  t <- ifelse(long > 0, pmin(pmax(-(x * ex + y * ey) / long, 0), 1), 0)
  x <- x + t * ex
  y <- y + t * ey
  turn <- ex * y - ey * x
  around <- least(turn, id) >= 0 | least(-turn, id) >= 0
  at <- order(id, x^2 + y^2)[cumsum(c(1L, corner$len[-length(k)]))]
  x <- p$xm[by] + ifelse(around, 0, x[at])
  y <- p$ym[by] + ifelse(around, 0, y[at])
  part$z0[k] + part$gx[k] * x + part$gy[k] * y - p$z0[by]
}

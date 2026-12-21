# The cartoon geom_backbone() draws: secondary structure read off the trace
# of residue points, and the ribbon a helix or strand is drawn as. All of it
# works in the page's frame (x, y, depth), a rotation of the structure's own,
# so lengths and angles are the structure's.

cross3 <- function(a, b) {
  cbind(
    a[, 2] * b[, 3] - a[, 3] * b[, 2],
    a[, 3] * b[, 1] - a[, 1] * b[, 3],
    a[, 1] * b[, 2] - a[, 2] * b[, 1]
  )
}

unit3 <- function(a) a / pmax(sqrt(rowSums(a^2)), 1e-9)

# Runs of TRUE at least `min` long
long_runs <- function(x, min) {
  r <- rle(x)
  r$values <- r$values & r$lengths >= min
  inverse.rle(r)
}

# Helix ("H"), strand ("E") or coil ("C") for each residue of a CA trace,
# from the shape of each four consecutive residues, as P-SEA assigns it
# (Labesse 1997): a helix where they coil with a dihedral near 50 degrees, a
# strand where they run extended beside another extended stretch. `p` is a
# matrix of points in chain order and `run` the unbroken stretch each is in.
# A nucleotide's steps are too long to count as either.
trace_ss <- function(p, run) {
  n <- nrow(p)
  ss <- rep("C", n)
  if (n < 5) return(ss)
  i <- seq_len(n - 3)
  b1 <- p[i + 1, , drop = FALSE] - p[i, , drop = FALSE]
  b2 <- p[i + 2, , drop = FALSE] - p[i + 1, , drop = FALSE]
  b3 <- p[i + 3, , drop = FALSE] - p[i + 2, , drop = FALSE]
  len <- function(v) sqrt(rowSums(v^2))
  peptide <- function(v) len(v) > 2.7 & len(v) < 4.2
  ok <- run[i] == run[i + 3] & peptide(b1) & peptide(b2) & peptide(b3)
  n1 <- cross3(b1, b2)
  n2 <- cross3(b2, b3)
  dihedral <- atan2(rowSums(cross3(n1, n2) * unit3(b2)), rowSums(n1 * n2)) * 180 / pi
  reach <- len(p[i + 3, , drop = FALSE] - p[i, , drop = FALSE])

  # window i spans residues i to i + 3; a helix's end residues are its caps
  coiled <- ok & dihedral > 25 & dihedral < 85 & reach < 6.6
  helix <- rep(FALSE, n)
  inner <- long_runs(coiled, 2)
  helix[i[inner] + 1] <- TRUE
  helix[i[inner] + 2] <- TRUE
  helix <- long_runs(helix, 4)

  extended <- ok & abs(dihedral) > 135 & reach > 8
  cand <- rep(FALSE, n)
  cand[i[extended] + 1] <- TRUE
  cand[i[extended] + 2] <- TRUE
  cand <- cand & !helix
  strand <- rep(FALSE, n)
  k <- which(cand)
  if (length(k) > 1) {
    q <- p[k, , drop = FALSE]
    d2 <- outer(rowSums(q^2), rowSums(q^2), "+") - 2 * tcrossprod(q)
    apart <- outer(run[k], run[k], "!=") | abs(outer(k, k, "-")) > 3
    strand[k] <- rowSums(d2 < 5.3^2 & apart) > 0
  }
  # a bulge of one residue does not end a strand
  mid <- 2:(n - 1)
  bulge <- !strand[mid] & strand[mid - 1] & strand[mid + 1] & !helix[mid] &
    run[mid - 1] == run[mid + 1]
  strand[mid[bulge]] <- TRUE
  strand <- long_runs(strand & !helix, 3)

  ss[strand] <- "E"
  ss[helix] <- "H"
  ss
}

# trace_ss() of a residue table, for a file that records none
residue_trace_ss <- function(residues) {
  ss <- rep("C", nrow(residues))
  i <- which(residues$polymer & !is.na(residues$label_seq_id))
  if (!length(i)) return(ss)
  i <- i[order(residues$chain[i], residues$label_seq_id[i])]
  d <- backbone_runs(data.frame(
    chain = residues$chain[i], seq = residues$label_seq_id[i],
    x = residues$x[i], y = residues$y[i], z3 = residues$z[i]
  ))
  ss[i] <- trace_ss(as.matrix(d[, c("x", "y", "z3")]), d$run)
  ss
}

# How much nearer the viewer (+) or farther (-) than it lies to draw each
# residue, so that two runs lying on each other, as a superposed model lies
# on its crystal, are told apart. Pieces are drawn in order of depth, and two
# ribbons closer than one piece's step in depth would take turns in front, in
# stripes. A depth buffer, PyMOL's or Mol*'s, settles that at every pixel,
# and this at every residue: of two residues within COINCIDENT of each
# other, about a ribbon's width, the one in front, averaged over the two
# residues either side of it, is drawn COINCIDENT_OFFSET nearer and the other
# as much farther. No two residues of one structure lie that close unless
# they follow each other. `p` holds the residues' points (z toward the
# viewer) in run order.
COINCIDENT <- 3
COINCIDENT_OFFSET <- 0.4
coincident_offset <- function(p, run) {
  n <- nrow(p)
  offset <- numeric(n)
  if (n < 2 || length(unique(run)) < 2) return(offset)
  # each residue's nearest of another run, among the cells around its own
  cell <- floor(p / COINCIDENT)
  key <- function(m) paste(m[, 1], m[, 2], m[, 3])
  by_cell <- split(seq_len(n), key(cell))
  nearest <- rep(Inf, n)
  mate <- rep(NA_integer_, n)
  shifts <- as.matrix(expand.grid(-1:1, -1:1, -1:1))
  for (s in seq_len(nrow(shifts))) {
    hits <- by_cell[key(sweep(cell, 2, shifts[s, ], "+"))]
    i <- rep(seq_len(n), lengths(hits))
    j <- unlist(hits, use.names = FALSE)
    d <- sqrt(rowSums((p[i, , drop = FALSE] - p[j, , drop = FALSE])^2))
    ok <- which(run[i] != run[j] & d < COINCIDENT)
    ok <- ok[order(d[ok], decreasing = TRUE)]
    closer <- ok[d[ok] < nearest[i[ok]]]
    nearest[i[closer]] <- d[closer]
    mate[i[closer]] <- j[closer]
  }
  # how far in front of the other run's trace each residue is, at the point
  # of that trace nearest it: the two runs' residues need not lie side by side
  ahead <- rep(NA_real_, n)
  i <- which(!is.na(mate))
  if (!length(i)) return(offset)
  gap <- rep(Inf, length(i))
  for (k in c(-1, 1)) {
    from <- p[mate[i], , drop = FALSE]
    j <- pmin(pmax(mate[i] + k, 1), n)
    step <- (p[j, , drop = FALSE] - from) * (run[j] == run[mate[i]])
    along <- rowSums((p[i, , drop = FALSE] - from) * step) / pmax(rowSums(step^2), 1e-9)
    # past the end of the other run, the line its last step runs on
    at <- from + step * pmin(pmax(along, -1), 1)
    d <- sqrt(rowSums((p[i, , drop = FALSE] - at)^2))
    closer <- d < gap
    gap[closer] <- d[closer]
    ahead[i[closer]] <- p[i[closer], 3] - at[closer, 3]
  }
  total <- weight <- numeric(n)
  for (k in -2:2) {
    j <- seq_len(n) + k
    ok <- which(j >= 1 & j <= n)
    ok <- ok[run[ok] == run[j[ok]] & !is.na(ahead[j[ok]])]
    total[ok] <- total[ok] + (3 - abs(k)) * ahead[j[ok]]
    weight[ok] <- weight[ok] + 3 - abs(k)
  }
  # in full once a residue is 0.03 in front or behind, and less inside that,
  # where one run passes through the other
  paired <- !is.na(ahead)
  offset[paired] <- COINCIDENT_OFFSET * pmin(pmax(total[paired] / weight[paired] / 0.03, -1), 1)
  offset
}

# Where the light comes from: over the viewer's left shoulder, PyMOL's
# default light (-0.4, -0.4, -1) in its camera, turned to point at the light
LIGHT <- c(-0.4, 0.4, 1) / sqrt(sum(c(-0.4, 0.4, 1)^2))

# How brightly a surface of unit normals `n` (rows, z toward the viewer) is
# lit, by the terms PyMOL's ray tracer sums at its default settings: ambient
# 0.14, a headlight of 0.45 down the view, and 0.49 from LIGHT, capped at 1
# (`bright`); and the white of its highlight, 0.5 at shininess 55, toward the
# half-way vector between the light and the viewer (`spec`)
HALFWAY <- (LIGHT + c(0, 0, 1)) / sqrt(sum((LIGHT + c(0, 0, 1))^2))
lighting <- function(n) {
  n <- matrix(n, ncol = 3)
  list(
    bright = pmin(0.14 + 0.45 * pmax(n[, 3], 0) + 0.49 * pmax(drop(n %*% LIGHT), 0), 1),
    spec = 0.5 * pmax(drop(n %*% HALFWAY), 0)^55
  )
}

smoothstep <- function(u) u * u * (3 - 2 * u)

# The tension Mol* splines its trace at, and through a helix
STANDARD_TENSION <- 0.5
HELIX_TENSION <- 0.9

# The pieces one unbroken run of residues is drawn as, each a row holding
# the aesthetics of the residue it belongs to:
# - a piece of tube from (x, y) to (xend, yend), through coil
# - a piece of ribbon, the quadrilateral (x, y), (xend, yend), (xmax, ymax),
#   (xmin, ymin), through a helix or strand. Its first two corners are one
#   edge of the ribbon and its last two the other
# `piece` numbers them along the run.
# `p` holds the run's points and `ss` its secondary structure. `light` is
# how squarely a ribbon piece faces the light, 0 to 1, `inside` whether it
# shows a helix's inner face, and `cap` whether the edge it starts at, from
# (xmin, ymin) to (x, y), is an edge of the ribbon.
#
# A ribbon is `thickness` thick. Its face toward the viewer is the
# quadrilateral above, and the side it shows, its edge from (xmin, ymin) to
# (xmax, ymax), runs down to (bx, by) and (bxend, byend), the side's far edge;
# `side_light` is how brightly that side is lit, and `spec` and `side_spec`
# the highlight on each.
#
# `guide` holds each residue's guide atom, its carbonyl O, where the file has
# one: a ribbon turns its face across the line from CA to O, as PyMOL and Mol*
# turn theirs, where without it the face lies across the plane the trace bends
# in.
#
# `offset` is how much nearer the viewer than it lies each residue is drawn
# (coincident_offset()).
run_pieces <- function(run, p, ss, smooth, ribbon_width, arrow = 1.5,
                       guide = NULL, thickness = 0, offset = NULL) {
  n <- nrow(p)
  keep <- setdiff(names(run), c("x", "y", "depth"))
  # a helix under three residues or a strand of one has no ribbon to draw
  element <- rle(ss)
  element$values[element$lengths < ifelse(element$values == "H", 3, 2)] <- "C"
  ss <- inverse.rle(element)
  element <- cumsum(c(TRUE, ss[-1] != ss[-n]))
  mid <- if (n >= 3) 2:(n - 1) else integer()

  # a strand's ribbon runs down the middle of its pleats
  centre <- p
  e <- mid[ss[mid] == "E"]
  centre[e, ] <- (p[e - 1, , drop = FALSE] + 2 * p[e, , drop = FALSE] + p[e + 1, , drop = FALSE]) / 4

  # A ribbon lies across the plane its residues bend in: along a helix's
  # axis, and in a strand's sheet, where the pleats turn it over at every
  # residue
  across <- matrix(0, n, 3)
  inward <- matrix(0, n, 3)
  if (length(mid)) {
    across[mid, ] <- cross3(
      p[mid, , drop = FALSE] - p[mid - 1, , drop = FALSE],
      p[mid + 1, , drop = FALSE] - p[mid, , drop = FALSE]
    )
    across[1, ] <- across[2, ]
    across[n, ] <- across[n - 1, ]
    inward[mid, ] <- p[mid - 1, , drop = FALSE] - 2 * p[mid, , drop = FALSE] + p[mid + 1, , drop = FALSE]
    inward[1, ] <- inward[2, ]
    inward[n, ] <- inward[n - 1, ]
  }
  carbonyl <- if (is.null(guide)) rep(FALSE, n) else is.finite(rowSums(guide))
  if (any(carbonyl)) across[carbonyl, ] <- guide[carbonyl, , drop = FALSE] - p[carbonyl, , drop = FALSE]
  across <- unit3(across)
  for (idx in split(seq_len(n), element)) {
    kind <- ss[idx[1]]
    if (kind == "C") next
    a <- across[idx, , drop = FALSE]
    m <- length(idx)
    by_carbonyl <- all(carbonyl[idx])
    # a strand's carbonyls, and the bends of its trace, alternate sides
    if (kind == "E" || by_carbonyl) {
      for (j in seq_len(m)[-1]) {
        if (sum(a[j, ] * a[j - 1, ]) < 0) a[j, ] <- -a[j, ]
      }
    }
    # Mol*'s weights for carbonyls, (previous + 2 this + next) / 4; wider
    # for a bend, which turns more from one residue to the next
    smoothed <- if (by_carbonyl) {
      t(vapply(seq_len(m), function(j) {
        a[max(1, j - 1), ] + 2 * a[j, ] + a[min(m, j + 1), ]
      }, numeric(3)))
    } else {
      reach <- if (kind == "H") 2 else 1
      t(vapply(seq_len(m), function(j) {
        colMeans(a[max(1, j - reach):min(m, j + reach), , drop = FALSE])
      }, numeric(3)))
    }
    across[idx, ] <- unit3(smoothed)
  }
  # a helix that runs straight into a strand hands its direction on
  for (j in seq_len(n)[-1]) {
    if (ss[j] != "C" && ss[j - 1] != "C" && sum(across[j, ] * across[j - 1, ]) < 0) {
      across[j, ] <- -across[j, ]
    }
  }

  # Mol*'s tensions: 0.9 through a helix, whose turn of 100 degrees a
  # residue Catmull-Rom's 0.5 cuts inside of, and half way between the two
  # at the helix's end residues, where Mol* eases from one to the other
  helix <- ss == "H"
  tension <- rep(STANDARD_TENSION, n)
  tension[helix] <- (STANDARD_TENSION + HELIX_TENSION) / 2
  tension[helix & c(FALSE, helix[-n]) & c(helix[-1], FALSE)] <- HELIX_TENSION
  sm <- trace_spline(centre, smooth, tension)
  pts <- sm$points
  np <- nrow(pts)
  a <- pts[-np, , drop = FALSE]
  b <- pts[-1, , drop = FALSE]
  interval <- rep(seq_len(n - 1), each = smooth)
  u0 <- rep((seq_len(smooth) - 1) / smooth, n - 1)
  owner <- sm$owner[-np]
  out <- run[owner, keep, drop = FALSE]
  out$x <- a[, 1]
  out$y <- a[, 2]
  out$xend <- b[, 1]
  out$yend <- b[, 2]
  out$depth <- (a[, 3] + b[, 3]) / 2
  if (!is.null(offset)) {
    um <- u0 + 0.5 / smooth
    out$depth <- out$depth + offset[interval] * (1 - um) + offset[interval + 1] * um
  }
  out$xmin <- out$ymin <- out$xmax <- out$ymax <- NA_real_
  out$piece <- seq_len(np - 1)
  out$ribbon <- FALSE
  out$light <- 1
  out$bx <- out$by <- out$bxend <- out$byend <- NA_real_
  out$side_light <- out$spec <- out$side_spec <- 0
  out$inside <- out$cap <- FALSE

  # A residue is drawn from half way to the one before it to half way to the
  # next, as Mol* draws it, so a helix or strand takes its shape where it
  # takes its residues' colour. `from` and `to` are where each residue's
  # helix or strand starts and ends, counted in pieces along the run.
  ribbon <- ss[owner] != "C"
  if (!any(ribbon)) return(out)
  half <- sum(u0[seq_len(smooth)] < 0.5)
  first <- as.vector(tapply(seq_len(n), element, min))[element]
  last <- as.vector(tapply(seq_len(n), element, max))[element]
  from <- ifelse(first > 1, (first - 2) * smooth + half, 0)
  to <- ifelse(last < n, (last - 1) * smooth + half, (n - 1) * smooth)

  # half the ribbon's width at each piece's two ends: a helix swells out of
  # the tube over a residue and back into it, a strand starts square and
  # ends in an arrowhead a residue long
  at <- seq_len(np - 1) - 1
  is_helix <- ss[owner] == "H"
  begun <- at - from[owner]
  left <- to[owner] - at
  swell <- function(q) smoothstep(pmin(pmax(q / smooth, 0), 1))
  head <- !is_helix & left <= smooth
  wa <- ribbon_width / 2 * ifelse(is_helix, swell(begun) * swell(left),
    ifelse(head, arrow * left / smooth, 1))
  wb <- ribbon_width / 2 * ifelse(is_helix, swell(begun + 1) * swell(left - 1),
    ifelse(head, arrow * (left - 1) / smooth, 1))

  # the ribbon's direction across, at each point of the curve, square to it
  node_interval <- c(interval, n - 1)
  node_u <- c(u0, 1)
  lerp <- function(v, i = node_interval, j = node_interval + 1) {
    v[i, , drop = FALSE] * (1 - node_u) + v[j, , drop = FALSE] * node_u
  }
  tangent <- unit3(pts[c(2:np, np), , drop = FALSE] - pts[c(1, 1:(np - 1)), , drop = FALSE])
  # the half step a ribbon reaches into coil keeps its end residue's direction
  iv <- seq_len(n - 1)
  near <- ifelse(ss[iv] != "C", iv, iv + 1)
  far <- ifelse(ss[iv + 1] != "C", iv + 1, iv)
  side <- lerp(across, near[node_interval], far[node_interval])
  side <- unit3(side - tangent * rowSums(side * tangent))
  toward_axis <- lerp(inward)

  r <- which(ribbon)
  # The ribbon's cross-section is a flat rectangle, as PyMOL's and Mol*'s
  # are: `side` across its width and `up` through its thickness. Of its
  # four faces the viewer sees the broad one `up` turns toward them, `lift`
  # off the curve, and the narrow one at the edge `side` turns toward them.
  up <- unit3(cross3(tangent, side))
  toward <- ifelse(up[r, 3] + up[r + 1, 3] < 0, -1, 1)
  lift_a <- up[r, , drop = FALSE] * (toward * thickness / 2)
  lift_b <- up[r + 1, , drop = FALSE] * (toward * thickness / 2)
  shown <- ifelse(side[r, 3] + side[r + 1, 3] < 0, -1, 1)
  # the free edge at -shown, the edge the side hangs from at +shown
  la <- a[r, , drop = FALSE] - side[r, , drop = FALSE] * (wa[r] * shown) + lift_a
  ra <- a[r, , drop = FALSE] + side[r, , drop = FALSE] * (wa[r] * shown) + lift_a
  lb <- b[r, , drop = FALSE] - side[r + 1, , drop = FALSE] * (wb[r] * shown) + lift_b
  rb <- b[r, , drop = FALSE] + side[r + 1, , drop = FALSE] * (wb[r] * shown) + lift_b
  out$x[r] <- la[, 1]
  out$y[r] <- la[, 2]
  out$xend[r] <- lb[, 1]
  out$yend[r] <- lb[, 2]
  out$xmax[r] <- rb[, 1]
  out$ymax[r] <- rb[, 2]
  out$xmin[r] <- ra[, 1]
  out$ymin[r] <- ra[, 2]
  if (thickness > 0) {
    out$bx[r] <- ra[, 1] - 2 * lift_a[, 1]
    out$by[r] <- ra[, 2] - 2 * lift_a[, 2]
    out$bxend[r] <- rb[, 1] - 2 * lift_b[, 1]
    out$byend[r] <- rb[, 2] - 2 * lift_b[, 2]
  }
  out$ribbon[r] <- TRUE

  # the face turned to the viewer, and the side
  normal <- unit3(cross3(b[r, , drop = FALSE] - a[r, , drop = FALSE],
    side[r, , drop = FALSE] + side[r + 1, , drop = FALSE]))
  normal <- normal * ifelse(normal[, 3] < 0, -1, 1)
  face <- lighting(normal)
  edge <- lighting(unit3((side[r, , drop = FALSE] + side[r + 1, , drop = FALSE]) * shown))
  out$light[r] <- face$bright
  out$spec[r] <- face$spec
  out$side_light[r] <- edge$bright
  out$side_spec[r] <- edge$spec
  out$inside[r] <- is_helix[r] &
    rowSums(normal * (toward_axis[r, , drop = FALSE] + toward_axis[r + 1, , drop = FALSE])) > 0
  # a strand's square start and its arrowhead's base are edges too
  out$cap[r] <- !is_helix[r] & (begun[r] == 0 | left[r] == smooth)
  out
}

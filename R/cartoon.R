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

# A run's secondary structure as it is drawn: a helix under three residues or
# a strand of one has no ribbon to draw, and is coil
drawn_ss <- function(ss) {
  element <- rle(ss)
  element$values[element$lengths < ifelse(element$values == "H", 3, 2)] <- "C"
  inverse.rle(element)
}

# The points a run is drawn through: its residues', but a strand's ribbon
# runs down the middle of its pleats
trace_centre <- function(p, ss) {
  n <- nrow(p)
  if (n < 3) return(p)
  e <- (2:(n - 1))[ss[2:(n - 1)] == "E"]
  centre <- p
  centre[e, ] <- (p[e - 1, , drop = FALSE] + 2 * p[e, , drop = FALSE] + p[e + 1, , drop = FALSE]) / 4
  centre
}

# The pieces one unbroken run of residues is drawn as, each a row holding
# the aesthetics of the residue it belongs to. A piece runs along the curve
# from (x, y, depth) to (xend, yend, depthend), and is the stretch of
# cartoon between the cross-sections at its two ends:
# - `kind`: "C" a tube, "H" a helix, "E" a strand
# - (tx, ty, tz) and (txend, tyend, tzend): the curve's direction at each end
# - (sx, sy, sz) and (sxend, syend, szend): the ribbon's direction across,
#   square to the curve; NA for a tube, which is round
# - `wa`, `wb`: how wide the ribbon is at each end, as a share of its full
#   width. A helix swells out of the tube over a residue, 0 to 1, and back
#   into it; a strand starts square at 1 and ends in an arrowhead a residue
#   long, from `arrow` down to 0
# - (ix, iy, iz): toward the axis a helix coils round, which tells its inner
#   face from its outer one
# `piece` numbers them along the run.
# `p` holds the run's points and `ss` its secondary structure.
#
# `guide` holds each residue's guide atom, its carbonyl O, where the file has
# one: a strand's ribbon lies in its residues' peptide planes, as PyMOL's
# does and Mol*'s very nearly, where without it the ribbon lies across the
# plane the trace bends in, as a helix's always does.
run_pieces <- function(run, p, ss, smooth, arrow = 1.5, guide = NULL) {
  n <- nrow(p)
  keep <- setdiff(names(run), c("x", "y", "depth"))
  ss <- drawn_ss(ss)
  element <- cumsum(c(TRUE, ss[-1] != ss[-n]))
  mid <- if (n >= 3) 2:(n - 1) else integer()
  centre <- trace_centre(p, ss)

  # A ribbon's direction across, from the trace alone: square to the plane
  # its residues bend in. Through a helix that lies on the cylinder the
  # residues coil round, where PyMOL's round helices lay their ribbon, and
  # through a strand in its sheet, where the pleats turn it over at every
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
  across <- unit3(across)
  # And from the peptide plane, which a residue's CA and carbonyl O share
  # with the next CA: in that plane, square to the line between the two CAs.
  # PyMOL lays a ribbon in this plane, whose normal is its orientation
  # vector, and Mol* across the line from C to O, which lies in it. The line
  # from CA to O does not: it leans out of a sheet by the pleat
  plane <- matrix(NA_real_, n, 3)
  if (!is.null(guide)) {
    step <- p[c(2:n, n), , drop = FALSE] - p[c(seq_len(n - 1), n - 1), , drop = FALSE]
    o <- guide - p
    plane <- unit3(o - step * (rowSums(o * step) / pmax(rowSums(step^2), 1e-9)))
  }
  in_plane <- is.finite(rowSums(plane))
  for (idx in split(seq_len(n), element)) {
    kind <- ss[idx[1]]
    if (kind == "C") next
    m <- length(idx)
    by_plane <- kind == "E" && all(in_plane[idx])
    a <- if (by_plane) plane[idx, , drop = FALSE] else across[idx, , drop = FALSE]
    if (kind == "H") {
      # the bends at a helix's two ends are half the coil's on either side
      a[1, ] <- a[2, ]
      a[m, ] <- a[m - 1, ]
    } else {
      # a strand's carbonyls, and the bends of its trace, alternate sides
      for (j in seq_len(m)[-1]) {
        if (sum(a[j, ] * a[j - 1, ]) < 0) a[j, ] <- -a[j, ]
      }
    }
    # Mol*'s weights for a strand's planes, (previous + 2 this + next) / 4;
    # wider for a helix's bends, which the coil's rise and fall tilt
    smoothed <- if (by_plane) {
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
  tangent <- unit3(pts[c(2:np, np), , drop = FALSE] - pts[c(1, 1:(np - 1)), , drop = FALSE])
  ends <- function(v, names) {
    out[names] <<- cbind(v[-np, , drop = FALSE], v[-1, , drop = FALSE])
  }
  ends(pts, c("x", "y", "depth", "xend", "yend", "depthend"))
  ends(tangent, c("tx", "ty", "tz", "txend", "tyend", "tzend"))
  out[c("sx", "sy", "sz", "sxend", "syend", "szend", "ix", "iy", "iz")] <- NA_real_
  out$wa <- out$wb <- 0
  out$kind <- ss[owner]
  out$piece <- seq_len(np - 1)

  # A residue is drawn from half way to the one before it to half way to the
  # next, as Mol* draws it, so a helix or strand takes its shape where it
  # takes its residues' colour. `from` and `to` are where each residue's
  # helix or strand starts and ends, counted in pieces along the run.
  ribbon <- out$kind != "C"
  if (!any(ribbon)) return(out)
  half <- sum(u0[seq_len(smooth)] < 0.5)
  first <- as.vector(tapply(seq_len(n), element, min))[element]
  last <- as.vector(tapply(seq_len(n), element, max))[element]
  from <- ifelse(first > 1, (first - 2) * smooth + half, 0)
  to <- ifelse(last < n, (last - 1) * smooth + half, (n - 1) * smooth)

  at <- seq_len(np - 1) - 1
  is_helix <- out$kind == "H"
  begun <- at - from[owner]
  left <- to[owner] - at
  swell <- function(q) smoothstep(pmin(pmax(q / smooth, 0), 1))
  head <- !is_helix & left <= smooth
  r <- which(ribbon)
  out$wa[r] <- ifelse(is_helix, swell(begun) * swell(left), ifelse(head, arrow * left / smooth, 1))[r]
  out$wb[r] <- ifelse(is_helix, swell(begun + 1) * swell(left - 1),
    ifelse(head, arrow * (left - 1) / smooth, 1))[r]

  # the ribbon's direction across, at each point of the curve, square to it
  node_interval <- c(interval, n - 1)
  node_u <- c(u0, 1)
  lerp <- function(v, i = node_interval, j = node_interval + 1) {
    v[i, , drop = FALSE] * (1 - node_u) + v[j, , drop = FALSE] * node_u
  }
  # the half step a ribbon reaches into coil keeps its end residue's direction
  iv <- seq_len(n - 1)
  near <- ifelse(ss[iv] != "C", iv, iv + 1)
  far <- ifelse(ss[iv + 1] != "C", iv + 1, iv)
  side <- lerp(across, near[node_interval], far[node_interval])
  side <- unit3(side - tangent * rowSums(side * tangent))
  out[r, c("sx", "sy", "sz")] <- side[r, , drop = FALSE]
  out[r, c("sxend", "syend", "szend")] <- side[r + 1, , drop = FALSE]
  toward_axis <- lerp(inward)
  h <- r[is_helix[r]]
  out[h, c("ix", "iy", "iz")] <- toward_axis[h, , drop = FALSE] + toward_axis[h + 1, , drop = FALSE]
  out
}

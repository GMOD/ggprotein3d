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
run_pieces <- function(run, p, ss, smooth, ribbon_width, arrow = 1.5,
                       guide = NULL, thickness = 0) {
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

  sm <- catmull_rom(centre, smooth)
  pts <- sm$points
  np <- nrow(pts)
  a <- pts[-np, , drop = FALSE]
  b <- pts[-1, , drop = FALSE]
  interval <- rep(seq_len(n - 1), each = smooth)
  u0 <- rep((seq_len(smooth) - 1) / smooth, n - 1)
  u1 <- u0 + 1 / smooth
  out <- run[sm$owner[-np], keep, drop = FALSE]
  out$x <- a[, 1]
  out$y <- a[, 2]
  out$xend <- b[, 1]
  out$yend <- b[, 2]
  out$depth <- (a[, 3] + b[, 3]) / 2
  out$xmin <- out$ymin <- out$xmax <- out$ymax <- NA_real_
  out$piece <- seq_len(np - 1)
  out$ribbon <- FALSE
  out$light <- 1
  out$bx <- out$by <- out$bxend <- out$byend <- NA_real_
  out$side_light <- out$spec <- out$side_spec <- 0
  out$inside <- out$cap <- FALSE

  ribbon <- ss[-n] != "C" & element[-n] == element[-1]
  if (!any(ribbon)) return(out)

  # half the ribbon's width at each interval's two ends: a helix swells out
  # of the tube and back into it, a strand starts square and ends in an
  # arrowhead
  iv <- seq_len(n - 1)
  joins <- function(other) ribbon[other] & element[other] == element[iv]
  first <- ribbon & !(iv > 1 & joins(pmax(iv - 1, 1)))
  last <- ribbon & !(iv < n - 1 & joins(pmin(iv + 1, n - 1)))
  is_helix <- ss[-n] == "H"
  w0 <- w1 <- ifelse(ribbon, ribbon_width / 2, 0)
  w0[first & is_helix] <- 0
  w1[last & is_helix] <- 0
  w0[last & !is_helix] <- arrow * ribbon_width / 2
  w1[last & !is_helix] <- 0
  ease <- function(u) ifelse(is_helix[interval], smoothstep(u), u)
  wa <- w0[interval] + (w1 - w0)[interval] * ease(u0)
  wb <- w0[interval] + (w1 - w0)[interval] * ease(u1)

  # the ribbon's direction across, at each point of the curve, square to it
  node_interval <- c(interval, n - 1)
  node_u <- c(u0, 1)
  lerp <- function(v) {
    v[node_interval, , drop = FALSE] * (1 - node_u) + v[node_interval + 1, , drop = FALSE] * node_u
  }
  tangent <- unit3(pts[c(2:np, np), , drop = FALSE] - pts[c(1, 1:(np - 1)), , drop = FALSE])
  side <- lerp(across)
  side <- unit3(side - tangent * rowSums(side * tangent))
  toward_axis <- lerp(inward)

  r <- which(ribbon[interval])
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
  out$inside[r] <- is_helix[interval[r]] &
    rowSums(normal * (toward_axis[r, , drop = FALSE] + toward_axis[r + 1, , drop = FALSE])) > 0
  # a strand's square start and its arrowhead's base are edges too
  out$cap[r] <- u0[r] == 0 & !is_helix[interval[r]] & (first | last)[interval[r]]
  out
}

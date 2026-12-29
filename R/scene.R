# The cartoon as a scene of flat polygons, for visible_order() to sort: the
# surfaces PyMOL and Mol* build as meshes, a tube round its curve, a helix as
# a flattened tube and a strand as a box, cut into the pieces
# geom_backbone()'s stat makes of each run. All in the page's frame, x and y
# on the page and z toward the viewer, in angstroms.
#
# Only what faces the viewer is built. A tube or helix is round, so the half
# of it turned to the viewer is found at each point of its curve and cut into
# strips along it; the strips' two outer edges are then its outline exactly,
# at any angle. A strand's box shows the two or three of its faces whose
# corners run anticlockwise on the page.
#
# An outline is geometry too: a fin along each edge where a surface turns out
# of sight, lying flat on the page just behind that edge. Whatever is nearer
# the viewer hides it and whatever is farther is drawn under it, which draws
# an outline wherever depth jumps, as PyMOL's ray_trace_mode 1 does, with no
# rule for which surface a line belongs to.

# How far behind its edge a fin lies
FIN_BEHIND <- 0.04
# The least half-width or radius anything is built with
THINNEST <- 0.02
# and how far in front of its face a crease's line does
CREASE_ABOVE <- 0.02
# Sides of the disc that rounds off a tube's end
CAP_SIDES <- 14
# Points across a strip its highlight is averaged over, which a strip a
# sixth of the tube wide is too coarse to carry on its middle alone
STRIP_SAMPLES <- 4
# A round piece is cut shorter where the half of it that shows turns by more
# than ROUND_TURN from one end to the other, as a helix's does where its
# ribbon passes edge-on, or its surface by more than ROUND_BEND, which
# shades a tight coil in steps; into ROUND_PARTS at most
ROUND_TURN <- pi / 8
ROUND_BEND <- pi / 30
ROUND_PARTS <- 6

# A piece's two ends, each `side` across and `up` through it, square to the
# curve. Coil has no side of its own and takes the page's, across the curve
# as the viewer sees it; so does a ribbon too short or too straight to have
# one, two residues or a run of them in a line, with no carbonyls to go by.
piece_frame <- function(tangent, side) {
  long <- rowSums(side^2)
  free <- !is.finite(long) | long < 1e-12
  if (any(free)) {
    across <- cbind(tangent[free, 2], -tangent[free, 1], 0)
    on_end <- rowSums(across^2) < 1e-12
    across[on_end, ] <- rep(c(1, 0, 0), each = sum(on_end))
    side[free, ] <- across
  }
  side <- unit3(side - tangent * rowSums(side * tangent))
  list(side = side, up = unit3(cross3(tangent, side)))
}

# Where round an oval cross-section it is nearest the viewer: the angle from
# `side` toward `up`. `a` and `b` are its half-width and half-thickness, the
# same for a tube.
nearest_angle <- function(frame, a, b) atan2(frame$up[, 3] / b, frame$side[, 3] / a)

# The half of an oval cross-section turned to the viewer, at `phi` round it
# from its nearest point: `x`, `y`, `z` of each, and the surface's direction
# `nx`, `ny`, `nz` there
visible_arc <- function(centre, frame, a, b, phi) {
  at <- outer(nearest_angle(frame, a, b), phi, "+")
  ca <- cos(at)
  sa <- sin(at)
  out <- list()
  for (k in 1:3) {
    out[[c("x", "y", "z")[k]]] <- centre[, k] + a * ca * frame$side[, k] + b * sa * frame$up[, k]
    out[[c("nx", "ny", "nz")[k]]] <- ca / a * frame$side[, k] + sa / b * frame$up[, k]
  }
  len <- sqrt(out$nx^2 + out$ny^2 + out$nz^2)
  out$nx <- out$nx / len
  out$ny <- out$ny / len
  out$nz <- out$nz / len
  out
}

# Collects a scene's polygons, each `add()` a batch of polygons of as many
# corners as its matrices have columns. `add()` returns each polygon's number
# in the scene, NA for one left out, and `order()` has one painted before
# another.
new_scene <- function() {
  batches <- list()
  count <- 0L
  first <- then <- integer()
  list(
    add = function(x, y, z, row, bright = 1, spec = 0, inside = FALSE,
                   ink = 0L, keep = TRUE) {
      n <- nrow(x)
      keep <- rep_len(keep, n) & is.finite(rowSums(x) + rowSums(y) + rowSums(z))
      index <- rep(NA_integer_, n)
      if (!any(keep)) return(index)
      index[keep] <- count + seq_len(sum(keep))
      count <<- count + sum(keep)
      pick <- function(v) rep_len(v, n)[keep]
      batches[[length(batches) + 1L]] <<- list(
        len = rep(ncol(x), sum(keep)),
        x = as.vector(t(x[keep, , drop = FALSE])), y = as.vector(t(y[keep, , drop = FALSE])),
        z = as.vector(t(z[keep, , drop = FALSE])),
        row = pick(row), bright = pick(bright), spec = pick(spec),
        inside = pick(inside), ink = pick(ink)
      )
      index
    },
    order = function(a, b) {
      ok <- !is.na(a) & !is.na(b)
      first <<- c(first, a[ok])
      then <<- c(then, b[ok])
    },
    polygons = function() {
      bind <- function(f) unlist(lapply(batches, `[[`, f), use.names = FALSE)
      p <- lapply(c(len = "len", x = "x", y = "y", z = "z", row = "row", bright = "bright",
        spec = "spec", inside = "inside", ink = "ink"), bind)
      p$first <- first
      p$then <- then
      p
    }
  )
}

# A polygon's area on the page from its corner matrices, above 0 where they
# run anticlockwise, which a face turned to the viewer's do
quad_area <- function(x, y) {
  k <- ncol(x)
  nxt <- c(2:k, 1)
  rowSums(x * y[, nxt, drop = FALSE] - x[, nxt, drop = FALSE] * y) / 2
}

# One coordinate of each of a polygon's corners, a column a corner
corner_matrix <- function(pts, k) {
  matrix(unlist(lapply(pts, function(p) p[, k]), use.names = FALSE), nrow = nrow(pts[[1]]))
}

# A fin `width` wide along the edge from a to b, out from it along the page
# by `na` at one end and `nb` at the other. Where `join_a` or `join_b` says
# the outline turns a corner at that end, a disc as wide rounds the corner,
# as a round join does a stroked line's. The surfaces that meet at the corner
# may slope away behind the disc, so it is painted before each of them, the
# polygons in `under`, whatever the image says of the two.
JOIN_SIDES <- 8
add_fins <- function(scene, a, b, na, nb, width, row, keep, join_a = FALSE, join_b = FALSE,
                     under = list()) {
  fin <- scene$add(
    cbind(a[, 1], b[, 1], b[, 1] + width * nb[, 1], a[, 1] + width * na[, 1]),
    cbind(a[, 2], b[, 2], b[, 2] + width * nb[, 2], a[, 2] + width * na[, 2]),
    cbind(a[, 3], b[, 3], b[, 3], a[, 3]) - FIN_BEHIND,
    row = row, ink = 1L, keep = keep
  )
  around <- seq(0, 2 * pi, length.out = JOIN_SIDES + 1)[-1]
  for (end in list(list(a, join_a), list(b, join_b))) {
    i <- which(rep_len(keep, nrow(a)) & rep_len(end[[2]], nrow(a)))
    if (!length(i)) next
    at <- end[[1]][i, , drop = FALSE]
    disc <- scene$add(
      at[, 1] + matrix(width * cos(around), length(i), JOIN_SIDES, byrow = TRUE),
      at[, 2] + matrix(width * sin(around), length(i), JOIN_SIDES, byrow = TRUE),
      matrix(at[, 3] - FIN_BEHIND - width, length(i), JOIN_SIDES),
      row = rep_len(row, nrow(a))[i], ink = 1L
    )
    for (surface in under) scene$order(disc, surface[i])
  }
  fin
}

# The direction across the page square to the edge from a to b, on the side
# away from `inner`
edge_outward <- function(a, b, inner) {
  along <- b[, 1:2, drop = FALSE] - a[, 1:2, drop = FALSE]
  out <- unit3(cbind(-along[, 2], along[, 1]))
  mid <- (a[, 1:2, drop = FALSE] + b[, 1:2, drop = FALSE]) / 2
  out * ifelse(rowSums(out * (mid - inner[, 1:2, drop = FALSE])) < 0, -1, 1)
}

#' The polygons of a cartoon
#'
#' @param d The pieces `StatBackbone` makes, in angstroms: each from
#'   (`x`, `y`, `depth`) to (`xend`, `yend`, `depthend`), with the curve's
#'   direction (`tx`...) and the ribbon's across it (`sx`...) at both ends,
#'   its `kind`, and `wa` and `wb`, how far it has swollen from tube to
#'   ribbon at each end; and `ra`, `rb`, the tube's radius there.
#' @param half_width,half_thick Half a ribbon's width and thickness.
#' @param strand_half_width Half a strand's width, where it is not a helix's.
#' @param outline,crease Width of an outline's line and of a crease's; 0 for
#'   none.
#' @param strips Strips a tube's visible half is cut into.
#' @return Polygons in long form (`len`, `x`, `y`, `z`), each with the `row`
#'   of `d` it draws, how brightly it is lit (`bright`, `spec`, `inside`),
#'   `ink` (0 a surface, 1 an outline, 2 a crease), and the pairs `first`,
#'   `then` to paint in that order.
#' @noRd
cartoon_scene <- function(d, half_width, half_thick, outline = 0, crease = 0, strips = 6,
                          strand_half_width = half_width) {
  scene <- new_scene()
  n <- nrow(d)
  if (!n) return(scene$polygons())
  # a ribbon or tube of no width or thickness has no surface to light
  half_thick <- max(half_thick, THINNEST)
  half_width <- max(half_width, THINNEST)
  strand_half_width <- max(strand_half_width, THINNEST)
  d$ra <- pmax(d$ra, THINNEST)
  d$rb <- pmax(d$rb, THINNEST)
  box <- d$kind == "E"
  # the piece before each along its run, and after
  prev <- c(NA, seq_len(n)[-n])
  prev[c(TRUE, d$piece[-1] != d$piece[-n] + 1)] <- NA
  nxt <- c(seq_len(n)[-1], NA)
  nxt[is.na(c(prev[-1], NA))] <- NA
  plate <- d$kind == "B"
  if (any(!box & !plate)) round_pieces(scene, d, which(!box & !plate), prev, nxt, half_width, half_thick, outline, strips)
  if (any(box)) box_pieces(scene, d, which(box), prev, strand_half_width, half_thick, outline, crease)
  if (any(plate)) base_plates(scene, d, which(plate), outline)
  scene$polygons()
}

# Half the thickness of a base's plate, in angstroms, PyMOL's
# cartoon_ring_width
PLATE_HALF <- 0.125
# The rings of a base, by the row of `ring` each corner is, and the edge the two
# of a purine share, by the corner of each it starts at
BASE_RINGS <- list(list(corners = 1:6, shared = 4), list(corners = c(5, 4, 9, 8, 7), shared = 1))

# A nucleotide's base: a plate over each of its rings, whose face toward the
# viewer shows and those of its sides that are turned to them. The pieces
# `plate` of d.
base_plates <- function(scene, d, plate, outline) {
  purine <- vapply(d$ring[plate], nrow, 1L) == 9
  solid <- !(d$clear[plate] %||% logical(length(plate))) %in% TRUE
  for (r in seq_along(BASE_RINGS)) {
    use <- if (r == 1) seq_along(plate) else which(purine)
    if (!length(use)) next
    row <- plate[use]
    k <- length(BASE_RINGS[[r]]$corners)
    corner <- lapply(BASE_RINGS[[r]]$corners, function(j) do.call(rbind, lapply(d$ring[row], function(m) m[j, ])))
    centre <- Reduce(`+`, corner) / k
    ahead <- c(2:k, 1)
    normal <- unit3(Reduce(`+`, lapply(seq_len(k), function(j) cross3(corner[[j]] - centre, corner[[ahead[j]]] - centre))))
    # the way round it runs with the normal; toward the viewer, a face's corners
    # run anticlockwise, and away from them the other way
    way <- ifelse(normal[, 3] < 0, -1, 1)
    up <- normal * way * PLATE_HALF
    top <- lapply(corner, `+`, up)
    under <- lapply(corner, `-`, up)
    lit <- lighting(normal * way)
    face <- scene$add(corner_matrix(top, 1), corner_matrix(top, 2), corner_matrix(top, 3), row = row,
      bright = lit$bright, spec = lit$spec, keep = abs(quad_area(corner_matrix(top, 1), corner_matrix(top, 2))) > 1e-6)
    outer <- purine[use]
    side <- shows <- vector("list", k)
    for (j in seq_len(k)) {
      a <- j
      b <- ahead[j]
      out <- unit3(cross3(corner[[b]] - corner[[a]], normal))
      # the edge a purine's two rings share has no side
      real <- !(outer & j == BASE_RINGS[[r]]$shared)
      shows[[j]] <- ifelse(real, out[, 3] > 1e-3, NA)
      pts <- list(top[[a]], top[[b]], under[[b]], under[[a]])
      lit <- lighting(out)
      side[[j]] <- scene$add(corner_matrix(pts, 1), corner_matrix(pts, 2), corner_matrix(pts, 3), row = row,
        bright = lit$bright, spec = lit$spec, keep = shows[[j]] %in% TRUE)
    }
    if (outline <= 0) next
    for (j in seq_len(k)) {
      a <- j
      b <- ahead[j]
      # along the edge where the plate turns out of sight: the far edge of a side
      # that shows, and the face's own where none does
      seen <- shows[[j]] %in% TRUE
      from <- top[[a]]
      to <- top[[b]]
      from[seen, ] <- under[[a]][seen, ]
      to[seen, ] <- under[[b]][seen, ]
      owner <- ifelse(seen, side[[j]], face)
      out <- edge_outward(from, to, centre)
      scene$order(add_fins(scene, from, to, out, out, outline, row = row, keep = !is.na(shows[[j]]),
        join_a = solid[use], join_b = solid[use], under = c(list(face), side)), owner)
      # and down the plate's corner, between a side that shows and one that does not
      turns <- (seen != (shows[[b]] %in% TRUE)) & !is.na(shows[[j]]) & !is.na(shows[[b]])
      out <- edge_outward(top[[b]], under[[b]], centre)
      scene$order(add_fins(scene, top[[b]], under[[b]], out, out, outline, row = row, keep = turns),
        ifelse(seen, side[[j]], side[[b]]))
    }
  }
}

# Coil, and a helix swelling out of it into an oval: the pieces `round` of d
round_pieces <- function(scene, d, round, prev, nxt, half_width, half_thick, outline, strips) {
  helix <- d$kind[round] == "H"
  oval <- function(r, w, to) r + (to - r) * ifelse(helix, w, 0)
  at_start <- list(
    centre = as.matrix(d[round, c("x", "y", "depth")]), tangent = as.matrix(d[round, c("tx", "ty", "tz")]),
    side = as.matrix(d[round, c("sx", "sy", "sz")]),
    a = oval(d$ra[round], d$wa[round], half_width), b = oval(d$ra[round], d$wa[round], half_thick)
  )
  at_end <- list(
    centre = as.matrix(d[round, c("xend", "yend", "depthend")]),
    tangent = as.matrix(d[round, c("txend", "tyend", "tzend")]),
    side = as.matrix(d[round, c("sxend", "syend", "szend")]),
    a = oval(d$rb[round], d$wb[round], half_width), b = oval(d$rb[round], d$wb[round], half_thick)
  )
  # toward the viewer, at each end: the middle of the half that shows
  facing <- function(e) {
    f <- piece_frame(e$tangent, e$side)
    at <- nearest_angle(f, e$a, e$b)
    list(angle = at, toward = f$side * cos(at) + f$up * sin(at))
  }
  fa <- facing(at_start)
  fb <- facing(at_end)
  turn <- abs((fb$angle - fa$angle + pi) %% (2 * pi) - pi)
  turn[abs(at_start$a - at_start$b) + abs(at_end$a - at_end$b) < 1e-9] <- 0
  angle <- function(a, b) acos(pmin(pmax(rowSums(a * b), -1), 1))
  bend <- pmax(angle(fa$toward, fb$toward), angle(at_start$tangent, at_end$tangent))
  parts <- pmin(pmax(ceiling(turn / ROUND_TURN), ceiling(bend / ROUND_BEND), 1), ROUND_PARTS)
  parts[!is.finite(parts)] <- 1
  # each piece's parts, the ends of each `u` of the way along it
  of <- rep.int(seq_along(round), parts)
  cut <- function(u) {
    mix <- function(a, b) a * (1 - u) + b * u
    list(
      centre = mix(at_start$centre[of, , drop = FALSE], at_end$centre[of, , drop = FALSE]),
      tangent = unit3(mix(at_start$tangent[of, , drop = FALSE], at_end$tangent[of, , drop = FALSE])),
      side = mix(at_start$side[of, , drop = FALSE], at_end$side[of, , drop = FALSE]),
      a = mix(at_start$a[of], at_end$a[of]), b = mix(at_start$b[of], at_end$b[of])
    )
  }
  ea <- cut((sequence(parts) - 1) / parts[of])
  eb <- cut(sequence(parts) / parts[of])
  row <- round[of]
  # the strips' edges, and the points between them their light is read at
  fine <- strips * STRIP_SAMPLES
  phi <- seq(-pi / 2, pi / 2, length.out = fine + 1)
  arc_a <- visible_arc(ea$centre, piece_frame(ea$tangent, ea$side), ea$a, ea$b, phi)
  arc_b <- visible_arc(eb$centre, piece_frame(eb$tangent, eb$side), eb$a, eb$b, phi)
  toward_axis <- as.matrix(d[row, c("ix", "iy", "iz")])
  edge <- seq(1, fine + 1, by = STRIP_SAMPLES)
  strip <- vector("list", strips)
  for (k in seq_len(strips)) {
    i <- edge[k]
    j <- edge[k + 1]
    x <- cbind(arc_a$x[, i], arc_a$x[, j], arc_b$x[, j], arc_b$x[, i])
    y <- cbind(arc_a$y[, i], arc_a$y[, j], arc_b$y[, j], arc_b$y[, i])
    z <- cbind(arc_a$z[, i], arc_a$z[, j], arc_b$z[, j], arc_b$z[, i])
    bright <- spec <- normal <- 0
    between <- if (j - i > 1) (i + 1):(j - 1) else c(i, j)
    for (m in between) {
      for (arc in list(arc_a, arc_b)) {
        nm <- cbind(arc$nx[, m], arc$ny[, m], arc$nz[, m])
        lit <- lighting(nm)
        bright <- bright + lit$bright
        spec <- spec + lit$spec
        normal <- normal + nm
      }
    }
    inside <- helix[of] & rowSums(normal * toward_axis) > 0
    # a strip whose corners run clockwise is one turning over, between two
    # ends that show different halves, and is as much a part of the surface
    strip[[k]] <- scene$add(x, y, z, row = row, bright = bright / (2 * length(between)),
      spec = spec / (2 * length(between)), inside = inside %in% TRUE, keep = abs(quad_area(x, y)) > 1e-9)
  }
  if (outline > 0) {
    # an outline down each side, out from the surface where it turns away,
    # which is square to the line of sight there, so along the page
    for (k in c(1, fine + 1)) {
      owner <- strip[[if (k == 1) 1 else strips]]
      fin <- add_fins(scene,
        cbind(arc_a$x[, k], arc_a$y[, k], arc_a$z[, k]), cbind(arc_b$x[, k], arc_b$y[, k], arc_b$z[, k]),
        unit3(cbind(arc_a$nx[, k], arc_a$ny[, k])), unit3(cbind(arc_b$nx[, k], arc_b$ny[, k])),
        outline, row = row, keep = !is.na(owner))
      scene$order(fin, owner)
    }
  }
  # A tube's end is rounded off, where no more tube follows it: a disc as
  # wide as the tube, at the depth of its middle, which the tube's own
  # strips cover wherever they reach. What is under it shows through one that is
  # not opaque: that has no outline's disc under its own, and bonds that meet at
  # an atom have one disc between them
  capped <- character()
  clear <- (d$clear %||% logical(nrow(d))) %in% TRUE
  around <- seq(0, 2 * pi, length.out = CAP_SIDES + 1)[-1]
  is_round <- d$kind != "E"
  # nor has one that runs on into a strand, whose box its disc would show through
  runs_on <- function(neighbour) clear[round] & !is.na(neighbour[round])
  cap <- function(open, end, r) {
    i <- which(open)
    see <- clear[round[i]]
    place <- paste(end$centre[i, 1], end$centre[i, 2], end$centre[i, 3])
    again <- see & (duplicated(place) | place %in% capped)
    capped <<- c(capped, place[see])
    i <- i[!again]
    see <- see[!again]
    if (!length(i)) return()
    disc <- function(radius, behind, ink, keep = TRUE) {
      scene$add(
        end$centre[i, 1] + outer(radius, cos(around)), end$centre[i, 2] + outer(radius, sin(around)),
        matrix(end$centre[i, 3] - behind, length(i), CAP_SIDES),
        row = round[i], bright = lighting(c(0, 0, 1))$bright, ink = ink, keep = keep)
    }
    face <- disc(r[i], FIN_BEHIND, 0L)
    if (outline > 0) scene$order(disc(r[i] + outline, 2 * FIN_BEHIND, 1L, keep = !see), face)
  }
  cap(!is_round[prev[round]] %in% TRUE & !runs_on(prev), at_start, d$ra[round])
  cap(!is_round[nxt[round]] %in% TRUE & !runs_on(nxt), at_end, d$rb[round])
}

# A strand: a box, whose corners at each end are numbered round it, 1 and 2
# on its upper face and 3 and 4 on its lower. Face f lies between corners f
# and f + 1: upper, one side, lower, the other side. The pieces `strand` of d.
box_pieces <- function(scene, d, strand, prev, half_width, half_thick, outline, crease) {
  m <- length(strand)
  across <- c(1, -1, -1, 1)
  through <- c(1, 1, -1, -1)
  start <- as.matrix(d[strand, c("x", "y", "depth")])
  end <- as.matrix(d[strand, c("xend", "yend", "depthend")])
  tangent <- as.matrix(d[strand, c("tx", "ty", "tz")])
  fa <- piece_frame(tangent, as.matrix(d[strand, c("sx", "sy", "sz")]))
  fb <- piece_frame(as.matrix(d[strand, c("txend", "tyend", "tzend")]),
    as.matrix(d[strand, c("sxend", "syend", "szend")]))
  corners <- function(centre, frame, w) {
    lapply(1:4, function(q) centre + frame$side * (across[q] * w) + frame$up * (through[q] * half_thick))
  }
  wa <- half_width * d$wa[strand]
  wb <- half_width * d$wb[strand]
  qa <- corners(start, fa, wa)
  qb <- corners(end, fb, wb)
  middle <- (start + end) / 2
  face_normal <- lapply(list(fa$up + fb$up, -(fa$side + fb$side), -(fa$up + fb$up), fa$side + fb$side), unit3)
  face_mid <- lapply(1:4, function(f) {
    g <- f %% 4 + 1
    (qa[[f]] + qa[[g]] + qb[[f]] + qb[[g]]) / 4
  })
  # Each face's polygons, by the edge of it each lies along: its start, the
  # corner after it, its end and its own corner. A side face is one polygon
  # on all four. An upper or lower face is four triangles about its middle:
  # a twisting ribbon's piece is not flat, and one plane through it would
  # leave a step in depth at each piece's end, where two ribbons lying on
  # each other would show through in stripes.
  face <- vector("list", 4)
  shows <- matrix(FALSE, m, 4)
  for (f in 1:4) {
    g <- f %% 4 + 1
    ring <- list(qa[[f]], qa[[g]], qb[[g]], qb[[f]])
    shows[, f] <- quad_area(corner_matrix(ring, 1), corner_matrix(ring, 2)) > 1e-9
    lit <- lighting(face_normal[[f]])
    put <- function(pts) {
      x <- corner_matrix(pts, 1)
      y <- corner_matrix(pts, 2)
      scene$add(x, y, corner_matrix(pts, 3), row = strand, bright = lit$bright, spec = lit$spec,
        keep = shows[, f] & quad_area(x, y) > 1e-9)
    }
    face[[f]] <- if (f %in% c(1, 3)) {
      lapply(1:4, function(k) put(list(ring[[k]], ring[[k %% 4 + 1]], face_mid[[f]])))
    } else {
      rep(list(put(ring)), 4)
    }
  }
  # the strand's piece before each, where the box runs on at the same width
  before <- match(prev[strand], strand)
  joined <- !is.na(before) & abs(d$wb[strand][before] - d$wa[strand]) < 1e-9
  after <- match(seq_len(m), before)
  after[!joined[after] %in% TRUE] <- NA
  # Where it does not, the box steps out: a strand's square start, or the
  # base of its arrowhead, wider than the strand behind it. The step faces
  # back down the strand, and is the box's whole end or its two flanges,
  # either side of the strand behind.
  narrow <- ifelse(is.na(before), 0, half_width * d$wb[strand][before])
  stepped <- !joined & wa > 0
  qi <- lapply(1:4, function(q) start + fa$side * (across[q] * narrow) + fa$up * (through[q] * half_thick))
  flange <- list(list(qi[[1]], qa[[1]], qa[[4]], qi[[4]]), list(qi[[2]], qi[[3]], qa[[3]], qa[[2]]))
  step_mid <- lapply(flange, function(pts) Reduce(`+`, pts) / 4)
  step_shows <- stepped & quad_area(corner_matrix(flange[[1]], 1), corner_matrix(flange[[1]], 2)) > 1e-9
  back <- lighting(-tangent)
  step_face <- lapply(flange, function(pts) {
    scene$add(corner_matrix(pts, 1), corner_matrix(pts, 2), corner_matrix(pts, 3), row = strand,
      bright = back$bright, spec = back$spec, keep = step_shows)
  })
  if (outline <= 0) return()

  # the surfaces that meet at a piece's corners: its own, and the piece's
  # before it
  own <- unique(c(unlist(face, recursive = FALSE), step_face))
  meet <- c(own, lapply(own, function(k) k[before]))
  # a corner's disc lies under the outlines that meet at it, and would show
  # through ones that are not opaque as a dot
  solid <- !(d$clear[strand] %||% logical(m)) %in% TRUE
  # an outline along the edge from a to b, out from the polygon `owner`,
  # whose middle is `within`, and past the edge's ends where `corner_a` and
  # `corner_b` say it ends at a corner of the box
  line <- function(a, b, within, owner, where, corner_a = TRUE, corner_b = TRUE) {
    if (!any(where)) return()
    out <- edge_outward(a, b, within)
    scene$order(add_fins(scene, a, b, out, out, outline, row = strand, keep = where,
      join_a = corner_a & solid, join_b = corner_b & solid, under = meet), owner)
  }
  # Down each corner, between the two faces it joins: an outline where one
  # of them shows, mitred to the next piece's, and a crease where both do,
  # drawn on the upper or lower face, the wide one
  for (q in 1:4) {
    f <- q
    g <- (q + 2) %% 4 + 1
    edge <- shows[, f] != shows[, g]
    if (any(edge)) {
      out <- edge_outward(qa[[q]], qb[[q]], middle)
      out_a <- out_b <- out
      # mitred where the next piece's outline runs on down the same corner
      runs_a <- joined & (edge[before] %in% TRUE)
      runs_b <- !is.na(after) & (edge[after] %in% TRUE)
      out_a[runs_a, ] <- unit3(out[runs_a, , drop = FALSE] + out[before[runs_a], , drop = FALSE])
      out_b[runs_b, ] <- unit3(out[runs_b, , drop = FALSE] + out[after[runs_b], , drop = FALSE])
      # and rounded where it turns onto the step's edge
      fin <- add_fins(scene, qa[[q]], qb[[q]], out_a, out_b, outline, row = strand, keep = edge,
        join_a = stepped & solid, under = meet)
      # face f lies along this corner by its fourth edge, face g by its second
      scene$order(fin, ifelse(shows[, f], face[[f]][[4]], face[[g]][[2]]))
    }
    onto <- if (f %in% c(1, 3)) f else g
    both <- shows[, f] & shows[, g] & 2 * pmin(wa, wb) > 3 * crease
    if (crease > 0 && any(both)) {
      into <- -edge_outward(qa[[q]], qb[[q]], face_mid[[onto]])
      mark <- crease_marks(scene, qa[[q]], qb[[q]], into, crease, face_mid[[onto]], strand, both)
      scene$order(face[[onto]][[if (onto == f) 4 else 2]], mark)
    }
  }
  for (f in 1:4) {
    g <- f %% 4 + 1
    # across a face's start, where the box runs on: an outline where the
    # face has turned out of sight on one side of it, a ribbon bending
    # over its own horizon; one seen end-on there, as a face turning past
    # the line of sight is, has no length to outline
    folds <- joined & shows[, f] != shows[before, f] &
      sqrt(rowSums((qa[[g]][, 1:2, drop = FALSE] - qa[[f]][, 1:2, drop = FALSE])^2)) > outline
    folds[is.na(folds)] <- FALSE
    line(qa[[f]], qa[[g]], face_mid[[f]], face[[f]][[1]], folds & shows[, f], FALSE, FALSE)
    theirs <- which(folds & !shows[, f])
    if (length(theirs)) {
      within <- face_mid[[f]]
      within[theirs, ] <- face_mid[[f]][before[theirs], , drop = FALSE]
      owner <- face[[f]][[1]]
      owner[theirs] <- face[[f]][[3]][before[theirs]]
      line(qa[[f]], qa[[g]], within, owner, seq_len(m) %in% theirs, FALSE, FALSE)
    }
    # and where it steps out: against the step, along the stretch of the
    # edge the step lies on, which is a side face's whole edge and an upper
    # or lower face's two ends, either side of the strand behind
    at_step <- stepped & shows[, f] != step_shows
    if (!any(at_step)) next
    parts <- switch(f,
      list(list(qa[[1]], qi[[1]], 1, TRUE, FALSE), list(qi[[2]], qa[[2]], 2, FALSE, TRUE)),
      list(list(qa[[2]], qa[[3]], 2, TRUE, TRUE)),
      list(list(qa[[3]], qi[[3]], 2, TRUE, FALSE), list(qi[[4]], qa[[4]], 1, FALSE, TRUE)),
      list(list(qa[[4]], qa[[1]], 1, TRUE, TRUE))
    )
    for (part in parts) {
      k <- part[[3]]
      within <- face_mid[[f]]
      within[!shows[, f], ] <- step_mid[[k]][!shows[, f], , drop = FALSE]
      line(part[[1]], part[[2]], within, ifelse(shows[, f], face[[f]][[1]], step_face[[k]]), at_step,
        corner_a = part[[4]], corner_b = part[[5]])
    }
  }
  # and down the arrowhead's point, where its two sides meet
  line(qb[[1]], qb[[4]], middle, ifelse(shows[, 2], face[[2]][[3]], face[[4]][[3]]),
    wb <= 1e-9 & shows[, 2] != shows[, 4], FALSE, FALSE)
}

# A crease's line: a strip `width` wide along the edge from a to b, lying
# just above the triangle that edge makes with `on`, the middle of the face
# it marks
crease_marks <- function(scene, a, b, into, width, on, row, keep) {
  normal <- unit3(cross3(b - a, on - a))
  # the triangle's depth at a point of the page; one seen nearly edge-on is
  # read as no steeper than 20 to 1
  nz <- ifelse(abs(normal[, 3]) < 0.05, 0.05, abs(normal[, 3])) * ifelse(normal[, 3] < 0, -1, 1)
  depth_at <- function(p) a[, 3] - rowSums(normal[, 1:2, drop = FALSE] * (p - a[, 1:2, drop = FALSE])) / nz
  pa <- a[, 1:2, drop = FALSE] + width * into
  pb <- b[, 1:2, drop = FALSE] + width * into
  scene$add(
    cbind(a[, 1], b[, 1], pb[, 1], pa[, 1]), cbind(a[, 2], b[, 2], pb[, 2], pa[, 2]),
    cbind(a[, 3], b[, 3], depth_at(pb), depth_at(pa)) + CREASE_ABOVE,
    row = row, ink = 2L, keep = keep
  )
}

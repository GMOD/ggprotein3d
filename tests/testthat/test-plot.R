library(ggplot2)

test_that("ggprotein projects residues and keeps the structure", {
  p <- ggprotein(af())
  expect_true(all(c("px", "py", "depth", "depth_cue", "protein_pos") %in% names(p$data)))
  expect_equal(range(p$data$depth_cue), c(0, 1))
  meta <- attr(p$data, "protein3d")
  expect_s3_class(meta$structure, "protein_structure")
  # the projection is a proper rotation: distances survive it
  d <- p$data
  i <- 1:2
  expect_equal(
    sqrt(sum(diff(as.matrix(d[i, c("x", "y", "z")]))^2)),
    sqrt(sum(diff(as.matrix(d[i, c("px", "py", "depth")]))^2))
  )
  expect_equal(det(meta$view$rotation), 1)
})

test_that("protein_view turns the projection", {
  a <- ggprotein(af())$data
  b <- ggprotein(af(), view = protein_view(spin = 90))$data
  expect_equal(b$px, -a$py, tolerance = 1e-9)
  expect_equal(b$py, a$px, tolerance = 1e-9)
})

test_that("geom_backbone draws one tube per run, broken at gaps", {
  s <- tup()
  b <- layer_data(ggprotein(s) + geom_backbone(smooth = 2, cartoon = FALSE))
  expect_true(all(c("x", "y", "xend", "yend", "depth", "depthend") %in% names(b)))
  expect_true(all(b$kind[!b$rung] == "C"))
  # no piece of tube spans a gap, and the DNA draws as well as the protein
  len <- sqrt((b$xend - b$x)^2 + (b$yend - b$y)^2)
  expect_lt(max(len), 4.4)
  expect_setequal(unique(b$chain), c("A", "B", "C", "E", "F"))
  expect_silent(drawn(ggprotein(s) + geom_backbone()))
  expect_silent(drawn(ggprotein(s) + geom_backbone(outline = NA)))
})

test_that("the trace's own shape gives its helices and strands", {
  r <- af()$residues
  ss <- trace_ss(as.matrix(r[, c("x", "y", "z")]), rep(1, nrow(r)))
  # p53's tetramerization helix, a strand of its DNA-binding domain and its
  # disordered N terminus
  expect_true(all(ss[337:354] == "H"))
  expect_true(all(ss[157:162] == "E"))
  expect_true(all(ss[1:10] == "C"))
  # turned in space, the trace reads the same
  turn <- rotation_about("y", 40) %*% rotation_about("x", 70)
  expect_equal(trace_ss(as.matrix(r[, c("x", "y", "z")]) %*% turn, rep(1, nrow(r))), ss)
  # DNA has neither
  d <- tup()$residues
  d <- d[d$chain %in% c("E", "F"), ]
  expect_true(all(trace_ss(as.matrix(d[, c("x", "y", "z")]), d$chain) == "C"))
})

test_that("a helix or strand draws as ribbon as wide as asked, coil as tube", {
  b <- layer_data(ggprotein(af()) + geom_backbone(ribbon_width = 2, strand_width = 3))
  # ribbon where the residues' ss says, and nowhere else
  expect_setequal(unique(b$kind), c("C", "H", "E"))
  expect_true(all(b$ss[b$kind != "C"] == b$kind[b$kind != "C"]))
  none <- layer_data(ggprotein(af()) + geom_backbone(aes(ss = "C")))
  expect_true(all(none$kind == "C"))
  # a tube has no direction across it, and a ribbon one square to its curve
  expect_true(all(is.na(b$sx[b$kind == "C"])))
  rib <- b[b$kind != "C", ]
  expect_equal(rib$sx^2 + rib$sy^2 + rib$sz^2, rep(1, nrow(rib)))
  expect_equal(rib$sx * rib$tx + rib$sy * rib$ty + rib$sz * rib$tz, rep(0, nrow(rib)))
  # a helix swells to its full width and no wider, and a strand's arrowhead
  # is half as wide again
  expect_equal(range(c(b$wa, b$wb)[b$kind == "H"]), c(0, 1))
  expect_equal(max(b$wa[b$kind == "E"]), 1.5)
  expect_true(all(b$wa[b$kind == "C"] == 0))
  # the panel makes room for the ribbon either side of its curve
  expect_equal(max(b$xmax - pmax(b$x, b$xend)), 1.5 * 3 / 2)
  expect_true(all(b$cue >= 0 & b$cue <= 1))
  # the disordered N terminus stays tube
  expect_true(all(b$kind[b$seq <= 10] == "C"))
  # and on the page no polygon lies farther from the curve than the
  # arrowhead reaches, with its thickness
  p <- cartoon_polygons(b, 2, ribbon_width = 2, strand_width = 3, outline = NA)
  reach <- sqrt((1.5 * 3 / 2)^2 + 0.25^2)
  expect_gte(min(p$x), min(b$x) - reach)
  expect_lte(max(p$x), max(b$x) + reach)
})

test_that("a helix splines round, at Mol*'s tension", {
  # an ideal alpha helix: 100 degrees and 1.5 angstroms a residue, 2.3 out
  turn <- (1:12) * 100 * pi / 180
  p <- cbind(2.3 * cos(turn), 2.3 * sin(turn), 1.5 * (1:12))
  from_axis <- function(tension) {
    s <- trace_spline(p, 10, tension)$points[21:91, ]
    min(sqrt(rowSums(s[, 1:2]^2)))
  }
  expect_gt(from_axis(HELIX_TENSION), 2.3 * 0.98)
  # Catmull-Rom cuts each corner
  expect_lt(from_axis(0.5), 2.3 * 0.85)
  # and passes through every residue either way
  expect_equal(trace_spline(p, 4, 0.5)$points[seq(1, 45, 4), ], p)
  expect_equal(trace_spline(p, 4, HELIX_TENSION)$points[seq(1, 45, 4), ], p)
})

test_that("a residue is drawn in one shape, from half way to each neighbour", {
  b <- layer_data(ggprotein(tup()) + geom_backbone())
  b <- b[!b$rung, ]
  shapes <- tapply(b$kind, paste(b$chain, b$seq), function(x) length(unique(x)))
  expect_true(all(shapes == 1))
  # a strand between two stretches of coil: ribbon from half a residue
  # before its first residue to half a residue after its last
  n <- 9
  p <- cbind(3.3 * seq_len(n), 0, 0)
  ss <- c("C", "C", "E", "E", "E", "E", "C", "C", "C")
  guide <- p + cbind(0, rep(2.3, n), 0)
  run <- data.frame(x = p[, 1], y = 0, depth = 0, colour = "grey", seq = seq_len(n))
  s <- run_pieces(run, p, ss, 4, guide = guide)
  expect_equal(s$kind == "E", s$seq %in% 3:6)
  expect_equal(range(s$piece[s$kind == "E"]), c(7, 22))
  # square at its start, and an arrowhead over its last residue, down to a
  # point
  expect_equal(s$wa[s$piece %in% 7:18], rep(1, 12))
  expect_equal(s$wa[s$piece %in% 19:22], 1.5 * c(1, 0.75, 0.5, 0.25))
  expect_equal(s$wb[s$piece %in% 19:22], 1.5 * c(0.75, 0.5, 0.25, 0))
  # each piece ends where the next starts
  expect_equal(s$xend[-nrow(s)], s$x[-1])
  expect_equal(s$txend[-nrow(s)], s$tx[-1])
  # a helix swells over its first residue and back over its last
  bend <- seq_len(n) * 20 * pi / 180
  p <- cbind(10 * sin(bend), 0, 10 * cos(bend))
  run <- data.frame(x = p[, 1], y = 0, depth = p[, 3], colour = "grey", seq = seq_len(n))
  h <- run_pieces(run, p, sub("E", "H", ss), 4)
  expect_equal(h$wa[h$piece %in% c(7, 11:19)], c(0, rep(1, 9)))
  expect_equal(h$wb[h$piece == 22], 0)
  expect_true(all(diff(h$wa[h$piece %in% 7:11]) > 0))
  expect_true(all(diff(h$wa[h$piece %in% 19:22]) < 0))
  # its ribbon lies across the plane its residues bend in, here an arc
  # toward and away from the viewer, so across the page
  expect_equal(abs(h$sy[h$kind == "H"]), rep(1, sum(h$kind == "H")))
  # and it knows which way its axis lies: toward the middle of the arc
  mid <- h[h$piece == 15, ]
  expect_lt(mid$ix * mid$x + mid$iz * mid$depth, 0)
})

test_that("the front of a structure keeps its color, and the back fades", {
  expect_equal(fog_at(c(1, 0.8, 0.55), 0.6), c(0, 0, 0))
  expect_equal(fog_at(0, 0.6), 0.6)
  expect_equal(fog_at(0.275, 0.6), 0.3)
})

test_that("two ribbons passing through each other each show on the side they are nearer on", {
  # two strands along x on the same line, each tilted about it the other
  # way, so one is nearer above the line and the other below
  n <- 8
  i <- seq_len(n)
  p <- cbind(3.3 * i, 0, 0)
  strand <- function(tilt, colour, chain) {
    data.frame(x = p[, 1], y = 0, depth = 0, chain = chain, seq = i, ss = "E", colour = colour,
      guide_x = p[, 1] + 1.65, guide_y = cos(tilt), guide_depth = sin(tilt), nucleotide = FALSE)
  }
  d <- rbind(strand(0.3, "red", "A"), strand(-0.3, "blue", "B"))
  pieces <- StatBackbone$compute_panel(d, NULL, smooth = 4)
  pieces$linewidth <- NA
  pieces$alpha <- NA
  shown <- cartoon_polygons(pieces, 4, shade = 0, fog = 0, outline = NA)
  # along the middle of the strands, either side of the line they cross on
  px <- rep(seq(8, 20, by = 0.5), 2)
  py <- rep(c(0.7, -0.7), each = length(px) / 2)
  top <- shown$fill[shows_at(shown, px, py)]
  expect_equal(unique(top[py > 0]), "#FF0000FF")
  expect_equal(unique(top[py < 0]), "#0000FFFF")
  # and each was cut along that line, not painted whole over the other
  start <- polygon_starts(shown$len)
  y_of <- function(k) shown$y[start[k] + 0:(shown$len[k] - 1)]
  on_line <- vapply(seq_along(shown$len), function(k) any(abs(y_of(k)) < 1e-6), NA)
  expect_true(any(on_line))
})

test_that("geom_residue joins residue tables by residue, site or protein position", {
  p <- ggprotein(map_protein(tup(), p53()))
  by_res <- layer_data(p + geom_residue(data = data.frame(residue = 248)), 1)
  expect_equal(by_res$site, "A:248")
  by_site <- layer_data(p + geom_residue(data = data.frame(site = c("B:248", "C:273"))), 1)
  expect_equal(by_site$site, c("B:248", "C:273"))
  by_pos <- layer_data(p + geom_residue(data = data.frame(protein_pos = 175)), 1)
  expect_equal(by_pos$site, "A:175")
  # a ligand's site is its own copy's chain and number, not every ZN
  ligands <- layer_data(p + geom_residue(data = ~ subset(.x, !polymer)), 1)
  expect_length(unique(ligands$site), 3)
  expect_true(all(grepl("^[ABC]:\\d+$", ligands$site)))
  # a variant outside the CDS has no protein position and marks nothing
  na_pos <- layer_data(p + geom_residue(data = data.frame(protein_pos = c(248, NA))), 1)
  expect_equal(na_pos$site, "A:248")
  expect_error(
    layer_data(p + geom_residue(data = data.frame(x = 1)), 1),
    "chain, residue, protein_pos or site"
  )
  expect_error(
    layer_data(p + geom_residue(data = data.frame(site = "A248")), 1),
    "chain:residue"
  )
  expect_equal(parse_sites(c("A:100A", "B:-3"))$ins_code, c("A", ""))
  # a filter that keeps no residue draws nothing rather than failing
  expect_equal(nrow(layer_data(p + geom_residue(data = ~ subset(.x, chain == "Z")), 1)), 0)
})

test_that("a table's structure column names which of a plot's structures it marks", {
  s <- tup()
  p <- ggprotein(list(crystal = s, model = s))
  at <- function(...) layer_data(p + geom_residue(data = data.frame(residue = 248, chain = "A", ...)), 1)$structure_index
  expect_equal(at(), 1)
  expect_equal(at(structure = "model"), 2)
  expect_equal(at(structure = c("model", "crystal")), c(2, 1))
  # a column of something else is only that
  expect_equal(at(structure = "1TUP"), 1)
  # and of a residue by its number alone, on each one's mapped chain
  m <- map_protein(s, p53())
  mapped <- ggprotein(list(crystal = m, model = s))
  two <- layer_data(mapped + geom_residue(data = data.frame(residue = 248, structure = "model")), 1)
  expect_equal(two$structure_index, 2)
})

test_that("an empty table of residues draws nothing, with a warning", {
  p <- ggprotein(tup()) + geom_residue(data = data.frame(residue = integer()))
  expect_warning(ggplot2::ggplotGrob(p), "no residue of the data")
})

test_that("geom_residue_label writes the residue as cited by default", {
  p <- ggprotein(tup()) + geom_residue_label(data = data.frame(residue = 248))
  expect_silent(ggplotGrob(p))
  lab <- layer_data(p, 1)
  expect_equal(lab$label_default, "R248")
  # the label is set off its residue, with a leader back to it
  grob <- layer_grob(p + geom_residue_label(data = data.frame(residue = 248), nudge_x = 4), 2)[[1]]
  expect_true(any(vapply(grob$children, inherits, NA, "segments")))
  expect_equal(layer_data(p, 1)$y, layer_data(ggprotein(tup()) + geom_residue(data = data.frame(residue = 248)), 1)$y)
})

test_that("each label takes a nudge of its own", {
  # out of the structure's order, and one not set off
  own <- data.frame(residue = c(273, 175, 248), dx = c(1, 0, -3), dy = c(2, 0, 4))
  p <- ggprotein(af()) + geom_backbone()
  given <- p + geom_residue_label(data = own, nudge_x = own$dx, nudge_y = own$dy)
  mapped <- p + geom_residue_label(aes(nudge_x = dx, nudge_y = dy), data = own)
  for (q in list(given, mapped)) {
    d <- layer_data(q, 2)
    expect_equal(d$label_default, c("R273", "R175", "R248"))
    expect_equal(d$nudge_x, own$dx)
    expect_equal(d$nudge_y, own$dy)
    # a leader to each label but the one that is not set off
    expect_length(layer_grob(q, 2)[[1]]$children[[1]]$x0, 2)
    offsets <- lapply(Filter(function(m) m$mark == "text", plot_view(q)$marks), `[[`, ".offset")
    expect_equal(offsets, list(c(1, 2), c(0, 0), c(-3, 4)))
  }
})

test_that("a nudge is the caller's, then the mapping's, then the default", {
  own <- data.frame(residue = c(273, 9999, 175), dx = c(1, 2, NA), .row = c("a", "b", "c"))
  p <- ggprotein(af()) + geom_backbone()
  d <- layer_data(p + aes(nudge_x = 5) + geom_residue_label(aes(label = .row), data = own), 2)
  expect_equal(d$nudge_x, c(5, 5))
  expect_equal(d$nudge_y, c(3, 3))
  expect_equal(d$label, c("a", "c"))
  # one that is missing leaves its label out of the plot and of the 3D views
  q <- p + geom_residue_label(aes(nudge_x = dx), data = own)
  expect_warning(ggplotGrob(q), "Removed 1 row")
  expect_length(plot_view(q)$marks, 1)
})

test_that("geom_distance measures between CA atoms", {
  s <- tup()
  d <- layer_data(ggprotein(s) + geom_distance("A:248", "B:248"), 2)
  r <- s$residues
  a <- r[r$chain == "A" & r$residue == 248, c("x", "y", "z")]
  b <- r[r$chain == "B" & r$residue == 248, c("x", "y", "z")]
  expect_equal(d$label, sprintf("%.1f \u00c5", sqrt(sum((a - b)^2))))
  expect_error(
    layer_data(ggprotein(s) + geom_distance("A:248", "Q:1"), 1),
    "lacks: Q:1"
  )
})

test_that("a ribbon turns its face across its residues' carbonyls", {
  # a pleated strand along x, pleats in the x-y plane, its carbonyls
  # alternating along y: the ribbon lies flat on the page across y, where
  # without them it would lie across the plane of its pleats, edge-on
  n <- 7
  i <- seq_len(n)
  p <- cbind(3.3 * i, 0.9 * (-1)^i, 0)
  guide <- p + cbind(0, 2.3 * (-1)^i, 0)
  run <- data.frame(x = p[, 1], y = p[, 2], depth = 0, colour = "grey")
  across <- function(b, k) stats::median(abs(b[[k]][b$piece < 4 * 5]))
  by_carbonyl <- run_pieces(run, p, rep("E", n), 5, guide = guide)
  by_bend <- run_pieces(run, p, rep("E", n), 5)
  expect_equal(across(by_carbonyl, "sy"), 1, tolerance = 0.01)
  expect_equal(across(by_bend, "sz"), 1, tolerance = 0.01)
})

test_that("a strand's ribbon lies in its sheet, and a helix's on its cylinder", {
  # a strand along x in a sheet flat on the page, its pleats toward and away
  # from the viewer. Each carbonyl O lies in the peptide plane, beside the
  # middle of the step to the next CA, so the line to it from CA leans out
  # of the sheet by the pleat; the ribbon lies flat all the same
  n <- 9
  i <- seq_len(n)
  p <- cbind(3.3 * i, 0, 0.9 * (-1)^i)
  o <- cbind(3.3 * (i + 0.5), 1.7 * (-1)^i, 0)
  run <- data.frame(x = p[, 1], y = 0, depth = p[, 3], colour = "grey")
  strand <- run_pieces(run, p, rep("E", n), 4, guide = o)
  expect_equal(abs(strand$sy[strand$piece <= 24]), rep(1, 24), tolerance = 1e-4)
  # an ideal alpha helix seen down its axis: the ribbon is on the cylinder,
  # so it shows only the 20 degrees it climbs by, whichever way its
  # carbonyls lean
  turn <- (1:14) * 100 * pi / 180
  p <- cbind(2.3 * cos(turn), 2.3 * sin(turn), 1.5 * (1:14))
  lean <- cbind(-0.9 * cos(turn), -0.9 * sin(turn), 1.2)
  run <- data.frame(x = p[, 1], y = p[, 2], depth = p[, 3], colour = "grey")
  helix <- run_pieces(run, p, rep("H", 14), 4, guide = p + lean)
  on_page <- sqrt(helix$sx^2 + helix$sy^2)[helix$piece %in% 13:40]
  expect_lt(stats::median(on_page), 0.4)
  expect_equal(helix$sx, run_pieces(run, p, rep("H", 14), 4)$sx)
})

test_that("a ribbon shows a side as thick as asked", {
  # a strand along x seen edge-on, its ribbon toward the viewer: all that
  # shows is its side, as tall on the page as the ribbon is thick
  f <- straight_run(8)
  pieces <- run_pieces(f$run, f$p, rep("E", 8), 4, guide = sweep(f$p, 2, c(1.65, 0, 2), "+"))
  pieces$rung <- FALSE
  pieces$linewidth <- NA
  pieces$alpha <- NA
  pieces$cue <- 1
  tall <- function(thick) diff(range(cartoon_polygons(pieces, 4, ribbon_thickness = thick, outline = NA)$y))
  expect_equal(tall(0.8), 0.8)
  expect_equal(tall(0.3), 0.3)
  # and an outline adds its width on each side, in mm on a page of 4 mm to
  # the angstrom
  lined <- cartoon_polygons(pieces, 4, ribbon_thickness = 0.8, outline_width = 0.4)
  expect_equal(diff(range(lined$y)), 0.8 + 2 * 0.4 / 4)
})

test_that("on a small page the outline thins with the tube", {
  f <- straight_run(6)
  pieces <- with_radius(run_pieces(f$run, f$p, rep("C", 6), 4))
  tall <- function(mm) diff(range(cartoon_polygons(pieces, mm, tube_radius = 0.3, outline_width = 0.2)$y))
  # a tube of 0.6 angstroms is 1.2 mm wide at 2 mm to the angstrom, and
  # its outline the 0.2 mm asked for
  expect_equal(tall(2), 0.6 + 2 * 0.2 / 2)
  # and 0.24 mm wide at 0.4, its outline two fifths of that
  expect_equal(tall(0.4), 0.6 + 2 * 0.4 * 0.6)
  # a linewidth sets the tube's width in mm at any scale
  pieces$linewidth <- 1
  expect_equal(tall(0.4), (1 + 2 * 0.2) / 0.4)
})

test_that("a nucleic acid draws a rung across each base", {
  s <- tup()
  b <- layer_data(ggprotein(s) + geom_backbone())
  rung <- b[b$rung, ]
  nucleotides <- sum(s$residues$polymer & s$residues$chain %in% c("E", "F"))
  expect_equal(nrow(rung), 3 * nucleotides)
  expect_setequal(unique(rung$chain), c("E", "F"))
  expect_false(any(b$rung[b$chain %in% c("A", "B", "C")]))
  expect_false(any(layer_data(ggprotein(s) + geom_backbone(rungs = FALSE))$rung))
  # a plate to each base, of its ring's six atoms or nine, and none of the ladder
  plates <- b[b$kind == "B", ]
  expect_equal(nrow(plates), nucleotides)
  r <- s$residues[s$residues$nucleotide, ]
  purines <- sum(r$residue_name %in% c("DA", "DG"))
  expect_equal(unname(c(table(vapply(plates$ring, nrow, 1L)))), c(nucleotides - purines, purines))
  # flat, and so read off the right atoms in the right order
  thick <- vapply(plates$ring, function(m) svd(sweep(m, 2, colMeans(m)))$d[3], 0)
  expect_lt(max(thick), 0.3)
  sides <- vapply(plates$ring, function(m) max(sqrt(rowSums((m[1:6, ] - m[c(2:6, 1), ])^2))), 0)
  expect_lt(max(sides), 1.6)
  ladder <- layer_data(ggprotein(s) + geom_backbone(bases = FALSE))
  expect_equal(nrow(ladder[ladder$rung, ]), 3 * nucleotides)
  expect_false(any(ladder$kind == "B"))
})

test_that("a table's own columns stand in for none of the plot's", {
  own <- data.frame(residue = c(175, 248), depth = c(9999, 30), aa = "Arg", polymer = "no", px = 0)
  p <- ggprotein(af())
  plain <- layer_data(p + geom_residue_label(data = own["residue"]))
  joined <- layer_data(p + geom_residue_label(data = own))
  keep <- c("x", "y", "depth", "cue", "site", "label_default")
  expect_equal(joined[keep], plain[keep])
  # and are there to map
  expect_equal(layer_data(p + geom_residue(aes(size = I(depth)), data = own))$size, c(9999, 30))
})

test_that("each sphere is painted whole before the next", {
  g <- sphere_grob(c(0.2, 0.8), 0.5, grid::unit(c(2, 4), "mm"), c("red", "blue"), c("black", "grey"), 0.6)
  k <- length(SPHERE_RINGS) + 2
  expect_length(g$x, 2 * k)
  expect_equal(g$gp$col, c("black", rep(NA, k - 1), "grey", rep(NA, k - 1)))
  expect_equal(as.numeric(g$r)[c(1, k + 1)], c(2, 4))
  red <- grDevices::col2rgb(g$gp$fill)
  expect_true(all(red["red", 1:(k - 1)] > red["blue", 1:(k - 1)]))
  expect_true(all(red["blue", k + 1:(k - 1)] > red["red", k + 1:(k - 1)]))
})

test_that("a label's leader sets off at the page's angle, whatever the panel's shape", {
  p <- ggprotein(af()) + geom_backbone() +
    geom_residue_label(data = data.frame(residue = 248), nudge_x = 6, nudge_y = 6)
  line <- layer_grob(p, 2)[[1]]$children[[1]]
  off <- function(u) as.numeric(sub(".*[+]([-0-9.]+)mm.*", "\\1", gsub("sum\\(|\\)|native|, ", "+", as.character(u))))
  expect_equal(off(line$x0), off(line$y0))
})

test_that("a cartoon takes any smooth, and no outline as NULL or NA", {
  p <- function(...) ggprotein(tup()) + geom_backbone(..., data = ~ subset(.x, chain == "B"))
  expect_equal(nrow(layer_data(p(smooth = 0))), nrow(layer_data(p(smooth = 1))))
  expect_equal(layer_data(p(smooth = 2.6)), layer_data(p(smooth = 3)))
  expect_silent(drawn(p(outline = NULL)))
})

test_that("a view centered on a chain the structure lacks is refused", {
  expect_error(ggprotein(tup(), view = protein_view(chains = "Z")), "no chain Z")
})

test_that("a site that is missing names no residue, and a distance needs pairs", {
  p <- ggprotein(af()) + geom_backbone()
  hot <- data.frame(site = c("A:175", NA))
  expect_equal(layer_data(p + geom_residue(data = hot), 2)$site, "A:175")
  expect_error(geom_distance("A:175", c("A:248", "A:273")), "1 of `a` and 2 of `b`")
})

test_that("two entities under one author chain id each draw", {
  f <- tempfile(fileext = ".cif")
  atom <- function(entity, seq) {
    sprintf("ATOM CA ALA E%d %d %d %d A %f %d 0", entity, entity, seq, 100 * entity + seq, seq * 3.8, 40 * entity)
  }
  writeLines(c("data_x", "loop_", paste0("_atom_site.", c("group_PDB", "label_atom_id", "label_comp_id",
    "label_asym_id", "label_entity_id", "label_seq_id", "auth_seq_id", "auth_asym_id", "Cartn_x", "Cartn_y",
    "Cartn_z")), atom(1, 1:6), atom(2, 1:6)), f)
  s <- read_structure(f)
  pieces <- layer_data(ggprotein(s) + geom_backbone(smooth = 1))
  # five steps in each
  expect_equal(nrow(pieces), 10)
  expect_equal(nrow(layer_data(ggprotein(list(a = s, b = s)) + geom_backbone(smooth = 1))), 20)
})

test_that("fog fades toward the theme's background, unless the layer names one", {
  faded <- function(theme, ...) {
    p <- ggprotein(tup()) + geom_backbone(colour = "red", fog = 1, shade = 0, outline = NA, ...) + theme
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grobs <- ggplot2::ggplotGrob(p)$grobs
    cartoon <- NULL
    find <- function(g) {
      if (inherits(g, "backbone_cartoon")) cartoon <<- g
      for (child in g$children) find(child)
    }
    for (g in grobs) find(g)
    cartoon$cartoons[[1]]$look$background
  }
  dark <- ggplot2::theme(plot.background = ggplot2::element_rect(fill = "grey10"))
  panel <- ggplot2::theme(panel.background = ggplot2::element_rect(fill = "navy"))
  expect_equal(faded(ggplot2::theme()), "white")
  expect_equal(faded(dark), "grey10")
  expect_equal(faded(dark + panel), "navy")
  expect_equal(faded(dark, background = "pink"), "pink")
  script <- pymol_script(ggprotein(tup()) + geom_backbone() + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "black")), "s.cif")
  expect_true("set_color ggp_bg, [0, 0, 0]" %in% script)
})

test_that("a label's leader leaves its residue toward the label on a flipped plot", {
  p <- ggprotein(tup()) + geom_residue_label(data = data.frame(site = "B:248"), nudge_x = 0, nudge_y = 5)
  leader <- function(p) {
    g <- ggplot2::layer_grob(p)[[1]]$children[[1]]
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    mm <- function(u) grid::convertUnit(u - grid::unit(as.numeric(grid::convertX(u, "native")) * 0, "native"), "mm", valueOnly = TRUE)
    c(x = mm(g$x1) - mm(g$x0), y = mm(g$y1) - mm(g$y0))
  }
  up <- leader(p)
  expect_equal(up[["x"]], 0, tolerance = 1e-6)
  across <- leader(suppressMessages(p + ggplot2::coord_flip()))
  expect_equal(across[["y"]], 0, tolerance = 1e-6)
})

test_that("a backbone layer whose data is empty leaves the plot's legend standing", {
  p <- ggprotein(tup()) + geom_backbone(ggplot2::aes(colour = chain)) +
    geom_backbone(ggplot2::aes(colour = chain), data = ~ subset(.x, chain == "none"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_s3_class(ggplot2::ggplotGrob(p), "gtable")
})

test_that("a reversed axis draws the plot's mirror image", {
  # the carbonyls a strand lies along, and a base's atoms, turn over with the residues
  p <- ggprotein(tup()) + geom_backbone(smooth = 2)
  a <- layer_data(p)
  b <- layer_data(p + ggplot2::scale_x_reverse())
  strand <- a$kind == "E"
  expect_equal(-b$sx[strand] * sign(b$sy[strand]), a$sx[strand] * sign(a$sy[strand]), tolerance = 1e-6)
  plate <- which(a$kind == "B")
  mirrored <- lapply(b$ring[plate], function(m) m %*% diag(c(-1, 1, 1)))
  expect_equal(mirrored, a$ring[plate], tolerance = 1e-6)
})

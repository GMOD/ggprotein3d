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
  expect_true(all(c("x", "y", "xend", "yend", "depth") %in% names(b)))
  expect_false(any(b$ribbon))
  # no piece of tube spans a gap, and the DNA draws as well as the protein
  len <- sqrt((b$xend - b$x)^2 + (b$yend - b$y)^2)
  expect_lt(max(len), 4.4)
  expect_setequal(unique(b$chain), c("A", "B", "C", "E", "F"))
  expect_silent(ggplotGrob(ggprotein(s) + geom_backbone()))
  expect_silent(ggplotGrob(ggprotein(s) + geom_backbone(outline = NA)))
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
  b <- layer_data(ggprotein(af()) + geom_backbone(ribbon_width = 3))
  # ribbon where the residues' ss says, and nowhere else
  expect_setequal(unique(b$ss[b$ribbon]), c("H", "E"))
  none <- layer_data(ggprotein(af()) + geom_backbone(aes(ss = "C")))
  expect_false(any(none$ribbon))
  rib <- b[b$ribbon, ]
  expect_gt(nrow(rib), 0)
  expect_true(all(is.na(b$xmin[!b$ribbon])))
  wide <- function(x, y, xo, yo) sqrt((x - xo)^2 + (y - yo)^2)
  # on the page a ribbon is no wider than its arrowhead, half as wide again
  expect_lte(max(wide(rib$x, rib$y, rib$xmin, rib$ymin)), 4.5 + 1e-9)
  expect_true(all(rib$light >= 0 & rib$light <= 1))
  expect_true(all(b$cue >= 0 & b$cue <= 1))
  # the disordered N terminus stays tube
  expect_false(any(b$ribbon[b$seq <= 10]))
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
  shapes <- tapply(b$ribbon, paste(b$chain, b$seq), function(x) length(unique(x)))
  expect_true(all(shapes == 1))
  # a strand between two stretches of coil: ribbon from half a residue
  # before its first residue to half a residue after its last
  n <- 9
  p <- cbind(3.3 * seq_len(n), 0, 0)
  ss <- c("C", "C", "E", "E", "E", "E", "C", "C", "C")
  guide <- p + cbind(0, rep(2.3, n), 0)
  run <- data.frame(x = p[, 1], y = 0, depth = 0, colour = "grey", seq = seq_len(n))
  s <- run_pieces(run, p, ss, 4, 3, guide = guide)
  expect_equal(s$ribbon, s$seq %in% 3:6)
  expect_equal(range(s$piece[s$ribbon]), c(7, 22))
  # square at its start, and an arrowhead over its last residue
  wide <- sqrt((s$x - s$xmin)^2 + (s$y - s$ymin)^2)
  expect_equal(wide[s$piece %in% 7:18], rep(3, 12))
  expect_equal(wide[s$piece %in% 19:22], 4.5 * c(1, 0.75, 0.5, 0.25))
  expect_equal(s$piece[s$cap], c(7, 19))
  # a helix swells over its first residue and back over its last. Its
  # ribbon lies across the plane its residues bend in, here an arc toward
  # and away from the viewer
  bend <- seq_len(n) * 20 * pi / 180
  p <- cbind(10 * sin(bend), 0, 10 * cos(bend))
  run <- data.frame(x = p[, 1], y = 0, depth = p[, 3], colour = "grey", seq = seq_len(n))
  h <- run_pieces(run, p, sub("E", "H", ss), 4, 3)
  wide <- sqrt((h$x - h$xmin)^2 + (h$y - h$ymin)^2)
  expect_equal(wide[h$piece %in% c(7, 11:19)], c(0, rep(3, 9)))
  expect_true(all(diff(wide[h$piece %in% 7:11]) > 0))
  expect_true(all(diff(wide[h$piece %in% 19:22]) < 0))
})

test_that("the front of a structure keeps its color, and the back fades", {
  expect_equal(fog_at(c(1, 0.8, 0.55), 0.6), c(0, 0, 0))
  expect_equal(fog_at(0, 0.6), 0.6)
  expect_equal(fog_at(0.275, 0.6), 0.3)
})

test_that("of two runs lying on each other, the one in front is drawn nearer", {
  # two strands 0.2 apart in depth, rising toward the viewer, the back one's
  # residues half a step along from the front one's
  i <- 1:10
  front <- cbind(3.3 * i, 0, 2 * i + 0.2)
  back <- cbind(3.3 * (i + 0.5), 0, 2 * (i + 0.5))
  offset <- coincident_offset(rbind(front, back), rep(1:2, each = 10))
  expect_true(all(offset[1:10] > 0))
  expect_true(all(offset[11:20] < 0))
  # one run alone, or two apart, are left where they are
  expect_equal(coincident_offset(front, rep(1, 10)), rep(0, 10))
  apart <- sweep(back, 2, c(0, 6, 0), "+")
  expect_equal(coincident_offset(rbind(front, apart), rep(1:2, each = 10)), rep(0, 20))
  # its pieces are drawn that much nearer, all of them
  run <- data.frame(x = front[, 1], y = 0, depth = front[, 3], colour = "grey")
  near <- run_pieces(run, front, rep("C", 10), 4, 3, offset = offset[1:10])
  flat <- run_pieces(run, front, rep("C", 10), 4, 3)
  expect_equal(near$depth - flat$depth, rep(COINCIDENT_OFFSET, nrow(flat)))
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
  wide <- function(b) {
    r <- b[b$ribbon & b$piece < 4 * 5, ]
    median(sqrt((r$x - r$xmin)^2 + (r$y - r$ymin)^2))
  }
  by_carbonyl <- run_pieces(run, p, rep("E", n), 5, 3, guide = guide)
  by_bend <- run_pieces(run, p, rep("E", n), 5, 3)
  expect_equal(wide(by_carbonyl), 3, tolerance = 0.05)
  expect_lt(wide(by_bend), 0.1)
})

test_that("a strand's ribbon lies in its sheet, and a helix's on its cylinder", {
  wide <- function(b) {
    r <- b[b$ribbon, ]
    stats::median(sqrt((r$x - r$xmin)^2 + (r$y - r$ymin)^2))
  }
  # a strand along x in a sheet flat on the page, its pleats toward and away
  # from the viewer. Each carbonyl O lies in the peptide plane, beside the
  # middle of the step to the next CA, so the line to it from CA leans out
  # of the sheet by the pleat; the ribbon lies flat all the same
  n <- 9
  i <- seq_len(n)
  p <- cbind(3.3 * i, 0, 0.9 * (-1)^i)
  o <- cbind(3.3 * (i + 0.5), 1.7 * (-1)^i, 0)
  run <- data.frame(x = p[, 1], y = 0, depth = p[, 3], colour = "grey")
  strand <- run_pieces(run, p, rep("E", n), 4, 3, guide = o)
  expect_equal(wide(strand[strand$piece <= 24, ]), 3, tolerance = 0.01)
  # an ideal alpha helix seen down its axis: the ribbon is on the cylinder,
  # so it shows only the 20 degrees it climbs by, whichever way its
  # carbonyls lean
  turn <- (1:14) * 100 * pi / 180
  p <- cbind(2.3 * cos(turn), 2.3 * sin(turn), 1.5 * (1:14))
  lean <- cbind(-0.9 * cos(turn), -0.9 * sin(turn), 1.2)
  run <- data.frame(x = p[, 1], y = p[, 2], depth = p[, 3], colour = "grey")
  helix <- run_pieces(run, p, rep("H", 14), 4, 3, guide = p + lean)
  expect_lt(wide(helix[helix$piece %in% 13:40, ]), 3 * 0.4)
  expect_equal(helix$x, run_pieces(run, p, rep("H", 14), 4, 3)$x)
})

test_that("a ribbon shows a side as thick as asked", {
  b <- layer_data(ggprotein(tup()) + geom_backbone(ribbon_thickness = 0.8))
  rib <- b[b$ribbon, ]
  side <- sqrt((rib$xmin - rib$bx)^2 + (rib$ymin - rib$by)^2)
  expect_lte(max(side), 0.8 + 1e-9)
  # edge-on somewhere, so its side shows nearly whole
  expect_gt(max(side), 0.6)
  expect_true(all(rib$side_light >= 0 & rib$side_light <= 1))
  flat <- layer_data(ggprotein(tup()) + geom_backbone(ribbon_thickness = 0))
  expect_true(all(is.na(flat$bx)))
  expect_silent(ggplotGrob(ggprotein(tup()) + geom_backbone(ribbon_thickness = 0)))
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
})

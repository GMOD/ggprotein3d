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
  b <- layer_data(ggprotein(s) + geom_backbone(smooth = 2))
  expect_true(all(c("x", "y", "xend", "yend", "depth") %in% names(b)))
  # no piece of tube spans a gap, and the DNA draws as well as the protein
  len <- sqrt((b$xend - b$x)^2 + (b$yend - b$y)^2)
  expect_lt(max(len), 4.4)
  expect_setequal(unique(b$chain), c("A", "B", "C", "E", "F"))
  expect_silent(ggplotGrob(ggprotein(s) + geom_backbone()))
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

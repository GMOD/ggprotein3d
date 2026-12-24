library(ggplot2)

moved <- function(s, rotation, shift) {
  for (cols in list(c("x", "y", "z"), c("gx", "gy", "gz"))) {
    s$residues[, cols] <- as.matrix(s$residues[, cols]) %*% t(rotation) +
      rep(shift, each = nrow(s$residues))
  }
  s
}

test_that("kabsch finds the rotation and translation between two point sets", {
  set.seed(1)
  p <- matrix(rnorm(60), ncol = 3)
  rotation <- rotation_about("y", 40) %*% rotation_about("x", 70)
  q <- p %*% t(rotation) + rep(c(5, -3, 2), each = nrow(p))
  fit <- kabsch(p, q)
  expect_equal(fit$rotation, rotation)
  expect_equal(fit$translation, c(5, -3, 2))
  # a mirror image is fitted by a proper rotation, never a reflection
  expect_equal(det(kabsch(p, p %*% diag(c(1, 1, -1)))$rotation), 1)
})

test_that("superpose puts a moved copy back on its structure", {
  s <- tup()
  away <- moved(s, rotation_about("z", 25) %*% rotation_about("x", -60), c(30, 10, -20))
  expect_message(back <- superpose(away, s), "superposed on 196 of 196 shared CA atoms, RMSD 0.00")
  expect_s3_class(back, "protein_structure")
  expect_equal(back$residues[, c("x", "y", "z")], s$residues[, c("x", "y", "z")], tolerance = 1e-6)
  # each residue's guide atom moves with it
  expect_equal(back$residues[, c("gx", "gy", "gz")], s$residues[, c("gx", "gy", "gz")], tolerance = 1e-6)
  # a mapping comes back a mapping, moved
  m <- suppressMessages(superpose(map_protein(away, p53()), map_protein(s, p53())))
  expect_s3_class(m, "protein_mapping")
  expect_equal(m$structure$residues$x, s$residues$x, tolerance = 1e-6)
})

test_that("superpose fits a model on a crystal through the protein they share", {
  expect_message(fit <- superpose(af(), tup()), "superposed on")
  sup <- attr(fit, "superposition")
  expect_lt(sup$rmsd, 1)
  expect_equal(sup$shared, 196)
  expect_lt(sup$pairs, sup$shared)
  expect_equal(det(sup$rotation), 1)
  # R248 of the model lands on R248 of chain A, whatever each file numbers it
  a <- fit$residues[fit$residues$residue == 248, c("x", "y", "z")]
  b <- subset(tup()$residues, chain == "A" & residue == 248)[, c("x", "y", "z")]
  expect_lt(sqrt(sum((a - b)^2)), 2)
  # every pair fitted is no better a fit than the core alone
  all_pairs <- attr(suppressMessages(superpose(af(), tup(), cycles = 0)), "superposition")
  expect_equal(all_pairs$pairs, 196)
  expect_gt(all_pairs$rmsd, sup$rmsd)
  # one region fits on its residues alone
  region <- attr(suppressMessages(superpose(af(), tup(), on = 100:150, cycles = 0)), "superposition")
  expect_equal(region$shared, 51)
  expect_error(superpose(af(), tup(), on = 1:2), "a fit needs three")
  expect_error(
    superpose(map_protein(af(), substr(p53(), 90, 300)), map_protein(tup(), p53())),
    "same sequence"
  )
})

test_that("ggprotein draws several structures in the first one's frame", {
  crystal <- tup()
  fit <- suppressMessages(superpose(af(), crystal))
  p <- ggprotein(list(crystal = crystal, model = fit))
  d <- p$data
  expect_equal(levels(d$structure), c("crystal", "model"))
  alone <- ggprotein(crystal)$data
  expect_equal(d$px[d$structure == "crystal"], alone$px)
  expect_true(all(d$depth_cue >= 0 & d$depth_cue <= 1))
  # the model's protein positions are in the crystal's protein
  expect_false(all(is.na(d$protein_pos[d$structure == "model"])))
  # each structure's chain A is its own run of backbone
  b <- layer_data(p + geom_backbone(aes(colour = structure)))
  expect_true(all(c("crystal A", "model A") %in% unique(b$chain)))
  expect_silent(ggplotGrob(p + geom_backbone(aes(colour = structure))))
  # a residue table and a distance name the first structure's residues
  site <- layer_data(p + geom_residue(data = data.frame(residue = 248)), 1)
  expect_equal(site$site, "A:248")
  expect_equal(nrow(layer_data(p + geom_distance("A:248", "B:248"), 1)), 1)
  # unnamed, structures take their ids
  expect_equal(levels(ggprotein(list(crystal, fit))$data$structure), c("1TUP", "AF-P04637-F1"))
  expect_error(ggprotein(list(1, 2)), "a list of them")
})

test_that("a moved structure keeps the whole move from its file", {
  s <- tup()
  away <- moved(s, rotation_about("z", 25), c(30, 10, -20))
  once <- suppressMessages(superpose(away, s))
  twice <- suppressMessages(superpose(once, moved(s, rotation_about("x", 50), c(1, 2, 3))))
  from_file <- as.matrix(away$residues[, c("x", "y", "z")]) %*% t(twice$transform$rotation) +
    rep(twice$transform$translation, each = nrow(away$residues))
  expect_equal(unname(from_file), unname(as.matrix(twice$residues[, c("x", "y", "z")])), tolerance = 1e-6)
})

test_that("several structures reach the 3D view and PyMOL", {
  fit <- suppressMessages(superpose(af(), tup()))
  p <- ggprotein(list(crystal = tup(), model = fit), view = protein_view(chains = "A")) +
    geom_backbone(aes(colour = structure), data = ~ subset(.x, chain == "A" & residue %in% 94:292)) +
    scale_colour_manual(values = c(crystal = "#5b9bd5", model = "#e69f00")) +
    geom_residue(data = data.frame(residue = 248))
  spec <- protein3d_spec(p)
  # the view superposes them itself, through the first structure's protein
  expect_length(spec$structures, 2)
  expect_null(names(spec$structures))
  expect_equal(spec$structures[[2]]$userProvidedTranscriptSequence,
    spec$structures[[1]]$userProvidedTranscriptSequence)
  expect_equal(spec$encoding$color$field, "structure")
  # the plot's colors, in the order the view deals its structures
  expect_equal(spec$encoding$color$scale$range, list("#5B9BD5", "#E69F00"))
  expect_equal(spec$encoding$color$scale$names, list("crystal", "model"))
  expect_null(spec$encoding$color$scale$domain)
  # each draws what the plot draws of it
  expect_equal(spec$structures[[1]]$chains, list("A"))
  expect_null(spec$structures[[2]]$chains)
  expect_equal(spec$structures[[2]]$filter, list(list(field = "residue", gte = 94, lte = 292)))
  expect_equal(spec$marks[[1]]$site, "A:248")
  expect_silent(jsonlite::toJSON(spec, auto_unbox = TRUE, null = "null"))

  script <- pymol_script(p, structure_file = c("crystal.cif", "model.cif"))
  expect_length(grep("^/cmd.load", script), 2)
  # the model is moved as superpose() moved it, and only its drawn residues show
  expect_length(grep("^/cmd.transform_selection\\('s2', .*homogenous=1", script), 1)
  expect_true("hide cartoon, (s or s2)" %in% script)
  expect_true(any(grepl("^show cartoon, s2 and chain A and resi 94\\+95", script)))
  expect_false(any(grepl("^show cartoon, s and chain B", script)))
  expect_true(any(grepl("^color ggp\\d+, s2 and chain A", script)))
  expect_error(pymol_script(p, structure_file = "crystal.cif"), "a structure_file for each")
  # the camera frames the drawn chain, not the whole crystal
  meta <- attr(p$data, "protein3d")
  expect_lt(max(view_fit(meta, backbone_residues(p))$half), max(view_fit(meta)$half))

  # a value by protein position is the first structure's mapped chain's, and
  # its copies' where that resolves no residue; the DNA has none
  expect_warning(by_pos <- protein3d_spec(ggprotein(list(crystal = tup(), model = fit)) +
    geom_backbone(aes(colour = protein_pos))), "gives 42 of")
  expect_equal(by_pos$transform[[1]]$type, "lookup")
  expect_length(by_pos$transform[[1]]$from$values, 219)
})

test_that("a mark on a later structure's residue names that structure", {
  p <- ggprotein(list(crystal = tup(), copy = tup())) +
    geom_backbone(aes(colour = structure), data = ~ subset(.x, chain == "A")) +
    geom_residue(data = ~ subset(.x, structure == "copy" & residue_name == "ZN" & chain == "A")) +
    geom_residue(data = ~ subset(.x, structure == "crystal" & chain == "A" & residue == 248)) +
    geom_residue_label(data = ~ subset(.x, structure == "copy" & residue_name == "ZN" & chain == "A"))
  spec <- protein3d_spec(p)
  expect_equal(spec$marks[[1]]$site, "A:951")
  expect_equal(spec$marks[[1]]$structure, 1L)
  expect_null(spec$marks[[2]]$structure)
  expect_equal(spec$marks[[3]]$mark, "text")
  expect_equal(spec$marks[[3]]$structure, 1L)

  script <- pymol_script(p, structure_file = c("a.cif", "b.cif"))
  # the copy's zinc shows, though ligands are otherwise the first structure's
  expect_true(any(grepl("^show spheres, \\(\\(s2 and chain A and resi 951\\)", script)))
  expect_true(any(grepl("^show spheres, \\(\\(s and chain A and resi 248\\)", script)))
  expect_true(any(grepl("^label first \\(\\(s2 and chain A and resi 951\\)", script)))
})

test_that("superpose finds the protein two structures share, or says they share none", {
  # p53 as the second protein of a structure, after a stranger
  s <- af()
  other <- s$entities
  other$entity <- "0"
  other$sequence <- strrep("GSWHK", 20)
  other$seq_ids <- I(list(1:100))
  other$chains <- I(list("Z"))
  complex <- s
  complex$entities <- rbind(other, s$entities)
  expect_message(fit <- superpose(tup(), complex), "superposed on")
  expect_lt(attr(fit, "superposition")$rmsd, 1)
  # given a mapping, the other structure is mapped to its protein
  expect_message(superpose(map_protein(tup(), p53()), complex), "of 196 shared")
  stranger <- map_protein(tup(), p53())
  stranger$low_similarity <- TRUE
  expect_warning(suppressMessages(superpose(stranger, s)), "may not share a protein")
})

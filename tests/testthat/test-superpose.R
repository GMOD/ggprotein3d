library(ggplot2)

moved <- function(s, rotation, shift) {
  s$residues[, c("x", "y", "z")] <- as.matrix(s$residues[, c("x", "y", "z")]) %*% t(rotation) +
    rep(shift, each = nrow(s$residues))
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
  expect_error(protein3d_spec(p + geom_backbone()), "several structures")
  expect_error(ggprotein(list(1, 2)), "a list of them")
})

library(ggplot2)

test_that("the 3D view paints each residue the plot's colour, or says how many it does not", {
  s <- tup()
  p <- function(...) ggprotein(s) + geom_backbone(...)
  exact <- list(
    chain = p(aes(colour = chain)),
    computed = p(aes(colour = factor(chain))),
    grouped = p(aes(colour = ifelse(chain %in% c("E", "F"), "DNA", paste("chain", chain)))),
    residue = p(aes(colour = residue)) + scale_colour_viridis_c(option = "turbo"),
    pronoun = p(aes(colour = .data[["b_factor"]])) + scale_colour_gradient2(midpoint = 20),
    residue_name = p(aes(colour = residue_name)),
    nucleotide = p(aes(colour = nucleotide)),
    limits = p(aes(colour = chain)) + scale_colour_manual(values = c(A = "red", B = "blue"), limits = "A", na.value = "grey30"),
    constant = ggprotein(s, aes(colour = chain)) + geom_backbone(colour = "red"),
    constant_beside_a_scale = ggprotein(s, aes(colour = chain)) + geom_backbone(colour = "red") + geom_point(),
    log = p(aes(colour = b_factor)) + scale_colour_viridis_c(transform = "log10"),
    layers = p(colour = "grey80") + geom_backbone(data = ~ subset(.x, chain == "B"), colour = "red"),
    model = ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
      scale_colour_gradientn(colours = c("blue", "white", "red"), values = c(0, 0.3, 1)),
    model_limits = ggprotein(af()) + geom_backbone(aes(colour = plddt)) + scale_colour_viridis_c(limits = c(50, 90)),
    model_column = ggprotein(af()) + geom_backbone(aes(colour = exon), data = function(d) transform(d, exon = residue %/% 50)),
    # a column of the user's by a field's name is the user's
    model_own = ggprotein(af()) + geom_backbone(aes(colour = b_factor), data = function(d) transform(d, b_factor = -residue)),
    # each panel a copy of the residues, the last panel's colours standing
    model_long = ggprotein(af()) + facet_wrap(~which) + geom_backbone(aes(colour = v), data = function(d) {
      rbind(transform(d, which = 1, v = residue), transform(d, which = 2, v = -residue))
    })
  )
  for (name in names(exact)) expect_equal(painted_otherwise(exact[[!!name]]), c(painted = 0, said = 0))
  # what differs from one copy of the protein to another, or colours the DNA
  apart <- list(p(aes(colour = aa)), p(aes(colour = ss)),
    p(colour = "grey80") + geom_backbone(data = ~ subset(.x, residue %in% 100:200 & chain == "A"), colour = "red"),
    p(aes(colour = b_factor)) + scale_colour_viridis_c(limits = c(0, 40)))
  for (q in apart) {
    n <- painted_otherwise(q)
    expect_gt(n[["said"]], 0)
    expect_equal(n[["painted"]], n[["said"]])
  }
  # PyMOL draws each residue in its own colour
  expect_silent(pymol_script(apart[[1]], "s.cif"))
})

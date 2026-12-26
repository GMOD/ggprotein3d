test_that("p53 maps to 1TUP's protein chains, past the DNA", {
  m <- map_protein(tup(), p53())
  expect_equal(m$entity, "3")
  expect_equal(m$chains, c("A", "B", "C"))
  expect_false(m$low_similarity)
  expect_equal(range(m$positions$protein_pos), c(94, 312))
  r <- protein_to_residue(m, c(248, 1))
  expect_equal(r$residue, c(248L, NA))
  expect_equal(r$label_seq_id, c(155L, NA))
  expect_equal(residue_to_protein(m, 273), 273)
  expect_match(m$description, "100% identity")
})

test_that("a chosen chain is aligned as chosen", {
  m <- map_protein(tup(), p53(), chain = "B")
  expect_equal(m$chain, "B")
  expect_error(map_protein(tup(), p53(), chain = "Z"), "no chain Z")
})

test_that("a structure alone maps to its own first protein", {
  m <- map_protein(af())
  expect_equal(nrow(m$positions), 393)
  expect_equal(m$positions$protein_pos, m$positions$residue)
})

test_that("an unrelated protein is flagged as possible chance", {
  m <- map_protein(af(), "GSGSGSGSWWWWHHHHHHKKKKPPPP")
  expect_true(m$low_similarity)
})

test_that("structure_residues adds protein positions on every mapped chain", {
  s <- tup()
  r <- structure_residues(s, map_protein(s, p53()))
  hit <- r[!is.na(r$protein_pos) & r$residue == 248, ]
  expect_setequal(hit$chain, c("A", "B", "C"))
  expect_true(all(is.na(r$protein_pos[r$chain %in% c("E", "F")])))
})

test_that("each chain reports its own residue numbers", {
  s <- tup()
  # renumber chain B and drop chain A's residue 250, which B and C resolve
  s$residues$residue[s$residues$chain == "B"] <- s$residues$residue[s$residues$chain == "B"] + 1000L
  s$residues <- s$residues[!(s$residues$chain == "A" & s$residues$residue == 250), ]
  m <- map_protein(s, p53())
  r <- do.call(rbind, lapply(c("A", "B", "C"), function(ch) protein_to_residue(m, 250, ch)))
  expect_equal(r$residue, c(NA, 1250L, 250L))
  expect_equal(residue_to_protein(m, 1248, chain = "B"), 248)
  expect_error(protein_to_residue(m, 1, chain = "E"), "not one the protein maps to")
  expect_equal(nrow(protein_to_residue(m, integer())), 0)
})

test_that("two entities under one author chain id map apart", {
  f <- tempfile(fileext = ".cif")
  row <- function(i, comp, asym, entity, seq, auth) {
    sprintf("ATOM %d CA %s %s %d %d %d A %f 0 0", i, comp, asym, entity, seq, auth, i * 3.8)
  }
  writeLines(c("data_x", "loop_", paste0("_atom_site.", c("group_PDB", "id", "label_atom_id",
    "label_comp_id", "label_asym_id", "label_entity_id", "label_seq_id", "auth_seq_id",
    "auth_asym_id", "Cartn_x", "Cartn_y", "Cartn_z")),
    row(1, "GLY", "A", 1, 1, 1), row(2, "ALA", "A", 1, 2, 2), row(3, "TRP", "A", 1, 3, 3),
    row(4, "LYS", "B", 2, 1, 101), row(5, "HIS", "B", 2, 2, 102), row(6, "LYS", "B", 2, 3, 103)
  ), f)
  s <- read_structure(f)
  for (m in list(map_protein(s, "KHK"), map_protein(s, "KHK", chain = "A"))) {
    expect_equal(protein_to_residue(m, 1:3)$residue, 101:103)
    expect_equal(residue_to_protein(m, 102), 2)
  }
})

test_that("a mapping is read on a chain the model holds", {
  # an entity whose first chain has no atoms, as in a file cut down to one copy
  lines <- readLines(ex("1TUP.cif.gz"))
  f <- tempfile(fileext = ".cif")
  writeLines(lines[!grepl("^(ATOM|HETATM).* A [A-Z0-9']+ *[0-9]+ *$", lines)], f)
  s <- read_structure(f)
  expect_false("A" %in% s$residues$chain[s$residues$polymer])
  m <- map_protein(s, p53())
  expect_equal(m$chain, "B")
  expect_equal(protein_to_residue(m, 248)$residue, 248)
  expect_equal(genome_to_residue(7674220, tp53_tx(), m)$residue, 248)
})

test_that("a protein that is no sequence, or none of the structure's, says so", {
  for (protein in list(NA, character(), "", c("MEEP", "QSDP"))) {
    expect_error(map_protein(af(), protein), "one protein sequence")
  }
  expect_error(map_protein(af(), "XXXX"), "aligns to no protein chain")
})

test_that("an mmCIF file reads its entities, chains and ligands", {
  s <- tup()
  expect_equal(s$entities$entity, c("1", "2", "3"))
  expect_equal(s$entities$nucleic_acid, c(TRUE, TRUE, FALSE))
  expect_equal(s$entities$chains[[3]], c("A", "B", "C"))
  expect_equal(s$entities$length[3], 219)
  r <- s$residues
  expect_setequal(unique(r$residue_name[!r$polymer]), "ZN")
  expect_false(s$plddt)
  expect_true(all(is.na(r$plddt)))
  # 1TUP numbers p53 as UniProt does: R248 is chain A's 155th residue
  r248 <- r[r$chain == "A" & r$residue == 248, ]
  expect_equal(r248$residue_name, "ARG")
  expect_equal(r248$label_seq_id, 155)
})

test_that("an AlphaFold model's B-factor reads as pLDDT", {
  s <- af()
  expect_true(s$plddt)
  expect_equal(s$entities$uniprot, "P04637")
  expect_equal(nrow(s$residues), 393)
  expect_equal(s$residues$plddt, s$residues$b_factor)
  expect_true(s$remote)
  expect_equal(s$source, af_url)
})

test_that("a PDB file numbers residues by their author numbers", {
  lines <- c(
    "HEADER    TEST                                    01-JAN-00   9XYZ",
    "ATOM      1  N   MET A  10       0.000   0.000   0.000  1.00 20.00           N",
    "ATOM      2  CA  MET A  10       1.000   0.000   0.000  1.00 20.00           C",
    "ATOM      3  CA  GLY A  11       4.800   0.000   0.000  1.00 30.00           C",
    "ATOM      4  CA  ALA A  13      12.400   0.000   0.000  1.00 40.00           C",
    "ATOM      5  CA  MET B  10       1.000   9.000   0.000  1.00 20.00           C",
    "ATOM      6  CA  GLY B  11       4.800   9.000   0.000  1.00 30.00           C",
    "ATOM      7  CA  ALA B  13      12.400   9.000   0.000  1.00 40.00           C",
    "HETATM    8 ZN    ZN A 101       5.000   5.000   5.000  1.00 10.00          ZN",
    "HETATM    9  O   HOH A 201       6.000   5.000   5.000  1.00 10.00           O",
    "END"
  )
  f <- tempfile(fileext = ".pdb")
  writeLines(lines, f)
  s <- read_structure(f)
  expect_equal(s$id, "9XYZ")
  expect_equal(s$entities$sequence, "MGA")
  expect_equal(s$entities$chains[[1]], c("A", "B"))
  expect_equal(s$entities$seq_ids[[1]], c(10L, 11L, 13L))
  expect_equal(s$residues$x[1], 1)
  expect_setequal(s$residues$residue_name[!s$residues$polymer], "ZN")
  expect_false(s$remote)
  expect_match(s$text, "^HEADER")
})

test_that("a missing file says so", {
  expect_error(read_structure("no/such.cif"), "no such file")
})

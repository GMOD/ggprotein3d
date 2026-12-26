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
  # the B-factor the 3D view reads: a nucleotide's O3', not its first atom's
  expect_equal(r$b_factor[r$chain == "E" & r$residue == 1001], 68.64)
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
  expect_equal(s$entities$sequence, c("MGA", "MGA"))
  expect_equal(unlist(s$entities$chains), c("A", "B"))
  expect_equal(s$entities$seq_ids[[1]], c(10L, 11L, 13L))
  expect_equal(s$residues$x[1], 1)
  expect_setequal(s$residues$residue_name[!s$residues$polymer], "ZN")
  expect_false(s$remote)
  expect_match(s$text, "^HEADER")
})

test_that("a missing file says so", {
  expect_error(read_structure("no/such.cif"), "no such file")
})

read_pdb_lines <- function(lines) {
  f <- tempfile(fileext = ".pdb")
  writeLines(lines, f)
  read_structure(f)
}

atom <- function(serial, comp, chain, num, x, ins = " ", name = " CA ", record = "ATOM  ") {
  sprintf("%s%5d %s %3s %1s%4d%1s   %8.3f%8.3f%8.3f  1.00 20.00           C",
    record, serial, name, comp, chain, num, ins, x, 0, 0)
}

test_that("a PDB file with SEQRES numbers residues against it, as Mol* does", {
  s <- read_pdb_lines(c(
    "SEQRES   1 A    5  MET GLY ALA SER LYS",
    atom(1, "GLY", "A", 10, 0), atom(2, "ALA", "A", 11, 3.8), atom(3, "SER", "A", 12, 7.6)
  ))
  expect_equal(s$entities$sequence, "MGASK")
  expect_equal(s$entities$seq_ids[[1]], 1:5)
  expect_equal(s$residues$label_seq_id, 2:4)
  expect_equal(s$residues$residue, 10:12)
})

test_that("an insertion code numbers a PDB file's residues linearly", {
  s <- read_pdb_lines(c(
    atom(1, "GLY", "A", 10, 0), atom(2, "ALA", "A", 10, 3.8, ins = "A"),
    atom(3, "SER", "A", 11, 7.6)
  ))
  expect_equal(s$residues$label_seq_id, 1:3)
  expect_equal(s$residues$ins_code, c("", "A", ""))
  m <- map_protein(s)
  expect_equal(residue_to_protein(m, 10, ins_code = "A"), 2)
  expect_equal(residue_to_protein(m, 10), 1)
})

test_that("a modified residue in a HETATM record stays in the chain", {
  het <- function(serial, name, x) atom(serial, "TPO", "A", 11, x, name = name, record = "HETATM")
  s <- read_pdb_lines(c(
    atom(1, "GLY", "A", 10, 0),
    het(2, " N  ", 3), het(3, " CA ", 3.8), het(4, " C  ", 4.6),
    atom(5, "SER", "A", 12, 7.6)
  ))
  # a PDB file names no parent for TPO, so its letter is X, as Mol* reads it
  expect_equal(s$entities$sequence, "GXS")
  expect_true(all(s$residues$polymer))
})

test_that("each PDB chain is its own entity, as Mol* makes them", {
  s <- read_pdb_lines(c(
    atom(1, "GLY", "A", 1, 0), atom(2, "ALA", "A", 2, 3.8),
    atom(3, "GLY", "B", 1, 0), atom(4, "ALA", "B", 2, 3.8)
  ))
  expect_equal(s$entities$entity, c("1", "2"))
  expect_equal(unlist(s$entities$chains), c("A", "B"))
})

test_that("ss is the file's record of helices and strands, else the trace's", {
  r <- af()$residues
  expect_setequal(unique(r$ss), c("H", "E", "C"))
  # AlphaFold DB records the tetramerization helix and this strand; its
  # polyproline stretches are no helix a cartoon draws
  expect_true(all(r$ss[r$residue %in% 336:354] == "H"))
  expect_true(all(r$ss[r$residue %in% 156:163] == "E"))
  expect_true(all(r$ss[r$residue %in% 83:89] == "C"))
  # 1TUP's records name chains by label_asym_id, and its DNA has none
  t <- tup()$residues
  expect_true(all(t$ss[t$chain == "A" & t$residue %in% 278:287] == "H"))
  expect_true(all(t$ss[t$chain == "A" & t$residue %in% 264:274] == "E"))
  expect_true(all(t$ss[t$chain %in% c("E", "F")] == "C"))

  # a PDB file's HELIX and SHEET records, by chain and author number
  atom <- function(i, x) sprintf("ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00  0.00           C", i, i, x, 0, 0)
  pdb <- c(
    "HELIX    1   1 ALA A    2  ALA A    4  1                                   3",
    "SHEET    1   A 2 ALA A   6  ALA A   7  0",
    vapply(1:8, function(i) atom(i, i * 3.8), "")
  )
  f <- tempfile(fileext = ".pdb")
  writeLines(pdb, f)
  expect_equal(read_structure(f)$residues$ss, c("C", "H", "H", "H", "C", "E", "E", "C"))
  # a file with no chain ids keeps its records
  writeLines(gsub(" A ", "   ", pdb, fixed = TRUE), f)
  expect_equal(read_structure(f)$residues$ss, c("C", "H", "H", "H", "C", "E", "E", "C"))
  # with no records, the trace decides: a straight line of CAs is all coil
  writeLines(pdb[-(1:2)], f)
  expect_equal(read_structure(f)$residues$ss, rep("C", 8))
})

test_that("a residue's guide atom is its carbonyl O, or its base's N1 or N3", {
  r <- tup()$residues
  apart <- sqrt((r$x - r$gx)^2 + (r$y - r$gy)^2 + (r$z - r$gz)^2)
  protein <- r$polymer & r$chain %in% c("A", "B", "C")
  dna <- r$polymer & r$chain %in% c("E", "F")
  # the C=O bond and the CA-C bond, about 2.4 A from CA
  expect_true(all(apart[protein] > 2.2 & apart[protein] < 2.6))
  # from C4' across the sugar and the base
  expect_true(all(apart[dna] > 5 & apart[dna] < 8))
  expect_true(all(is.na(r$gx[!r$polymer])))
})

test_that("a bgzipped file reads whole", {
  # bgzip writes a file as many gzip members, which memDecompress() hangs on
  lines <- readLines(ex("AF-P04637-F1.cif.gz"))
  f <- tempfile(fileext = ".cif.gz")
  parts <- split(lines, cut(seq_along(lines), 4))
  for (k in seq_along(parts)) {
    con <- gzfile(f, open = if (k == 1) "wb" else "ab")
    writeLines(parts[[k]], con)
    close(con)
  }
  expect_equal(read_structure(f)$residues, af()$residues)
})

cif_atoms <- function(rows, fields = c("group_PDB", "id", "label_atom_id", "label_comp_id",
                        "label_asym_id", "label_entity_id", "label_seq_id", "auth_seq_id",
                        "auth_asym_id", "Cartn_x", "Cartn_y", "Cartn_z"), after = character()) {
  f <- tempfile(fileext = ".cif")
  writeLines(c("data_x", "#", "loop_", paste0("_atom_site.", fields), rows, "#", after), f)
  read_structure(f)
}

test_that("an mmCIF file with little but atoms reads as one", {
  # padded as Biopython writes it, so its rows start as a PDB file's do
  s <- cif_atoms(c("ATOM   1 CA GLY A 1 1 10 A 0 0 0", "ATOM   2 CA ALA A 1 2 11 A 3.8 0 0"))
  expect_equal(s$format, "mmcif")
  expect_equal(s$entities$sequence, "GA")
  expect_equal(s$residues$residue, 10:11)
  # by its author columns alone, two chains stay two
  s <- cif_atoms(
    c("ATOM 1 CA GLY 10 A 0 0 0", "ATOM 2 CA ALA 11 A 3.8 0 0", "ATOM 3 CA SER 10 B 0 9 0"),
    fields = c("group_PDB", "id", "label_atom_id", "label_comp_id", "auth_seq_id",
      "auth_asym_id", "Cartn_x", "Cartn_y", "Cartn_z"),
    after = c("loop_", "_struct_conf.conf_type_id", "_struct_conf.beg_auth_asym_id", "HELX_P A", "#")
  )
  expect_equal(s$entities$sequence, c("GA", "S"))
  expect_equal(s$residues$label_seq_id, c(10L, 11L, 10L))
})

test_that("an mmCIF file is told past its comments, whatever its line endings", {
  f <- tempfile(fileext = ".cif")
  on.exit(unlink(f))
  cif <- readLines(ex("1TUP.cif.gz"))
  writeLines(c("# a comment", "", "# another", cif), f, sep = "\r\n")
  s <- read_structure(f)
  expect_equal(s$format, "mmcif")
  expect_equal(nrow(s$residues), nrow(read_structure(ex("1TUP.cif.gz"))$residues))
})

test_that("an entity's chains are the observed ones where the file names none", {
  s <- cif_atoms("ATOM 1 CA GLY A 1 1 10 Q 0 0 0",
    after = c("_entity_poly.entity_id 1", "_entity_poly.type 'polypeptide(L)'", "_entity_poly.pdbx_strand_id ?"))
  expect_equal(s$entities$chains[[1]], "Q")
  expect_false(s$entities$nucleic_acid)
})

test_that("a modified residue takes its parent's letter from the file's sequence", {
  s <- cif_atoms(
    c("ATOM 1 CA GLY A 1 1 1 A 0 0 0", "HETATM 2 CA MLE A 1 2 2 A 3.8 0 0"),
    after = c("_entity_poly.entity_id 1", "_entity_poly.type 'polypeptide(L)'",
      "_entity_poly.pdbx_seq_one_letter_code_can GL")
  )
  expect_equal(s$entities$sequence, "GL")
  expect_equal(s$residues$aa, c("G", "L"))
})

test_that("a residue before an unobserved loop keeps its place in SEQRES", {
  comps <- c("MET", "GLY", "ALA", "SER", "LYS", "VAL", "PRO", "GLY", "SER", "GLU", "LEU", "ALA",
    "TRP", "HIS", "ASP", "ASN", "THR", "GLN", "ARG", "SER", "PHE", "TYR")
  seen <- c(1:9, 13:22)
  s <- read_pdb_lines(c(
    sprintf("SEQRES %3d A %4d  %s", 1:2, length(comps),
      c(paste(comps[1:13], collapse = " "), paste(comps[14:22], collapse = " "))),
    vapply(seen, function(k) atom(k, comps[k], "A", k + 100, k * 3.8), "")
  ))
  expect_equal(s$residues$label_seq_id, seen)
})

test_that("RNA with modified bases is a nucleic acid", {
  base <- function(serial, comp, num, name) atom(serial, comp, "A", num, num * 6, name = name, record = "HETATM")
  s <- read_pdb_lines(c(
    base(1, "PSU", 1, " P  "), base(2, "PSU", 1, " C4'"), base(3, "PSU", 1, " N3 "),
    atom(4, "  G", "A", 2, 12, name = " C4'"), atom(5, "  C", "A", 3, 18, name = " C4'")
  ))
  expect_true(s$entities$nucleic_acid)
  expect_true(all(s$residues$nucleotide))
  expect_equal(s$residues$gx[1], 6)
  expect_error(map_protein(s), "no protein entity")
})

test_that("a PDB file's alternative residues are one, and its ligands no part of a chain", {
  s <- read_pdb_lines(c(
    atom(1, "GLY", "A", 1, 0), atom(2, "PRO", "A", 2, 3.8), atom(3, "SER", "A", 2, 3.8),
    atom(4, "GLU", "A", 3, 7.6), "TER",
    atom(5, "GLU", "A", 100, 20, name = " N  ", record = "HETATM"),
    atom(6, "GLU", "A", 100, 21, record = "HETATM"),
    atom(7, "GLU", "A", 100, 22, name = " C  ", record = "HETATM"),
    # as molecular dynamics programs write water and ions
    atom(8, "SOL", "A", 101, 30, name = " OW "), atom(9, " NA", "A", 102, 40, name = " NA ")
  ))
  expect_equal(s$entities$sequence, "GPE")
  expect_equal(s$residues$residue[!s$residues$polymer], c(100L, 102L))
  expect_true(is.na(residue_to_protein(map_protein(s), 100)))
})

test_that("alphafold_structure() takes the longest model of an entry with only parts", {
  # the prediction API's answer and the files, as read_text() keeps a download
  files <- "https://alphafold.ebi.ac.uk/files/"
  listing <- function(accession, models) {
    rows <- data.frame(uniprotAccession = models$accession, cifUrl = paste0(files, models$file),
      sequence = strrep("A", models$length))
    assign(paste0("https://alphafold.ebi.ac.uk/api/prediction/", accession), as.character(jsonlite::toJSON(rows)), the$downloads)
  }
  read_text(ex("P04637.fasta"))
  before <- ls(the$downloads)
  on.exit(rm(list = setdiff(ls(the$downloads), before), envir = the$downloads))
  for (f in c("nsp10.cif", "polymerase.cif", "isoform.cif")) {
    assign(paste0(files, f), "data_x\nloop_\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.auth_seq_id\n0 0 0 CA GLY A 1 1\n", the$downloads)
  }
  # P0DTD1 has a model to each cleavage product, the 126 residues of one first
  listing("P0DTD1", data.frame(accession = "P0DTD1", file = c("nsp10.cif", "polymerase.cif"), length = c(126, 928)))
  expect_equal(alphafold_structure("P0DTD1")$source, paste0(files, "polymerase.cif"))
  # the entry's own model over a longer isoform's
  listing("P1", data.frame(accession = c("P1-2", "P1"), file = c("isoform.cif", "polymerase.cif"), length = c(500, 400)))
  expect_equal(alphafold_structure("P1")$source, paste0(files, "polymerase.cif"))
  assign("https://alphafold.ebi.ac.uk/api/prediction/P2", "[]", the$downloads)
  expect_error(alphafold_structure("P2"), "AlphaFold DB has no model of P2")
})

test_that("an accession AlphaFold DB refuses has no model, and an outage is an outage", {
  answers <- function(status) function(file) stop("HTTP ", status, " fetching ", file, call. = FALSE)
  local_mocked_bindings(read_text = answers(400))
  expect_error(alphafold_structure("NOPE"), "AlphaFold DB has no model of NOPE")
  local_mocked_bindings(read_text = answers(503))
  expect_error(alphafold_structure("P04637"), "HTTP 503")
})

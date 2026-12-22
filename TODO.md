# TODO

Work that is still open and that we want to do. When an item is done, remove it
from this file and note the change in NEWS.md.

## Reading files

- **A PDB residue beside an unobserved loop can be numbered across it.** When
  the last residue seen before the loop is the same amino acid as the loop's
  own last one, the alignment to SEQRES has two equal placements. For SEQRES
  `G A S K V S W L` with residues 4 to 6 unobserved, SER 3 gets `label_seq_id`
  6, so `map_protein()` gives it the wrong protein position. `alignToSeqres()` in
  `tools/structure.js` breaks the tie as Mol\* does, so that a residue R names
  is the one the plugin draws. The author numbers could settle it, but the
  change has to reach Mol\* or the plugin too. An mmCIF file states its
  numbering and is read right.

## Rendering

- **Spheres drawn over the cartoon.** `geom_residue()` is a layer above
  `geom_backbone()`, so ggplot2 draws every sphere over the whole cartoon,
  where PyMOL and Mol\* hide a sphere behind a nearer helix. The spheres
  would have to join the backbone's scene for `visible_order()` to sort them
  with its polygons.
- **Cartoon proportions against PyMOL's.** In the gallery the ggplot2
  strands are wider than PyMOL's beside them and the tubes thicker:
  `ribbon_width` is 2.8 angstroms and `tube_radius` 0.3, against PyMOL's
  `cartoon_rect_length` of 1.4 and `cartoon_loop_radius` of 0.2. Measure
  PyMOL's strand across before changing the defaults.
- **The size of a vector file.** A cartoon is tens of thousands of polygons,
  and the PDF of a domain of 200 residues is about half a megabyte.
  Neighbouring strips of one tube that are lit alike could be painted as one
  polygon.
- **Spheres on strands.** `geom_residue()` marks the CA, and a strand's ribbon
  runs down the middle of its pleats, so a sphere can sit about 1 Å off the
  ribbon. PyMOL does the same unless flat sheets are turned off.

## 3D renders

- **PyMOL figures drawn with the old fog.** `pymol_save()` now takes the plot's
  own fog, 0.55 by default, where it drew 0.35, and the PyMOL figures in
  `man/figures/` predate that. Redraw them with `tools/gallery.R`,
  `tools/demo-gapdh.R`, `tools/demo-met.R` and `tools/specs.R`.
- **A plot whose backbone draws no residues.** `pymol_script()` warns about
  `min()` and `max()` of nothing and writes a `set_view` of `NaN` and `Inf`.
  It should stop and say that the backbone's data is empty.
- **Residue filters the plugin cannot express.** When a plot's backbones leave
  residues out, the plugin's spec gets a `residue` filter only where one stretch
  or one set of numbers fits every chain (`residue_filter()`); otherwise it
  draws those chains whole, where PyMOL draws only the plotted residues.

## Gallery

- **Stories not yet built**, from isoform-explorer and interface-explorer:
  - LEF1 and β-catenin: isoforms -3, -4 and -7 lack all 28 interface residues of
    AF-0000000210844536. The isoform models' pLDDT is 55-61, so say "lacks the
    residues", not "loses binding".
  - CD22: fit 5VL3 (epratuzumab, d1-d3) and 7O52 (m971, d6-d7) onto
    AF-P20273-F1, so both antibodies sit on one chain; CD22-alpha (P20273-2)
    lacks 241-417 and with it part of the epratuzumab epitope.
  - Predicted against crystal dimers: SOD1 (AF-0000000066211449 on 1AZV), TTR
    (AF-0000000066262578 on 4ANK), PRPH2-ROM1 (AF-0000000204178514 on 7ZW1).
  - The dog SOD1 E40K story (7WX0) and BTG2's compensated pair (V141M with K80)
    from jbrowse-components' protein tutorials.

## Dependencies

- **TxDb input to `transcript_map()`.** Dropped in d77a2d2 because
  GenomicFeatures and txdbmaker pull in BiocParallel, and BiocParallel 1.46.0
  no longer builds from source against CRAN's BH 1.93. A TxDb still maps through
  `cdsBy()`'s GRanges. Bring direct TxDb input back once a Bioconductor release
  of BiocParallel builds against current BH.

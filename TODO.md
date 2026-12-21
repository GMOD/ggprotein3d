# TODO

Work that is still open and that we want to do. When an item is done, remove it
from this file and note the change in NEWS.md.

## Rendering

- **The Mol\* screenshots in docs/mapping.md predate the plot's colours.**
  `variants-protein3d.png` shows p53 in blues and the DNA in oranges, where
  `protein3d()` now takes the plot's discrete scale, ggplot2's default hues.
  `protein3d_save()` redraws it in the plot's colours, but without the
  plugin's key that the screenshot and its alt text show, and it writes the
  A:248 to B:248 distance as 14.32 Å where the plot writes the CA-CA 22.8 Å;
  find which atoms the plugin measures before retaking it.
- **Two ribbons crossed like scissors.** Of two chains passing through each
  other, the one in front over each few residues is drawn over the other
  (`coincident_offset()`), up to a straight cut where they swap. A ribbon in
  front along one edge and behind along the other shows whole or not at all,
  where PyMOL's depth buffer draws the line they cross on. Where a tube runs
  through a ribbon, the pieces either side of the point they meet at lie
  closer in depth than one piece's step and show as two or three dashes: in
  the KRAS row the GDP state's residue 59 passes 1.7 angstroms over the GTP
  strand's arrowhead and then under its residues 59 and 60. Sorting each half
  of a ribbon's width by its own depth was tried for this and left the dashes
  as they were. No outline is drawn between two ribbons in one depth slice.
- **Spheres on strands.** `geom_residue()` marks the CA, and a strand's ribbon
  runs down the middle of its pleats, so a sphere can sit about 1 Å off the
  ribbon. PyMOL does the same unless flat sheets are turned off.

## 3D renders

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

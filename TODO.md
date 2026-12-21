# TODO

Work that is still open and that we want to do. When an item is done, remove it
from this file and note the change in NEWS.md.

## Rendering

- **Nucleic acid base rungs.** DNA and RNA draw as a plain tube, where PyMOL
  and Mol\* draw a rung per base. The parser needs a second atom per nucleotide
  (C4' and N1/N3), so this is a bundle change. 1TUP's DNA is in three README
  figures, so it is the most visible gain here.
- **Ribbon thickness.** A ribbon seen edge-on draws as its outline alone; PyMOL's
  has a visible side. Side faces would roughly double the pieces drawn.
- **Coincident ribbons stripe.** Two ribbons at almost the same depth, such as
  superposed strands (p53's model on 1TUP, KRAS's switch I) or a Kunitz domain
  on its own model, stripe into each other and break up the outline between
  them. More depth slices (`slices = 80`) reduce it at some drawing cost.
- **Spheres on strands.** `geom_residue()` marks the CA, and a strand's ribbon
  runs down the middle of its pleats, so a sphere can sit about 1 Å off the
  ribbon. PyMOL does the same unless flat sheets are turned off.

## 3D renders

- **Per-structure colour in the plugin.** In a plot of several structures, the
  protein3d plugin colours each structure from its own palette, not the plot's
  `scale_colour_manual()`. PyMOL already takes the plot's colours.
- **Ligands of superposed structures.** PyMOL shows only the first structure's
  ligands, so superposed copies of one ligand don't pile up. A plot that colors
  a second structure's ligand gets no ligand in PyMOL.
- **Residue filters the plugin cannot express.** When a plot's backbones leave
  residues out, the plugin's spec gets a `residue` filter only where one stretch
  or one set of numbers fits every chain (`residue_filter()`); otherwise it
  draws those chains whole, where PyMOL draws only the plotted residues.

## Gallery

- **Re-render the older PyMOL halves.** The plddt, clinvar, alphamissense,
  pocket, interface and track PyMOL images have not been re-rendered since
  `pymol_script()` last changed. Their plots draw every residue, so they should
  come out the same; re-run `tools/gallery.R` with PyMOL to confirm.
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

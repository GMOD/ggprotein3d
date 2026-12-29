# ggprotein3d (development version)

- `geom_residue()`'s spheres that overlap meet on a curve, as PyMOL and Mol* draw
  them. The nearer was painted whole over the farther.
- `pymol_save()` draws GFP's chromophore, or any residue of a chain with no CA,
  as one sphere where the plot has it, with its label and distances. It drew a
  sphere on each of its atoms, and no distance.
- `geom_backbone()` draws a nucleic acid as PyMOL does: a tube 0.5 angstroms in
  radius (`nucleic_radius`), and each base a plate over its rings, on a stick
  from the backbone. `bases = FALSE` draws the ladder of rungs it drew before.
- A plot with a reversed axis draws the structure's mirror image. Strands lay
  turned out of their sheets, and rungs led away from their partners.
- The gallery has CD22 bound by two antibodies, and what one isoform takes from
  each.
- `geom_backbone()`'s fog fades toward the theme's background, its panel's or
  else its plot's, and `pymol_save()` renders on it. Under a dark theme the back
  of a structure faded to white and stood out in front of the rest. A
  `background` given to the layer still stands.
- A translucent strand has no dark dots at its corners, nor a darker disc where
  coil runs into it.
- `pymol_save()` draws a disulfide's bond in its sticks' colors, where its middle
  took the cartoon's, and frames a nucleic acid's bases and phosphates, which it could cut off at
  the image's edge. `protein3d()`'s camera takes them in too.
- A label's leader leaves its residue on the label's side in a flipped plot.
- A plot with a legend draws where one of its `geom_backbone()` layers has no data.
  It stopped with an error.
- A column of the user's named `structure`, such as a residue's secondary
  structure, is an ordinary column in a plot of one structure. `protein3d()` and
  `pymol_save()` read it as which structure the residue is of, and stopped.
- `geom_backbone()` draws two entities under one author chain id, such as a
  protein and the peptide bound to it in a file that calls both chain A. It drew
  neither.
- `protein_view(chains = )` refuses a chain the structure lacks, which it ignored;
  a missing `site` in a table names no residue, as a missing residue number does;
  and `geom_distance()` says when its two ends are not pairs.
- `protein3d()` warns that the view draws every model of a file of several, such
  as an NMR ensemble, where the plot draws the first. A structure's `models` says
  how many its file holds.
- `protein3d()` colours the chain the plot's mapping is on. Of a PDB file with two
  copies of a protein, `map_protein(chain = "B")`'s `protein_pos` coloured chain A,
  since the view found the chain itself. A mapping by `needleman_wunsch` is
  aligned by it there too.
- `protein3d()` and `pymol_save()` frame a plot of one residue, or of a file of
  ligands alone. The camera sat on its target, or nowhere.
- `translate_transcript()` warns of a stop codon inside the protein, which a
  mitochondrial gene read by the standard genetic code has.
- `transcript_map()` refuses the CDS parts of several transcripts, such as a
  `GRangesList` of two or a table whose `transcript` or `transcript_id` column
  names two, as `rtracklayer::import()`'s does. It chained
  their codons into one protein. No parts, or one without an end, is an error
  that says so.
- `genome_to_protein()` and `genome_to_residue()` read a position given as text.
  `"100000"` missed, as R writes that number `1e+05`.
- `map_protein()` reads author numbers off the entity's first chain that has
  atoms. In a file that names a chain it holds none of, as one cut down to a
  single copy does, `protein_to_residue()` and `genome_to_residue()` gave `NA` for
  every residue. A protein that is `NA`, empty or several sequences, or that
  aligns to nothing, is an error that says so.
- `protein3d()` takes a reversed binned scale, such as
  `scale_colour_viridis_b(transform = "reverse")`, which was an error, names a
  binned scale's bins by the labels given with its breaks in any order, and paints
  the values a binned scale's `oob = scales::censor` leaves out the scale's
  `na.value`, as the plot does. They took the end bins' colours.
- `alphafold_structure()` opens the longest model of an entry AlphaFold DB has
  only parts of. `alphafold_structure("P0DTD1")`, the SARS-CoV-2 polyprotein,
  gave the part listed first, 126 residues, where the longest is the
  polymerase's 928, and for `"P11532"`, dystrophin, a 525-residue isoform where
  the longest has 2,344. An accession with no model is an error that says so.
- `protein3d()` draws every chain the file holds, as the plot does. The plugin
  built the entry's first biological assembly, so a crystal's other molecules,
  and any mark on them, were missing.
- `protein3d()` gives each residue the plot's colour, in each copy of a protein
  and in DNA, and draws only the residues the plot's backbones do. Where the
  plugin cannot say a colour, a warning counts the residues that differ. This
  needs a jbrowse-plugin-protein3d later than 5.6.0. A computed column of the chains, such
  as `factor(chain)`, coloured every copy of the protein as the mapped chain
  and the DNA grey, a column of the user's named `b_factor` was read from the file,
  chains left out of a scale's `limits` took palette colours, `turbo` and
  off-centre gradients were sampled too coarsely, a steep transformation such as
  `log1p` painted most residues wrong, and a constant colour over
  one the plot maps was an error, in `pymol_script()` too.
- The key of a colouring by chain lists the plot's labels in the plot's order,
  with the value beside a chain's name where a continuous scale gives it one.
- Plots whose spec the plugin refused open: a colour by `residue` or a column
  named `exon` or `position`, a `merge()`d column over several structures,
  facets of a long table, a date, a blank level or label, and marks of one
  label in two colours.
- In 3D a mark is named by its own level where two share a colour, each
  `geom_distance()` keeps its colour, a mark with no fill is left out as in the
  plot, and a structure of several that no backbone draws is hidden.
- `protein3d()` and `pymol_save()` warn where a plot's facets differ, since
  they draw one picture, and `protein3d()` where it draws a mark's `alpha` or
  size, or a chain's residues, otherwise than the plot.
- `pymol_save()` draws a `geom_residue()`'s `alpha`, and marks over three times
  the default's size at their own. Its `background` is by default the plot's.
- `b_factor` of a nucleotide is its O3' atom's, which the 3D view colours it by,
  where it was the residue's first atom's.
- `coding_exons()` gives the residues each coding exon of a `transcript_map()`
  encodes.
- `geom_backbone()` draws at the sizes PyMOL does: a strand 2 angstroms wide,
  set by the new `strand_width`, a helix 2.7 (`ribbon_width`, which no longer
  sets a strand's) and a tube 0.2 in radius. All ribbons were 2.8 wide and
  tubes 0.3.
- `geom_residue()`'s spheres are hidden by the parts of the cartoon in front of
  them, and stand out of the ribbon they sit in, as in PyMOL and Mol\*. They
  were all drawn over the cartoon; `on_top = TRUE` draws them so. They are
  drawn with the plot's first `geom_backbone()`, so a layer of another kind
  between the two, such as a `geom_point()`, now lies over them.
- `geom_residue(mark = "stick")` draws a ligand's bonds and a residue's side
  chain as sticks, as PyMOL and Mol\* do, a ligand's nitrogen, oxygen and other
  atoms in their element's color. It drew a sphere, and still does for an ion or
  a glycine, as `pymol_save()` and `protein3d()` now do too. `stick_radius` sets
  their width, in `pymol_save()` too.
- Several `geom_backbone()` layers in one plot are sorted by depth. Each was
  drawn over the whole of the one before; one that draws the same residues
  again still is.
- `geom_residue_label()` takes a `nudge_x` and `nudge_y` for each label, as a
  vector or as aesthetics. A vector stopped the plot from drawing.
- A table of residues with a `structure` column marks the structures it names, in
  a plot of several. It marked the first whatever the column said.
- An empty table of residues draws nothing, with a warning. It stopped the plot.
- A plot with a legend for `geom_backbone()`'s colour draws with ggplot2 3.5.
- `pymol_save()` draws a residue's `mark = "stick"` in the mark's colour
  throughout; its nitrogens and oxygens took the cartoon's.
- `pymol_save()` no longer colours the cartoon under a `geom_residue()` in the
  mark's colour.
- `pymol_save()` and `protein3d()` stop with a message where a plot's
  backbones draw no residues, rather than aim the camera at nothing.

# ggprotein3d 0.1.0

First release.

## Mapping

- `transcript_map()` maps a transcript's codons onto the genome with
  g2p_mapper. It reads the transcript from a GFF3 or GTF file by id
  (`read_cds()`), or takes its CDS parts as a data frame or `GRanges`.
  `translate_transcript()` translates it from the genome sequence.
- `read_structure()`, `alphafold_structure()` and `pdb_structure()` read mmCIF
  and PDB files. They number residues as Mol\* does, which
  `tools/molstar-conformance.mjs` checks against Mol\* itself.
- `map_protein()` picks the chain of a structure that is a protein and aligns
  the two, with p2s_mapper. `genome_to_residue()` carries genome positions
  through both mappings to each chain's residues, and leaves out those on
  other chromosomes.

## Figures

- `ggprotein()` projects a structure for ggplot2. `geom_backbone()` draws a
  cartoon: helices as ribbons and strands as arrows, from the file's own
  records (the residue table's `ss` column), or read off the CA trace where a
  file has none. `geom_residue()`, `geom_residue_label()` and `geom_distance()`
  mark sites.
- `geom_backbone()` draws its cartoon by PyMOL's and Mol\*'s methods. A
  strand's ribbon lies in its residues' peptide planes, the plane a CA and
  its carbonyl O share with the next CA, where PyMOL lays it, smoothed with
  Mol\*'s weights; a helix's lies on the cylinder its residues coil round, as
  PyMOL's round helices do. The cartoon is solid: a tube `tube_radius`
  angstroms round its curve, a helix as an oval tube, and a strand as a box
  as thick as `ribbon_thickness`, so one seen edge-on shows its side. A
  nucleic acid draws a rung from each C4' to its base's N1 or N3, as PyMOL's
  ladder does (`rungs`). The cartoon and `geom_residue()`'s spheres are lit
  by PyMOL's default lighting terms. The residue table has the guide atom as
  `gx`, `gy` and `gz`.
- `geom_backbone()` hides surfaces as a ray tracer does, and its drawing is
  still vector graphics. When the plot is drawn, it ray-casts the cartoon
  into an image with pixels `sampling` mm wide and reads from it which
  polygons show and the order to paint them in. Two polygons that pass
  through each other are each cut along the line they meet on, so a
  superposed model's strand and its crystal's each show on the side where it
  is nearer, split along the strand as PyMOL and Mol\* split them. An
  outline (`outline_width`) is drawn wherever a surface turns out of sight in
  front of a farther one, and a thinner line (`crease_width`) along the edge
  of a strand's face. On a small page both lines thin with the tube. A piece
  drawn with `alpha` below 1 hides nothing, so what is behind it shows
  through. [docs/hidden-surfaces.md](docs/hidden-surfaces.md) describes the
  method.
- A plot facets as any ggplot does: a layer whose data has the facet column
  splits across the panels, and a layer without it, such as the backbone, draws
  in each. `geom_residue()`'s legend keys take the layer's sizes, so a
  `scale_size_area()` key reads as the spheres do.
- The cartoon's curve is Mol\*'s spline, at its tension of 0.9 through a
  helix, which keeps the coil round where a Catmull-Rom curve cut 17% inside
  it. Each residue is drawn from half way to the one before it to half way to
  the next, as Mol\* draws it, so a helix or strand changes shape where it
  changes colour. The fog starts 45% of the way back, PyMOL's `fog_start`, so
  the front of a structure keeps the colours its scale gives it.
- `superpose()` moves one structure onto another, fitting the CA atoms of the
  residues they share through one protein, and `ggprotein()` draws a list of
  structures in one plot, which `pymol_save()` and `protein3d()` render too,
  each structure in the colour the plot's discrete scale gives it. A
  `geom_residue()` or `geom_residue_label()` on a later structure's residue
  or ligand marks it on that structure.
- `pymol_save()` ray-traces the same plot in PyMOL, and `protein3d_save()`
  saves Mol\*'s render of it. `protein3d()` opens it in the protein3d plugin's
  Mol\* view, with its colour scale, marks, distances and angle carried over.
  Both draw and frame only the residues the plot's backbones draw, so a second
  copy in an asymmetric unit, or a model's disordered tail, that the plot
  leaves out stays out. A residue several backbone layers draw takes the last
  one's colour, as in the plot, and PyMOL draws a backbone's `alpha` and `fog`.

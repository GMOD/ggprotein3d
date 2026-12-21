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
  through both mappings to each chain's residues.

## Figures

- `ggprotein()` projects a structure for ggplot2. `geom_backbone()` draws a
  cartoon: helices as ribbons and strands as arrows, from the file's own
  records (the residue table's `ss` column), or read off the CA trace where a
  file has none. `geom_residue()`, `geom_residue_label()` and `geom_distance()`
  mark sites.
- `geom_backbone()` draws its cartoon by PyMOL's and Mol\*'s methods. A ribbon
  turns across each residue's CA-to-carbonyl-O line, smoothed with Mol\*'s
  weights. It has a thickness (`ribbon_thickness`), so a ribbon seen edge-on
  shows its side. A nucleic acid draws a rung from each C4' to its base's N1
  or N3, as PyMOL's ladder does (`rungs`). Ribbons, tubes and
  `geom_residue()`'s spheres are lit by PyMOL's default lighting terms. The
  residue table carries the guide atom as `gx`, `gy` and `gz`.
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
  leaves out stays out.

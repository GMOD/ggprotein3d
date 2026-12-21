# ggprotein3d

Draw protein structures with ggplot2, and map genome positions onto them.

- Map genome positions to protein residues and to PDB or AlphaFold structures.
- Draw structures as ggplot2 layers.
- Render the same plot in PyMOL or Mol\*, or view it in JBrowse's [protein3d plugin](https://github.com/GMOD/jbrowse-plugin-protein3d).

```r
# install.packages("pak")
pak::pak("GMOD/ggprotein3d")
```

pak installs the Bioconductor packages some examples use (GenomicRanges,
Biostrings) as well. Running `pak::pak("GMOD/ggprotein3d")` again takes in the
latest g2p_mapper and p2s_mapper, which a daily job rebundles into the package
once they pass its checks.

## Gallery

Each row draws one plot twice: on the left as ggplot2 draws it, and on the right
as `pymol_save()` renders it. All data comes from public sources: UCSC's ClinVar
track, RCSB, UniProt and AlphaFold DB. The code is in
[tools/gallery.R](tools/gallery.R).

<table>
<tr><th width="50%">ggplot2</th><th width="50%">pymol_save()</th></tr>
<tr><td colspan="2"><b>AlphaFold confidence in AlphaFold DB's own bands</b>: p53 folds two of its domains and
leaves the rest loose. The DNA-binding and tetramerization domains have a median pLDDT of 97 and 94; the N-terminal
93 residues, the linker and the C-terminal tail have 43-47, and almost all of their residues are under 70. The three
commonest cancer hotspots, R175, R248 and R273, sit in the folded core (pLDDT 97-99). A binned
<code>scale_colour_stepsn()</code> draws the bands</td></tr>
<tr><td><img src="man/figures/gallery/plddt-ggplot.webp" alt="p53's AlphaFold model drawn by ggplot2 as a cartoon colored in pLDDT bands, dark blue in the folded DNA-binding domain and orange in the disordered termini, with R175, R248 and R273 as labelled magenta spheres"></td>
<td><img src="man/figures/gallery/plddt-pymol.webp" alt="The same plot ray-traced by PyMOL as a cartoon in the same bands and at the same angle, the three hotspots as magenta spheres"></td></tr>
<tr><td colspan="2"><b>Pathogenic TP53 variants are buried, benign ones on the surface</b>:
<code>genome_to_residue()</code> places ClinVar's missense variants on chain B of 1TUP, the core domain in the DNA's
major groove, each sphere sized by its variant count. A pathogenic site has a median of 20 Cα within 10 Å, a benign
one 13 (Wilcoxon p = 5 × 10<sup>-7</sup>); the panel beside the structure shows each site. The other p53 chains
and the DNA each have their own colour</td></tr>
<tr><td><img src="man/figures/gallery/clinvar-ggplot.webp" alt="1TUP drawn by ggplot2: p53 chains A, B and C in pale green, grey and lavender on an orange DNA duplex, chain B covered in red spheres for pathogenic missense variants and blue for benign ones; beside it, a box plot of each site's Cα neighbours within 10 Å, the pathogenic sites higher than the benign"></td>
<td><img src="man/figures/gallery/clinvar-pymol.webp" alt="The structure ray-traced by PyMOL: red pathogenic spheres fill chain B's core above the DNA, blue benign ones sit around its rim"></td></tr>
<tr><td colspan="2"><b>AlphaMissense falls with distance from PTEN's active site</b>: PTEN's AlphaFold model coloured
by each residue's mean pathogenicity over its substitutions. Over the phosphatase and C2 domains it averages 0.98
within 10 Å of the catalytic C124, then 0.89, 0.75 and 0.63 in each 10 Å shell out, and 0.47 beyond 40 Å, as the
panel beside the structure plots</td></tr>
<tr><td><img src="man/figures/gallery/alphamissense-ggplot.webp" alt="PTEN drawn by ggplot2 with a blue-white-red scale, red across the phosphatase core and blue on its loops and tail, a yellow sphere on C124; beside it, each residue's AlphaMissense mean against its distance from C124, high near C124 and spreading lower past 20 Å"></td>
<td><img src="man/figures/gallery/alphamissense-pymol.webp" alt="The same plot ray-traced by PyMOL: a red phosphatase core of helices and sheets with pale and blue loops, C124 as a yellow sphere"></td></tr>
<tr><td colspan="2"><b>A drug's pocket under switch II</b>: KRAS G12C bound to sotorasib (6OIM), the residues within
9 Å of the drug picked in R from the residue table. Six of the 13 are switch II's (58-63), the rest the P-loop with
C12, to which the drug bonds, and H95, Y96 and Q99 of helix α3. The crystal holds GDP: sotorasib binds the inactive
state, under the switch that moves when KRAS turns on (the KRAS switch row below)</td></tr>
<tr><td><img src="man/figures/gallery/pocket-ggplot.webp" alt="KRAS drawn by ggplot2 in pale grey with its P-loop purple, switch I pale blue, switch II teal and helix α3 green, pocket residues as small dark spheres around an orange sphere for sotorasib, C12 in magenta and GDP labelled"></td>
<td><img src="man/figures/gallery/pocket-pymol.webp" alt="The same plot ray-traced by PyMOL: sotorasib in orange sticks between teal switch II and green helix α3, pocket residues as dark sticks, C12 as a magenta sphere, GDP in grey sticks above"></td></tr>
<tr><td colspan="2"><b>PD-1 closes a loop over PD-L1</b>: PD-1 against PD-L1 (4ZQK), each chain's residues within
9 Å of the other in a darker shade, and unbound PD-1 (3RRQ) laid on it by <code>superpose()</code>, its CC′ loop in
dark grey. Bound and unbound PD-1 agree to a median 0.36 Å per Cα, except at the CC′ loop: residues 74-76 move up to 8.2 Å,
and their Cα come within 5.8-8.3 Å of PD-L1, against 9.9-13.2 Å unbound</td></tr>
<tr><td><img src="man/figures/gallery/interface-ggplot.webp" alt="PD-L1 in pale blue on the left and PD-1 in pale orange on the right drawn by ggplot2, the strands where they meet in dark blue and dark red, and unbound PD-1's CC' loop in dark grey hanging below the bound loop"></td>
<td><img src="man/figures/gallery/interface-pymol.webp" alt="The same plot ray-traced by PyMOL: two immunoglobulin domains side by side, the touching strands of each in dark blue and dark red, unbound PD-1's CC' loop in dark grey"></td></tr>
<tr><td colspan="2"><b>One protein in 1D and 3D</b>: ClinVar's pathogenic missense counts along p53, composed with
patchwork above its AlphaFold model in the same domain colours and with the same hotspots. 229 of the 244
pathogenic variants fall in the DNA-binding domain, half the protein; the transactivation domain has none</td></tr>
<tr><td><img src="man/figures/gallery/track-ggplot.webp" alt="A lollipop plot of pathogenic missense counts along p53 over bars for its transactivation, DNA-binding and tetramerization domains, above p53's structure in the same domain colours with the busiest residues as red spheres"></td>
<td><img src="man/figures/gallery/track-pymol.webp" alt="The structure half ray-traced by PyMOL: the DNA-binding domain in green with red spheres on its hotspots, the tetramerization helix in orange, the disordered regions in grey"></td></tr>
<tr><td colspan="2"><b>One base to one contact</b>: the sickle cell variant rs334, carried by
<code>genome_to_residue()</code> from chr11:5,227,002 to valine 6 of a β chain in deoxyhemoglobin S (2HBS), where it
reaches the F85 and L88 of the next molecule's β chain and joins the two into a fibre</td></tr>
<tr><td><img src="man/figures/gallery/sickle-ggplot.webp" alt="Two hemoglobin tetramers drawn by ggplot2 side by side, all helices, the first in blues and the second in oranges, touching at one point where a magenta sphere labelled V6 (rs334) on the second meets two teal spheres labelled F85, L88 on the first"></td>
<td><img src="man/figures/gallery/sickle-pymol.webp" alt="The same plot ray-traced by PyMOL, each chain's heme in green sticks, the magenta valine of one tetramer against the teal pocket of the other"></td></tr>
<tr><td colspan="2"><b>What moves when KRAS switches on</b>: the GDP state (4OBE) laid on the GTP state (6GOD) by
<code>superpose()</code>, the GTP state colored by how far each Cα moved and the GDP state drawn in blue at the two
switches. The hotspot Q61 rides switch II, 4.9 Å from where it was; G12 and G13 stay put beside the nucleotide</td></tr>
<tr><td><img src="man/figures/gallery/switch-ggplot.webp" alt="KRAS drawn by ggplot2 in pale grey, its two switch loops red where the GTP state has moved and their GDP-state positions in blue beside them, yellow spheres on G12, G13 and Q61, Q61 on the red switch II"></td>
<td><img src="man/figures/gallery/switch-pymol.webp" alt="The same plot ray-traced by PyMOL: a grey KRAS with its nucleotide in sticks, red and blue copies of the two switches diverging at the left, and three yellow spheres, Q61 on the red loop"></td></tr>
<tr><td colspan="2"><b>What an isoform keeps of an interface</b>: RAD51C isoform 2's AlphaFold model (O43502-2,
134 of 376 residues) laid by <code>superpose(on = 90:134)</code> on the canonical chain of AlphaFold DB's predicted
RAD51C–XRCC3 complex, as <a href="https://cmdcolin.github.io/isoform-explorer/">isoform explorer</a> superposes it
(0.74 Å over 38 Cα). Of the 52 RAD51C residues within 8 Å of XRCC3, the isoform keeps 6</td></tr>
<tr><td><img src="man/figures/gallery/isoform-ggplot.webp" alt="Drawn by ggplot2: XRCC3 in pale orange beside RAD51C, whose first 134 residues are grey and the rest pale lilac; the blue isoform model lies over the grey part, and 52 spheres mark the RAD51C residues touching XRCC3, 46 red on the lilac part the isoform lacks and 6 blue near residue 130"></td>
<td><img src="man/figures/gallery/isoform-pymol.webp" alt="The same plot ray-traced by PyMOL: the blue isoform over RAD51C's grey N-terminal part, red contact residues lining the lilac core where it meets the orange XRCC3"></td></tr>
<tr><td colspan="2"><b>An interface only some isoforms carry</b>: AlphaFold DB's predicted complex of APP with the
protease KLK11, APP's folded domains colored by the isoforms that carry them. All 14 APP residues within 8 Å of KLK11
lie in the Kunitz domain, which APP751 keeps and the neuronal APP695 lacks; APP751's own model folds it as the
complex does (0.41 Å over 53 Cα, by <code>superpose()</code>)</td></tr>
<tr><td><img src="man/figures/gallery/kunitz-ggplot.webp" alt="Drawn by ggplot2: KLK11 in pale tan against APP's E1 and E2 domains in pale blue, the orange Kunitz domain between them with a ring of red spheres where it presses into KLK11, a sliver of purple OX-2 at its edge"></td>
<td><img src="man/figures/gallery/kunitz-pymol.webp" alt="The same plot ray-traced by PyMOL: the orange Kunitz domain's red contact residues against the tan protease, APP's E1 above and E2's long helices below in pale blue"></td></tr>
</table>

## From genome to structure, with ggjbrowse

[ggjbrowse](https://github.com/GMOD/ggjbrowse) reads genome tracks as JBrowse
draws them. This example combines it with both mappers to ask what one exon
adds to how GAPDH assembles. g2p_mapper's codons give each residue the exon
that encodes it, and translate the transcript from the genome, matching UniProt
letter for letter. p2s_mapper places the residues on 1U8F, the GAPDH tetramer.
The walkthrough is in [docs/genome-to-structure.md](docs/genome-to-structure.md).

<table>
<tr><th width="55%">ggjbrowse + ggplot2, composed with patchwork</th><th width="45%">pymol_save() of the structure panel</th></tr>
<tr><td><img src="man/figures/gapdh-linked.webp" alt="A linked figure in five lettered panels: A, GAPDH-201's gene model on chr12 with its eight coding exons numbered, exon 7 orange and the rest blue; B, phyloP across it, high over every coding exon; C, ribbons joining each coding exon's genome span to the residues it encodes, exon 7's orange ribbon covering residues 176 to 313; D, lanes along chain P marking the exon that encodes each residue and the residues that touch chains O, Q and R, most of them in the orange stretch, with the S-loop tip beside chain Q's NAD; E, the GAPDH tetramer with chain P blue and orange, chains O, Q and R green, lavender and pink, NAD as dark spheres and chain P's S-loop tip as orange spheres against chain Q's NAD"></td>
<td><img src="man/figures/gapdh-pymol.webp" alt="The structure panel ray-traced by PyMOL: chain P blue with its exon-7 domain orange, chains O, Q and R green, lavender and pink, the NAD as dark spheres and chain P's S-loop tip as orange spheres reaching chain Q's NAD, labelled as in the ggplot2 panel"></td></tr>
<tr><td colspan="2">GAPDH works as a tetramer. Exon 7, its largest coding exon at 413 bases,
encodes residues 176-313, most of the catalytic domain (orange). It encodes
41% of the chain but 49 of the 63 residues where chain P comes within 8 Å of
another chain (panel D). Among them is the S-loop, whose tip, residues 188-191,
reaches across to the NAD bound by chain Q: each subunit's cofactor site is
finished by a neighbour, and exon 7 encodes that reach. Conservation (B)
doesn't single out exon 7; its median phyloP is no higher than the other
coding exons'.</td></tr>
</table>

## An exon skipped, from reads to structure

Many lung cancers carry a DNA change at a splice site around _MET_ exon 14 that
makes the RNA skip the exon. Exon 14 encodes tyrosine 1003, which CBL binds to
mark the MET receptor for degradation. This figure follows the skip in two
CCLE cell lines from the reads to the structure: ggjbrowse draws the reads as
JBrowse does, `genome_to_protein()` finds the residues exon 14 encodes
(963-1010), and `map_protein()` places them on 3BUX, CBL bound to MET residues
998-1005. The script is [tools/demo-met.R](tools/demo-met.R); it follows
jbrowse-components'
[MET exon 14 tutorial](https://jbrowse.org/jb2/docs/tutorials/protein_variants_met_exon14/)
and reads its BAM files by URL.

<table>
<tr><th width="55%">ggjbrowse + ggplot2, composed with patchwork</th><th width="45%">pymol_save() of the structure panel</th></tr>
<tr><td><img src="man/figures/met-linked.webp" alt="Four panels, top to bottom: NCI-H596 RNA-seq coverage over MET exons 13 to 15 with an arc of 339 reads joining exon 13 to exon 15 and almost no coverage on exon 14; EBC-1 RNA-seq with arcs of 462 and 475 reads into and out of exon 14; NCI-H596 DNA reads sorted on the first base of the intron after exon 14, every read carrying a red T; and CBL's TKB domain in pale grey holding the short orange MET peptide, phosphotyrosine 1003 as a magenta sphere"></td>
<td><img src="man/figures/met-pymol.webp" alt="The structure panel ray-traced by PyMOL: CBL's TKB domain in pale blue, the orange MET peptide in its groove, pY1003 in magenta sticks against teal CBL residues"></td></tr>
<tr><td colspan="2">NCI-H596 joins exon 13 straight to exon 15 in 339 reads and enters exon
14 in 8, and all 15 of its DNA reads at the first base of the next intron
read T where the donor site needs G. EBC-1 keeps the exon. Every MET residue in
3BUX is encoded by exon 14, so the skipped receptor lacks the whole stretch CBL
grips.</td></tr>
</table>

## A structure by pLDDT, with marked residues

```r
library(ggprotein3d)
library(ggplot2)

s <- alphafold_structure("P04637")
hot <- data.frame(residue = c(175, 248, 273), kind = c("structural", "contact", "contact"))

p <- ggprotein(s, view = protein_view(turn = 20)) +
  geom_backbone(aes(colour = plddt)) +
  scale_colour_viridis_c(name = "pLDDT") +
  geom_residue(aes(fill = kind), data = hot, size = 4) +
  scale_fill_manual(values = c(structural = "#e69f00", contact = "#d1007a"), name = NULL) +
  geom_residue_label(data = hot)

p                                  # the ggplot
pymol_save(p, "p53.png")           # ray-traced by PyMOL
protein3d_save(p, "p53-molstar.png", occlusion = TRUE)  # rendered by Mol*
protein3d(p)                       # interactive, in Mol*
```

<table>
<tr><th width="50%">ggplot2</th><th width="50%">protein3d(p)</th></tr>
<tr><td><img src="man/figures/plddt-ggplot.png" alt="The AlphaFold model of p53 drawn by ggplot2 as a cartoon colored by pLDDT, yellow in the folded DNA-binding domain and purple in the disordered loops, with R175 as an orange sphere and R248 and R273 as magenta ones, each labelled"></td>
<td><img src="man/figures/plddt-protein3d.png" alt="The same plot opened in the protein3d plugin: a Mol* cartoon at the same angle and in the same viridis colors, its key reading pLDDT 32.8 to 98.7, and the three residues as spheres under a Marks key of structural and contact"></td></tr>
</table>

## From genome variants to a crystal structure

`genome_to_residue()` places genome positions on the structure in two steps:
through the transcript's codons to the protein, then through the alignment to
each chain.

```r
ex <- function(f) system.file("extdata", f, package = "ggprotein3d")
p53 <- paste(readLines(ex("P04637.fasta"))[-1], collapse = "")
tup <- pdb_structure("1TUP")                      # p53 core domains on DNA
m <- map_protein(tup, p53)                        # picks chains A, B, C over the DNA
tx <- transcript_map(ex("tp53_refseq.gff3.gz"), "NM_000546")  # GFF3, GTF, GRanges or a table

v <- genome_to_residue(
  data.frame(pos = c(7675088, 7674220, 7673802), id = c("R175H", "R248W", "R273H")),
  tx, m
)
v
#>       pos    id protein_pos codon_base aa chain residue ins_code label_seq_id plddt
#> 1 7675088 R175H         175          2  R     A     175                   82    NA
#> 2 7674220 R248W         248          2  R     A     248                  155    NA
#> 3 7673802 R273H         273          2  R     A     273                  180    NA

ggprotein(m, view = protein_view(turn = 30, tilt = 50)) +
  geom_backbone(aes(colour = chain)) +
  geom_residue(data = ~ subset(.x, !polymer), fill = "grey50", size = 2.5) +  # zinc
  geom_residue(data = v, fill = "#d1007a", size = 4) +
  geom_residue_label(aes(label = id), data = v) +
  geom_distance("A:248", "B:248")
```

<table>
<tr><th width="50%">ggplot2</th><th width="50%">protein3d(p)</th></tr>
<tr><td><img src="man/figures/variants-ggplot.png" alt="1TUP drawn by ggplot2 in ggplot2's default hues, a key for each chain: p53 chains A, B and C in red, olive and green on a DNA duplex whose strands E and F are blue and pink, the R175H, R248W and R273H sites of chain A as labelled magenta spheres, R248 and R273 touching the DNA, and a dashed distance from chain A's R248 to chain B's"></td>
<td><img src="man/figures/variants-protein3d.png" alt="The same plot in the protein3d plugin: the Mol* cartoon at the same angle, chains colored as in the plot under a key of p53 A, B, C and DNA E, F, and the three sites as magenta spheres against the DNA"></td></tr>
</table>

## Two structures, superposed

`superpose()` moves one structure onto another, pairing residues through the
protein both map to, so a model and a crystal pair whatever each file numbers
its residues. A list of structures draws in one plot, with a `structure` column
to color by, and `pymol_save()` and `protein3d()` draw the same plot.

```r
crystal <- pdb_structure("1TUP")
model <- alphafold_structure("P04637")
fit <- superpose(model, crystal)
#> superposed on 172 of 196 shared CA atoms, RMSD 0.41 Å

p <- ggprotein(list(`1TUP` = crystal, AlphaFold = fit), view = protein_view(chains = "A")) +
  geom_backbone(aes(colour = structure),
    data = ~ subset(.x, chain == "A" & residue %in% 94:292)) +
  scale_colour_manual(values = c(`1TUP` = "#5b9bd5", AlphaFold = "#e69f00"), name = NULL)
```

<table>
<tr><th width="33%">ggplot2</th><th width="33%">pymol_save(p)</th><th width="33%">protein3d(p)</th></tr>
<tr><td><img src="man/figures/superpose-ggplot.png" alt="p53's DNA-binding domain twice over, drawn by ggplot2: chain A of the 1TUP crystal in blue and the same residues of the AlphaFold model in orange, lying on one another strand for strand and differing only in a few loops"></td>
<td><img src="man/figures/superpose-pymol.png" alt="The same overlay ray-traced by PyMOL at the same angle, blue and orange cartoons interleaved"></td>
<td><img src="man/figures/superpose-protein3d.png" alt="The same overlay in the protein3d plugin: both structures in one Mol* view, in the plot's blue and orange under a key naming 1TUP and the AlphaFold model, at the same angle"></td></tr>
</table>

- The fit leaves out the pairs that lie farthest apart and refits, as PyMOL's
  `super` does. `on` fits on chosen protein positions, such as one domain's.
- PyMOL loads each file and moves it exactly as `superpose()` did.
- The plugin superposes the structures itself, through the same protein, and
  colors each structure as the plot's discrete scale does.
- Both draw, and frame, only the chains and residues the plot's backbones draw.

## Static images

| function            | what it draws                                                                                                    | needs                                                                      |
| ------------------- | ---------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------- |
| `ggsave(p)`         | ggplot2's own drawing: a cartoon through each residue's CA, helices and strands as the file records them, as PDF, SVG or PNG | nothing more                                                         |
| `pymol_save(p)`     | a PyMOL cartoon (helices, sheets, ligands as sticks), ray-traced headless, as PNG                                | `pip install pymol-open-source`, or `options(ggprotein3d.pymol = <path>)`  |
| `protein3d_save(p)` | the protein3d plugin's Mol\* cartoon, from Mol\*'s own image export in headless Chrome, as PNG                   | chromote and Chrome                                                        |

The ggplot is vector graphics, so it composes with other plots (patchwork,
facets of a residue table) and scales to any size. The PyMOL and Mol\* images
are the cartoons structural biologists expect, from the same plot.

`pymol_script(p)` returns the PyMOL script, if you want to adjust it by hand. It
sets each residue's colour from the plot's scale, so the PyMOL image matches the
ggplot exactly, censored values and `na.value` included. `protein3d_save()`
takes `protein3d_spec()`'s options, such as `occlusion = TRUE` or
`surface = 0.4`. Where the system forbids Chrome's sandbox, as Ubuntu 23.10 and
later do for a Chrome outside a package, set
`options(ggprotein3d.chrome_args = c("--no-sandbox", "--enable-unsafe-swiftshader"))`.

## What carries over to 3D

| ggplot2                                              | protein3d view and PyMOL                                                                                |
| ---------------------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| `geom_backbone(aes(colour = plddt))`, `chain`, `b_factor`, `residue_name` | `encoding.color` on the plugin's own field, every chain                                                |
| `geom_backbone(aes(colour = <your column>))`         | a `transform` lookup keyed by protein position, then `encoding.color` on it: the mapped protein's chains. PyMOL colours every residue the column covers |
| continuous, binned, discrete colour scale            | `linear` (or `log`) ramp sampled from the scale, `threshold` at its breaks, `ordinal` with its labels    |
| `geom_residue()`                                     | a sphere or stick mark per residue, with its fill, size and key name                                    |
| `geom_residue_label()`                               | a text mark                                                                                             |
| `geom_distance()`                                    | a distance measurement                                                                                  |
| `protein_view()`                                     | the camera                                                                                              |

Other layers draw only in the ggplot. `protein3d_spec()` returns the spec as a
list, and `protein3d_url()` returns the link. The spec goes in the link's
`#fragment`, which no server reads, so a long spec or a local structure file
sent inline does not hit a URL length limit.

## Positions

Every position in R is 1-based: genome positions as in a VCF or `GRanges`, and
protein positions as papers cite them. `residue` is a structure's author number
(`auth_seq_id`), the one a paper cites, such as R248 in 1TUP chain A, and
`ins_code` is its insertion code. `label_seq_id` is the residue's place in its
entity's full sequence, which is how Mol\* addresses it.

## Data

The bundled examples in `inst/extdata` are the AlphaFold DB model of p53
(AF-P04637-F1, CC BY 4.0), PDB entry 1TUP (CC0), UniProt P04637's sequence
(CC BY 4.0), and NCBI RefSeq NM_000546.6's coding exons as UCSC serves them.

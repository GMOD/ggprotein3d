# Gallery

Each figure carries a finding you can check in the figure, from public data:
UCSC's ClinVar track, RCSB, UniProt and AlphaFold DB. Where a figure has two
images, the left is the plot as ggplot2 draws it and the right is the same
plot ray-traced by `pymol_save()`. The code for all of them is
[tools/gallery.R](../tools/gallery.R), apart from the PKM and MET figures,
which have their own scripts.

[showcase.md](showcase.md) has the figures whose finding is a calculation over
the coordinates, run in R: a mode of motion, coevolving contacts, two mutation
scans of one enzyme, every KRAS structure at once, and tumour hotspots around a
binding site.

## ClinVar's TP53 variants in one panel per significance

ClinVar's missense variants in TP53, from UCSC's track, placed on AlphaFold's
whole p53 chain by `genome_to_protein()`. Each sphere is a residue with at
least one variant, sized by how many and filled by AlphaMissense's mean over
all of that residue's substitutions; one behind the cartoon is hidden. 94% of the pathogenic variants lie in the
DNA-binding domain (residues 94-292), against 30% of the benign ones, which
spread along the disordered tails. The 577 of uncertain significance fall in
between: 56% lie in the DNA-binding domain, and 49% sit on residues whose
AlphaMissense mean is above 0.564, its likely-pathogenic cutoff.

`facet_wrap(~ class)` draws one panel per class. The variant layer has a
`class` column and splits across the panels. The backbone layer has none, so
ggplot2 draws it in each panel, and every panel shares one fill scale and one
size scale. PyMOL draws one panel, so this figure is ggplot2's alone.

```r
ggprotein(af, view = protein_view(turn = 20)) +
  geom_backbone(colour = "grey80") +         # no `class` column: in every panel
  geom_residue(aes(size = variants, fill = am_pathogenicity), data = by_class) +
  scale_fill_gradient2(low = "#3b6fb6", mid = "#f2f2f2", high = "#c0143c",
    midpoint = 0.5, limits = c(0, 1), name = "AlphaMissense\nmean") +
  scale_size_area(max_size = 3.5, name = "ClinVar missense\nvariants") +
  facet_wrap(~ class) +
  theme(legend.position = "bottom")
```

<p align="center"><img src="../man/figures/gallery/facets-ggplot.webp" alt="Three panels of the same p53 AlphaFold model in grey, titled Pathogenic (244), Uncertain (577) and Benign (160). In the pathogenic panel red spheres pack the DNA-binding domain and the tails are bare; in the benign panel small blue spheres line the long disordered loops and few show on the domain; the uncertain panel has red spheres on the domain and blue ones along the loops"></p>

## AlphaFold confidence in AlphaFold DB's own bands

p53 folds two of its domains and leaves the rest loose. The DNA-binding and
tetramerization domains have a median pLDDT of 97 and 94; the N-terminal 93
residues, the linker and the C-terminal tail have 43-47, and almost all of
their residues are under 70. The three commonest cancer hotspots, R175, R248
and R273, sit in the folded core (pLDDT 97-99). A binned
<code>scale_colour_stepsn()</code> draws the bands, with <code>values</code> at
the middle of each so that ggplot2 does not blend neighbouring colours.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/plddt-ggplot.webp" alt="p53's AlphaFold model drawn by ggplot2 as a cartoon colored in pLDDT bands, dark blue in the folded DNA-binding domain and orange in the disordered termini, with R175, R248 and R273 as labelled magenta spheres"></td>
<td width="50%"><img src="../man/figures/gallery/plddt-pymol.webp" alt="The same plot ray-traced by PyMOL as a cartoon in the same bands and at the same angle, the three hotspots as magenta spheres"></td></tr>
</table>

## Pathogenic TP53 variants are buried, benign ones on the surface

<code>genome_to_residue()</code> places ClinVar's missense variants on chain B
of 1TUP, the core domain in the DNA's major groove, each sphere sized by its
variant count. A pathogenic site has a median of 20 Cα within 10 Å, a benign
one 13 (Wilcoxon p = 5 × 10<sup>-7</sup>); the panel beside the structure shows
each site, and that the two overlap. The other p53 chains and the DNA each have their own colour.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/clinvar-ggplot.webp" alt="1TUP drawn by ggplot2: p53 chains A, B and C in pale green, grey and lavender on an orange DNA duplex, chain B covered in red spheres for pathogenic missense variants and blue for benign ones; beside it, a box plot of each site's Cα neighbours within 10 Å, the pathogenic sites higher than the benign"></td>
<td width="50%"><img src="../man/figures/gallery/clinvar-pymol.webp" alt="The structure ray-traced by PyMOL: red pathogenic spheres fill chain B's core above the DNA, blue benign ones sit around its rim"></td></tr>
</table>

## AlphaMissense falls with distance from PTEN's active site

PTEN's AlphaFold model coloured by each residue's mean pathogenicity over its
substitutions. Over the phosphatase and C2 domains it averages 0.98 within 10 Å
of the catalytic C124, then 0.89, 0.75 and 0.63 in each 10 Å shell out, and
0.47 beyond 40 Å, as the panel beside the structure plots. Buried residues score
high wherever they are, and C124 lies in a well-packed domain, but that is only
part of it: the rank correlation with distance is -0.60, and -0.45 between
residues equally buried.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/alphamissense-ggplot.webp" alt="PTEN drawn by ggplot2 with a blue-white-red scale, red across the phosphatase core and blue on its loops and tail, a yellow sphere on C124; beside it, each residue's AlphaMissense mean against its distance from C124, high near C124 and spreading lower past 20 Å"></td>
<td width="50%"><img src="../man/figures/gallery/alphamissense-pymol.webp" alt="The same plot ray-traced by PyMOL: a red phosphatase core of helices and sheets with pale and blue loops, C124 as a yellow sphere"></td></tr>
</table>

## A drug's pocket under switch II

KRAS G12C bound to sotorasib (6OIM), the residues within 9 Å of the drug picked
in R from the residue table. Six of the 13 are switch II's (58-63), the rest
the P-loop with C12, to which the drug bonds, and H95, Y96 and Q99 of helix α3.
The crystal holds GDP: sotorasib binds the inactive state, under the switch
that moves when KRAS turns on (the KRAS switch row below).

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/pocket-ggplot.webp" alt="KRAS drawn by ggplot2 in pale grey with its P-loop purple, switch I pale blue, switch II teal and helix α3 green, sotorasib as orange sticks between switch II and α3, its pocket's side chains as dark sticks and glycines as small dark spheres, C12 as a magenta sphere and GDP as grey sticks above"></td>
<td width="50%"><img src="../man/figures/gallery/pocket-pymol.webp" alt="The same plot ray-traced by PyMOL: sotorasib in orange sticks between teal switch II and green helix α3, pocket residues as dark sticks and glycines as small dark spheres, C12 as a magenta sphere, GDP in grey sticks above"></td></tr>
</table>

## Pembrolizumab takes PD-L1's place on PD-1

Tumours can switch T cells off by holding PD-L1 against PD-1, and pembrolizumab is
an antibody that stops them. PD-1 bound to PD-L1 (4ZQK) and PD-1 bound to the
antibody (5GGS), laid on one another by `superpose()`, show how: both sit on
the same face. Of the PD-1 residues both crystals resolve, PD-L1 comes within
8 Å of 11 and the antibody of 8, and 5 are the same (red; p = 2 × 10<sup>-4</sup>).
In the shared frame 35 of PD-L1's 115 Cα lie within 4 Å of one of the
antibody's, so PD-1 cannot hold both. `facet_wrap(~ structure)` draws the two
side by side, so the figure is ggplot2's alone.

<p align="center"><img src="../man/figures/gallery/interface-ggplot.webp" alt="Two panels in one frame. Left, PD-L1 in pale blue against the left face of PD-1 in pale grey, with a few of PD-1's strand residues there in red. Right, the same PD-1 with pembrolizumab's variable domains in orange over the same red residues, covering the space PD-L1 had"></p>

## One base to one contact

The sickle cell variant rs334, carried by <code>genome_to_residue()</code> from
chr11:5,227,002 to valine 6 of a β chain in deoxyhemoglobin S (2HBS), where it
reaches the F85 and L88 of the next molecule's β chain and joins the two into a
fibre.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/sickle-ggplot.webp" alt="Two hemoglobin tetramers drawn by ggplot2 side by side, all helices, the first in blues and the second in oranges, touching at one point where a magenta sphere labelled V6 (rs334) on the second meets two teal spheres labelled F85, L88 on the first"></td>
<td width="50%"><img src="../man/figures/gallery/sickle-pymol.webp" alt="The same plot ray-traced by PyMOL, each chain's heme in green sticks, the magenta valine of one tetramer against the teal pocket of the other"></td></tr>
</table>

## What moves when KRAS switches on

The GDP state (4OBE) laid on the GTP state (6GOD) by <code>superpose()</code>,
the GTP state colored by how far each Cα moved and the GDP state drawn in blue
at the two switches. The hotspot Q61 rides switch II, 4.9 Å from where it was;
G12 and G13 stay put beside the nucleotide. The pair is a typical one: 4.9 Å is
also the median for Q61 over every GDP and GTP structure of KRAS in the PDB,
which [showcase.md](showcase.md#every-kras-structure-in-the-pdb-compared-at-once)
compares.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/switch-ggplot.webp" alt="KRAS drawn by ggplot2 in pale grey, its two switch loops red where the GTP state has moved and their GDP-state positions in blue beside them, the nucleotide as dark sticks, yellow spheres on G12, G13 and Q61, Q61 on the red switch II"></td>
<td width="50%"><img src="../man/figures/gallery/switch-pymol.webp" alt="The same plot ray-traced by PyMOL: a grey KRAS with its nucleotide in sticks, red and blue copies of the two switches diverging at the left, and three yellow spheres, Q61 on the red loop"></td></tr>
</table>

## A protease contact only some APP isoforms carry

AlphaFold DB's predicted complex of APP with the protease KLK11, APP's folded
domains colored by the isoforms that carry them. All 14 APP residues within 8 Å
of KLK11 lie in the Kunitz domain, which APP751 keeps and the neuronal APP695
lacks; APP751's own model folds it as the complex does (0.41 Å over 53 Cα, by
<code>superpose()</code>). The complex is a prediction, but a Kunitz domain is a
known protease inhibitor, and this one is placed as a crystal has it: laid on
APP's Kunitz domain bound to chymotrypsin (1CA0), 12 of the 14 touch
chymotrypsin too. That supports how the two would fit, not that they meet in
a cell.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/kunitz-ggplot.webp" alt="Drawn by ggplot2: KLK11 in pale tan against APP's E1 and E2 domains in pale blue, the orange Kunitz domain between them with a ring of red spheres where it presses into KLK11, a sliver of purple OX-2 at its edge"></td>
<td width="50%"><img src="../man/figures/gallery/kunitz-pymol.webp" alt="The same plot ray-traced by PyMOL: the orange Kunitz domain's red contact residues against the tan protease, APP's E1 above and E2's long helices below in pale blue"></td></tr>
</table>

## One CD22 isoform, two antibodies

Epratuzumab and m971 both bind CD22, a target on B-cell leukaemias, at opposite
ends of its chain. The isoform CD22-α (P20273-2) skips residues 241-417, and with
them 7 of the 19 residues epratuzumab touches and none of the 17 that m971 does
(Cα within 8 Å). All four copies of the complex in epratuzumab's crystal lose the
same 7. Neither crystal holds the whole of CD22, so `superpose()` lays each
(5VL3, 7O52) on AlphaFold's model of it, at 0.7 and 0.8 Å RMSD. The figure shows
which contacts CD22-α lacks, not how tightly either antibody binds it, and the
bend of the chain between the two crystals is the model's.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/cd22-ggplot.webp" alt="CD22 drawn by ggplot2 as an arched chain of seven domains in grey, the third and fourth orange where CD22-α skips them. A pale blue epratuzumab Fab sits over the join of the second and third domains, its contacts red on the orange domain and dark on the grey; a pale green m971 Fab holds the last domain, its contacts all dark"></td>
<td width="50%"><img src="../man/figures/gallery/cd22-pymol.webp" alt="The same plot ray-traced by PyMOL: the arched CD22 with its orange stretch, epratuzumab in blue against red and dark contacts at one end and m971 in green against dark ones at the other"></td></tr>
</table>

## The exon PKM swaps, with ggjbrowse

[ggjbrowse](https://github.com/GMOD/ggjbrowse) reads genome tracks as JBrowse
draws them. This example combines it with both mappers to follow a splicing
choice onto the enzyme it changes. `coding_exons()` gives the residues exons 9
and 10 encode, and `map_protein()` places them on 3SRD, the PKM2 tetramer. The
walkthrough is in [genome-to-structure.md](genome-to-structure.md).

<table>
<tr><th width="55%">ggjbrowse + ggplot2, composed with patchwork</th><th width="45%">pymol_save() of the structure panel</th></tr>
<tr><td><img src="../man/figures/pkm-linked.webp" alt="A linked figure in six lettered panels: A, PKM's exons 8 to 11 on chr15, exon 9 purple and exon 10 orange; B, RNA-seq coverage in skeletal muscle, high over exons 8, 9 and 11 and almost none over exon 10; C, the same in cultured fibroblasts, with exon 10 covered and exon 9 almost bare; D, 54 GTEx tissues placed by exon 9's share of the two, fibroblasts and lung low, heart in between, brain cortex and muscle high; E, lanes along the protein marking where M1 and M2 differ and which residues touch chain B, chain C and the activator, the shaded exon 10 stretch holding all the differences and most of chain B's contacts; F, the PKM2 tetramer with chain A blue and its exon 10 stretch orange against green chain B, chains C and D pale blue and pink, K433 an orange sphere beside the dark activator"></td>
<td><img src="../man/figures/pkm-pymol.webp" alt="The structure panel ray-traced by PyMOL: chain A blue with its exon 10 stretch orange, two of its helices against green chain B, chains C and D pale blue and pink, the activator in dark ball and stick and K433 an orange sphere beside it"></td></tr>
<tr><td colspan="2">Pyruvate kinase M1 is always active, and M2 is activated by fructose
1,6-bisphosphate. The two differ only in the 56 residues exon 9 or exon 10
encodes. Skeletal muscle uses exon 9 and cultured fibroblasts exon 10 (B, C).
On the tetramer the stretch holds 22 of the 30 residues where chain A touches
chain B, 12 of them different in M1, and K433, the one residue touching the
activator that M1 changes (E, F). The figure shows where the forms differ, not
which difference frees M1 from the activator.</td></tr>
</table>

## An exon skipped, from reads to structure

Some lung cancers carry a DNA change at a splice site around _MET_ exon 14 that
makes the RNA skip the exon. Exon 14 encodes tyrosine 1003, which CBL binds to
mark the MET receptor for degradation. This figure follows the skip in two
CCLE cell lines from the reads to the structure: ggjbrowse draws the reads as
JBrowse does, `genome_to_protein()` finds the residues exon 14 encodes
(963-1010), and `map_protein()` places them on 3BUX, CBL bound to MET residues
998-1005. The script is [tools/demo-met.R](../tools/demo-met.R); it follows
jbrowse-components'
[MET exon 14
tutorial](https://jbrowse.org/jb2/docs/tutorials/protein_variants_met_exon14/)
and reads its BAM files by URL.

<table>
<tr><th width="55%">ggjbrowse + ggplot2, composed with patchwork</th><th width="45%">pymol_save() of the structure panel</th></tr>
<tr><td><img src="../man/figures/met-linked.webp" alt="Four panels, top to bottom: NCI-H596 RNA-seq coverage over MET exons 13 to 15 with an arc of 339 reads joining exon 13 to exon 15 and almost no coverage on exon 14; EBC-1 RNA-seq with arcs of 462 and 475 reads into and out of exon 14; NCI-H596 DNA reads sorted on the first base of the intron after exon 14, every read that covers that base carrying a red T; and CBL's TKB domain in pale grey holding the short orange MET peptide, phosphotyrosine 1003 as magenta sticks and the CBL side chains round it as teal ones"></td>
<td><img src="../man/figures/met-pymol.webp" alt="The structure panel ray-traced by PyMOL: CBL's TKB domain in pale blue, the orange MET peptide in its groove, pY1003 in magenta sticks against teal CBL residues"></td></tr>
<tr><td colspan="2">NCI-H596 joins exon 13 straight to exon 15 in 339 reads and enters exon
14 in 8, and all 15 of its DNA reads at the first base of the next intron
read T where the donor site needs G. EBC-1 keeps the exon. Every MET residue in
3BUX is encoded by exon 14, so the skipped receptor lacks the whole stretch CBL
grips.</td></tr>
</table>

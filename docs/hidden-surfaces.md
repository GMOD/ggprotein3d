# How geom_backbone() hides surfaces

`geom_backbone()` paints a cartoon as vector polygons, and each polygon shows
where a ray tracer would show it. When the plot is drawn, the layer ray-casts
the cartoon into a coarse image and reads three things from it: which polygons
show, where two pass through each other, and the order to paint them in. The
polygons it paints are the cartoon's own, so their edges are exact at any size.

<img src="../man/figures/hidden-surfaces.png" alt="Four panels of the same 4 angstrom window, where an orange strand passes through a blue one. A, sorted by depth alone: orange triangles show through the blue strand in spikes. B, the ray-cast image: the same view in square pixels, blue below a stepped boundary and orange above it. C, what shows, cut where two meet: the polygons with their edges in white, long triangles across each strand and small pieces along the boundary. D, painted in the image's order: a clean blue strand under an orange one, the boundary between them a fine sawtooth, with dark outlines along the strands' edges">

The window is 4 Å of p53's β-sheet, where a strand of the AlphaFold model
(orange) passes through the 1TUP crystal's (blue).
[tools/hidden-surfaces.R](../tools/hidden-surfaces.R) draws the figure from the
renderer's own steps:

- **A:** every polygon painted in order of its middle's depth, which leaves
  orange triangles showing through the blue strand.
- **B:** the image, each pixel in the color of the polygon nearest the viewer
  at its centre.
- **C:** the polygons that show, with their edges in white. The ones along the
  line where the strands meet are cut on it.
- **D:** the polygons of C as the plot paints them.

## A page has no depth buffer

A graphics device paints shapes in the order it is given them, and of the
shapes that cover a point, the last one painted shows. PyMOL's ray tracer and
Mol\*'s depth buffer decide which surface shows at each pixel, and their output
is an image.

The painter's algorithm draws a 3D scene on a page by sorting its polygons by
depth and painting them from the back ([Newell, Newell and Sancha
1972](#references)). Depth gives no usable order in three cases:

- Two polygons pass through each other, so each is in front over part of the
  other. Two superposed chains do this along every strand.
- Three polygons each lie over the next in a ring.
- A polygon's middle is nearer than another's, though it lies behind the other
  where they overlap. A strand's wide face and a narrow strip of tube do this.

In panel A, orange triangles are painted over the blue strand they lie
behind.

## The steps

| step | function | what it does |
| ---- | -------- | ------------ |
| 1 | `cartoon_scene()` | builds the polygons that face the viewer |
| 2 | `raster_samples()` | ray-casts them into an image |
| 3 | `occlusions()` | reads from the image which polygons show, and which is painted before which |
| 4 | `clip_polygons()` | cuts two polygons that pass through each other |
| 5 | `paint_keys()` | orders the polygons that show |

Steps 2 to 5 are `visible_order()` in `R/visibility.R`. They run in
`makeContent()`, when the plot is drawn, because the pixel's width and the
outline's are in mm of the page.

**1. Polygons.** A tube and a helix are round, so `cartoon_scene()` finds the
half turned to the viewer at each point of the curve and cuts it into strips.
A strand is a box, and its faces whose corners run anticlockwise on the page
face the viewer. A strand's wide face is four triangles a piece, because a
twisting ribbon's piece is not flat.

**2. The image.** `raster_samples()` finds every pixel centre inside each
polygon and the polygon's depth there. The image is an item buffer ([Weghorst,
Hooper and Greenberg 1984](#references)): a pixel holds the polygon seen there
in place of a color. This one also holds the polygons behind it, with their
depths. A pixel is `sampling` mm wide, 0.1 by default, and never more than 0.08 Å,
so that a small panel's outlines are resolved.

**3. What shows.** At each pixel, the nearest polygon hides the others:

- a polygon nearest at no pixel is hidden, and is left out of the drawing
- a polygon nearest at a pixel is painted after every other polygon that
  shows somewhere and covers that pixel

**4. Cuts.** Two polygons pass through each other when each is nearest at a
pixel the other covers. Both are flat, so they meet on a straight line, and
`clip_polygons()` cuts each along it, one pass of the polygon clip of
[Sutherland and Hodgman (1974)](#references). The image's samples are divided
between the two parts, and step 3 runs again, up to four times, since a part
may still cross a third polygon.

**5. Order.** `paint_keys()` starts from the depth sort and moves a polygon
later until it follows every polygon that step 3 found must be painted before
it. Most polygons are in place by depth alone. `ring_breaks()` first leaves out
one pair of each ring of polygons that each hide the next, which no order fits.

## Outlines are polygons

PyMOL and Mol\* find outlines in the image. PyMOL's `ray_trace_mode 1` compares
each pixel's color and depth with its neighbours' (`find_edge()` and the
`ray_trace_gain`, `ray_trace_depth_factor` and `ray_trace_slope_factor` settings
in [layer1/Ray.cpp](#references)), and Mol\*'s outline shader reads its depth
texture ([outlines.frag.ts](#references)). Drawing a line where a depth image
jumps is the discontinuity line of [Saito and Takahashi (1990)](#references).

A vector drawing needs the line as a shape. `cartoon_scene()` adds a fin along
each edge where a surface turns out of sight: a strip `outline_width` wide,
flat on the page, just behind the edge. The fin is a polygon in the scene, so
steps 2 to 5 sort it with the rest. A nearer surface hides it, and a farther
one is painted under it, which draws the outline wherever depth jumps.

## Spheres

ggplot2 draws each layer over the one before, so `geom_residue()`'s spheres
would cover the whole cartoon. Once every layer has drawn, `join_scenes()`
moves a panel's spheres, and any second `geom_backbone()`, into the scene of
its first cartoon.

A sphere is painted as circles, not polygons, so it is smooth at any size. In
the image of step 2 it is one item, whose depth at each pixel is the sphere's
own. A flat polygon that passes through it meets it in a circle, and
`cut_at_spheres()` cuts the polygon there before the image is made, with
straight cuts within 0.02 Å of the circle. The part inside the sphere is left
out, and the part outside is painted before the sphere or after it.

Two spheres that overlap meet in a circle too, and `meeting_spheres()` has the one
whose middle is farther painted first. What shows of the nearer is then a convex
part of it, bounded by its own outline and the front of that circle, whichever
others it meets. `cut_spheres()` cuts each of its circles to that part, as
polygons of 72 sides, along 24 chords of each circle two spheres meet in. A
sphere that is not opaque cuts none in front of it.

## Sticks

`geom_residue(mark = "stick")` draws a tube to each bond, built by
`cartoon_scene()` as the backbone's tube is, so steps 2 to 5 sort it with the
rest. A tube is two pieces, half in each atom's color.

## Pieces drawn with alpha

A polygon whose `alpha` is below 1 hides nothing. At each pixel the nearest
opaque polygon hides what is behind it, and every polygon in front of it shows
and is painted after the one next behind it. A translucent polygon is painted
without the stroke that closes the hairline between two opaque ones, which
would show as a darker line along every edge.

## Other ways to draw a 3D scene as vector graphics

| approach | examples | cost |
| -------- | -------- | ---- |
| Sort by depth | [gl2ps](#references)'s simple sort | wrong wherever the three cases above occur |
| Cut every polygon by the planes of the others, in a BSP tree ([Fuchs, Kedem and Naylor 1980](#references)) | [gl2ps](#references)'s BSP sort, [VRender](#references)'s | always a correct order, and many more polygons: VRender's page reports a much larger file |
| Order by what hides what, and cut only the polygons no order fits | [VRender](#references)'s topological sort; the occlusion graph of [Eisemann, Paris and Durand (2009)](#references) | the order relation has to be worked out |
| Embed the ray-traced image | `pymol_save()`, `protein3d_save()` | a raster image |

`geom_backbone()` is of the third kind. It reads the order relation from the
image of step 2, which makes it as correct as the image is fine.

Vector cartoons are older than ray-traced ones: MolScript ([Kraulis
1991](#references)) writes its schematic drawings as PostScript.

## Checking the drawing against a ray cast

`expect_painted_as_seen()` in `tests/testthat/helper-scene.R` picks random
points on the page. At each point, the helper finds the last polygon painted
that holds the point. It also ray-casts the scene there itself to find the
polygon nearest the viewer, and compares the two.

- At 4,000 random points they agree on 99.9% of those that fall on 1TUP's chain
  B, and on 99.4% of those on the superposed pair of the figure.
- Where they differ, the painted polygon lies within about 0.1 Å of the
  nearest one.
- The test "what is painted of a structure is what a ray cast of it sees" runs
  the comparison on 1TUP's chain B on every push, and fails below 97%.
- "a structure's spheres show where a ray cast of it sees them" compares the
  two at random points of 27 spheres on that chain, against the scene before
  any polygon is cut at a sphere.
- "spheres that meet are each painted where a ray cast sees them" compares the
  two over 60 crowded spheres, and fails where more than 1% of the page differs.

## Limits

- **The image's pixel.** A part of a polygon narrower than a pixel may be
  painted in the wrong order, since no pixel centre falls on it. Panel D
  magnifies a figure seven times, and a few slivers show in it that are about
  a hundredth of a millimetre wide on that figure's page. A smaller `sampling`
  narrows them and takes longer.
- **Rings.** Three polygons that each hide the next are painted in an order
  that is wrong for one of them, where the fewest pixels show it
  (`ring_breaks()`). Cutting one of the three would fix it, as VRender does.
- **Flat pieces.** Two strands meet on a sawtooth, because each is a strip of
  flat triangles. PyMOL's and Mol\*'s meshes give the same sawtooth.
- **Time and size.** The cartoon is built again at each draw, in about a
  second for 400 residues. It is tens of thousands of polygons, and a domain
  of 200 residues is about half a megabyte as PDF.

## References

- Eisemann E, Paris S, Durand F (2009). A visibility algorithm for converting
  3D meshes into editable 2D vector graphics. *ACM Transactions on Graphics*
  28(3), 83:1-83:8. <https://graphics.tudelft.nl/Publications-new/2009/EPD09>
- Fuchs H, Kedem ZM, Naylor BF (1980). On visible surface generation by a
  priori tree structures. *SIGGRAPH '80*, 124-133.
  <https://history.siggraph.org/?p=106440>
- Geuzaine C. GL2PS: an OpenGL to PostScript printing library.
  <https://geuz.org/gl2ps/>
- Kraulis PJ (1991). MOLSCRIPT: a program to produce both detailed and
  schematic plots of protein structures. *Journal of Applied Crystallography*
  24, 946-950.
- Mol\* contributors. `src/mol-gl/shader/outlines.frag.ts`.
  <https://github.com/molstar/molstar/blob/master/src/mol-gl/shader/outlines.frag.ts>
- Newell ME, Newell RG, Sancha TL (1972). A solution to the hidden surface
  problem. *Proceedings of the ACM Annual Conference*, 443-450.
  <https://ohiostate.pressbooks.pub/app/uploads/sites/45/2017/09/newell-newell-sancha.pdf>
- Saito T, Takahashi T (1990). Comprehensible rendering of 3-D shapes.
  *Computer Graphics* 24(4) (SIGGRAPH '90), 197-206.
  <https://history.siggraph.org/?p=122063>
- Schrödinger, LLC. PyMOL, `layer1/Ray.cpp`.
  <https://github.com/schrodinger/pymol-open-source/blob/master/layer1/Ray.cpp>
- Sehnal D, Bittrich S, Deshpande M, et al. (2021). Mol\* Viewer: modern web
  app for 3D visualization and analysis of large biomolecular structures.
  *Nucleic Acids Research* 49(W1), W431-W437.
  <https://doi.org/10.1093/nar/gkab314>
- Soler C. VRender library. <https://artis.inrialpes.fr/Logiciels/VRender>
- Sutherland IE, Hodgman GW (1974). Reentrant polygon clipping.
  *Communications of the ACM* 17(1), 32-42.
  <https://doi.org/10.1145/360767.360802>
- Weghorst H, Hooper G, Greenberg DP (1984). Improved computational methods
  for ray tracing. *ACM Transactions on Graphics* 3(1), 52-69.

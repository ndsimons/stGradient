# Map Cells of One Pair With Distance Bands

Spatial plot of the outside-tumor cells used by
\[calculate_nhood_enrichment_by_band()\], highlighting the anchor and
neighbor types of one pair, with tumor polygons (hatched) and band edges
(dashed) drawn and labeled in the legend. Useful for checking where an
enrichment comes from.

## Usage

``` r
plot_nhood_enrichment_map(
  ne,
  type1,
  type2,
  point_size = 0.4,
  hatch_spacing = NULL,
  hatch_color = "grey60",
  band_edge_dash = c(4, 4)
)
```

## Arguments

- ne:

  Output of \[calculate_nhood_enrichment_by_band()\].

- type1:

  Anchor cell type.

- type2:

  Neighbor cell type.

- point_size:

  Point size.

- hatch_spacing:

  Distance between hatch lines in the tumor ROI, in coordinate units
  (microns). Smaller values give denser hatching. \`NULL\` uses 1/50 of
  the larger side of the cell extent.

- hatch_color:

  Color of the hatch lines in the tumor ROI (any R color, e.g.
  \`"grey60"\`, \`"black"\`, \`"#1f77b4"\`). Also used in the legend
  key.

- band_edge_dash:

  Two whole numbers from 1 to 15: dash length and gap length of the
  band-edge lines, in multiples of the line width. Smaller values give
  tighter dashes, e.g. \`c(2, 2)\`; the default \`c(4, 4)\` is ggplot2's
  \`"dashed"\`.

## Value

ggplot object.

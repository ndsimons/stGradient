# Map Cells of One Pair With Distance Bands

Spatial plot of the outside-tumor cells used by
\[calculate_nhood_enrichment_by_band()\], highlighting the anchor and
neighbor types of one pair, with tumor polygons (hatched) and band edges
(dashed) drawn and labeled in the legend. Useful for checking where an
enrichment comes from.

## Usage

``` r
plot_nhood_enrichment_map(ne, type1, type2, point_size = 0.4)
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

## Value

ggplot object.

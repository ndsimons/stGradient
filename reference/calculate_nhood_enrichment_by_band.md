# Neighborhood Enrichment Within Distance Bands Around Tumor Polygons

For every ordered cell-type pair (anchor type A, neighbor type B) and
every distance band around the tumor, counts how often type-A cells in
the band have type-B cells as spatial neighbors, and compares that count
to a label permutation null. The result says which pairs are neighbors
more often (enriched) or less often (depleted) than expected by chance,
and how that changes with distance from the tumor.

## Usage

``` r
calculate_nhood_enrichment_by_band(
  seurat_obj,
  polygons,
  celltype_col,
  band_width = 25,
  max_distance = NULL,
  band_breaks = NULL,
  neighbor_method = c("radius", "knn"),
  radius = 30,
  k = 10,
  neighbor_scope = c("outside", "band"),
  null_model = c("band_shuffle", "local_shuffle", "global_shuffle"),
  tile_size = 150,
  nsim = 999,
  cell_types = NULL,
  exclude_types = NULL,
  min_cells = 10,
  fov_name = "fov",
  include_self_pairs = TRUE,
  p_adjust_method = "BH",
  show_progress = interactive()
)
```

## Arguments

- seurat_obj:

  Seurat object with spatial coordinates.

- polygons:

  sf polygon object representing tumor regions.

- celltype_col:

  Metadata column containing cell type labels.

- band_width:

  Band width in coordinate units (microns). Ignored when \`band_breaks\`
  is supplied.

- max_distance:

  Outer edge of the last band. \`NULL\` covers all outside cells
  (rounded up to a whole band). Ignored when \`band_breaks\` is
  supplied.

- band_breaks:

  Optional increasing numeric vector of band edges, e.g. \`c(0, 25, 50,
  100, 200)\`. Overrides \`band_width\` and \`max_distance\`.

- neighbor_method:

  \`"radius"\` (all cells within \`radius\`) or \`"knn"\` (the \`k\`
  nearest cells).

- radius:

  Neighbor radius in coordinate units for \`"radius"\`.

- k:

  Number of nearest neighbors for \`"knn"\`.

- neighbor_scope:

  \`"outside"\` (neighbors anywhere outside the tumor) or \`"band"\`
  (neighbors only in the anchor's band).

- null_model:

  \`"band_shuffle"\`, \`"local_shuffle"\`, or \`"global_shuffle"\`. See
  Details.

- tile_size:

  Tile side length in coordinate units for \`null_model =
  "local_shuffle"\`.

- nsim:

  Number of label permutations.

- cell_types:

  Optional character vector of cell types to analyze; other types are
  removed.

- exclude_types:

  Optional character vector of cell types to remove, e.g. tumor or
  epithelial types found outside the ROI. Removed cells are dropped
  entirely: they are neither anchors nor neighbors and are not shuffled.
  With \`neighbor_method = "radius"\` counts among the remaining types
  are unchanged; with \`"knn"\` neighbors are the k nearest remaining
  cells.

- min_cells:

  Minimum cells of a type: types with fewer outside cells are dropped;
  pairs are \`NA\` in bands with fewer anchor cells than this (and, with
  \`neighbor_scope = "band"\`, fewer neighbor-type cells in the band).

- fov_name:

  Field of view/image name passed to \`Seurat::GetTissueCoordinates\`.

- include_self_pairs:

  Logical; include same-type pairs (A-\>A).

- p_adjust_method:

  Method passed to \[stats::p.adjust()\].

- show_progress:

  Logical; show a text progress bar.

## Value

Data frame with one row per band and ordered pair: \`band\`,
\`band_inner\`, \`band_outer\`, \`band_label\`, \`type1\` (anchor),
\`type2\` (neighbor), \`n_type1\` (anchor cells in the band),
\`n_type2\` (neighbor-type cells in scope), \`observed\` (A-\>B links),
\`mean_neighbors\` (\`observed / n_type1\`), \`null_mean\`, \`null_sd\`,
\`null_lo\`, \`null_hi\` (2.5% and 97.5% simulation quantiles of the
link count), \`z_score\`, \`log2_enrichment\` (\`log2((observed + 1) /
(null_mean + 1))\`), \`p_value\`, \`p_adj\`. Attributes:
\`neighbor_method\`, \`radius\`, \`k\`, \`neighbor_scope\`,
\`null_model\`, \`nsim\`, \`band_breaks\`, \`cells\` (outside cells with
\`x\`, \`y\`, \`cellType\`, \`d_tumor\`, \`band\`) and \`tumor\`
(unioned tumor geometry), used by \[plot_nhood_enrichment_map()\].

## Details

Only cells outside the tumor polygons are used. A neighbor graph is
built once over all outside cells, either by fixed radius
(\`neighbor_method = "radius"\`) or k nearest neighbors (\`"knn"\`). An
anchor cell belongs to the band given by its distance to the nearest
tumor polygon (bands follow the tumor outline, as in
\[calculate_pcf_by_band()\]). With \`neighbor_scope = "outside"\` its
neighbors may lie in any band, so there are no band-edge effects; with
\`"band"\` only neighbors in the same band are counted.

The statistic for a pair (A, B) in band k is the number of A-\>B
neighbor links from type-A cells in band k. Cell positions, and
therefore the neighbor graph, are fixed; only cell-type labels are
permuted: \* \`"band_shuffle"\` (default): labels are permuted among
cells in the same band (cells beyond the last band form their own
group). Each band keeps its cell type composition, so two types that are
both enriched near the tumor are not reported as neighbors just because
of that shared gradient. \* \`"local_shuffle"\`: labels are permuted
only among cells in the same band and the same square tile of side
\`tile_size\`. Each local neighborhood keeps its cell-type mix, so
tissue compartments (ducts, stroma, immune aggregates) are not reported
as enrichment. Tests whether A cells touch B cells more than expected
from the cell mix around them; usually the most informative null for
real tissue. \`tile_size\` should be clearly larger than \`radius\`
(e.g. 3-5 times); smaller tiles give a stricter test. \*
\`"global_shuffle"\`: labels are permuted across all outside cells. Also
flags composition gradients with distance from the tumor.

With \`"band_shuffle"\` and \`"global_shuffle"\`, large sections often
show almost every pair as significant: tissue is never randomly mixed
within a band, and with many cells even small deviations are
significant. Use \`"local_shuffle"\` and judge effect sizes
(\`log2_enrichment\`, or \`min_effect\` in the plotting functions)
rather than p-values alone.

The z-score is \`(observed - null_mean) / null_sd\`. The p-value is a
two-sided Monte Carlo test, \`(1 + k) / (nsim + 1)\`, where \`k\` is the
number of simulations with \`abs(sim - null_mean) \>= abs(observed -
null_mean)\`. \`p_adj\` adjusts these across all rows with
\`p_adjust_method\`. The smallest possible p-value is \`1 / (nsim +
1)\`, so keep \`nsim\` large (the default 999 gives 0.001) when many
pairs and bands are tested; permutations are cheap because the neighbor
graph is built once.

Results are for one tissue section. For conclusions across patients,
compute this per sample and test the per-sample \`z_score\` or
\`log2_enrichment\` across samples.

## Examples

``` r
if (FALSE) { # \dontrun{
set.seed(1)
ne <- calculate_nhood_enrichment_by_band(
  seurat_obj, auto_polygons, celltype_col = "cellType",
  band_breaks = c(0, 50, 100, 150, 200), radius = 30,
  null_model = "local_shuffle", tile_size = 150,
  exclude_types = c("DCIS 1", "DCIS 2", "Invasive_Tumor"), nsim = 999
)
plot_nhood_enrichment_heatmap(ne, value = "log2_enrichment", min_effect = 0.5)
plot_nhood_enrichment_dotplot(ne, min_effect = 0.5)
plot_nhood_enrichment_profile(ne, pairs = "CD8+ T Cells -> Macrophages")
plot_nhood_enrichment_map(ne, "CD8+ T Cells", "Macrophages")
} # }
```

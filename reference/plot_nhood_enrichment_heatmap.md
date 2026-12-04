# Plot Per-Band Neighborhood Enrichment Heatmaps

Draws one anchor-by-neighbor heatmap per distance band from the output
of \[calculate_nhood_enrichment_by_band()\].

## Usage

``` r
plot_nhood_enrichment_heatmap(
  ne,
  value = c("z_score", "log2_enrichment", "mean_neighbors"),
  alpha = 0.05,
  min_effect = 0,
  limit = NULL
)
```

## Arguments

- ne:

  Output of \[calculate_nhood_enrichment_by_band()\].

- value:

  \`"z_score"\`, \`"log2_enrichment"\`, or \`"mean_neighbors"\` (average
  type-B neighbors per type-A cell; not compared to the null).

- alpha:

  Significance level for marking cells with \`\*\` (uses \`p_adj\`). Set
  \`NULL\` to hide markers.

- min_effect:

  Minimum absolute \`log2_enrichment\` for a cell to be marked: only
  pairs with \`p_adj \< alpha\` and \`abs(log2_enrichment) \>=
  min_effect\` get \`\*\`. E.g. 0.5 requires at least about 1.4-fold
  enrichment or depletion.

- limit:

  Color scale limit; values beyond \`+/- limit\` are drawn at the limit.
  \`NULL\` uses the largest absolute value. Ignored for
  \`"mean_neighbors"\`.

## Value

ggplot object, faceted by band.

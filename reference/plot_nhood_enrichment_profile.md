# Plot Neighborhood Enrichment Across Distance Bands

Plots enrichment against distance from the tumor (band midpoint) for
each anchor -\> neighbor pair. For \`"log2_enrichment"\` and
\`"mean_neighbors"\` the null 95% simulation interval is shaded; for
\`"z_score"\` dashed lines mark +/- 1.96.

## Usage

``` r
plot_nhood_enrichment_profile(
  ne,
  pairs = NULL,
  value = c("log2_enrichment", "z_score", "mean_neighbors"),
  alpha = 0.05,
  min_effect = 0
)
```

## Arguments

- ne:

  Output of \[calculate_nhood_enrichment_by_band()\].

- pairs:

  Optional character vector of pairs, written \`"TypeA -\> TypeB"\`
  (anchor -\> neighbor). \`NULL\` shows all pairs.

- value:

  \`"log2_enrichment"\`, \`"z_score"\`, or \`"mean_neighbors"\`.

- alpha:

  Significance level for filled points (uses \`p_adj\`).

- min_effect:

  Minimum absolute \`log2_enrichment\` for a point to count as
  significant (in addition to \`p_adj \< alpha\`).

## Value

ggplot object, faceted by pair.

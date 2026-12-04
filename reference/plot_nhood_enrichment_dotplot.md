# Dot Plot of Neighborhood Enrichment by Pair and Band

Summarizes \[calculate_nhood_enrichment_by_band()\] in one panel: one
row per anchor -\> neighbor pair, one column per band. Color shows
enrichment, dot size shows \`-log10(p_adj)\`, and significant dots are
outlined in black.

## Usage

``` r
plot_nhood_enrichment_dotplot(
  ne,
  value = c("log2_enrichment", "z_score"),
  alpha = 0.05,
  min_effect = 0,
  only_significant = TRUE,
  pairs = NULL,
  include_self_pairs = TRUE,
  limit = NULL
)
```

## Arguments

- ne:

  Output of \[calculate_nhood_enrichment_by_band()\].

- value:

  \`"log2_enrichment"\` or \`"z_score"\`.

- alpha:

  Significance level for outlined dots and for \`only_significant\`.

- min_effect:

  Minimum absolute \`log2_enrichment\` for a dot to count as significant
  (in addition to \`p_adj \< alpha\`); also used by
  \`only_significant\`.

- only_significant:

  Logical; show only pairs significant in at least one band (all pairs
  are shown if none is).

- pairs:

  Optional character vector of pairs, written \`"TypeA -\> TypeB"\`.

- include_self_pairs:

  Logical; show same-type pairs.

- limit:

  Color scale limit; \`NULL\` uses the largest absolute value.

## Value

ggplot object.

# Package index

## Loading & Setup

Load data and launch the interactive selector

- [`load_xenium_seurat()`](load_xenium_seurat.md) : Load Xenium Seurat
  Object with Stable Cell IDs
- [`launch_stGradient()`](launch_stGradient.md) : Launch stGradient
  Interactive Polygon Selector

## Region Selection

Define ROIs via DBSCAN or interactive polygons

- [`add_dbscan_polygons()`](add_dbscan_polygons.md) : Automatically
  detect cancer cell regions and create polygons
- [`get_cancer_regions()`](get_cancer_regions.md) : Get Cancer Region
  Polygons
- [`optimize_dbscan_params()`](optimize_dbscan_params.md) : Optimize
  DBSCAN Parameters
- [`add_polygon_membership()`](add_polygon_membership.md) : Add Polygon
  Membership to Seurat Object
- [`plot_dbscan_polygons()`](plot_dbscan_polygons.md) : Plot
  DBSCAN-based cancer region polygons

## Distance Metrics

Boundary distances and separation metrics

- [`calculate_boundary_distances()`](calculate_boundary_distances.md) :
  Calculate Boundary Distances
- [`calculate_distance_profile()`](calculate_distance_profile.md) :
  Calculate Distance Profile
- [`calculate_transcriptomic_distance()`](calculate_transcriptomic_distance.md)
  : Calculate Transcriptomic Distance
- [`calculate_composition_difference()`](calculate_composition_difference.md)
  : Calculate Cell Type Composition Difference
- [`calculate_de_strength()`](calculate_de_strength.md) : Calculate
  Differential Expression Strength
- [`find_critical_distance()`](find_critical_distance.md) : Find
  Critical Distance
- [`compute_distance_from_boundary()`](compute_distance_from_boundary.md)
  : Compute Signed Distance From Tumor Boundary

## PCF Analysis

Pair correlation functions outside tumor polygons

- [`build_outside_ppp()`](build_outside_ppp.md) : Build an
  Outside-Polygon Point Pattern for PCF
- [`calculate_pcf_outside_summary()`](calculate_pcf_outside_summary.md)
  : Calculate Outside-Polygon Pair Correlation Summary
- [`plot_pcf_outside_heatmap()`](plot_pcf_outside_heatmap.md) : Plot
  Outside-Polygon PCF Heatmap
- [`plot_pcf_outside_pair_envelopes()`](plot_pcf_outside_pair_envelopes.md)
  : Plot Outside-Polygon PCF Envelopes for All Cell-Type Pairs
- [`plot_pcf_pair_gg()`](plot_pcf_pair_gg.md) : Plot a Single
  Outside-Polygon PCF Pair as a ggplot
- [`calculate_pcf_by_band()`](calculate_pcf_by_band.md) : Calculate Pair
  Correlation Within Distance Bands Around Tumor Polygons
- [`plot_pcf_band_heatmap()`](plot_pcf_band_heatmap.md) : Plot Per-Band
  PCF Heatmaps
- [`plot_pcf_band_profile()`](plot_pcf_band_profile.md) : Plot PCF
  Across Distance Bands

## Neighborhood Enrichment

Cell-type neighbor enrichment by distance band from tumor polygons

- [`calculate_nhood_enrichment_by_band()`](calculate_nhood_enrichment_by_band.md)
  : Neighborhood Enrichment Within Distance Bands Around Tumor Polygons
- [`plot_nhood_enrichment_heatmap()`](plot_nhood_enrichment_heatmap.md)
  : Plot Per-Band Neighborhood Enrichment Heatmaps
- [`plot_nhood_enrichment_profile()`](plot_nhood_enrichment_profile.md)
  : Plot Neighborhood Enrichment Across Distance Bands
- [`plot_nhood_enrichment_dotplot()`](plot_nhood_enrichment_dotplot.md)
  : Dot Plot of Neighborhood Enrichment by Pair and Band
- [`plot_nhood_enrichment_map()`](plot_nhood_enrichment_map.md) : Map
  Cells of One Pair With Distance Bands

## Gene-Distance Analysis

Model gene expression as a function of spatial distance

- [`find_distance_associated_genes()`](find_distance_associated_genes.md)
  : Find Distance-Associated Genes
- [`plot_distance_genes()`](plot_distance_genes.md) : Plot
  Distance-Associated Gene Results

## TLS Analysis

Detect tertiary lymphoid structures and score a TLS gene signature

- [`call_tls()`](call_tls.md) : Call Tertiary Lymphoid Structures (TLS)
- [`get_tls_summary()`](get_tls_summary.md) : Get TLS Aggregate Summary
- [`tls_signature_genes()`](tls_signature_genes.md) : Default TLS
  Signature Genes
- [`add_tls_score()`](add_tls_score.md) : Add a TLS Signature Score
- [`summarize_tls_score()`](summarize_tls_score.md) : Summarize TLS
  Signature Scores
- [`plot_tls_map()`](plot_tls_map.md) : Plot Called TLS on the Tissue
- [`plot_tls_composition()`](plot_tls_composition.md) : Plot TLS
  Cellular Composition
- [`plot_tls_score()`](plot_tls_score.md) : Plot TLS Signature Score
  Over Space
- [`plot_tls_score_comparison()`](plot_tls_score_comparison.md) :
  Compare TLS Signature Score In vs. Outside TLS

## Visualization

QC plots, ROI composition, and distance profile visualization

- [`qc_plot_xenium()`](qc_plot_xenium.md) : QC Visualization for Xenium
  Spatial Data
- [`plot_roi_celltype_dist()`](plot_roi_celltype_dist.md) : Plot Cell
  Type Distribution Inside ROI
- [`plot_roi_inout_celltype_stack()`](plot_roi_inout_celltype_stack.md)
  : Plot Stacked Cell Type Composition Inside vs Outside ROI
- [`plot_roi_inout_celltype_dodge()`](plot_roi_inout_celltype_dodge.md)
  : Plot Dodged Cell Type Comparison Inside vs Outside ROI
- [`plot_distance_comparison()`](plot_distance_comparison.md) : Plot
  Distance Profile Comparison
- [`plot_all_metrics()`](plot_all_metrics.md) : Plot All Metrics Faceted
- [`plot_celltype_heatmap()`](plot_celltype_heatmap.md) : Plot Cell Type
  Contributions Heatmap
- [`plot_celltype_proportions()`](plot_celltype_proportions.md) : Plot
  Cell Type Proportions

## Utilities

Internal helpers

- [`parse_svg_path()`](parse_svg_path.md) : Parse SVG Path to
  Coordinates

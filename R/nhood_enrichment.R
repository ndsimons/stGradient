#' Neighborhood Enrichment Within Distance Bands Around Tumor Polygons
#'
#' For every ordered cell-type pair (anchor type A, neighbor type B) and every
#' distance band around the tumor, counts how often type-A cells in the band have
#' type-B cells as spatial neighbors, and compares that count to a label
#' permutation null. The result says which pairs are neighbors more often
#' (enriched) or less often (depleted) than expected by chance, and how that
#' changes with distance from the tumor.
#'
#' Only cells outside the tumor polygons are used. A neighbor graph is built once
#' over all outside cells, either by fixed radius (`neighbor_method = "radius"`)
#' or k nearest neighbors (`"knn"`). An anchor cell belongs to the band given by
#' its distance to the nearest tumor polygon (bands follow the tumor outline, as
#' in [calculate_pcf_by_band()]). With `neighbor_scope = "outside"` its neighbors
#' may lie in any band, so there are no band-edge effects; with `"band"` only
#' neighbors in the same band are counted.
#'
#' The statistic for a pair (A, B) in band k is the number of A->B neighbor links
#' from type-A cells in band k. Cell positions, and therefore the neighbor graph,
#' are fixed; only cell-type labels are permuted:
#' * `"band_shuffle"` (default): labels are permuted among cells in the same band
#'   (cells beyond the last band form their own group). Each band keeps its cell
#'   type composition, so two types that are both enriched near the tumor are
#'   not reported as neighbors just because of that shared gradient.
#' * `"local_shuffle"`: labels are permuted only among cells in the same band
#'   and the same square tile of side `tile_size`. Each local neighborhood keeps
#'   its cell-type mix, so tissue compartments (ducts, stroma, immune
#'   aggregates) are not reported as enrichment. Tests whether A cells touch B
#'   cells more than expected from the cell mix around them; usually the most
#'   informative null for real tissue. `tile_size` should be clearly larger than
#'   `radius` (e.g. 3-5 times); smaller tiles give a stricter test.
#' * `"global_shuffle"`: labels are permuted across all outside cells. Also flags
#'   composition gradients with distance from the tumor.
#'
#' With `"band_shuffle"` and `"global_shuffle"`, large sections often show almost
#' every pair as significant: tissue is never randomly mixed within a band, and
#' with many cells even small deviations are significant. Use `"local_shuffle"`
#' and judge effect sizes (`log2_enrichment`, or `min_effect` in the plotting
#' functions) rather than p-values alone.
#'
#' The z-score is `(observed - null_mean) / null_sd`. The p-value is a two-sided
#' Monte Carlo test, `(1 + k) / (nsim + 1)`, where `k` is the number of
#' simulations with `abs(sim - null_mean) >= abs(observed - null_mean)`. `p_adj`
#' adjusts these across all rows with `p_adjust_method`. The smallest possible
#' p-value is `1 / (nsim + 1)`, so keep `nsim` large (the default 999 gives
#' 0.001) when many pairs and bands are tested; permutations are cheap because
#' the neighbor graph is built once.
#'
#' Results are for one tissue section. For conclusions across patients, compute
#' this per sample and test the per-sample `z_score` or `log2_enrichment` across
#' samples.
#'
#' @param seurat_obj Seurat object with spatial coordinates.
#' @param polygons sf polygon object representing tumor regions.
#' @param celltype_col Metadata column containing cell type labels.
#' @param band_width Band width in coordinate units (microns). Ignored when
#'   `band_breaks` is supplied.
#' @param max_distance Outer edge of the last band. `NULL` covers all outside
#'   cells (rounded up to a whole band). Ignored when `band_breaks` is supplied.
#' @param band_breaks Optional increasing numeric vector of band edges, e.g.
#'   `c(0, 25, 50, 100, 200)`. Overrides `band_width` and `max_distance`.
#' @param neighbor_method `"radius"` (all cells within `radius`) or `"knn"`
#'   (the `k` nearest cells).
#' @param radius Neighbor radius in coordinate units for `"radius"`.
#' @param k Number of nearest neighbors for `"knn"`.
#' @param neighbor_scope `"outside"` (neighbors anywhere outside the tumor) or
#'   `"band"` (neighbors only in the anchor's band).
#' @param null_model `"band_shuffle"`, `"local_shuffle"`, or `"global_shuffle"`.
#'   See Details.
#' @param tile_size Tile side length in coordinate units for
#'   `null_model = "local_shuffle"`.
#' @param cell_types Optional character vector of cell types to analyze; other
#'   types are removed.
#' @param exclude_types Optional character vector of cell types to remove, e.g.
#'   tumor or epithelial types found outside the ROI. Removed cells are dropped
#'   entirely: they are neither anchors nor neighbors and are not shuffled. With
#'   `neighbor_method = "radius"` counts among the remaining types are
#'   unchanged; with `"knn"` neighbors are the k nearest remaining cells.
#' @param nsim Number of label permutations.
#' @param min_cells Minimum cells of a type: types with fewer outside cells are
#'   dropped; pairs are `NA` in bands with fewer anchor cells than this (and,
#'   with `neighbor_scope = "band"`, fewer neighbor-type cells in the band).
#' @param fov_name Field of view/image name passed to `Seurat::GetTissueCoordinates`.
#' @param include_self_pairs Logical; include same-type pairs (A->A).
#' @param p_adjust_method Method passed to [stats::p.adjust()].
#' @param show_progress Logical; show a text progress bar.
#' @return Data frame with one row per band and ordered pair: `band`,
#'   `band_inner`, `band_outer`, `band_label`, `type1` (anchor), `type2`
#'   (neighbor), `n_type1` (anchor cells in the band), `n_type2` (neighbor-type
#'   cells in scope), `observed` (A->B links), `mean_neighbors` (`observed /
#'   n_type1`), `null_mean`, `null_sd`, `null_lo`, `null_hi` (2.5\% and 97.5\%
#'   simulation quantiles of the link count), `z_score`, `log2_enrichment`
#'   (`log2((observed + 1) / (null_mean + 1))`), `p_value`, `p_adj`.
#'   Attributes: `neighbor_method`, `radius`, `k`, `neighbor_scope`,
#'   `null_model`, `nsim`, `band_breaks`, `cells` (outside cells with `x`, `y`,
#'   `cellType`, `d_tumor`, `band`) and `tumor` (unioned tumor geometry), used by
#'   [plot_nhood_enrichment_map()].
#' @export
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' ne <- calculate_nhood_enrichment_by_band(
#'   seurat_obj, auto_polygons, celltype_col = "cellType",
#'   band_breaks = c(0, 50, 100, 150, 200), radius = 30,
#'   null_model = "local_shuffle", tile_size = 150,
#'   exclude_types = c("DCIS 1", "DCIS 2", "Invasive_Tumor"), nsim = 999
#' )
#' plot_nhood_enrichment_heatmap(ne, value = "log2_enrichment", min_effect = 0.5)
#' plot_nhood_enrichment_dotplot(ne, min_effect = 0.5)
#' plot_nhood_enrichment_profile(ne, pairs = "CD8+ T Cells -> Macrophages")
#' plot_nhood_enrichment_map(ne, "CD8+ T Cells", "Macrophages")
#' }
calculate_nhood_enrichment_by_band <- function(seurat_obj,
                                               polygons,
                                               celltype_col,
                                               band_width = 25,
                                               max_distance = NULL,
                                               band_breaks = NULL,
                                               neighbor_method = c("radius", "knn"),
                                               radius = 30,
                                               k = 10,
                                               neighbor_scope = c("outside", "band"),
                                               null_model = c("band_shuffle", "local_shuffle",
                                                              "global_shuffle"),
                                               tile_size = 150,
                                               nsim = 999,
                                               cell_types = NULL,
                                               exclude_types = NULL,
                                               min_cells = 10,
                                               fov_name = "fov",
                                               include_self_pairs = TRUE,
                                               p_adjust_method = "BH",
                                               show_progress = interactive()) {
  neighbor_method <- match.arg(neighbor_method)
  neighbor_scope <- match.arg(neighbor_scope)
  null_model <- match.arg(null_model)
  if (!celltype_col %in% colnames(seurat_obj@meta.data)) {
    stop("Column '", celltype_col, "' not found in seurat_obj@meta.data", call. = FALSE)
  }
  check_polygons(polygons)

  coords <- get_cell_coords(seurat_obj, fov_name)
  coords$cellType <- as.character(seurat_obj@meta.data[coords$cell_id, celltype_col])
  tumor <- sf::st_union(sf::st_make_valid(sf::st_set_crs(sf::st_geometry(polygons), NA)))
  pts <- sf::st_as_sf(coords[, c("x", "y")], coords = c("x", "y"))
  inside <- lengths(sf::st_intersects(pts, tumor)) > 0
  cells <- coords[!inside & !is.na(coords$cellType), c("x", "y", "cellType"), drop = FALSE]

  for (arg in c("cell_types", "exclude_types")) {
    v <- get(arg)
    if (is.null(v)) next
    if (!is.character(v)) stop("`", arg, "` must be NULL or a character vector.", call. = FALSE)
    unknown <- setdiff(v, unique(cells$cellType))
    if (length(unknown) > 0) {
      warning("`", arg, "` value(s) not found among outside-tumor cells: ",
              paste(unknown, collapse = ", "), call. = FALSE)
    }
  }
  if (!is.null(cell_types)) cells <- cells[cells$cellType %in% cell_types, , drop = FALSE]
  if (!is.null(exclude_types)) cells <- cells[!cells$cellType %in% exclude_types, , drop = FALSE]

  type_counts <- table(cells$cellType)
  cells <- cells[cells$cellType %in% names(type_counts)[type_counts >= min_cells], , drop = FALSE]
  if (length(unique(cells$cellType)) < 2) {
    stop("Fewer than two cell types with at least `min_cells` cells outside the polygons.",
         call. = FALSE)
  }
  cells$d_tumor <- as.numeric(sf::st_distance(
    sf::st_as_sf(cells[, c("x", "y")], coords = c("x", "y")), tumor
  ))

  band_breaks <- resolve_band_breaks(band_breaks, band_width, max_distance, cells$d_tumor)
  n_bands <- length(band_breaks) - 1L
  band_idx <- findInterval(cells$d_tumor, band_breaks)
  band_idx[band_idx < 1L | band_idx > n_bands] <- NA_integer_
  cells$band <- band_idx
  rownames(cells) <- NULL

  out <- nhood_enrichment_core(
    xy = as.matrix(cells[, c("x", "y")]),
    cell_type = cells$cellType,
    band_idx = band_idx,
    band_breaks = band_breaks,
    neighbor_method = neighbor_method,
    radius = radius,
    k = k,
    neighbor_scope = neighbor_scope,
    null_model = null_model,
    tile_size = tile_size,
    nsim = nsim,
    min_cells = min_cells,
    include_self_pairs = include_self_pairs,
    p_adjust_method = p_adjust_method,
    show_progress = show_progress
  )
  attr(out, "cells") <- cells
  attr(out, "tumor") <- tumor
  out
}

# Neighbor counting and permutation test on plain coordinates; see
# calculate_nhood_enrichment_by_band() for the meaning of each argument.
nhood_enrichment_core <- function(xy, cell_type, band_idx, band_breaks,
                                  neighbor_method = "radius", radius = 30, k = 10,
                                  neighbor_scope = "outside", null_model = "band_shuffle",
                                  tile_size = 150,
                                  nsim = 999, min_cells = 10, include_self_pairs = TRUE,
                                  p_adjust_method = "BH", show_progress = FALSE) {
  if (!(is.numeric(nsim) && length(nsim) == 1 && is.finite(nsim) && nsim >= 1 &&
        nsim == round(nsim))) {
    stop("`nsim` must be a single positive whole number.", call. = FALSE)
  }
  nsim <- as.integer(nsim)
  n <- nrow(xy)
  n_bands <- length(band_breaks) - 1L

  if (neighbor_method == "radius") {
    if (!(is.numeric(radius) && length(radius) == 1 && is.finite(radius) && radius > 0)) {
      stop("`radius` must be a single positive number.", call. = FALSE)
    }
    ids <- dbscan::frNN(xy, eps = radius)$id
    from <- rep.int(seq_len(n), lengths(ids))
    to <- as.integer(unlist(ids, use.names = FALSE))
  } else {
    if (!(is.numeric(k) && length(k) == 1 && k >= 1 && k == round(k) && k < n)) {
      stop("`k` must be a whole number between 1 and the number of cells minus 1.",
           call. = FALSE)
    }
    from <- rep.int(seq_len(n), k)
    to <- as.vector(dbscan::kNN(xy, k = k)$id)
  }

  keep <- !is.na(band_idx[from])
  if (neighbor_scope == "band") keep <- keep & !is.na(band_idx[to]) & band_idx[to] == band_idx[from]
  from <- from[keep]
  to <- to[keep]
  band_from <- band_idx[from]

  types <- sort(unique(as.character(cell_type)))
  nt <- length(types)
  codes <- match(as.character(cell_type), types)
  nbins <- n_bands * nt * nt
  # Bin index ordered as [neighbor type, anchor type, band].
  count_links <- function(m) {
    tabulate((band_from - 1L) * nt * nt + (m[from] - 1L) * nt + m[to], nbins = nbins)
  }

  observed <- count_links(codes)
  band0 <- ifelse(is.na(band_idx), 0L, band_idx)
  strata <- switch(
    null_model,
    band_shuffle = band0,
    global_shuffle = rep(1L, n),
    local_shuffle = {
      if (!(is.numeric(tile_size) && length(tile_size) == 1 && is.finite(tile_size) &&
            tile_size > 0)) {
        stop("`tile_size` must be a single positive number.", call. = FALSE)
      }
      as.integer(interaction(band0, floor(xy[, 1] / tile_size), floor(xy[, 2] / tile_size),
                             drop = TRUE))
    }
  )
  # Vectorized within-stratum permutation: slots sorted by stratum receive the
  # labels of the same strata in random order.
  slots <- order(strata)
  shuffle <- function() {
    out <- codes
    out[slots] <- codes[order(strata, stats::runif(n))]
    out
  }
  sims <- matrix(0, nrow = nsim, ncol = nbins)
  pb <- NULL
  if (isTRUE(show_progress)) {
    pb <- utils::txtProgressBar(min = 0, max = nsim, style = 3)
    on.exit(close(pb), add = TRUE)
  }
  for (s in seq_len(nsim)) {
    sims[s, ] <- count_links(shuffle())
    if (!is.null(pb)) utils::setTxtProgressBar(pb, s)
  }

  null_mean <- colMeans(sims)
  null_sd <- sqrt(pmax(colSums(sweep(sims, 2, null_mean)^2) / max(nsim - 1L, 1L), 0))
  null_lo <- apply(sims, 2, stats::quantile, probs = 0.025, names = FALSE)
  null_hi <- apply(sims, 2, stats::quantile, probs = 0.975, names = FALSE)
  extreme <- colSums(abs(sweep(sims, 2, null_mean)) >=
                       rep(abs(observed - null_mean), each = nsim) - 1e-9)
  p_value <- (1 + extreme) / (nsim + 1)

  grid <- expand.grid(t2 = seq_len(nt), t1 = seq_len(nt), band = seq_len(n_bands))
  anchor_n <- table(factor(band_idx, levels = seq_len(n_bands)), factor(codes, levels = seq_len(nt)))
  neighbor_n <- if (neighbor_scope == "band") {
    anchor_n[cbind(grid$band, grid$t2)]
  } else {
    tabulate(codes, nbins = nt)[grid$t2]
  }
  n_type1 <- as.integer(anchor_n[cbind(grid$band, grid$t1)])
  band_labels <- paste0(format_num(band_breaks[-length(band_breaks)]), "\u2013",
                        format_num(band_breaks[-1]))

  out <- data.frame(
    band = grid$band,
    band_inner = band_breaks[grid$band],
    band_outer = band_breaks[grid$band + 1L],
    band_label = factor(band_labels[grid$band], levels = band_labels),
    type1 = types[grid$t1],
    type2 = types[grid$t2],
    n_type1 = n_type1,
    n_type2 = as.integer(neighbor_n),
    observed = observed,
    mean_neighbors = ifelse(n_type1 > 0, observed / n_type1, NA_real_),
    null_mean = null_mean,
    null_sd = null_sd,
    null_lo = null_lo,
    null_hi = null_hi,
    z_score = ifelse(null_sd > 0, (observed - null_mean) / null_sd, NA_real_),
    log2_enrichment = log2((observed + 1) / (null_mean + 1)),
    p_value = ifelse(null_sd > 0 | observed != null_mean, p_value, NA_real_),
    stringsAsFactors = FALSE
  )
  too_few <- out$n_type1 < min_cells | out$n_type2 < min_cells
  stat_cols <- c("observed", "mean_neighbors", "null_mean", "null_sd", "null_lo", "null_hi",
                 "z_score", "log2_enrichment", "p_value")
  out[too_few, stat_cols] <- NA
  if (!include_self_pairs) out <- out[out$type1 != out$type2, , drop = FALSE]
  out <- out[order(out$band, out$type1, out$type2), , drop = FALSE]
  out$p_adj <- stats::p.adjust(out$p_value, method = p_adjust_method)
  rownames(out) <- NULL

  attr(out, "neighbor_method") <- neighbor_method
  attr(out, "radius") <- if (neighbor_method == "radius") radius else NULL
  attr(out, "k") <- if (neighbor_method == "knn") k else NULL
  attr(out, "neighbor_scope") <- neighbor_scope
  attr(out, "null_model") <- null_model
  attr(out, "tile_size") <- if (null_model == "local_shuffle") tile_size else NULL
  attr(out, "nsim") <- nsim
  attr(out, "band_breaks") <- band_breaks
  out
}

#' Plot Per-Band Neighborhood Enrichment Heatmaps
#'
#' Draws one anchor-by-neighbor heatmap per distance band from the output of
#' [calculate_nhood_enrichment_by_band()].
#'
#' @param ne Output of [calculate_nhood_enrichment_by_band()].
#' @param value `"z_score"`, `"log2_enrichment"`, or `"mean_neighbors"`
#'   (average type-B neighbors per type-A cell; not compared to the null).
#' @param alpha Significance level for marking cells with `*` (uses `p_adj`).
#'   Set `NULL` to hide markers.
#' @param min_effect Minimum absolute `log2_enrichment` for a cell to be marked:
#'   only pairs with `p_adj < alpha` and `abs(log2_enrichment) >= min_effect`
#'   get `*`. E.g. 0.5 requires at least about 1.4-fold enrichment or depletion.
#' @param limit Color scale limit; values beyond `+/- limit` are drawn at the
#'   limit. `NULL` uses the largest absolute value. Ignored for
#'   `"mean_neighbors"`.
#' @return ggplot object, faceted by band.
#' @export
plot_nhood_enrichment_heatmap <- function(ne,
                                          value = c("z_score", "log2_enrichment",
                                                    "mean_neighbors"),
                                          alpha = 0.05, min_effect = 0, limit = NULL) {
  value <- match.arg(value)
  check_nhood_result(ne)
  df <- ne
  df$value <- df[[value]]
  df$sig <- ifelse(nhood_significant(df, alpha, min_effect), "*", "")
  types <- sort(unique(c(df$type1, df$type2)))
  df$type1 <- factor(df$type1, levels = rev(types))
  df$type2 <- factor(df$type2, levels = types)

  .data <- NULL
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$type2, y = .data$type1, fill = .data$value)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = .data$sig), size = 5, vjust = 0.75) +
    ggplot2::facet_wrap(~band_label, labeller = ggplot2::labeller(
      band_label = function(x) paste("Band", x)
    ))
  if (value == "mean_neighbors") {
    p <- p + ggplot2::scale_fill_gradient(low = "white", high = "firebrick", na.value = "grey90")
  } else {
    lim <- if (is.null(limit)) max(abs(df$value), na.rm = TRUE) else limit
    if (!is.finite(lim) || lim <= 0) lim <- 1
    p <- p + ggplot2::scale_fill_gradient2(
      low = "steelblue", mid = "white", high = "firebrick", midpoint = 0,
      limits = c(-lim, lim), oob = squish_to, na.value = "grey90"
    )
  }
  p +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(
      title = "Neighborhood enrichment by distance band from tumor",
      subtitle = nhood_subtitle(ne, alpha, min_effect),
      x = "Neighbor cell type",
      y = "Anchor cell type (in band)",
      fill = nhood_value_label(value)
    )
}

#' Plot Neighborhood Enrichment Across Distance Bands
#'
#' Plots enrichment against distance from the tumor (band midpoint) for each
#' anchor -> neighbor pair. For `"log2_enrichment"` and `"mean_neighbors"` the
#' null 95\% simulation interval is shaded; for `"z_score"` dashed lines mark
#' +/- 1.96.
#'
#' @param ne Output of [calculate_nhood_enrichment_by_band()].
#' @param pairs Optional character vector of pairs, written `"TypeA -> TypeB"`
#'   (anchor -> neighbor). `NULL` shows all pairs.
#' @param value `"log2_enrichment"`, `"z_score"`, or `"mean_neighbors"`.
#' @param alpha Significance level for filled points (uses `p_adj`).
#' @param min_effect Minimum absolute `log2_enrichment` for a point to count as
#'   significant (in addition to `p_adj < alpha`).
#' @return ggplot object, faceted by pair.
#' @export
plot_nhood_enrichment_profile <- function(ne, pairs = NULL,
                                          value = c("log2_enrichment", "z_score",
                                                    "mean_neighbors"),
                                          alpha = 0.05, min_effect = 0) {
  value <- match.arg(value)
  check_nhood_result(ne)
  df <- select_nhood_pairs(ne, pairs)
  df$band_mid <- (df$band_inner + df$band_outer) / 2
  df$value <- df[[value]]
  df$significant <- nhood_significant(df, alpha, min_effect)
  if (value == "log2_enrichment") {
    df$lo <- log2((df$null_lo + 1) / (df$null_mean + 1))
    df$hi <- log2((df$null_hi + 1) / (df$null_mean + 1))
  } else if (value == "mean_neighbors") {
    df$lo <- df$null_lo / df$n_type1
    df$hi <- df$null_hi / df$n_type1
  }

  .data <- NULL
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$band_mid, y = .data$value))
  if (value == "z_score") {
    p <- p + ggplot2::geom_hline(yintercept = c(-1, 1) * stats::qnorm(0.975),
                                 linetype = "dashed", color = "grey50") +
      ggplot2::geom_hline(yintercept = 0, color = "grey50")
  } else {
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi),
                                  fill = "grey70", alpha = 0.5)
    if (value == "log2_enrichment") {
      p <- p + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey50")
    }
  }
  p +
    ggplot2::geom_line(color = "steelblue", linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$significant), color = "steelblue",
                        size = 2.5, fill = "white") +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 19),
                                labels = c(`FALSE` = "not significant",
                                           `TRUE` = nhood_sig_label(alpha, min_effect)),
                                drop = FALSE, name = NULL) +
    ggplot2::facet_wrap(~pair, scales = "free_y") +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Neighborhood enrichment vs. distance from tumor",
      subtitle = nhood_subtitle(ne, alpha, min_effect),
      x = "Distance from tumor boundary (band midpoint)",
      y = nhood_value_label(value)
    )
}

#' Dot Plot of Neighborhood Enrichment by Pair and Band
#'
#' Summarizes [calculate_nhood_enrichment_by_band()] in one panel: one row per
#' anchor -> neighbor pair, one column per band. Color shows enrichment, dot
#' size shows `-log10(p_adj)`, and significant dots are outlined in black.
#'
#' @param ne Output of [calculate_nhood_enrichment_by_band()].
#' @param value `"log2_enrichment"` or `"z_score"`.
#' @param alpha Significance level for outlined dots and for `only_significant`.
#' @param min_effect Minimum absolute `log2_enrichment` for a dot to count as
#'   significant (in addition to `p_adj < alpha`); also used by
#'   `only_significant`.
#' @param only_significant Logical; show only pairs significant in at least one
#'   band (all pairs are shown if none is).
#' @param pairs Optional character vector of pairs, written `"TypeA -> TypeB"`.
#' @param include_self_pairs Logical; show same-type pairs.
#' @param limit Color scale limit; `NULL` uses the largest absolute value.
#' @return ggplot object.
#' @export
plot_nhood_enrichment_dotplot <- function(ne, value = c("log2_enrichment", "z_score"),
                                          alpha = 0.05, min_effect = 0,
                                          only_significant = TRUE,
                                          pairs = NULL, include_self_pairs = TRUE,
                                          limit = NULL) {
  value <- match.arg(value)
  check_nhood_result(ne)
  df <- select_nhood_pairs(ne, pairs)
  if (!include_self_pairs) df <- df[df$type1 != df$type2, , drop = FALSE]
  df$significant <- nhood_significant(df, alpha, min_effect)
  if (only_significant) {
    keep <- unique(df$pair[df$significant])
    if (length(keep) == 0) {
      message("No pair meets ", nhood_sig_label(alpha, min_effect), "; showing all pairs.")
    } else {
      df <- df[df$pair %in% keep, , drop = FALSE]
    }
  }
  df$value <- df[[value]]
  df$neg_log_p <- -log10(df$p_adj)
  # Order pairs by mean enrichment across bands.
  ord <- stats::aggregate(value ~ pair, data = df, FUN = mean, na.action = stats::na.pass)
  df$pair <- factor(df$pair, levels = ord$pair[order(ord$value)])
  lim <- if (is.null(limit)) max(abs(df$value), na.rm = TRUE) else limit
  if (!is.finite(lim) || lim <= 0) lim <- 1

  .data <- NULL
  ggplot2::ggplot(df, ggplot2::aes(x = .data$band_label, y = .data$pair)) +
    ggplot2::geom_point(ggplot2::aes(size = .data$neg_log_p, fill = .data$value,
                                     color = .data$significant), shape = 21, stroke = 0.7) +
    ggplot2::scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick",
                                  midpoint = 0, limits = c(-lim, lim), oob = squish_to,
                                  na.value = "grey90") +
    ggplot2::scale_color_manual(values = c(`FALSE` = "grey70", `TRUE` = "black"),
                                labels = c(`FALSE` = "not significant",
                                           `TRUE` = nhood_sig_label(alpha, min_effect)),
                                drop = FALSE, name = NULL) +
    ggplot2::scale_size_continuous(range = c(1, 6), name = "-log10(p_adj)") +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Neighborhood enrichment by distance band from tumor",
      subtitle = nhood_subtitle(ne, alpha, min_effect),
      x = "Distance band from tumor boundary",
      y = "Anchor -> neighbor",
      fill = nhood_value_label(value)
    )
}

#' Map Cells of One Pair With Distance Bands
#'
#' Spatial plot of the outside-tumor cells used by
#' [calculate_nhood_enrichment_by_band()], highlighting the anchor and neighbor
#' types of one pair, with tumor polygons (hatched) and band edges (dashed)
#' drawn and labeled in the legend. Useful for checking where an enrichment
#' comes from.
#'
#' @param ne Output of [calculate_nhood_enrichment_by_band()].
#' @param type1 Anchor cell type.
#' @param type2 Neighbor cell type.
#' @param point_size Point size.
#' @param hatch_spacing Distance between hatch lines in the tumor ROI, in
#'   coordinate units (microns). Smaller values give denser hatching. `NULL`
#'   uses 1/50 of the larger side of the cell extent.
#' @param hatch_color Color of the hatch lines in the tumor ROI (any R color,
#'   e.g. `"grey60"`, `"black"`, `"#1f77b4"`). Also used in the legend key.
#' @param band_edge_dash Two whole numbers from 1 to 15: dash length and gap
#'   length of the band-edge lines, in multiples of the line width. Smaller
#'   values give tighter dashes, e.g. `c(2, 2)`; the default `c(4, 4)` is
#'   ggplot2's `"dashed"`.
#' @return ggplot object.
#' @export
plot_nhood_enrichment_map <- function(ne, type1, type2, point_size = 0.4,
                                      hatch_spacing = NULL, hatch_color = "grey60",
                                      band_edge_dash = c(4, 4)) {
  check_nhood_result(ne)
  if (!is.null(hatch_spacing) &&
      !(is.numeric(hatch_spacing) && length(hatch_spacing) == 1 &&
        is.finite(hatch_spacing) && hatch_spacing > 0)) {
    stop("`hatch_spacing` must be NULL or a single positive number.", call. = FALSE)
  }
  if (!(length(hatch_color) == 1 && !is.na(hatch_color) &&
        !inherits(tryCatch(grDevices::col2rgb(hatch_color), error = identity), "error"))) {
    stop("`hatch_color` must be a single valid R color.", call. = FALSE)
  }
  if (!(is.numeric(band_edge_dash) && length(band_edge_dash) == 2 &&
        all(band_edge_dash %in% 1:15))) {
    stop("`band_edge_dash` must be two whole numbers from 1 to 15 (dash, gap).",
         call. = FALSE)
  }
  edge_linetype <- sprintf("%X%X", band_edge_dash[1], band_edge_dash[2])
  cells <- attr(ne, "cells")
  tumor <- attr(ne, "tumor")
  if (is.null(cells) || is.null(tumor)) {
    stop("`ne` has no stored cells; it must come from calculate_nhood_enrichment_by_band().",
         call. = FALSE)
  }
  missing_types <- setdiff(c(type1, type2), unique(cells$cellType))
  if (length(missing_types) > 0) {
    stop("Cell type(s) not found: ", paste(missing_types, collapse = ", "), call. = FALSE)
  }
  role_levels <- if (identical(type1, type2)) c(type1, "other") else
    c(paste(type1, "(anchor)"), paste(type2, "(neighbor)"), "other")
  cells$role <- "other"
  cells$role[cells$cellType == type2] <- role_levels[min(2, length(role_levels) - 1)]
  cells$role[cells$cellType == type1] <- role_levels[1]
  cells$role <- factor(cells$role, levels = role_levels)
  cells <- cells[order(cells$role != "other"), , drop = FALSE]
  colors <- stats::setNames(c("firebrick", "steelblue", "grey85")[
    c(seq_len(length(role_levels) - 1), 3)], role_levels)

  breaks <- attr(ne, "band_breaks")
  bbox <- sf::st_as_sfc(sf::st_bbox(c(xmin = min(cells$x), ymin = min(cells$y),
                                      xmax = max(cells$x), ymax = max(cells$y))))
  edges <- do.call(c, lapply(breaks[breaks > 0], function(b) {
    sf::st_intersection(sf::st_boundary(sf::st_buffer(tumor, b, nQuadSegs = 32)), bbox)
  }))

  if (is.null(hatch_spacing)) {
    hatch_spacing <- max(diff(range(cells$x)), diff(range(cells$y))) / 50
  }
  bb <- sf::st_bbox(tumor)
  if (2 * ((bb[["xmax"]] - bb[["xmin"]]) + (bb[["ymax"]] - bb[["ymin"]])) / hatch_spacing > 20000) {
    stop("`hatch_spacing` is too small for this ROI (over 20000 hatch lines).", call. = FALSE)
  }
  hatch <- hatch_lines(tumor, spacing = hatch_spacing)

  .data <- NULL
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data = cells, ggplot2::aes(x = .data$x, y = .data$y, color = .data$role),
                        size = point_size)
  if (length(hatch) > 0) {
    p <- p + ggplot2::geom_sf(data = sf::st_sf(geometry = hatch), color = hatch_color,
                              linewidth = 0.3)
  }
  p <- p +
    ggplot2::geom_sf(data = sf::st_sf(lbl = "Tumor ROI", geometry = tumor),
                     ggplot2::aes(fill = .data$lbl), color = "black", linewidth = 0.5,
                     key_glyph = draw_key_hatch(hatch_color))
  if (length(edges) > 0) {
    p <- p + ggplot2::geom_sf(data = sf::st_sf(lbl = "Band edge", geometry = edges),
                              ggplot2::aes(linetype = .data$lbl), color = "grey30",
                              linewidth = 0.3)
  }
  p +
    ggplot2::scale_color_manual(values = colors, name = NULL) +
    ggplot2::scale_fill_manual(values = c(`Tumor ROI` = "transparent"), name = NULL) +
    ggplot2::scale_linetype_manual(values = c(`Band edge` = edge_linetype), name = NULL) +
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 3), order = 1),
                    fill = ggplot2::guide_legend(order = 2),
                    linetype = ggplot2::guide_legend(order = 3)) +
    ggplot2::coord_sf(datum = NA) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = paste(type1, "->", type2),
      subtitle = paste0("Band edges at ", paste(format_num(breaks[breaks > 0]), collapse = ", ")),
      x = NULL, y = NULL
    )
}

# ---- internal helpers -------------------------------------------------------

check_nhood_result <- function(ne) {
  needed <- c("band_label", "type1", "type2", "z_score", "log2_enrichment", "p_adj")
  if (!is.data.frame(ne) || !all(needed %in% names(ne))) {
    stop("`ne` must be the output of calculate_nhood_enrichment_by_band().", call. = FALSE)
  }
  if (nrow(ne) == 0) stop("`ne` is empty.", call. = FALSE)
  invisible(ne)
}

select_nhood_pairs <- function(ne, pairs) {
  df <- ne
  df$pair <- paste(df$type1, "->", df$type2)
  if (!is.null(pairs)) {
    missing_pairs <- setdiff(pairs, df$pair)
    if (length(missing_pairs) > 0) {
      stop("Pair(s) not found: ", paste(missing_pairs, collapse = ", "),
           ". Write pairs as 'Anchor -> Neighbor'.", call. = FALSE)
    }
    df <- df[df$pair %in% pairs, , drop = FALSE]
  }
  df
}

nhood_value_label <- function(value) {
  switch(value,
         z_score = "z-score",
         log2_enrichment = "log2 enrichment",
         mean_neighbors = "neighbors per anchor")
}

nhood_subtitle <- function(ne, alpha, min_effect = 0) {
  nb <- if (identical(attr(ne, "neighbor_method"), "knn")) {
    paste0("k = ", attr(ne, "k"), " nearest neighbors")
  } else {
    paste0("radius = ", format_num(attr(ne, "radius")))
  }
  null <- attr(ne, "null_model")
  if (identical(null, "local_shuffle")) {
    null <- paste0(null, ", tile ", format_num(attr(ne, "tile_size")))
  }
  s <- paste0(nb, "  |  neighbors: ", attr(ne, "neighbor_scope"),
              "  |  null: ", null, " (", attr(ne, "nsim"), " perms)")
  if (!is.null(alpha)) s <- paste0(s, ", marked: ", nhood_sig_label(alpha, min_effect))
  s
}

# Significance used by the plots: p_adj < alpha and |log2_enrichment| >= min_effect.
nhood_significant <- function(df, alpha, min_effect) {
  if (!(is.numeric(min_effect) && length(min_effect) == 1 && is.finite(min_effect) &&
        min_effect >= 0)) {
    stop("`min_effect` must be a single non-negative number.", call. = FALSE)
  }
  if (is.null(alpha)) return(rep(FALSE, nrow(df)))
  !is.na(df$p_adj) & df$p_adj < alpha &
    !is.na(df$log2_enrichment) & abs(df$log2_enrichment) >= min_effect
}

nhood_sig_label <- function(alpha, min_effect) {
  s <- paste0("p_adj < ", alpha)
  if (min_effect > 0) s <- paste0(s, " & |log2 enr.| >= ", format_num(min_effect))
  s
}

# Diagonal hatch lines clipped to a polygon geometry.
hatch_lines <- function(geom, spacing) {
  bb <- sf::st_bbox(geom)
  w <- unname((bb["xmax"] - bb["xmin"]) + (bb["ymax"] - bb["ymin"]))
  if (!is.finite(w) || w <= 0 || !is.finite(spacing) || spacing <= 0) {
    return(sf::st_sfc())
  }
  x0 <- unname(bb["xmin"])
  y0 <- unname(bb["ymin"])
  lines <- sf::st_sfc(lapply(seq(-w, w, by = spacing), function(o) {
    sf::st_linestring(rbind(c(x0, y0 + o), c(x0 + w, y0 + o + w)))
  }))
  out <- sf::st_intersection(sf::st_union(lines), geom)
  out[!sf::st_is_empty(out)]
}

# Legend key showing a hatched, outlined square with hatch lines in `color`.
draw_key_hatch <- function(color) {
  function(data, params, size) {
    grid::grobTree(
      grid::segmentsGrob(x0 = c(0, 0, 0.33), y0 = c(0.33, 0, 0),
                         x1 = c(0.67, 1, 1), y1 = c(1, 1, 0.67),
                         gp = grid::gpar(col = color, lwd = 1)),
      grid::rectGrob(gp = grid::gpar(col = "black", fill = NA, lwd = 1))
    )
  }
}

squish_to <- function(x, range = c(0, 1), only.finite = TRUE) {
  ok <- if (only.finite) is.finite(x) else !is.na(x)
  x[ok & x < range[1]] <- range[1]
  x[ok & x > range[2]] <- range[2]
  x
}

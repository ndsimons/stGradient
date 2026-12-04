# Synthetic cells on a strip; "tumor distance" is the x coordinate.
make_strip <- function(n = 1500, plant_band1 = TRUE) {
  x <- stats::runif(n, 0, 200)
  y <- stats::runif(n, 0, 200)
  type <- sample(c("A", "B", "C"), n, replace = TRUE)
  if (plant_band1) {
    # Move B cells in band 1 (x < 100) next to a random A cell in band 1.
    a1 <- which(type == "A" & x < 100)
    b1 <- which(type == "B" & x < 100)
    host <- a1[sample.int(length(a1), length(b1), replace = TRUE)]
    x[b1] <- pmin(pmax(x[host] + stats::runif(length(b1), -3, 3), 0), 99.9)
    y[b1] <- y[host] + stats::runif(length(b1), -3, 3)
  }
  list(xy = cbind(x, y), type = type, band = findInterval(x, c(0, 100, 200)))
}

run_core <- function(d, ...) {
  nhood_enrichment_core(d$xy, d$type, d$band, c(0, 100, 200), radius = 10, nsim = 99,
                        min_cells = 5, ...)
}

get_row <- function(res, band, t1, t2) res[res$band == band & res$type1 == t1 & res$type2 == t2, ]

test_that("planted A-B clustering is detected only in its band", {
  set.seed(1)
  res <- run_core(make_strip())
  expect_equal(nrow(res), 2 * 3 * 3)

  ab1 <- get_row(res, 1, "A", "B")
  expect_gt(ab1$z_score, 3)
  expect_gt(ab1$log2_enrichment, 0)
  expect_lt(ab1$p_adj, 0.05)
  expect_equal(ab1$mean_neighbors, ab1$observed / ab1$n_type1)

  ab2 <- get_row(res, 2, "A", "B")
  expect_lt(abs(ab2$z_score), 3)
})

test_that("observed counts equal direct neighbor counts", {
  set.seed(2)
  d <- make_strip(400, plant_band1 = FALSE)
  res <- run_core(d)
  dm <- as.matrix(stats::dist(d$xy))
  diag(dm) <- Inf
  direct <- sum(dm[d$type == "A" & d$band == 2, d$type == "C"] <= 10)
  expect_equal(get_row(res, 2, "A", "C")$observed, direct)

  res_band <- run_core(d, neighbor_scope = "band")
  direct_band <- sum(dm[d$type == "A" & d$band == 2, d$type == "C" & d$band == 2] <= 10)
  expect_equal(get_row(res_band, 2, "A", "C")$observed, direct_band)
})

test_that("random labels give few significant pairs and knn works", {
  set.seed(3)
  d <- make_strip(plant_band1 = FALSE)
  res <- run_core(d)
  expect_lte(sum(res$p_adj < 0.05, na.rm = TRUE), 1)

  res_knn <- run_core(d, neighbor_method = "knn", k = 6)
  expect_equal(sum(res_knn$observed), 6 * sum(!is.na(d$band)))
})

test_that("pairs with too few anchors are NA and self pairs can be dropped", {
  set.seed(4)
  d <- make_strip(300, plant_band1 = FALSE)
  res <- nhood_enrichment_core(d$xy, d$type, d$band, c(0, 100, 200), radius = 10,
                               nsim = 19, min_cells = 1000, include_self_pairs = FALSE)
  expect_true(all(is.na(res$z_score)))
  expect_false(any(res$type1 == res$type2))
})

test_that("local_shuffle ignores compartments but keeps fine-scale contacts", {
  set.seed(6)
  n <- 3000
  x <- stats::runif(n, 0, 100)
  y <- stats::runif(n, 0, 400)
  # Two compartments: A/B mixed at random below y = 200; C, D (rare) and E above.
  type <- ifelse(y < 200, sample(c("A", "B"), n, TRUE),
                 sample(c("C", "D", "E"), n, TRUE, prob = c(0.1, 0.1, 0.8)))
  # Planted contact: C cells moved next to D cells.
  cc <- which(type == "C")
  dd <- which(type == "D")
  host <- dd[sample.int(length(dd), length(cc), replace = TRUE)]
  x[cc] <- pmin(pmax(x[host] + stats::runif(length(cc), -2, 2), 0), 99.9)
  y[cc] <- pmin(pmax(y[host] + stats::runif(length(cc), -2, 2), 200), 399.9)
  band <- rep(1L, n)

  run <- function(null) {
    nhood_enrichment_core(cbind(x, y), type, band, c(0, 100), radius = 10, nsim = 199,
                          null_model = null, tile_size = 50, min_cells = 5)
  }
  band_res <- run("band_shuffle")
  local_res <- run("local_shuffle")

  expect_gt(get_row(band_res, 1, "A", "B")$z_score, 5)
  expect_lt(abs(get_row(local_res, 1, "A", "B")$z_score), 3)
  expect_gt(get_row(local_res, 1, "C", "D")$z_score, 3)
  expect_equal(attr(local_res, "tile_size"), 50)
})

test_that("min_effect requires both p_adj and effect size", {
  df <- data.frame(p_adj = c(0.01, 0.01, 0.2, NA), log2_enrichment = c(1, 0.1, 2, 2))
  expect_equal(nhood_significant(df, 0.05, 0), c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(nhood_significant(df, 0.05, 0.5), c(TRUE, FALSE, FALSE, FALSE))
  expect_error(nhood_significant(df, 0.05, -1), "min_effect")
})

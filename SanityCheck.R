# ------------------------------------------------------------------
# Random benchmark for the QDP classification procedure
#
# Simulates ratings of n respondents over m parties, drawn independently
# and uniformly from a (0,10)-scale (as in the CSES data), and applies the classification
# procedure of the paper: k-means (25 random starts) for k = 2, ..., kmax,
# selection of k by the average silhouette width. A respondent is
# classified as QDP if the selected k equals 2.
# ------------------------------------------------------------------

library(dplyr)
library(purrr)
library(cluster)

set.seed(20261229)

n      <- 10000   # respondents
m      <- 6       # parties
kmax   <- 5       # largest number of clusters considered 
scale  <- 0:10    # rating scale
nstart <- 25      # random starts for k-means

# Optional: non-uniform marginal distribution of ratings, e.g. the
# empirical frequencies of 0..10. Must have length(scale) and sum to 1.
prob <- NULL      # NULL = uniform

# --- Classification of one rating vector ---------------------------------
# Returns the selected number of clusters, or NA if the vector is constant.
select_k <- function(r, kmax, nstart) {
  n_distinct <- length(unique(r))
  if (n_distinct < 2) return(NA_integer_)
  # k-means cannot use more centers than distinct values
  ks <- 2:min(kmax, n_distinct)
  d  <- dist(r)
  sil <- map_dbl(ks, function(k) {
    cl <- kmeans(r, centers = k, nstart = nstart, iter.max = 100)$cluster
    if (k == length(r)) return(0)          # all singletons: silhouette 0
    mean(silhouette(cl, d)[, "sil_width"]) # singletons get 0 by convention
  })
  ks[which.max(sil)]                       # ties resolved in favour of smaller k
}

# --- Simulation ----------------------------------------------------------
ratings <- matrix(sample(scale, n * m, replace = TRUE, prob = prob),
                  nrow = n, ncol = m)

results <- tibble(id = seq_len(n)) |>
  mutate(k_opt = map_int(id, \(i) select_k(ratings[i, ], kmax, nstart)))

# --- Summary -------------------------------------------------------------
results |>
  filter(!is.na(k_opt)) |>
  count(k_opt) |>
  mutate(share = n / sum(n))

qdp_share <- results |>
  filter(!is.na(k_opt)) |>
  summarise(qdp_share = mean(k_opt == 2))

print(qdp_share)
## qdp_share with 9 parties: 0.442
## qdp_share with 8 parties: 0.489
## qdp_share with 7 parties: 0.584
## qdp_share with 6 parties: 0.695

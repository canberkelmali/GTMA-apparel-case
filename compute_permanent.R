# Reproduce calculations from the supplied aggregate B and v inputs.
# Run from this directory: Rscript compute_permanent.R

permanent_ryser <- function(A) {
  A <- as.matrix(A)
  stopifnot(is.numeric(A), nrow(A) == ncol(A), all(is.finite(A)))
  n <- nrow(A)
  if (n == 0L) return(1)
  stopifnot(n <= 20L)
  total <- 0
  for (mask in seq_len(2^n - 1)) {
    included <- as.logical(intToBits(mask)[seq_len(n)])
    total <- total + (-1)^(n - sum(included)) *
      prod(rowSums(A[, included, drop = FALSE]))
  }
  total
}

B <- as.matrix(read.csv("B_matrix.csv", row.names = 1, check.names = FALSE))
v_data <- read.csv("v_vector.csv", stringsAsFactors = FALSE)
stopifnot(nrow(B) == ncol(B), identical(rownames(B), colnames(B)),
          identical(rownames(B), as.character(v_data$Component)),
          all(is.finite(B)), all(B >= 0 & B <= 1), all(diag(B) == 1))
v <- v_data$v_i
stopifnot(is.numeric(v), all(is.finite(v)), all(v >= 0 & v <= 1))
n <- length(v)
stopifnot(max(abs((B + t(B))[row(B) != col(B)] - 1)) < 1e-10)

contributions <- function(vv) {
  M <- B
  diag(M) <- vv
  vapply(seq_len(n), function(i) {
    vv[i] * permanent_ryser(M[-i, -i, drop = FALSE])
  }, numeric(1))
}
rank_desc <- function(x) rank(-round(x, 10), ties.method = "min")
M <- B
diag(M) <- v
per_M <- permanent_ryser(M)
C <- contributions(v)
Q <- per_M - C
O <- rowSums(B) - diag(B)
I <- colSums(B) - diag(B)
N <- O - I
print(M)
cat("per(M) =", format(per_M, digits = 12), "\n")
print(data.frame(Component = rownames(B), v_i = v, C_i = C, Q_i = Q,
                 O_i = O, I_i = I, N_i = N, Rank_C = rank_desc(C)))
cat("Spearman rho =", cor(v, C, method = "spearman"), "\n")

base_rank <- rank_desc(C)
rows <- list()
for (i in seq_len(n)) {
  for (delta in c(-0.1, 0.1)) {
    vv <- v
    vv[i] <- min(1, max(0, v[i] + delta))
    new_rank <- rank_desc(contributions(vv))
    rows[[length(rows) + 1L]] <- data.frame(
      Component = rownames(B)[i],
      Perturbation = if (delta < 0) "v_i - 0.1" else "v_i + 0.1",
      Base_Rank = base_rank[i], Perturbed_Rank = new_rank[i])
  }
}
sensitivity <- do.call(rbind, rows)
write.csv(sensitivity, "sensitivity_results.csv", row.names = FALSE)
print(sensitivity, row.names = FALSE)

# Runtime benchmark of the R package on a SuperSLIM model file: load time, per-gene latency, batch throughput and
# determinism (the R counterpart of bench_runtime.py).
#
#   Rscript benchmarks/bench_runtime.R path/to/model.npz [repeat]
#
# Timings use proc.time(). Its resolution is coarse on some systems (about 10 ms on Windows), so the one-gene latency
# is the mean over `repeat` consecutive calls (default 200), not a median of single calls as in the Python script.
# Genes are a fixed random sample (set.seed(0)); they differ from the Python sample, which uses NumPy's generator.
suppressPackageStartupMessages(library(superslim))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript benchmarks/bench_runtime.R model.npz [repeat]")
model <- args[1]
rep_n <- if (length(args) >= 2) as.integer(args[2]) else 200L

elapsed_ms <- function(expr) {
  t <- proc.time()[["elapsed"]]
  force(expr)
  (proc.time()[["elapsed"]] - t) * 1000
}

cat(sprintf("superslim %s, %s, %s, model %d bytes\n", packageVersion("superslim"), R.version.string,
            R.version$platform, file.size(model)))
loads <- vapply(1:5, function(i) elapsed_ms(m <- ss_load(model)), numeric(1))
m <- ss_load(model)
cat(sprintf("load (median of 5): %.0f ms\n", median(loads)))

set.seed(0)
pick <- sample(ss_genes(m), 1000)
cat("system\toutput_genes\tone_gene_ms_mean\tgenes_per_second_batch1000\n")
for (L in ss_lines(m)) {
  invisible(ss_predict(m, pick[1:2], L))  # warm-up
  t <- proc.time()[["elapsed"]]
  for (g in pick[seq_len(rep_n)]) invisible(ss_predict(m, g, L))
  one <- (proc.time()[["elapsed"]] - t) * 1000 / rep_n
  t <- proc.time()[["elapsed"]]
  invisible(ss_predict(m, pick, L))
  dt <- proc.time()[["elapsed"]] - t
  cat(sprintf("%s\t%d\t%.2f\t%.0f\n", L, length(ss_output_genes(m, L)), one, 1000 / dt))
}

L0 <- ss_lines(m)[1]
x1 <- ss_predict(m, pick[1:50], L0)$values
x2 <- ss_predict(m, pick[1:50], L0)$values
x3 <- ss_predict(ss_load(model), pick[1:50], L0)$values
cat(sprintf("repeat identical: %s, reload identical: %s, finite: %s\n",
            identical(x1, x2), identical(x1, x3), all(is.finite(x1))))

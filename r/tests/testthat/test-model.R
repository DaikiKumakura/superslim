fx <- function(f) testthat::test_path("fixtures", f)

test_that("the synthetic model loads and reports its contents", {
  m <- ss_load(fx("synthetic_open.npz"))
  expect_s3_class(m, "superslim_model")
  expect_identical(ss_lines(m), "sysa")
  expect_length(ss_genes(m), 20L)
  expect_identical(ss_info(m)$n_output_genes[["sysa"]], 9L)
  expect_output(print(m), "superslim_model")
})

test_that("predictions equal the Python package (golden values)", {
  m <- ss_load(fx("synthetic_open.npz"))
  g <- utils::read.csv(fx("golden_sysa.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  p <- ss_predict(m, g$gene, "sysa")
  expect_identical(p$output_genes, setdiff(colnames(g), "gene"))
  expect_equal(unname(p$values), unname(as.matrix(g[, -1])), tolerance = 1e-5)
})

test_that("floor, own-gene constant and input checks work", {
  m <- ss_load(fx("synthetic_open.npz"))
  p <- ss_predict(m, c("G1", "G2"), "sysa")
  expect_equal(unname(p$values[1, "G1"]), -0.3, tolerance = 1e-6)
  expect_equal(unname(p$values[2, "G2"]), -0.3, tolerance = 1e-6)
  expect_error(ss_predict(m, "NOPE", "sysa"), "Unsupported input gene")
  expect_error(ss_predict(m, "G0", "nosuch"), "Unknown system")
  expect_identical(ss_predict(m, "G0", "sysa")$values, ss_predict(m, "G0", "sysa")$values)
})

test_that("ss_top and ss_compare return sensible shapes", {
  m <- ss_load(fx("synthetic_open.npz"))
  p <- ss_predict(m, c("G0", "G5"), "sysa")
  tp <- ss_top(p, "G5", n = 3, direction = "up")
  expect_equal(nrow(tp), 3L)
  expect_true(all(diff(tp$change) <= 0))
  expect_named(ss_compare(m, "G0"), "sysa")
})

test_that("non-model files are rejected and the registry is consistent", {
  tf <- tempfile(fileext = ".npz"); writeLines("not an archive", tf)
  expect_error(ss_load(tf))
  expect_error(read_npz(tempfile()), "File not found")
  expect_true(all(nchar(ss_models()$sha256) == 64L))
  expect_error(ss_download("nosuch"), "Unknown model")
})

test_that("the released model matches the Python package (needs SUPERSLIM_MODEL and fixtures/golden_real.npz; run in CI)", {
  path <- Sys.getenv("SUPERSLIM_MODEL", unset = "")
  gold <- fx("golden_real.npz")
  skip_if(!nzchar(path) || !file.exists(path) || !file.exists(gold), "set SUPERSLIM_MODEL and run r/tools/make_real_golden.py to enable this test")
  m <- ss_load(path); g <- read_npz(gold)
  for (line in ss_lines(m)) {
    p <- ss_predict(m, g$genes, line)
    expect_equal(unname(p$values), unname(g[[line]]), tolerance = 1e-5, label = line)
    expect_lt(max(abs(unname(p$values) - unname(g[[line]]))), 1e-6, label = paste(line, "maximum absolute difference"))
  }
  s <- ss_screen(m, "cd4_rest", genes = g$screen_genes, n = 10)
  expect_identical(s$output_gene, as.vector(g$screen_hits))  # read_npz returns string arrays flattened in row order
  expect_lt(max(abs(matrix(s$change, ncol = 10, byrow = TRUE) - g$screen_values)), 1e-6)
  r <- suppressWarnings(ss_reverse(m, stats::setNames(as.vector(g$reverse_signature), ss_output_genes(m, "cd4_rest")), "cd4_rest", genes = g$screen_genes))  # cd4_rest warns about its hit rates
  # genes with identical predictions tie, and their order can follow last-bit rounding: compare scores gene by gene
  py <- stats::setNames(as.vector(g$reverse_scores), as.vector(g$reverse_genes))
  expect_setequal(r$gene, names(py))
  expect_lt(max(abs(r$score - py[r$gene])), 1e-5)
  expect_lt(max(abs(r$score - as.vector(g$reverse_scores))), 1e-5)
})

test_that("ss_screen equals the Python package and a full sort", {
  m <- ss_load(fx("synthetic_open.npz"))
  g <- utils::read.csv(fx("golden_screen.csv"), stringsAsFactors = FALSE)
  s <- ss_screen(m, "sysa", n = 4, chunk = 7)
  expect_identical(s$gene, g$gene)
  expect_identical(s$rank, g$rank)
  expect_identical(s$output_gene, g$output_gene)
  expect_equal(s$change, g$change, tolerance = 1e-5)
  p <- ss_predict(m, ss_genes(m), "sysa")
  up <- ss_screen(m, "sysa", n = 3, direction = "up", include_self = TRUE)
  for (gene in c("G0", "G7", "G19")) {
    expect_identical(up$output_gene[up$gene == gene], ss_top(p, gene, n = 3, direction = "up")$gene)
  }
  sub <- ss_screen(m, "sysa", genes = c("G3", "G1"), output_genes = c("G1", "O0"), chunk = 1)
  expect_equal(unname(sub$values), unname(p$values[c("G3", "G1"), c("G1", "O0")]), tolerance = 1e-12)
  expect_error(ss_screen(m, "sysa", output_genes = "NOPE"), "Not an output gene")
})

test_that("ss_reverse equals the Python package", {
  m <- ss_load(fx("synthetic_open.npz"))
  sg <- utils::read.csv(fx("signature_sysa.csv"), stringsAsFactors = FALSE)
  sig <- stats::setNames(sg$change, sg$gene)
  g <- utils::read.csv(fx("golden_reverse.csv"), stringsAsFactors = FALSE)
  for (spec in c(TRUE, FALSE)) {
    r <- ss_reverse(m, sig, "sysa", specific = spec, min_genes = 5, chunk = 6)
    gg <- g[g$specific == if (spec) "True" else "False", ]
    expect_equal(attr(r, "n_signature_genes"), length(sig))
    expect_equal(r$score, gg$score, tolerance = 1e-5)
    expect_identical(r$gene, gg$gene)
  }
  expect_true(all(diff(ss_reverse(m, sig, "sysa", mode = "mimic", min_genes = 5)$score) <= 0))
  expect_error(ss_reverse(m, c(O0 = 1), "sysa"), "signature genes")
})

test_that("ss_reverse adds hit rates and warnings for a released model", {
  m <- ss_load(fx("synthetic_open.npz"))
  sg <- utils::read.csv(fx("signature_sysa.csv"), stringsAsFactors = FALSE)
  sig <- stats::setNames(sg$change, sg$gene)
  expect_no_warning(r <- ss_reverse(m, sig, "sysa", min_genes = 5))
  expect_true(all(is.na(r$hit_rate)))
  main <- c(0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
  local_mocked_bindings(hit_tables = function() list("test-sha" = list(sysa = list(status = "experimental", low = TRUE, main = main, upper = main))))
  m$sha256 <- "test-sha"
  expect_warning(r <- ss_reverse(m, sig, "sysa", min_genes = 5), "experimental")
  expect_match(attr(r, "note"), "barely better than chance")
  expect_equal(r$hit_rate[c(1, 3, 10)], c(0.01, 0.03, 0.1))
  expect_true(all(diff(r$hit_rate) >= 0))
  expect_warning(r2 <- ss_reverse(m, sig, "sysa", genes = c("G0", "G1", "G2"), min_genes = 5))
  expect_true(all(is.na(r2$hit_rate)))
})

test_that("the hit-rate table of open-v5 is present", {
  e <- ss_hit_tables[["ffd29937a76aa98adfff8f52c03067cfeec60a174b8c98a4730203f6db929fcf"]]
  expect_length(e, 10L)
  expect_true(all(vapply(e, function(x) length(x$main) == length(ss_hit_k) && all(diff(x$main) >= 0), logical(1))))
})

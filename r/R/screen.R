gene_chunks <- function(model, genes, chunk) {
  genes <- if (is.null(genes)) model$catalog else as.character(genes)
  gene_positions(model, genes)  # check every gene before any work
  if (!length(genes)) return(list())
  split(genes, ceiling(seq_along(genes) / chunk))
}

# Column indices of the n smallest values of each row of V, in order; equal values keep the lower index first.
top_k_rows <- function(V, n) {
  n <- min(n, ncol(V))
  t(apply(V, 1L, function(v) {
    if (n < length(v)) {
      thr <- sort(v, partial = n)[n]
      cand <- which(v <= thr)
    } else cand <- seq_along(v)
    cand[order(v[cand])][seq_len(n)]
  }))
}

#' Screen many perturbations
#'
#' Predicts the response of `line` to knocking down many genes (default: every input gene), in chunks, and keeps only
#' what is needed: the `n` strongest predicted changes per perturbed gene, or the changes of chosen output genes.
#' Memory grows with `chunk` times the number of output genes, not with the number of perturbed genes. The values equal
#' the Python package (`SuperSLIM.screen`).
#'
#' @param model A model from [ss_load()].
#' @param line A system name from [ss_lines()].
#' @param genes Input genes to perturb (default: all, see [ss_genes()]).
#' @param n Number of strongest changes kept per perturbed gene.
#' @param direction `"down"` for the strongest decreases, `"up"` for increases.
#' @param output_genes If given, return the predicted changes of these output genes instead of the strongest changes.
#' @param include_self Keep the perturbed gene itself among the hits (default `FALSE`).
#' @param chunk Number of genes predicted at a time.
#' @return Without `output_genes`: a data frame with columns `gene`, `rank`, `output_gene` and `change` (long format).
#'   With `output_genes`: a `superslim_prediction` restricted to those output genes.
#' @examples
#' \dontrun{
#' m <- ss_load(ss_download("open-v5"))
#' # every input gene, its 10 strongest decreases
#' hits <- ss_screen(m, "cd4_rest", n = 10)
#' # two output genes for every input gene
#' sub <- ss_screen(m, "cd4_rest", output_genes = c("MYC", "IL2"))
#' }
#' @export
ss_screen <- function(model, line, genes = NULL, n = 20L, direction = c("down", "up"), output_genes = NULL,
                      include_self = FALSE, chunk = 1000L) {
  check_line(model, line)
  direction <- match.arg(direction)
  og <- model$output[[line]]
  chunks <- gene_chunks(model, genes, chunk)
  if (!is.null(output_genes)) {
    output_genes <- as.character(output_genes)
    cols <- match(output_genes, og)
    if (anyNA(cols)) stop("Not an output gene of '", line, "': ", paste(utils::head(output_genes[is.na(cols)], 5L), collapse = ", "), call. = FALSE)
    vals <- do.call(rbind, lapply(chunks, function(g) ss_raw(model, g, line, cols)))
    if (is.null(vals)) vals <- matrix(numeric(0), 0L, length(cols), dimnames = list(NULL, output_genes))
    return(structure(list(line = line, genes = rownames(vals) %||% character(0), output_genes = output_genes, values = vals),
                     class = "superslim_prediction"))
  }
  k <- max(0L, min(as.integer(n), length(og) - if (include_self) 0L else 1L))
  parts <- lapply(chunks, function(g) {
    V <- ss_raw(model, g, line)
    if (!include_self) {
      j <- match(g, og); ok <- !is.na(j)
      V[cbind(which(ok), j[ok])] <- if (direction == "down") Inf else -Inf
    }
    idx <- top_k_rows(if (direction == "down") V else -V, k)
    if (k == 1L) idx <- matrix(idx, ncol = 1L)
    data.frame(gene = rep(g, each = k), rank = rep(seq_len(k), times = length(g)), output_gene = og[t(idx)],
               change = V[cbind(rep(seq_along(g), each = k), as.vector(t(idx)))], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, parts)
  if (is.null(out)) out <- data.frame(gene = character(0), rank = integer(0), output_gene = character(0), change = numeric(0))
  rownames(out) <- NULL
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# The average predicted response over every input gene, computed in the latent space (base + s * mean latent %*% basis; no floor).
ss_background <- function(model, line) {
  key <- paste0("background/", line)
  b <- model$cache[[key]]
  if (!is.null(b)) return(b)
  h <- ss_head(model, line); g <- model$catalog
  Z <- do.call(rbind, lapply(split(g, ceiling(seq_along(g) / 2000L)), function(x) ss_latent(model, x, line)))
  b <- h$base + h$s * as.vector(colMeans(Z) %*% h$B)
  assign(key, b, envir = model$cache)
  b
}

#' Find perturbations that reverse or mimic a signature
#'
#' Ranks candidate perturbations by the Pearson correlation between their predicted changes and a signature, over the
#' signature genes that are output genes of `line` (the candidate's own gene is left out). With `specific = TRUE`
#' (default) the background, the average predicted response over every input gene, is subtracted from each prediction
#' first, so that the score reflects what is specific to a perturbation rather than the response shared by most
#' knockdowns (predicted responses are strongly correlated across perturbations). The scores equal the Python package
#' (`SuperSLIM.reverse`). The ranking generates hypotheses: reversing a signature is not evidence of a therapeutic effect.
#'
#' For a released model loaded from its file, with all input genes as candidates and `specific = TRUE`, the column
#' `hit_rate` gives, for each rank, how often in validation the true knockdown ranked within the top that many when its
#' response measured in another cell type was the signature (interpolated between ranks 1, 5, 10, 20, 50, 100, 200, 500
#' and 1000; `NA` beyond 1000 and in all other cases). Signatures from disease or drug studies are further from a
#' knockdown, so expect lower rates. A warning is given for systems where the rates are experimental or barely better
#' than chance. Identifying the model file needs R >= 4.5.0 or the 'digest' package; otherwise `hit_rate` is `NA`.
#'
#' @param model A model from [ss_load()].
#' @param signature A named numeric vector: output gene symbols and their change (for example a disease-versus-healthy
#'   log fold change).
#' @param line A system name from [ss_lines()].
#' @param genes Candidate input genes (default: all).
#' @param mode `"reverse"` lists the most negative scores first, `"mimic"` the most positive.
#' @param specific Subtract the background response before scoring.
#' @param min_genes Minimum number of signature genes that must be output genes of `line`.
#' @param chunk Number of genes predicted at a time.
#' @return A data frame with columns `gene`, `score` and `hit_rate`, ordered; the attribute `n_signature_genes` gives the
#'   number of signature genes used, and the attribute `note` repeats the warning, if any.
#' @examples
#' \dontrun{
#' m <- ss_load(ss_download("open-v5"))
#' sig <- -ss_predict(m, "MYC", "cd4_rest")$values[1, ]   # the opposite of the predicted MYC knockdown
#' head(ss_reverse(m, sig, "cd4_rest"))
#' }
#' @export
ss_reverse <- function(model, signature, line, genes = NULL, mode = c("reverse", "mimic"), specific = TRUE,
                       min_genes = 10L, chunk = 1000L) {
  check_line(model, line)
  mode <- match.arg(mode)
  if (!is.numeric(signature) || is.null(names(signature))) stop("signature must be a named numeric vector", call. = FALSE)
  og <- model$output[[line]]
  keep <- names(signature) %in% og & is.finite(signature) & !duplicated(names(signature))
  sg <- names(signature)[keep]; y <- as.numeric(signature[keep])
  if (length(sg) < min_genes) stop("Only ", length(sg), " signature genes are output genes of '", line, "' (need at least ", min_genes, ").", call. = FALSE)
  cols <- match(sg, og)
  bg <- if (specific) ss_background(model, line)[cols] else 0
  chunks <- gene_chunks(model, genes, chunk)
  sc <- unlist(lapply(chunks, function(g) {
    P <- sweep(ss_raw(model, g, line, cols), 2L, bg, "-")
    Y <- matrix(y, nrow(P), ncol(P), byrow = TRUE)
    j <- match(g, sg); ok <- !is.na(j); drop <- cbind(which(ok), j[ok])  # the candidate's own gene is left out
    P[drop] <- NA; Y[drop] <- NA
    a <- P - rowMeans(P, na.rm = TRUE); b <- Y - rowMeans(Y, na.rm = TRUE)
    a[drop] <- 0; b[drop] <- 0
    den <- sqrt(rowSums(a * a) * rowSums(b * b))
    ifelse(den > 1e-12, rowSums(a * b) / pmax(den, 1e-300), 0)
  }), use.names = FALSE)
  names_all <- unlist(chunks, use.names = FALSE)
  o <- order(if (mode == "reverse") sc else -sc)
  out <- data.frame(gene = names_all[o], score = sc[o], hit_rate = NA_real_, stringsAsFactors = FALSE)
  attr(out, "n_signature_genes") <- length(sg)
  e <- hit_entry(model, line)
  if (!is.null(e)) {
    if (is.null(genes) && isTRUE(specific)) out$hit_rate <- stats::approx(ss_hit_k, e$main, xout = seq_len(nrow(out)), rule = 1)$y
    msgs <- c(if (identical(e$status, "experimental")) paste0("Hit rates for '", line, "' are experimental: in validation, the table overestimated how often the true knockdown ranks near the top."),
              if (isTRUE(e$low)) paste0("In '", line, "', a signature measured in another cell type is barely better than chance at ranking the true knockdown near the top; ",
                                        "signatures measured in the same cell type work much better."))
    if (length(msgs)) {
      attr(out, "note") <- paste(msgs, collapse = " ")
      warning(attr(out, "note"), call. = FALSE)
    }
  }
  out
}

hit_tables <- function() ss_hit_tables

hit_entry <- function(model, line) {
  sha <- model$sha256
  if (is.null(sha) || is.na(sha) || is.null(hit_tables()[[sha]])) return(NULL)
  hit_tables()[[sha]][[line]]
}

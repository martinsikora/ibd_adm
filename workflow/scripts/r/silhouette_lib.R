# Copyright 2025 Martin Sikora <martin.sikora@sund.ku.dk>
#
#  This file is free software: you may copy, redistribute and/or modify it
#  under the terms of the GNU General Public License as published by the
#  Free Software Foundation, either version 2 of the License, or (at your
#  option) any later version.
#
#  This file is distributed in the hope that it will be useful, but
#  WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
#  General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program.  If not, see <http://www.gnu.org/licenses/>.

## Shared helpers for the silhouette diagnostics (cluster_silhouette.R,
## tvd_silhouette.R, source_diagnostics.R). Contains no top-level side effects.
##
## Definition used throughout. For an individual i of group X (a cluster or a
## population), with a dissimilarity d to a group G:
##   a(i)  = d(i, X)                        own group, i itself left out
##   b(i)  = min over G != X of d(i, G)     nearest other group
##   silhouette(i) = (b - a) / max(a, b)    in [-1, 1]; > 0 closer to own group
## Two dissimilarities are used:
##   distance  d(i, G) = mean over the members of G of the cached clustering
##             distance (m_d);
##   tvd       d(i, G) = total variation distance between the normalised IBD
##             sharing vector of i and the profile of G (sum of the members'
##             raw sharing, normalised; the construction of tvd_matrix.py).
## Two roles. "member" individuals define the groups: they enter every group
## mean / profile. "recipient" individuals are scored against the groups but
## never enter any mean or profile, so they cannot change another individual's
## values. A group with fewer than `min_members` members cannot be scored (a
## single pair is not a mean); its individuals get NA and the group is flagged,
## but it still counts as a candidate nearest group for the others.

SIL_MIN_MEMBERS <- 3L

## --------------------------------------------------
## generic

fail <- function(...) stop(paste0(...), call. = FALSE)

require_cols <- function(d, cols, what) {
  miss <- setdiff(cols, colnames(d))
  if (length(miss) > 0) {
    fail(what, " must contain column(s): ", paste(miss, collapse = ", "),
      " (found: ", paste(colnames(d), collapse = ", "), ")")
  }
}

require_file <- function(f, what) {
  if (is.null(f) || is.na(f) || !file.exists(f)) {
    fail(what, " not found: ", f)
  }
}

sil_value <- function(a, b) {
  s <- (b - a) / pmax(a, b)
  s[!is.finite(s)] <- NA_real_
  s
}

## M: N x K matrix of dissimilarities of each row to each group (K columns);
## own: column index of each row's own group. The own column is excluded from
## the minimum. Returns b and the index of the nearest other group.
nearest_other <- function(M, own) {
  n <- nrow(M)
  if (ncol(M) < 2L) {
    return(list(b = rep(NA_real_, n), idx = rep(NA_integer_, n)))
  }
  M[cbind(seq_len(n), own)] <- Inf
  idx <- max.col(-M, ties.method = "first")
  b <- M[cbind(seq_len(n), idx)]
  b[!is.finite(b)] <- NA_real_
  list(b = b, idx = idx)
}

## --------------------------------------------------
## distance-based: group means from the cached distance matrix

## Sum of the distance of every row individual to the members of every group:
## an N x K matrix, computed in column chunks with rowsum (no per-pair loop, no
## K-column indicator product) so that only chunk x n_members of the distance
## matrix is copied at a time.
dist_group_sums <- function(md, rows, mem_ids, mem_group, chunk = 2000L) {
  g <- factor(mem_group, levels = sort(unique(mem_group), method = "radix"))
  lv <- levels(g)
  ri <- match(rows, rownames(md))
  ci <- match(mem_ids, colnames(md))
  if (anyNA(ri) || anyNA(ci)) fail("internal: ids missing from the distance matrix")
  S <- matrix(0, nrow = length(rows), ncol = length(lv),
    dimnames = list(rows, lv))
  for (k in split(seq_along(ri), ceiling(seq_along(ri) / chunk))) {
    sub <- md[ri[k], ci, drop = FALSE]
    S[k, ] <- t(rowsum(t(sub), g, reorder = TRUE)[lv, , drop = FALSE])
  }
  list(S = S, groups = lv, n = as.vector(table(g)[lv]),
    self = md[cbind(ri, match(rows, colnames(md)))])
}

## Silhouette of `rows` against the groups defined by the members `mem_ids` /
## `mem_group` on the distance matrix `md`. row_group: the own group of each
## row; row_member: TRUE if the row is itself one of the members (left out of
## its own group's mean), FALSE for a recipient. Groups without members cannot
## be an own group. Returns a data.frame in the order of `rows`.
dist_silhouette <- function(md, rows, row_group, row_member, mem_ids, mem_group,
                            min_members = SIL_MIN_MEMBERS, chunk = 2000L) {
  res <- dist_group_sums(md, rows, mem_ids, mem_group, chunk)
  N <- length(rows)
  own <- match(row_group, res$groups)
  n_own <- res$n[own]
  S <- res$S
  S_own <- S[cbind(seq_len(N), ifelse(is.na(own), 1L, own))]
  S_own[is.na(own)] <- NA_real_
  a <- ifelse(row_member, (S_own - res$self) / (n_own - 1), S_own / n_own)
  S <- S / rep(res$n, each = N)
  nb <- nearest_other(S, ifelse(is.na(own), 1L, own))
  ok <- !is.na(own) & n_own >= min_members
  a[!ok] <- NA_real_
  b <- ifelse(ok, nb$b, NA_real_)
  data.frame(
    n_members = ifelse(is.na(own), 0L, n_own),
    a = a, b = b,
    nearest = ifelse(ok, res$groups[nb$idx], NA_character_),
    silhouette = sil_value(a, b),
    stringsAsFactors = FALSE
  )
}

## --------------------------------------------------
## TVD-based: profiles from the raw per-individual sharing matrix

tvd_to_profiles <- function(p, prof) {
  ## total variation distance between vector p (D) and every row of prof (P x D)
  0.5 * rowSums(abs(prof - rep(p, each = nrow(prof))))
}

## X: N x D raw sharing (cM) of every individual in `pop`; is_member: members
## (enter the profiles) vs recipients; score: rows to score; comp: populations
## of the comparison set (default: every population with a member).
## Profile of a population = sum of the raw sharing of its members, normalised.
## Own population: members are scored against the profile with themselves left
## out, recipients against the full profile.
tvd_silhouette <- function(X, pop, is_member, score = rep(TRUE, nrow(X)),
                           comp = NULL, min_members = SIL_MIN_MEMBERS,
                           threads = 1L) {
  stopifnot(nrow(X) == length(pop), length(is_member) == nrow(X))
  if (is.null(comp)) comp <- unique(pop[is_member])
  comp <- sort(intersect(unique(comp), unique(pop[is_member])), method = "radix")
  pm <- is_member & pop %in% comp
  g <- factor(pop[pm], levels = comp)
  Rm <- rowsum(X[pm, , drop = FALSE], g, reorder = TRUE)[comp, , drop = FALSE]
  n_k <- as.vector(table(g)[comp])
  Rtot <- rowSums(Rm)
  prof <- Rm / ifelse(Rtot > 0, Rtot, 1)
  idx <- which(score & pop %in% comp)
  tot <- rowSums(X[idx, , drop = FALSE])
  one <- function(ii) {
    i <- idx[ii]
    if (!(tot[ii] > 0)) return(c(NA_real_, NA_real_, NA_real_))
    p <- X[i, ] / tot[ii]
    d <- tvd_to_profiles(p, prof)
    o <- match(pop[i], comp)
    if (n_k[o] < min_members) return(c(NA_real_, NA_real_, NA_real_))
    if (is_member[i]) {
      r <- Rm[o, ] - X[i, ]
      rt <- sum(r)
      a <- 0.5 * sum(abs(p - (if (rt > 0) r / rt else r)))
    } else {
      a <- d[o]
    }
    d[o] <- Inf
    j <- which.min(d)
    c(a, if (is.finite(d[j])) d[j] else NA_real_, j)
  }
  blocks <- split(seq_along(idx), ceiling(seq_along(idx) / 256L))
  out <- if (threads > 1L) {
    parallel::mclapply(blocks, function(b) t(vapply(b, one, numeric(3))),
      mc.cores = threads)
  } else {
    lapply(blocks, function(b) t(vapply(b, one, numeric(3))))
  }
  bad <- vapply(out, function(x) !is.matrix(x), logical(1))
  if (any(bad)) fail("TVD scoring worker failed (out of memory?); raise the job memory or lower threads")
  res <- do.call(rbind, out)
  if (is.null(res)) res <- matrix(numeric(0), 0, 3)
  a <- res[, 1]
  b <- res[, 2]
  data.frame(
    row = idx,
    n_members = n_k[match(pop[idx], comp)],
    a = a, b = b,
    nearest = comp[res[, 3]],
    silhouette = sil_value(a, b),
    stringsAsFactors = FALSE
  )
}

## --------------------------------------------------
## panel roles (mirrors tvd_matrix.py / panel_pops.py)

## Members of a panel population are the `donor_recipient` samples, plus every
## sample of a pop forced in (--include_pops / --include_recipient_only_pops),
## minus the pops dropped (--exclude_pops): exactly the samples that tvd_matrix.py
## keeps on the recipient side of the TVD matrix. Recipients are the remaining
## `recipient` samples of non-dropped pops (the pops that carry the "_r" suffix
## in the mixmodel sample_map). Keep in step with panel_pops.py.
panel_roles <- function(panel, include_pops = NULL,
                        include_recipient_only = FALSE, exclude_pops = NULL) {
  require_cols(panel, c("sample_id", "pop_id", "group"), "the panel file")
  csv <- function(v) if (is.null(v) || is.na(v) || !nzchar(v)) character(0) else trimws(strsplit(v, ",")[[1]])
  dropped <- csv(exclude_pops)
  forced <- character(0)
  if (isTRUE(include_recipient_only)) {
    donor_pops <- unique(panel$pop_id[panel$group == "donor_recipient"])
    forced <- setdiff(unique(panel$pop_id), donor_pops)
  }
  forced <- setdiff(union(forced, csv(include_pops)), dropped)
  usable <- panel$pop_id != "exclude" & !(panel$pop_id %in% dropped)
  member <- usable & (panel$group == "donor_recipient" | panel$pop_id %in% forced)
  recipient <- usable & !member & panel$group == "recipient"
  panel$role <- ifelse(member, "member", ifelse(recipient, "recipient", NA_character_))
  panel
}

## Panel options shared by the scripts that read an aggregation panel file: the
## sample file and the same pop options as tvd_matrix.py (full_cluster_pop_flags()).
add_panel_args <- function(parser) {
  parser$add_argument("-s", "--sample_file", dest = "sample_file",
    help = "Aggregation panel file (sample_id, pop_id, group), as passed to tvd_matrix.py")
  parser$add_argument("--include_pops", default = NULL)
  parser$add_argument("--include_recipient_only_pops", action = "store_true", default = FALSE)
  parser$add_argument("--exclude_pops", default = NULL)
  invisible(parser)
}

## The panel file with the role of every sample (NA = not scored), from the
## options added by add_panel_args().
read_panel_roles <- function(args) {
  require_file(args$sample_file, "panel file")
  panel_roles(as.data.frame(data.table::fread(args$sample_file, sep = "\t", colClasses = "character")),
    args$include_pops, args$include_recipient_only_pops, args$exclude_pops)
}

## --------------------------------------------------
## summaries

mode_of <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(list(m = NA_character_, f = NA_real_))
  tb <- table(x)
  tb <- tb[order(-as.vector(tb), names(tb), method = "radix")]
  list(m = names(tb)[1], f = as.vector(tb)[1] / length(x))
}

## ind: data.frame with columns grp, role, n_members, a, b, nearest, silhouette.
## One row per group: member statistics from the members only, recipients in
## separate columns.
summarise_groups <- function(ind, min_members = SIL_MIN_MEMBERS) {
  gs <- sort(unique(ind$grp), method = "radix")
  rows <- lapply(gs, function(g) {
    x <- ind[ind$grp == g, ]
    m <- x[x$role == "member", ]
    r <- x[x$role == "recipient", ]
    ms <- m[!is.na(m$silhouette), ]
    rs <- r[!is.na(r$silhouette), ]
    md <- mode_of(ms$nearest)
    nm <- if (nrow(x) > 0) max(x$n_members) else 0L
    data.frame(
      grp = g,
      n_members = nm,
      n_scored = nrow(ms),
      mean_silhouette = if (nrow(ms)) mean(ms$silhouette) else NA_real_,
      median_silhouette = if (nrow(ms)) median(ms$silhouette) else NA_real_,
      frac_silhouette_gt0 = if (nrow(ms)) mean(ms$silhouette > 0) else NA_real_,
      mean_a = if (nrow(ms)) mean(ms$a) else NA_real_,
      mean_b = if (nrow(ms)) mean(ms$b) else NA_real_,
      nearest_mode = md$m,
      frac_nearest_mode = md$f,
      flag = if (nm < min_members) "not_scorable" else "ok",
      n_recipients = nrow(r),
      n_recipients_scored = nrow(rs),
      recipient_mean_silhouette = if (nrow(rs)) mean(rs$silhouette) else NA_real_,
      recipient_frac_silhouette_gt0 = if (nrow(rs)) mean(rs$silhouette > 0) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

write_tsv_dt <- function(d, file) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  data.table::fwrite(d, file, sep = "\t", na = "NA", quote = FALSE)
}

## Write the per-individual and per-population tables of a whole-panel silhouette
## (tvd_silhouette.R, panel_dist_silhouette.R).
## ind: data.frame of the scored rows (sample_id, pop_id, n_members, a, b, nearest,
## silhouette, role); scored: every member / recipient of the panel (sample_id,
## pop_id, role). Individuals of `scored` that are not in `ind` (no sharing, no
## distance, or a population without members) are listed with NA values so that
## every member and recipient of the panel appears. mem_n: members per population
## to report for those rows (default: members in `scored`).
write_panel_tables <- function(ind, scored, out_ind, out_pop,
                               min_members = SIL_MIN_MEMBERS, mem_n = NULL) {
  ind <- data.table::as.data.table(ind)
  miss <- scored[!(scored$sample_id %in% ind$sample_id), ]
  if (nrow(miss) > 0) {
    nm <- if (is.null(mem_n)) table(scored$pop_id[scored$role == "member"]) else mem_n
    ind <- rbind(ind, data.table::data.table(
      sample_id = miss$sample_id, pop_id = miss$pop_id,
      n_members = as.integer(ifelse(miss$pop_id %in% names(nm), nm[miss$pop_id], 0L)),
      a = NA_real_, b = NA_real_, nearest = NA_character_,
      silhouette = NA_real_, role = miss$role))
  }
  data.table::setorder(ind, pop_id, role, sample_id)
  out <- data.table::copy(ind)
  data.table::setnames(out, "nearest", "nearest_pop")
  write_tsv_dt(out, out_ind)
  q <- summarise_groups(data.frame(
    grp = ind$pop_id, role = ind$role, n_members = ind$n_members, a = ind$a,
    b = ind$b, nearest = ind$nearest, silhouette = ind$silhouette
  ), min_members = min_members)
  data.table::setnames(q, c("grp", "nearest_mode", "frac_nearest_mode"),
    c("pop_id", "nearest_pop_mode", "frac_nearest_pop_mode"))
  write_tsv_dt(q, out_pop)
  cat(sprintf("__ %d individuals scored (%d members, %d recipients); %d of %d populations not scorable __\n",
    sum(!is.na(ind$silhouette)), sum(!is.na(ind$silhouette) & ind$role == "member"),
    sum(!is.na(ind$silhouette) & ind$role == "recipient"),
    sum(q$flag == "not_scorable"), nrow(q)))
  invisible(list(ind = ind, summary = q))
}

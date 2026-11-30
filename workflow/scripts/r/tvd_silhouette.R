#!/usr/bin/env Rscript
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

## TVD silhouette of every individual of an aggregation panel. The profile of an
## individual is its IBD sharing over the donor populations (summed over
## chromosomes, normalised); the profile of a population is built as in
## tvd_matrix.py (raw sharing of its members summed, then normalised). a = TVD to
## the own population with the individual left out, b = smallest TVD to another
## population. Members are the samples tvd_matrix.py keeps on the recipient side;
## the other `recipient` samples are scored too but never enter a profile.
## Also writes the per-individual sharing matrix (cM) that source_diagnostics.R
## reads. Definition: workflow/scripts/r/silhouette_lib.R.

suppressPackageStartupMessages({
  library(argparse)
  library(data.table)
})

get_script_dir <- function() {
  a <- commandArgs(FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f) > 0) dirname(sub("^--file=", "", f[1])) else "."
}
source(file.path(get_script_dir(), "silhouette_lib.R"))

parser <- ArgumentParser()
parser$add_argument("files", nargs = "+", help = "per-chromosome ibd_pop tables (aggregate_ibd.py output)")
parser$add_argument("-s", "--sample_file", dest = "sample_file",
  help = "Panel file (sample_id, pop_id, group), as passed to tvd_matrix.py")
parser$add_argument("--include_pops", default = NULL)
parser$add_argument("--include_recipient_only_pops", action = "store_true", default = FALSE)
parser$add_argument("--exclude_pops", default = NULL)
parser$add_argument("--out_ind", dest = "out_ind", help = "Output per-individual table")
parser$add_argument("--out_pop", dest = "out_pop", help = "Output per-population table")
parser$add_argument("--out_palette", dest = "out_palette",
  help = "Output .rds of the individual x donor-population sharing matrix (cM)")
parser$add_argument("--min_members", dest = "min_members", type = "integer",
  default = SIL_MIN_MEMBERS,
  help = "Smallest number of members a population needs to be scored [default %(default)s]")
parser$add_argument("-t", "--threads", dest = "threads", type = "integer", default = 1L)
args <- parser$parse_args()

require_file(args$sample_file, "panel file")
for (f in args$files) require_file(f, "ibd_pop table")
data.table::setDTthreads(args$threads)

cat("__ reading panel __\n")
panel <- fread(args$sample_file, sep = "\t", colClasses = "character")
panel <- panel_roles(as.data.frame(panel), args$include_pops,
  args$include_recipient_only_pops, args$exclude_pops)
scored <- panel[!is.na(panel$role), ]
donor_pops <- sort(unique(panel$pop_id[panel$group == "donor_recipient" & panel$pop_id != "exclude"]),
  method = "radix")
cat(sprintf("__ %d members, %d recipients, %d donor populations __\n",
  sum(scored$role == "member"), sum(scored$role == "recipient"), length(donor_pops)))

N <- nrow(scored)
X <- matrix(0, nrow = N, ncol = length(donor_pops),
  dimnames = list(scored$sample_id, donor_pops))
for (f in args$files) {
  d <- fread(f, sep = "\t", select = c("sample1", "pop_id2", "ibd"),
    colClasses = c(sample1 = "character", pop_id2 = "character", ibd = "numeric"),
    nThread = args$threads)
  i <- match(d$sample1, scored$sample_id)
  d <- d[!is.na(i)]
  i <- i[!is.na(i)]
  j <- match(d$pop_id2, donor_pops)
  if (anyNA(j)) {
    fail(basename(f), ": pop_id2 value(s) that are not donor_recipient pops of ",
      args$sample_file, " (e.g. ", paste(head(unique(d$pop_id2[is.na(j)]), 3), collapse = ", "),
      "); ibd_pop tables and panel file come from different runs")
  }
  ## (sample1, pop_id2) is unique within one chromosome table
  k <- i + (j - 1) * N
  X[k] <- X[k] + d$ibd
  cat(sprintf("__ %s: %d rows __\n", basename(f), nrow(d)))
  rm(d, i, j, k)
}
absent <- scored$sample_id[rowSums(X) <= 0]
if (length(absent) > 0) {
  cat(sprintf("__ %d individual(s) without IBD sharing are not scored (e.g. %s) __\n",
    length(absent), paste(head(absent, 3), collapse = ", ")))
}

cat("__ writing sharing matrix __\n")
dir.create(dirname(args$out_palette), showWarnings = FALSE, recursive = TRUE)
saveRDS(X, args$out_palette)

cat("__ scoring __\n")
has <- rowSums(X) > 0
Xs <- X[has, , drop = FALSE]
sc_panel <- scored[has, ]
res <- tvd_silhouette(Xs, pop = sc_panel$pop_id, is_member = sc_panel$role == "member",
  min_members = args$min_members, threads = args$threads)
ind <- data.table(
  sample_id = sc_panel$sample_id[res$row], pop_id = sc_panel$pop_id[res$row],
  n_members = res$n_members, a = res$a, b = res$b, nearest_pop = res$nearest,
  silhouette = res$silhouette, role = sc_panel$role[res$row]
)
## individuals whose population has no member profile, or that share nothing:
## listed with NA values so that every member / recipient of the panel appears
miss <- scored[!(scored$sample_id %in% ind$sample_id), ]
if (nrow(miss) > 0) {
  nm <- table(scored$pop_id[scored$role == "member"])
  ind <- rbind(ind, data.table(
    sample_id = miss$sample_id, pop_id = miss$pop_id,
    n_members = as.integer(ifelse(miss$pop_id %in% names(nm), nm[miss$pop_id], 0L)),
    a = NA_real_, b = NA_real_, nearest_pop = NA_character_,
    silhouette = NA_real_, role = miss$role))
}
setorder(ind, pop_id, role, sample_id)
write_tsv_dt(ind, args$out_ind)

q <- summarise_groups(data.frame(
  grp = ind$pop_id, role = ind$role, n_members = ind$n_members, a = ind$a,
  b = ind$b, nearest = ind$nearest_pop, silhouette = ind$silhouette
), min_members = args$min_members)
setnames(q, c("grp", "nearest_mode", "frac_nearest_mode"),
  c("pop_id", "nearest_pop_mode", "frac_nearest_pop_mode"))
write_tsv_dt(q, args$out_pop)
cat(sprintf("__ %d individuals scored (%d members, %d recipients); %d of %d populations not scorable __\n",
  sum(!is.na(ind$silhouette)), sum(!is.na(ind$silhouette) & ind$role == "member"),
  sum(!is.na(ind$silhouette) & ind$role == "recipient"),
  sum(q$flag == "not_scorable"), nrow(q)))
cat("__ done! __\n")

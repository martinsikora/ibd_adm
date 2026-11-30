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

## Panel-relative source diagnostics for one mixture set. Both silhouettes (the
## distance silhouette on the cached clustering distance matrix and the TVD
## silhouette on the sharing profiles) are recomputed with the comparison set
## restricted to the source populations of the set. One row per source
## individual. Every member of a source population enters the population mean /
## profile (the populations as the mixture model's palette sees them); only the
## source individuals are listed and scored. A source individual that is not a
## member of its population (a panel `recipient`) is scored as a recipient.
## Nothing is selected or filtered on these values.
## Definition: workflow/scripts/r/silhouette_lib.R.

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
parser$add_argument("-g", "--group_file", dest = "group_file",
  help = "Mixture set (sample_id, group); sources have group == source")
parser$add_argument("-s", "--sample_file", dest = "sample_file",
  help = "Aggregation panel file (sample_id, pop_id, group)")
parser$add_argument("--include_pops", default = NULL)
parser$add_argument("--include_recipient_only_pops", action = "store_true", default = FALSE)
parser$add_argument("--exclude_pops", default = NULL)
parser$add_argument("--dist", dest = "dist_file", help = "distance-matrix .rds (m_d)")
parser$add_argument("--palette", dest = "palette_file",
  help = "individual x donor-population sharing matrix .rds (tvd_silhouette.R)")
parser$add_argument("--out_ind", dest = "out_ind", help = "Output per-source-individual table")
parser$add_argument("--out_source", dest = "out_src", help = "Output per-source table")
parser$add_argument("--min_members", dest = "min_members", type = "integer",
  default = SIL_MIN_MEMBERS)
parser$add_argument("-t", "--threads", dest = "threads", type = "integer", default = 1L)
args <- parser$parse_args()

for (x in list(c(args$group_file, "mixture set"), c(args$sample_file, "panel file"),
  c(args$dist_file, "distance matrix"), c(args$palette_file, "sharing matrix"))) {
  require_file(x[1], x[2])
}

grp <- fread(args$group_file, sep = "\t", colClasses = "character")
require_cols(grp, c("sample_id", "group"), args$group_file)
src_ids <- unique(grp$sample_id[grp$group == "source"])
if (length(src_ids) == 0) fail("no source individual (group == source) in ", args$group_file)

panel <- panel_roles(as.data.frame(fread(args$sample_file, sep = "\t", colClasses = "character")),
  args$include_pops, args$include_recipient_only_pops, args$exclude_pops)
panel <- panel[!is.na(panel$role), ]
src <- panel[panel$sample_id %in% src_ids, ]
if (nrow(src) < length(src_ids)) {
  cat(sprintf("__ %d of %d source individuals are not in the panel / its populations and are not scored __\n",
    length(src_ids) - nrow(src), length(src_ids)))
}
src_pops <- sort(unique(src$pop_id), method = "radix")
mem <- panel[panel$role == "member" & panel$pop_id %in% src_pops, ]
src_pops <- intersect(src_pops, mem$pop_id)
cat(sprintf("__ %d source individuals, %d source populations, %d member individuals __\n",
  nrow(src), length(src_pops), nrow(mem)))
src <- src[src$pop_id %in% src_pops, ]

## ---- distance silhouette
md <- readRDS(args$dist_file)
have_d <- mem$sample_id %in% rownames(md)
if (any(!have_d)) {
  cat(sprintf("__ %d member(s) of source populations are missing from the distance matrix and left out __\n", sum(!have_d)))
}
mem_d <- mem[have_d, ]
src_d <- src[src$sample_id %in% rownames(md), ]
dsc <- dist_silhouette(md, rows = src_d$sample_id, row_group = src_d$pop_id,
  row_member = src_d$role == "member", mem_ids = mem_d$sample_id,
  mem_group = mem_d$pop_id, min_members = args$min_members)
rm(md); invisible(gc())

## ---- TVD silhouette
X <- readRDS(args$palette_file)
need <- union(mem$sample_id, src$sample_id)
miss <- setdiff(need, rownames(X))
if (length(miss) > 0) {
  fail(length(miss), " individual(s) are missing from the sharing matrix ", args$palette_file,
    " (e.g. ", paste(head(miss, 3), collapse = ", "), "); it was built from a different panel file")
}
info <- rbind(mem[, c("sample_id", "pop_id", "role")], src[!(src$sample_id %in% mem$sample_id), c("sample_id", "pop_id", "role")])
Xs <- X[info$sample_id, , drop = FALSE]
rm(X)
tsc <- tvd_silhouette(Xs, pop = info$pop_id, is_member = info$role == "member",
  score = info$sample_id %in% src$sample_id, comp = src_pops,
  min_members = args$min_members, threads = args$threads)
tsc$sample_id <- info$sample_id[tsc$row]

out <- data.table(sample_id = src$sample_id, source_pop = src$pop_id, role = src$role)
out$n_members <- as.integer(table(mem$pop_id)[out$source_pop])
di <- match(out$sample_id, src_d$sample_id)
out$dist_a <- dsc$a[di]
out$dist_b <- dsc$b[di]
out$dist_nearest <- dsc$nearest[di]
out$dist_silhouette <- dsc$silhouette[di]
ti <- match(out$sample_id, tsc$sample_id)
out$tvd_a <- tsc$a[ti]
out$tvd_b <- tsc$b[ti]
out$tvd_nearest <- tsc$nearest[ti]
out$tvd_silhouette <- tsc$silhouette[ti]
setorder(out, source_pop, role, sample_id)
write_tsv_dt(out, args$out_ind)

one <- function(prefix) {
  s <- summarise_groups(data.frame(
    grp = out$source_pop, role = out$role, n_members = out$n_members,
    a = out[[paste0(prefix, "_a")]], b = out[[paste0(prefix, "_b")]],
    nearest = out[[paste0(prefix, "_nearest")]],
    silhouette = out[[paste0(prefix, "_silhouette")]]
  ), min_members = args$min_members)
  keep <- c("grp", "n_scored", "mean_silhouette", "median_silhouette", "frac_silhouette_gt0",
    "mean_a", "mean_b", "nearest_mode", "frac_nearest_mode", "n_recipients_scored",
    "recipient_mean_silhouette")
  x <- s[, keep]
  colnames(x)[-1] <- paste0(prefix, "_", colnames(x)[-1])
  list(x = x, s = s)
}
d1 <- one("dist")
t1 <- one("tvd")
q <- merge(
  data.frame(source_pop = d1$s$grp, n_members = d1$s$n_members,
    n_source_individuals = as.vector(table(out$source_pop)[d1$s$grp]),
    flag = d1$s$flag, stringsAsFactors = FALSE),
  merge(d1$x, t1$x, by = "grp"), by.x = "source_pop", by.y = "grp")
write_tsv_dt(q, args$out_src)
cat(sprintf("__ %d source individuals listed; distance silhouette scored for %d, TVD silhouette for %d __\n",
  nrow(out), sum(!is.na(out$dist_silhouette)), sum(!is.na(out$tvd_silhouette))))
cat("__ done! __\n")

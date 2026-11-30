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

## Stage 4c: clustering silhouette of the final cluster assignment, from the
## cached distance matrix (no distance is recomputed). Members are the
## cluster_full individuals; cluster_min_dist individuals (assigned by k-NN, so
## not part of the cluster definition) are scored as recipients against the
## member means and never enter a mean. Individuals labelled "unassigned" have
## no cluster and are not scored. Definition: workflow/scripts/r/silhouette_lib.R.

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
parser$add_argument("--dist", dest = "dist_file", help = "distance-matrix .rds (m_d)")
parser$add_argument("--clusters", dest = "clusters_file", help = "clusters.tsv of the final assignment")
parser$add_argument("--height", dest = "height",
  help = "cut_height of the final assignment in clusters.tsv (the base height, or base+'g'+gate for the gated panel)")
parser$add_argument("--out_ind", dest = "out_ind", help = "Output per-individual table")
parser$add_argument("--out_cluster", dest = "out_cl", help = "Output per-cluster table")
parser$add_argument("--min_members", dest = "min_members", type = "integer",
  default = SIL_MIN_MEMBERS,
  help = "Smallest number of members a cluster needs to be scored [default %(default)s]")
parser$add_argument("--chunk", dest = "chunk", type = "integer", default = 2000L,
  help = "Individuals per block of the distance sums (memory/speed) [default %(default)s]")
args <- parser$parse_args()

require_file(args$clusters_file, "clusters.tsv")
require_file(args$dist_file, "distance matrix")

cat("__ reading clusters __\n")
cl <- fread(args$clusters_file, sep = "\t", select = c("sample_id", "cut_height", "group", "cluster_label"),
  colClasses = list(character = c("sample_id", "cut_height", "group", "cluster_label")),
  na.strings = c("NA", ""))
require_cols(cl, c("sample_id", "cut_height", "group", "cluster_label"), args$clusters_file)
## clusters.tsv also holds the deeper tree labels (cut_height -1): keep the rows of the final cut, as
## make_agg_panel_from_clusters.py does
h_num <- suppressWarnings(as.numeric(args$height))
sel <- if (is.na(h_num)) cl$cut_height == args$height else {
  ch <- suppressWarnings(as.numeric(cl$cut_height))
  !is.na(ch) & abs(ch - h_num) < 1e-9
}
cl <- cl[which(sel)]
if (nrow(cl) == 0) fail("no row with cut_height ", args$height, " in ", args$clusters_file)
if (anyDuplicated(cl$sample_id)) fail("more than one row per individual at cut_height ", args$height, " in ", args$clusters_file)
n_unassigned <- sum(is.na(cl$cluster_label) | cl$cluster_label == "unassigned")
cl <- cl[!is.na(cluster_label) & cluster_label != "unassigned"]
cl[, role := ifelse(group == "cluster_full", "member", "recipient")]
cat(sprintf("__ %d members, %d recipients, %d unassigned (not scored) __\n",
  sum(cl$role == "member"), sum(cl$role == "recipient"), n_unassigned))
if (!any(cl$role == "member")) fail("no cluster_full individual with a cluster in ", args$clusters_file)

cat("__ loading distance matrix __\n")
md <- readRDS(args$dist_file)
if (!is.matrix(md) || is.null(rownames(md)) || is.null(colnames(md))) {
  fail("distance matrix must be a matrix with sample ids as dimnames: ", args$dist_file)
}
miss <- setdiff(cl$sample_id, rownames(md))
if (length(miss) > 0) {
  fail(length(miss), " individual(s) of ", args$clusters_file,
    " are missing from the distance matrix ", args$dist_file,
    " (e.g. ", paste(head(miss, 3), collapse = ", "), "); cluster file and distance matrix come from different runs")
}
cat(sprintf("__ distance matrix %d x %d __\n", nrow(md), ncol(md)))

cat("__ scoring __\n")
mem <- cl[role == "member"]
sc <- dist_silhouette(md, rows = cl$sample_id, row_group = cl$cluster_label,
  row_member = cl$role == "member", mem_ids = mem$sample_id,
  mem_group = mem$cluster_label, min_members = args$min_members, chunk = args$chunk)
rm(md); invisible(gc())

ind <- data.table(
  sample_id = cl$sample_id, cluster_label = cl$cluster_label,
  n_members = sc$n_members, a = sc$a, b = sc$b,
  nearest_cluster = sc$nearest, silhouette = sc$silhouette, role = cl$role
)
setorder(ind, cluster_label, role, sample_id)
write_tsv_dt(ind, args$out_ind)

q <- summarise_groups(data.frame(
  grp = ind$cluster_label, role = ind$role, n_members = ind$n_members, a = ind$a,
  b = ind$b, nearest = ind$nearest_cluster, silhouette = ind$silhouette
), min_members = args$min_members)
setnames(q, c("grp", "nearest_mode", "frac_nearest_mode"),
  c("cluster_label", "nearest_cluster_mode", "frac_nearest_cluster_mode"))
write_tsv_dt(q, args$out_cl)
cat(sprintf("__ %d individuals scored (%d members, %d recipients); %d of %d clusters not scorable __\n",
  sum(!is.na(ind$silhouette)), sum(!is.na(ind$silhouette) & ind$role == "member"),
  sum(!is.na(ind$silhouette) & ind$role == "recipient"),
  sum(q$flag == "not_scorable"), nrow(q)))
cat("__ done! __\n")

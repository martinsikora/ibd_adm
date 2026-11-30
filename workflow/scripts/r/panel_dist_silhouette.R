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

## Distance silhouette of every individual of an aggregation panel, on the panel's
## own population labels (pop_id) and the cached clustering distance matrix. This is
## cluster_silhouette.R with the panel as the grouping: a curated panel relabels
## individuals relative to clusters.tsv, and this table scores those labels.
## Roles are those of tvd_silhouette.R (the same panel file and pop options):
## members build the population means, `recipient` samples are scored against
## them and never enter a mean. Individuals missing from the distance matrix are
## listed with NA. Definition: workflow/scripts/r/silhouette_lib.R.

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
add_panel_args(parser)
parser$add_argument("--dist", dest = "dist_file", help = "distance-matrix .rds (m_d)")
parser$add_argument("--out_ind", dest = "out_ind", help = "Output per-individual table")
parser$add_argument("--out_pop", dest = "out_pop", help = "Output per-population table")
parser$add_argument("--min_members", dest = "min_members", type = "integer",
  default = SIL_MIN_MEMBERS,
  help = "Smallest number of members a population needs to be scored [default %(default)s]")
parser$add_argument("--chunk", dest = "chunk", type = "integer", default = 2000L,
  help = "Individuals per block of the distance sums (memory/speed) [default %(default)s]")
args <- parser$parse_args()

require_file(args$dist_file, "distance matrix")
cat("__ reading panel __\n")
panel <- read_panel_roles(args)
scored <- panel[!is.na(panel$role), ]
cat(sprintf("__ %d members, %d recipients __\n",
  sum(scored$role == "member"), sum(scored$role == "recipient")))
if (!any(scored$role == "member")) fail("no member individual in ", args$sample_file)

cat("__ loading distance matrix __\n")
md <- readRDS(args$dist_file)
if (!is.matrix(md) || is.null(rownames(md)) || is.null(colnames(md))) {
  fail("distance matrix must be a matrix with sample ids as dimnames: ", args$dist_file)
}
have <- scored$sample_id %in% rownames(md)
cat(sprintf("__ distance matrix %d x %d; %d of %d panel individuals (%d members, %d recipients) are not in it and are listed with NA __\n",
  nrow(md), ncol(md), sum(!have), nrow(scored),
  sum(!have & scored$role == "member"), sum(!have & scored$role == "recipient")))
sd <- scored[have, ]
mem <- sd[sd$role == "member", ]

cat("__ scoring __\n")
sc <- dist_silhouette(md, rows = sd$sample_id, row_group = sd$pop_id,
  row_member = sd$role == "member", mem_ids = mem$sample_id,
  mem_group = mem$pop_id, min_members = args$min_members, chunk = args$chunk)
rm(md); invisible(gc())

ind <- data.table(
  sample_id = sd$sample_id, pop_id = sd$pop_id, n_members = sc$n_members,
  a = sc$a, b = sc$b, nearest = sc$nearest, silhouette = sc$silhouette, role = sd$role
)
## n_members of the listed-with-NA rows: the members that have a distance
write_panel_tables(ind, scored, args$out_ind, args$out_pop, args$min_members,
  mem_n = table(mem$pop_id))
cat("__ done! __\n")

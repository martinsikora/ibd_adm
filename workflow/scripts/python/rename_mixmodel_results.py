#!/usr/bin/env python3
"""Rename mixture results made before the palette scale became part of the file names.

Older runs wrote one fit per method, without a scale in the name:

    tables/<prefix>.mixmodel_nnls.tsv                       tables/<prefix>.mixmodel_nnls_<scale>.tsv
    tables/<prefix>.mixmodel_bayesian.tsv                   tables/<prefix>.mixmodel_bayesian_<scale>.tsv
    tables/<prefix>.mixmodel_<method>.cv.tsv                tables/<prefix>.mixmodel_<method>_<scale>.cv.tsv
    plots/<prefix>.mixmodel_<method>{,_grid,.source_legend}.pdf   (same, with _<scale> after <method>)
    diagnostics/<prefix>.residual_diagnostic.<table>.tsv    diagnostics/<prefix>.residual_diagnostic_<scale>.<table>.tsv
    diagnostics/<prefix>.target_R_flags.tsv                 diagnostics/<prefix>.target_R_flags_<scale>.tsv

(source_R_flags.tsv, the profiles and the sample maps keep their names.) The scale is the
`mixture.palette_scale` the old run used: `normalized` unless it was set to `raw`. The script cannot
read it from the files, so give it with --scale (and --panel NAME=SCALE for panels whose
config/panels/<name>/panel.yml set another one).

Dry run by default: it prints one `mv old new` line per file and changes nothing. With --apply it
renames the files (mv only: nothing is deleted or overwritten; a target that exists is reported and
skipped). Files that already carry a scale are left alone, so a second run does nothing.

  rename_mixmodel_results.py results --scale normalized
  rename_mixmodel_results.py results --scale normalized --panel my_panel=raw --apply

Afterwards set `mixture.palette_scale` to the scale of the renamed fits (for the old default:
`palette_scale: normalized`), otherwise the workflow asks for the other scale and fits it.
"""
import argparse
import os
import re
import shlex
import sys

SCALES = ("raw", "normalized")

# (directory, regex on the file name, replacement); \1 etc. refer to the groups
RULES = [
    ("tables", r"^(.+\.mixmodel_(?:nnls|bayesian))(\.cv)?\.tsv$", r"\1_{s}\2.tsv"),
    ("plots", r"^(.+\.mixmodel_(?:nnls|bayesian))((?:_grid|\.source_legend)?\.pdf)$", r"\1_{s}\2"),
    ("diagnostics", r"^(.+\.residual_diagnostic)(\.(?:cluster_residuals|source_sink_by_stratum|source_flags)\.tsv)$", r"\1_{s}\2"),
    ("diagnostics", r"^(.+\.target_R_flags)\.tsv$", r"\1_{s}.tsv"),
]


def plan(results, default_scale, per_panel):
    """Yield (panel, old path, new path) for every file to rename."""
    panels = os.path.join(results, "panels")
    if not os.path.isdir(panels):
        sys.exit(f"{panels} is not a directory (give the results directory that holds panels/)")
    for panel in sorted(os.listdir(panels)):
        scale = per_panel.get(panel, default_scale)
        mixdir = os.path.join(panels, panel, "mixmodel")
        if not os.path.isdir(mixdir):
            continue
        for mixset in sorted(os.listdir(mixdir)):
            for sub, pat, repl in RULES:
                d = os.path.join(mixdir, mixset, sub)
                if not os.path.isdir(d):
                    continue
                for name in sorted(os.listdir(d)):
                    m = re.match(pat, name)
                    if m:
                        yield panel, os.path.join(d, name), os.path.join(d, m.expand(repl.format(s=scale)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", help="results directory (the one that holds panels/)")
    ap.add_argument("--scale", required=True, choices=SCALES, help="palette scale the old fits were made with")
    ap.add_argument("--panel", action="append", default=[], metavar="NAME=SCALE",
                    help="scale of one panel (directory name under panels/) that differs from --scale; repeatable")
    ap.add_argument("--apply", action="store_true", help="rename the files (default: only print the mv commands)")
    a = ap.parse_args()

    per_panel = {}
    for item in a.panel:
        name, _, sc = item.partition("=")
        if sc not in SCALES or not name:
            ap.error(f"--panel needs NAME=raw or NAME=normalized, got {item!r}")
        per_panel[name] = sc

    n_mv = n_skip = 0
    for panel, old, new in plan(a.results, a.scale, per_panel):
        if os.path.exists(new):
            print(f"# SKIP (exists) {new}", file=sys.stderr)
            n_skip += 1
            continue
        print(f"mv {shlex.quote(old)} {shlex.quote(new)}")
        n_mv += 1
        if a.apply:
            os.rename(old, new)
    verb = "renamed" if a.apply else "would rename"
    print(f"# {verb} {n_mv} file(s), skipped {n_skip}" + ("" if a.apply else " (dry run; add --apply to rename)"), file=sys.stderr)


if __name__ == "__main__":
    main()

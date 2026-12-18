#!/usr/bin/env python3
"""Migrate a DRUtES configuration (drutes.conf) to the Picard tolerance per equation (December 2026).

Before: global.conf held one tolerance of the Picard method (the line after the maximum number of
iterations), compared with the norm of the change of all unknowns together.
Now: every equation has its own tolerance, the largest change of its solution between two iterations
(L-infinity norm, in the units of the solution), on the line just before its boundary conditions in the
model configuration file (read by readtools::readbcvals), kinwave in kinwave.conf after the
initial-condition switch.

This script removes the tolerance from global.conf and writes it (or the value given by --tol) before every
boundary-condition section of the model configuration files that exist in the given drutes.conf directory.
Check the value for each equation afterwards: it is in the units of that equation's solution.

usage: migrate_picard_tol.py DRUTES_CONF_DIR [--tol VALUE] [--dry-run]
"""
import argparse
import os
import re
import sys

# files whose boundary sections are read by readbcvals with a Picard tolerance
BC_FILES = ["water.conf/matrix.conf", "heat/heat.conf", "ADE/contaminant.conf", "REdual/dual_bc.conf",
            "freeze/freeze.conf", "freeze/freeze_ICENE.conf", "freeze/freeze_neq.conf",
            "freeze/freeze_heat_LTE.conf", "freeze/freeze_heat_LTNE.conf",
            "boussinesq.conf/bouss.boundaries", "netcdf/netcdf.conf"]

COMMENT = ("# tolerance of the Picard method for this equation: the largest change of the solution between two\n"
           "# iterations (L-infinity norm) in the units of the solution, e.g. [m] for the pressure head,\n"
           "# [K] for the temperature, concentration units for solutes\n")

NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+)?$")


def is_comment(line):
    s = line.strip()
    return s == "" or s.startswith("#")


def is_bc_record(line):
    tok = line.split()
    return (len(tok) >= 4 and tok[0].isdigit() and int(tok[0]) >= 101 and tok[2] in ("y", "n")
            and tok[1].lstrip("-").isdigit())


def migrate_global(path, dry):
    lines = open(path).read().split("\n")
    vals = [i for i, l in enumerate(lines) if not is_comment(l)]
    # entries: 1 model, 2 dimension, 3 mesh type, 4 max. iterations, 5 tolerance (old) / time units (new)
    i5 = vals[4]
    if not NUM.match(lines[i5].strip()):
        return None
    tol = lines[i5].strip()
    start = i5
    while start > 0 and lines[start - 1].strip().startswith("#") and \
            re.search(r"tolerance|criterion", lines[start - 1], re.I):
        start -= 1
    new = lines[:start] + lines[i5 + 1:]
    if not dry:
        open(path, "w").write("\n".join(new))
    return tol


def migrate_bc_file(path, tol, dry):
    """write the tolerance before every boundary section (consecutive boundary records), above the comment
    block that introduces the section; returns the number of sections, -1 if already migrated"""
    lines = open(path).read().split("\n")
    if any("tolerance of the Picard method" in l for l in lines):
        return -1
    after = []          # insert after this line index (-1 = at the top of the file)
    for i, l in enumerate(lines):
        if is_comment(l) or not is_bc_record(l):
            continue
        j = i - 1
        while j >= 0 and is_comment(lines[j]):
            j -= 1
        if j < 0 or not is_bc_record(lines[j]):
            after.append(j)
    block = ["", *COMMENT.rstrip("\n").split("\n"), tol, ""]
    out = block[1:] if -1 in after else []
    for i, l in enumerate(lines):
        out.append(l)
        if i in after:
            out += block
    if not dry and after:
        open(path, "w").write("\n".join(out))
    return len(after)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("conf", help="drutes.conf directory")
    ap.add_argument("--tol", help="tolerance to write (default: the value removed from global.conf)")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    g = os.path.join(a.conf, "global.conf")
    old = migrate_global(g, a.dry_run)
    print(f"global.conf: {'removed tolerance ' + old if old else 'no tolerance found (already migrated)'}")
    tol = a.tol or old
    if tol is None:
        sys.exit("no tolerance in global.conf, give it with --tol")
    for f in BC_FILES:
        p = os.path.join(a.conf, f)
        if not os.path.exists(p):
            continue
        n = migrate_bc_file(p, tol, a.dry_run)
        print(f"{f}: " + ("already migrated" if n < 0 else f"tolerance {tol} written before {n} boundary section(s)"))
    k = os.path.join(a.conf, "kinwave/kinwave.conf")
    if os.path.exists(k):
        print("kinwave/kinwave.conf: add the tolerance(s) by hand after the initial-condition switch [y/n], "
              "one value per equation (water depth, and solute concentration if solutes are transported)")


if __name__ == "__main__":
    main()

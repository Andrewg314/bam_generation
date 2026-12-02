#!/usr/bin/env python3
"""
Export ballistic aggregates for the viewer.

Reads aggregates stored in FASTMM format:
    size_parameter    x    y    z

computes their diagnostics, and writes one JSON file per aggregate plus
a manifest.json listing all exported aggregates.  The viewer (a Vite +
React app) loads these files from its public/data folder, so point
--outdir there.

Each <name>.json holds the monomer positions, the number of contacts of
each monomer, and the porosity and other shape statistics.

Exporting another file adds it to the existing manifest; exporting a
file with the same name replaces its entry.
"""

import argparse
import json
import os

from common import (A, CONTACT, contact_numbers, equivalent_ellipsoid,
                    min_separation, porosity, radius_of_gyration, read_fastmm)


def load(path, scale=1.0):
    """
    Read a FASTMM file and return the monomer centers in units of the
    monomer radius.  scale is the monomer radius in the file's units.
    """
    centers, _ = read_fastmm(path)
    centers = centers / scale
    sep = min_separation(centers)
    if sep < CONTACT - 1.0e-3:
        print(f"Warning: {os.path.basename(path)} has minimum separation "
              f"{sep:.4g}; monomers overlap or --scale is wrong.")
    return centers


def analyse(path, scale=1.0):
    """Load a file and compute everything the viewer shows."""
    centers = load(path, scale)
    nc = contact_numbers(centers)
    P, R_abc, com = porosity(centers)

    return {
        "name": os.path.splitext(os.path.basename(path))[0],
        "n": len(centers),
        "porosity": round(P, 6),
        "filling_factor": round(1.0 - P, 6),
        "R_abc": round(R_abc, 6),
        "a_eff": round(len(centers) ** (1.0 / 3.0) * A, 6),
        "R_g": round(radius_of_gyration(centers), 6),
        "semi_axes": [round(v, 6) for v in equivalent_ellipsoid(centers)],
        "min_separation": round(min_separation(centers), 10),
        "contacts_mean": round(float(nc.mean()), 6),
        "contacts_min": int(nc.min()),
        "positions": [round(float(v), 3) for v in centers.ravel()],
        "contacts": [int(v) for v in nc],
    }


def update_manifest(outdir, entries):
    """
    Add entries to outdir/manifest.json, replacing any existing entry
    with the same name.
    """
    path = os.path.join(outdir, "manifest.json")
    manifest = {"aggregates": []}
    if os.path.exists(path):
        with open(path) as f:
            manifest = json.load(f)

    names = {e["name"] for e in entries}
    kept = [e for e in manifest["aggregates"] if e["name"] not in names]
    manifest["aggregates"] = kept + entries

    with open(path, "w") as f:
        json.dump(manifest, f, indent=2)
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--outdir", default="data")
    ap.add_argument("--scale", type=float, default=1.0)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    entries = []
    for path in args.files:
        a = analyse(path, args.scale)
        out = os.path.join(args.outdir, a["name"] + ".json")
        with open(out, "w") as f:
            json.dump(a, f, separators=(",", ":"))
        entries.append({"name": a["name"], "file": a["name"] + ".json",
                         "n": a["n"], "porosity": a["porosity"]})

        print(f"\n{a['name']}")
        print(f"Monomers          : {a['n']}")
        print(f"Porosity          : {a['porosity']:.4f}")
        print(f"R_abc             : {a['R_abc']:.6f} monomer radii")
        print(f"Contacts          : mean {a['contacts_mean']:.3f}, min {a['contacts_min']}")
        print(f"Output            : {out}")

    manifest = update_manifest(args.outdir, entries)
    print(f"\nManifest          : {manifest}")


if __name__ == "__main__":
    main()
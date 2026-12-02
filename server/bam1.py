#!/usr/bin/env python3
"""
Generate a BAM1 ballistic aggregate for FASTMM.

BAM1 = ballistic agglomeration with one migration, following
Shen, Draine & Johnson (2008): after first contact, the incoming
equal-size sphere rolls/slides over the first-contact sphere to make
contact with a second sphere, choosing the nearest accessible second
contact.

Output format:
    size_parameter    x    y    z

Coordinates are in units of the monomer radius.  Thus the monomer
radius is 1.0 in the generated geometry.  If your FASTMM convention
uses a different length unit, use --scale to multiply x,y,z by the
desired monomer radius.

The first column is set to SIZE_PARAMETER (default 1.0), as in the
user's FASTMM example.

This is an independent implementation of the published BAM1 growth
rule; it is not a bit-for-bit reproduction of Draine's historical
random realizations.
"""

import argparse
import os
import random

import numpy as np

from common import (CONTACT, add_to_grid, choose_migration, first_collision,
                    new_grid, print_summary, random_unit_vector, write_fastmm)


# Generated aggregates go in server/data/, next to this script.
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def generate_bam1(N, seed=1):
    if N < 2:
        raise ValueError("N must be at least 2.")
    if N & (N-1):
        raise ValueError("N must be a power of two.")

    rng = random.Random(seed)

    centers = np.zeros((N, 3), dtype=float)
    grid = new_grid()

    # Monomer 1 at origin.
    centers[0] = (0.0, 0.0, 0.0)
    add_to_grid(grid, centers[0], 0, 2.0)

    # Monomer 2: random contact direction.
    d = random_unit_vector(rng)
    centers[1] = CONTACT * d
    add_to_grid(grid, centers[1], 1, 2.0)

    for i in range(2, N):
        # Center of mass and bounding radius of the current cluster.
        com = centers[:i].mean(axis=0)
        bounding_R = float(np.max(np.linalg.norm(centers[:i] - com, axis=1)))

        # A valid BAM1 step requires a second contact; if no legal
        # migration exists, retry the ballistic trajectory.
        for _ in range(200):
            first_j, p_first = first_collision(centers[:i], rng, com, bounding_R)
            q, second_j = choose_migration(first_j, p_first, centers[:i], grid)
            if q is not None:
                break
        else:
            raise RuntimeError(
                f"Failed to find BAM1 migration at monomer {i+1}. "
                "Try a different seed."
            )

        centers[i] = q
        add_to_grid(grid, q, i, 2.0)

        if (i+1) % 1024 == 0:
            print(f"Generated {i+1}/{N} monomers")

    return centers


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=32768)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--size-parameter", type=float, default=1.0)
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--output", default=os.path.relpath(os.path.join(DATA_DIR, "BAM1_32768_FASTMM.dat")))
    args = ap.parse_args()

    centers = generate_bam1(args.N, args.seed)
    write_fastmm(args.output, centers, args.size_parameter, args.scale)
    print_summary("BAM1", centers, args.seed, args.size_parameter, args.output)


if __name__ == "__main__":
    main()
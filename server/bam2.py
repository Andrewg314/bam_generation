#!/usr/bin/env python3
"""
Generate a BAM2 ballistic aggregate for FASTMM.

BAM2 = ballistic agglomeration with two migrations, following
Shen, Draine & Johnson (2008): monomers 2 and 3 are added as for BAM1.
Monomers 4 and later make the BAM1 migration to a second contact, then
roll over both contacted spheres to make contact with a third sphere,
choosing the nearest accessible third contact.

The paper gives no rule for when the second migration cannot reach a
third sphere.  With --on-fail stay (default) the monomer keeps its
BAM1 position; with --on-fail retry a new trajectory is fired.

Output format:
    size_parameter    x    y    z

Coordinates are in units of the monomer radius.  Thus the monomer
radius is 1.0 in the generated geometry.  If your FASTMM convention
uses a different length unit, use --scale to multiply x,y,z by the
desired monomer radius.

The first column is set to SIZE_PARAMETER (default 1.0), as in the
user's FASTMM example.

This is an independent implementation of the published BAM2 growth
rule; it is not a bit-for-bit reproduction of Draine's historical
random realizations.
"""

import argparse
import os
import math
import random

import numpy as np

from common import (CONTACT, EPS, add_to_grid, choose_migration, first_collision,
                    nearby_indices, new_grid, norm, overlaps, print_summary,
                    random_unit_vector, unit, write_fastmm)


def contact_circle(c1, c2, q):
    """
    A sphere touching both c1 and c2 has its center on the circle
    {x : |x-c1| = |x-c2| = 2}.  Return the circle's center o, radius
    rho, and orthonormal vectors e1, e2 in its plane, with e1 pointing
    from o to the current position q.
    """
    axis = unit(c2 - c1)
    d = norm(c2 - c1)
    o = 0.5 * (c1 + c2)
    rho = math.sqrt(max(0.0, CONTACT*CONTACT - 0.25*d*d))
    e1 = unit(q - o)
    e2 = np.cross(axis, e1)
    return o, rho, e1, e2


def circle_point(o, rho, e1, e2, phi):
    return o + rho * (math.cos(phi)*e1 + math.sin(phi)*e2)


def third_contact_candidates(o, rho, e1, e2, c3):
    """
    Find where a sphere rolling around the contact circle first touches
    a sphere at c3, rolling in the +phi and in the -phi direction.

    On the circle, |x(phi)-c3|^2 = 4 reduces to
        A cos(phi) + B sin(phi) = C.
    Returns a list of (phi, point); phi < 0 means rolling backward.
    """
    w = o - c3
    A_ = float(np.dot(w, e1))
    B_ = float(np.dot(w, e2))
    C_ = (CONTACT*CONTACT - float(np.dot(w, w)) - rho*rho) / (2.0 * rho)
    M = math.hypot(A_, B_)
    if M < EPS or abs(C_) > M:
        return []

    psi = math.atan2(B_, A_)
    half = math.acos(max(-1.0, min(1.0, C_ / M)))
    r1 = (psi - half) % (2.0 * math.pi)
    r2 = (psi + half) % (2.0 * math.pi)
    lo, hi = min(r1, r2), max(r1, r2)

    # The start (phi=0) is outside the region touching c3, so rolling
    # forward first meets c3 at lo, and rolling backward at hi.
    forward = lo
    backward = -(2.0 * math.pi - hi)
    return [(forward, circle_point(o, rho, e1, e2, forward)),
            (backward, circle_point(o, rho, e1, e2, backward))]


def circle_path_is_clear(o, rho, e1, e2, phi, centers, grid, ignore):
    """
    Check that the sphere rolling from phi=0 to phi around the contact
    circle does not intersect any sphere other than those in ignore.
    The path is checked at points about 0.08 apart.
    """
    n = max(8, int(math.ceil(rho * abs(phi) / 0.08)))
    for k in range(1, n+1):
        p = circle_point(o, rho, e1, e2, phi * k / n)
        if overlaps(p, centers, grid, ignore=ignore):
            return False
    return True


def choose_second_migration(c1_index, c2_index, q, centers, grid):
    """
    The monomer at q touches spheres c1_index and c2_index.  Roll it
    over both, around their contact circle, and choose the nearest
    accessible third contact.
    """
    c1 = centers[c1_index]
    c2 = centers[c2_index]
    o, rho, e1, e2 = contact_circle(c1, c2, q)
    if rho < EPS:
        return None, None

    candidates = []

    # Any third-contact sphere must be within rho+2 of the circle center.
    for m in nearby_indices(grid, o, 2.0, rho + CONTACT + EPS):
        if m == c1_index or m == c2_index:
            continue

        # Already touching a third sphere: no migration needed.
        if norm(centers[m] - q) <= CONTACT + 1.0e-7:
            return q, m

        if norm(centers[m] - o) > rho + CONTACT + EPS:
            continue

        for phi, p in third_contact_candidates(o, rho, e1, e2, centers[m]):
            candidates.append((rho * abs(phi), phi, m, p))

    candidates.sort(key=lambda x: x[0])

    for path, phi, m, p in candidates:
        # p must touch c1, c2 and m and must not overlap any other sphere.
        if overlaps(p, centers, grid, ignore=(c1_index, c2_index, m)):
            continue
        if circle_path_is_clear(o, rho, e1, e2, phi, centers, grid,
                                (c1_index, c2_index, m)):
            return p, m

    return None, None


# Generated aggregates go in server/data/, next to this script.
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def generate_bam2(N, seed=1, on_fail="stay"):
    if N < 2:
        raise ValueError("N must be at least 2.")
    if N & (N-1):
        raise ValueError("N must be a power of two.")

    rng = random.Random(seed)

    centers = np.zeros((N, 3), dtype=float)
    grid = new_grid()
    n_stay = 0
    n_retry = 0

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

        for _ in range(200):
            # First migration, as for BAM1.
            first_j, p_first = first_collision(centers[:i], rng, com, bounding_R)
            q, second_j = choose_migration(first_j, p_first, centers[:i], grid)
            if q is None:
                continue

            # Monomer 3 makes only the first migration.
            if i < 3:
                break

            # Second migration, to a third contact.
            q3, third_j = choose_second_migration(first_j, second_j, q,
                                                  centers[:i], grid)
            if q3 is not None:
                q = q3
                break
            if on_fail == "stay":
                n_stay += 1
                break
            n_retry += 1
        else:
            raise RuntimeError(
                f"Failed to find BAM2 migration at monomer {i+1}. "
                "Try a different seed."
            )

        centers[i] = q
        add_to_grid(grid, q, i, 2.0)

        if (i+1) % 1024 == 0:
            print(f"Generated {i+1}/{N} monomers")

    return centers, n_stay, n_retry


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=32768)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--size-parameter", type=float, default=1.0)
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--on-fail", choices=["stay", "retry"], default="stay")
    ap.add_argument("--output", default=os.path.relpath(os.path.join(DATA_DIR, "BAM2_32768_FASTMM.dat")))
    args = ap.parse_args()

    centers, n_stay, n_retry = generate_bam2(args.N, args.seed, args.on_fail)
    write_fastmm(args.output, centers, args.size_parameter, args.scale)
    print_summary("BAM2", centers, args.seed, args.size_parameter, args.output)
    print(f"No third contact  : {n_stay} kept BAM1 position, {n_retry} retried")


if __name__ == "__main__":
    main()

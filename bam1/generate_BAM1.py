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
uses a different length unit, multiply x,y,z by the desired monomer
radius.

The first column is set to SIZE_PARAMETER (default 1.0), as in the
user's FASTMM example.

This is an independent implementation of the published BAM1 growth
rule; it is not a bit-for-bit reproduction of Draine's historical
random realizations.
"""

import argparse
import math
import random
from collections import defaultdict

import numpy as np


# Geometry is normalized to monomer radius a = 1.
A = 1.0
CONTACT = 2.0 * A
EPS = 1.0e-8


def norm(v):
    return math.sqrt(sum(q*q for q in v))


def unit(v):
    n = norm(v)
    if n == 0:
        return np.array([1.0, 0.0, 0.0])
    return np.asarray(v, dtype=float) / n


def random_unit_vector(rng):
    z = rng.uniform(-1.0, 1.0)
    phi = rng.uniform(0.0, 2.0 * math.pi)
    s = math.sqrt(max(0.0, 1.0 - z*z))
    return np.array([s * math.cos(phi), s * math.sin(phi), z])


def add_to_grid(grid, p, i, cell_size):
    key = tuple(np.floor(p / cell_size).astype(int))
    grid[key].append(i)


def nearby_indices(grid, p, cell_size, reach):
    c = np.floor(p / cell_size).astype(int)
    n = int(math.ceil(reach / cell_size))
    for ix in range(c[0]-n, c[0]+n+1):
        for iy in range(c[1]-n, c[1]+n+1):
            for iz in range(c[2]-n, c[2]+n+1):
                for j in grid.get((ix, iy, iz), ()):
                    yield j


def overlaps(p, centers, grid, ignore, reach=CONTACT):
    """True if a new unit-radius sphere at p overlaps an existing sphere."""
    for j in nearby_indices(grid, p, 2.0, reach + EPS):
        if j == ignore:
            continue
        d2 = float(np.dot(p - centers[j], p - centers[j]))
        if d2 < (CONTACT - EPS) ** 2:
            return True
    return False


def ray_sphere_first_hit(origin, direction, center):
    """
    Return the distance t>=0 to the first intersection of
    origin+t*direction with a radius-2 sphere, or None.
    """
    oc = origin - center
    b = float(np.dot(oc, direction))
    c = float(np.dot(oc, oc) - CONTACT*CONTACT)
    disc = b*b - c
    if disc < 0:
        return None
    s = math.sqrt(max(0.0, disc))
    t1 = -b - s
    t2 = -b + s
    if t1 >= 0:
        return t1
    if t2 >= 0:
        return t2
    return None


def first_collision(centers, grid, direction, rng, bounding_radius):
    """
    Generate a random rectilinear trajectory and find its first
    collision with the aggregate.

    A random direction is selected. The trajectory impact point is
    sampled uniformly in a disk normal to that direction, large enough
    to contain the aggregate.
    """
    # Rejection sampling over a disk containing the aggregate.
    # A small margin avoids grazing numerical failures.
    R = bounding_radius + 2.5
    for _ in range(20000):
        u = random_unit_vector(rng)
        # Make an orthonormal basis perpendicular to u.
        tmp = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(tmp, u)) > 0.9:
            tmp = np.array([0.0, 1.0, 0.0])
        e1 = unit(tmp - np.dot(tmp, u) * u)
        e2 = np.cross(u, e1)

        rr = R * math.sqrt(rng.random())
        ph = 2.0 * math.pi * rng.random()
        b = rr * (math.cos(ph)*e1 + math.sin(ph)*e2)

        # Start well before the aggregate along -u.
        origin = b - R * 2.0 * u

        best_t = float("inf")
        best_j = None
        for j in nearby_indices(grid, b, 2.0, R + 2.0):
            t = ray_sphere_first_hit(origin, u, centers[j])
            if t is not None and t < best_t:
                best_t = t
                best_j = j

        if best_j is not None:
            p = origin + best_t * u
            return best_j, p

    raise RuntimeError("Could not find a ballistic trajectory hitting the aggregate.")


def migration_candidates(c1, c2, p_first):
    """
    Find the point on the sphere |p-c1|=2 that is closest to p_first
    while also satisfying |p-c2|=2.

    The intersection is a circle. We return the point on that circle
    giving the shortest spherical migration from p_first, and the
    antipodal alternative.
    """
    dvec = c2 - c1
    d = norm(dvec)

    if d < EPS or d > 4.0 + EPS or d < EPS:
        return []

    u = dvec / d
    R = CONTACT

    # Intersection circle of two radius-R spheres:
    # center = c1 + (d/2) u
    h = d / 2.0
    rho2 = R*R - h*h
    if rho2 < -EPS:
        return []
    rho = math.sqrt(max(0.0, rho2))

    v = unit(p_first - c1)
    vp = v - np.dot(v, u) * u
    nv = norm(vp)

    if nv < EPS:
        # First-contact direction is parallel to the line joining c1,c2.
        # Any direction in the intersection circle is equivalent.
        tmp = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(tmp, u)) > 0.9:
            tmp = np.array([0.0, 1.0, 0.0])
        w = unit(tmp - np.dot(tmp, u) * u)
    else:
        w = vp / nv

    q = c1 + h*u + rho*w
    q2 = c1 + h*u - rho*w
    return [q, q2]


def arc_points(c1, p0, p1, n):
    """
    Sample the shorter great-circle arc on the radius-2 sphere.
    """
    v0 = unit(p0 - c1)
    v1 = unit(p1 - c1)
    dot = max(-1.0, min(1.0, float(np.dot(v0, v1))))
    theta = math.acos(dot)

    if theta < 1e-12:
        return [p0]

    # Spherical linear interpolation.
    s = math.sin(theta)
    pts = []
    for k in range(1, n+1):
        t = k / n
        a = math.sin((1-t)*theta) / s
        b = math.sin(t*theta) / s
        v = unit(a*v0 + b*v1)
        pts.append(c1 + CONTACT*v)
    return pts


def path_is_clear(c1, p0, p1, centers, grid, first_j, second_j):
    """
    Check that the migrating sphere does not intersect another sphere
    along the shortest arc. The endpoints are allowed to touch the
    first and second contacted spheres.
    """
    arc_len = CONTACT * math.acos(
        max(-1.0, min(1.0,
                       float(np.dot(unit(p0-c1), unit(p1-c1)))))
    )
    n = max(8, int(math.ceil(arc_len / 0.08)))

    for p in arc_points(c1, p0, p1, n):
        for j in nearby_indices(grid, p, 2.0, CONTACT + EPS):
            if j == first_j or j == second_j:
                continue
            d2 = float(np.dot(p-centers[j], p-centers[j]))
            if d2 < (CONTACT-EPS)**2:
                return False
    return True


def choose_migration(c1_index, p_first, centers, grid):
    """
    Search neighboring spheres of the first-contact sphere and choose
    the nearest accessible second contact.
    """
    c1 = centers[c1_index]
    candidates = []

    # Any second-contact sphere must have center separation <=4.
    for j in nearby_indices(grid, c1, 2.0, 4.0 + EPS):
        if j == c1_index:
            continue

        d = norm(centers[j] - c1)
        if d > 4.0 + EPS or d < EPS:
            continue

        for q in migration_candidates(c1, centers[j], p_first):
            # q itself must not overlap a third sphere.
            if overlaps(q, centers, grid, ignore=c1_index, reach=CONTACT):
                # overlaps() would also see second_j; this is handled
                # below by a direct check in the calling loop.
                pass

            angle = math.acos(max(-1.0, min(1.0,
                float(np.dot(unit(p_first-c1), unit(q-c1))))))
            path = CONTACT * angle

            # Store candidate; collision/path checking is done below.
            candidates.append((path, j, q))

    candidates.sort(key=lambda x: x[0])

    for path, j, q in candidates:
        # q must touch j and c1 and must not overlap any other sphere.
        good = True
        for k in nearby_indices(grid, q, 2.0, CONTACT + EPS):
            if k == c1_index or k == j:
                continue
            d2 = float(np.dot(q-centers[k], q-centers[k]))
            if d2 < (CONTACT-EPS)**2:
                good = False
                break
        if not good:
            continue

        if path_is_clear(c1, p_first, q, centers, grid,
                         c1_index, j):
            return q, j

    return None, None


def porosity(centers):
    """
    Estimate Shen et al.-style porosity using the radius of the
    smallest sphere centered at the aggregate center of mass that
    contains all monomers. This is a simple reproducible macro-
    porosity estimate, not necessarily identical to every historical
    porosity convention.
    """
    c = centers.mean(axis=0)
    rmax = max(norm(p-c) for p in centers) + A
    v_agg = 4.0/3.0 * math.pi * rmax**3
    v_mono = len(centers) * 4.0/3.0 * math.pi * A**3
    return 1.0 - v_mono/v_agg, rmax, c


def generate_bam1(N, seed=1):
    if N < 2:
        raise ValueError("N must be at least 2.")
    if N & (N-1):
        raise ValueError("N must be a power of two.")

    rng = random.Random(seed)

    centers = np.zeros((N, 3), dtype=float)
    grid = defaultdict(list)

    # Monomer 1 at origin.
    centers[0] = (0.0, 0.0, 0.0)
    add_to_grid(grid, centers[0], 0, 2.0)

    # Monomer 2: random contact direction.
    d = random_unit_vector(rng)
    centers[1] = CONTACT * d
    add_to_grid(grid, centers[1], 1, 2.0)

    current_R = CONTACT

    for i in range(2, N):
        # Estimate a conservative bounding radius from current cluster.
        c = centers[:i].mean(axis=0)
        current_R = max(current_R, max(norm(p-c) for p in centers[:i]) + A)

        first_j, p_first = first_collision(
            centers[:i], grid, random_unit_vector(rng), rng, current_R
        )

        q, second_j = choose_migration(
            first_j, p_first, centers[:i], grid
        )

        if q is None:
            # If no legal migration exists, retry the ballistic
            # trajectory. A valid BAM1 step requires a second contact.
            success = False
            for _ in range(200):
                first_j, p_first = first_collision(
                    centers[:i], grid, random_unit_vector(rng), rng, current_R
                )
                q, second_j = choose_migration(
                    first_j, p_first, centers[:i], grid
                )
                if q is not None:
                    success = True
                    break
            if not success:
                raise RuntimeError(
                    f"Failed to find BAM1 migration at monomer {i+1}. "
                    "Try a different seed."
                )

        centers[i] = q
        add_to_grid(grid, q, i, 2.0)

        if (i+1) % 1024 == 0:
            print(f"Generated {i+1}/{N} monomers")

    return centers


def write_fastmm(filename, centers, size_parameter=1.0):
    with open(filename, "w") as f:
        for p in centers:
            f.write(
                f"{size_parameter:24.16f}"
                f"{p[0]:24.16f}{p[1]:24.16f}{p[2]:24.16f}\n"
            )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=32768)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--size-parameter", type=float, default=1.0)
    ap.add_argument("--output", default="BAM1_32768_FASTMM.dat")
    args = ap.parse_args()

    centers = generate_bam1(args.N, args.seed)

    P, R, com = porosity(centers)
    write_fastmm(args.output, centers, args.size_parameter)

    print("\nFinished.")
    print(f"Monomers          : {len(centers)}")
    print(f"Seed              : {args.seed}")
    print(f"Size parameter    : {args.size_parameter}")
    print(f"R_aggregate       : {R:.6f} monomer radii")
    print(f"Macro porosity    : {P:.4f}")
    print(f"Filling factor    : {1-P:.4f}")
    print(f"Output            : {args.output}")


if __name__ == "__main__":
    main()
#!/usr/bin/env python3
"""
Shared functions for the BAM1 and BAM2 ballistic aggregate generators.

BAM1 = ballistic agglomeration with one migration, and
BAM2 = ballistic agglomeration with two migrations, following
Shen, Draine & Johnson (2008).

Coordinates are in units of the monomer radius.  Thus the monomer
radius is 1.0 in the generated geometry, and two monomers touch when
their centers are CONTACT = 2.0 apart.
"""

import math
import os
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


def perpendicular(u):
    """Return a unit vector perpendicular to the unit vector u."""
    tmp = np.array([1.0, 0.0, 0.0])
    if abs(np.dot(tmp, u)) > 0.9:
        tmp = np.array([0.0, 1.0, 0.0])
    return unit(tmp - np.dot(tmp, u) * u)


def random_unit_vector(rng):
    z = rng.uniform(-1.0, 1.0)
    phi = rng.uniform(0.0, 2.0 * math.pi)
    s = math.sqrt(max(0.0, 1.0 - z*z))
    return np.array([s * math.cos(phi), s * math.sin(phi), z])


def new_grid():
    return defaultdict(list)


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


def overlaps(p, centers, grid, ignore=()):
    """
    True if a new unit-radius sphere at p overlaps an existing sphere.
    Spheres whose indices are in ignore are skipped.
    """
    for j in nearby_indices(grid, p, 2.0, CONTACT + EPS):
        if j in ignore:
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


def first_collision(centers, rng, com, bounding_radius):
    """
    Generate a random rectilinear trajectory and find its first
    collision with the aggregate.

    A random direction is selected. The trajectory impact point is
    sampled uniformly in a disk normal to that direction, centered on
    the aggregate's center of mass, and large enough that every
    monomer can be hit.
    """
    # An incoming sphere touches monomer j when its center passes
    # within CONTACT of c_j, so the disk needs radius R + CONTACT.
    R = bounding_radius + CONTACT
    for _ in range(20000):
        u = random_unit_vector(rng)
        e1 = perpendicular(u)
        e2 = np.cross(u, e1)

        rr = R * math.sqrt(rng.random())
        ph = 2.0 * math.pi * rng.random()
        b = com + rr * (math.cos(ph)*e1 + math.sin(ph)*e2)

        # Start well before the aggregate along -u.
        origin = b - R * 2.0 * u

        # Only spheres whose centers lie within CONTACT of the
        # trajectory line can be hit; find them all at once.
        oc = centers - origin
        t_par = oc @ u
        perp2 = np.einsum("ij,ij->i", oc, oc) - t_par * t_par
        near = np.nonzero(perp2 < CONTACT * CONTACT)[0]

        best_t = float("inf")
        best_j = None
        for j in near:
            t = ray_sphere_first_hit(origin, u, centers[j])
            if t is not None and t < best_t:
                best_t = t
                best_j = int(j)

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

    if d < EPS or d > 2.0 * CONTACT + EPS:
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
        w = perpendicular(u)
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
        if overlaps(p, centers, grid, ignore=(first_j, second_j)):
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
    for j in nearby_indices(grid, c1, 2.0, 2.0 * CONTACT + EPS):
        if j == c1_index:
            continue

        d = norm(centers[j] - c1)
        if d > 2.0 * CONTACT + EPS or d < EPS:
            continue

        for q in migration_candidates(c1, centers[j], p_first):
            angle = math.acos(max(-1.0, min(1.0,
                float(np.dot(unit(p_first-c1), unit(q-c1))))))
            path = CONTACT * angle
            candidates.append((path, j, q))

    candidates.sort(key=lambda x: x[0])

    for path, j, q in candidates:
        # q must touch j and c1 and must not overlap any other sphere.
        if overlaps(q, centers, grid, ignore=(c1_index, j)):
            continue
        if path_is_clear(c1, p_first, q, centers, grid, c1_index, j):
            return q, j

    return None, None


def equivalent_ellipsoid(centers):
    """
    Semi-axes (a, b, c) of the uniform-density ellipsoid with the same
    mass and principal moments of inertia as the aggregate, including
    each monomer's own moment of inertia 2/5 m A^2.
    """
    N = len(centers)
    r = centers - centers.mean(axis=0)
    inertia = np.sum(r*r) * np.eye(3) - r.T @ r
    inertia += N * 0.4 * A*A * np.eye(3)
    I1, I2, I3 = np.linalg.eigvalsh(inertia)
    a2 = 2.5 / N * (I2 + I3 - I1)
    b2 = 2.5 / N * (I3 + I1 - I2)
    c2 = 2.5 / N * (I1 + I2 - I3)
    return tuple(sorted(math.sqrt(x) for x in (a2, b2, c2)))


def porosity(centers):
    """
    Porosity as defined by Shen, Draine & Johnson (2008):

        P = 1 - (a_eff / R_abc)^3

    where a_eff = N^(1/3) A is the radius of a sphere with the same
    solid volume, and R_abc = (abc)^(1/3) is the radius of a sphere
    with the same volume as the equivalent ellipsoid.
    """
    a, b, c = equivalent_ellipsoid(centers)
    R_abc = (a * b * c) ** (1.0 / 3.0)
    a_eff = len(centers) ** (1.0 / 3.0) * A
    return 1.0 - (a_eff / R_abc)**3, R_abc, centers.mean(axis=0)


def radius_of_gyration(centers):
    r = centers - centers.mean(axis=0)
    return math.sqrt(float(np.sum(r*r)) / len(centers))


def build_grid(centers):
    grid = new_grid()
    for i, p in enumerate(centers):
        add_to_grid(grid, p, i, 2.0)
    return grid


def contact_numbers(centers, tol=1.0e-6):
    """Number of touching neighbors (center distance <= 2+tol) of each monomer."""
    grid = build_grid(centers)
    n = np.zeros(len(centers), dtype=int)
    for i, p in enumerate(centers):
        for j in nearby_indices(grid, p, 2.0, CONTACT + tol):
            if j != i and norm(centers[j] - p) <= CONTACT + tol:
                n[i] += 1
    return n


def min_separation(centers):
    """Smallest center-to-center distance; must be >= 2 for a valid aggregate."""
    grid = build_grid(centers)
    best = float("inf")
    for i, p in enumerate(centers):
        for j in nearby_indices(grid, p, 2.0, CONTACT + 1.0):
            if j > i:
                best = min(best, norm(centers[j] - p))
    return best


def write_fastmm(filename, centers, size_parameter=1.0, scale=1.0):
    # Create the output folder (e.g. data/) if it does not exist yet.
    folder = os.path.dirname(filename)
    if folder:
        os.makedirs(folder, exist_ok=True)

    with open(filename, "w") as f:
        for p in centers:
            p = p * scale
            f.write(
                f"{size_parameter:24.16f}"
                f"{p[0]:24.16f}{p[1]:24.16f}{p[2]:24.16f}\n"
            )


def read_fastmm(filename):
    """Return the monomer centers (N x 3) and the size-parameter column."""
    data = np.loadtxt(filename, ndmin=2)
    return data[:, 1:4].copy(), data[:, 0].copy()


def print_summary(name, centers, seed, size_parameter, output):
    P, R, com = porosity(centers)
    nc = contact_numbers(centers)
    print("\nFinished.")
    print(f"Rule              : {name}")
    print(f"Monomers          : {len(centers)}")
    print(f"Seed              : {seed}")
    print(f"Size parameter    : {size_parameter}")
    print(f"R_abc             : {R:.6f} monomer radii")
    print(f"R_gyration        : {radius_of_gyration(centers):.6f} monomer radii")
    print(f"Porosity          : {P:.4f}")
    print(f"Filling factor    : {1-P:.4f}")
    print(f"Min separation    : {min_separation(centers):.10f}")
    print(f"Contacts          : mean {nc.mean():.3f}, min {nc.min()}")
    print(f"Output            : {output}")
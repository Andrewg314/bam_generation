# BAM1

### Generates BAM1 ballistic aggregates for FASTMM.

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

### Functions

- `norm(v)` : returns the Euclidean norm (length) of the vector `v`
- `unit(v)` : returns the unit vector of `v` as a float array; if `v` is the zero vector, returns `[1, 0, 0]` instead
- `random_unit_vector(rng)` : returns a unit vector in `R³` with a direction drawn uniformly at random over the sphere, using the random generator `rng`
- `add_to_grid(grid, p, i, cell_size)` : adds index `i` to the spatial-hash grid cell that contains point `p`, where each cell is a cube with side `cell_size`
- `nearby_indices(grid, p, cell_size, reach)` : yields the indices of all spheres stored in grid cells within `reach` of point `p` (a fast neighbor search; it may include some spheres slightly farther than `reach`)
- `overlaps(p, centers, grid, ignore, reach=CONTACT)` : returns `True` if a sphere placed at `p` would overlap any existing sphere (center distance less than `CONTACT`), skipping the sphere with index `ignore`
- `ray_sphere_first_hit(origin, direction, center)` : returns the distance `t ≥ 0` along the ray `origin + t·direction` to its first intersection with the sphere of radius `CONTACT` around `center`, or `None` if the ray misses
- `first_collision(centers, grid, direction, rng, bounding_radius)` : fires a random straight-line trajectory at the aggregate, aimed uniformly over a disk that covers it, and returns `(j, p)`: the index `j` of the first sphere hit and the contact position `p` of the incoming sphere; retries up to 20000 times and raises `RuntimeError` if nothing is hit
- `migration_candidates(c1, c2, p_first)` : returns the two points that are distance `CONTACT` from both `c1` and `c2` and lie closest to and farthest from `p_first` on the circle where the two contact spheres intersect (the possible spots where the new sphere touches both); returns `[]` if the spheres are too far apart or coincide
- `arc_points(c1, p0, p1, n)` : returns `n` evenly spaced points along the shorter great-circle arc from `p0` to `p1` on the sphere of radius `CONTACT` around `c1` (spherical linear interpolation, slerp); returns `[p0]` if the two points coincide
- `path_is_clear(c1, p0, p1, centers, grid, first_j, second_j)` : returns `True` if the new sphere can roll along the arc from `p0` to `p1` around `c1` without overlapping any sphere other than `first_j` and `second_j`; the arc is checked at points about 0.08 apart
- `choose_migration(c1_index, p_first, centers, grid)` : after the first contact with sphere `c1_index` at `p_first`, finds the shortest roll over that sphere that brings the new sphere into contact with a second sphere, with no overlaps at the final position or along the way; returns `(q, j)`, the final position and the second sphere's index, or `(None, None)` if no valid roll exists
- `porosity(centers)` : estimates the aggregate's porosity as `1 − (total monomer volume / volume of the smallest sphere centered at the center of mass that contains every monomer)`; returns `(porosity, rmax, center_of_mass)`
- `generate_bam1(N, seed=1)` : builds a BAM1 (ballistic aggregation with one migration) aggregate of `N` monomers, where `N` must be a power of two ≥ 2; each new monomer is fired at the cluster, hits it, then rolls to touch a second monomer; returns an `N × 3` array of monomer centers and raises `RuntimeError` if a valid placement can't be found
- `write_fastmm(filename, centers, size_parameter=1.0)` : writes the monomer centers to `filename` in FaSTMM input format, one line per monomer: `size_parameter x y z`, each field 24 characters wide with 16 decimal places
- `main()` : command-line entry point; reads the options `--N` (number of monomers, default `32768`), `--seed` (random seed, default `1`), `--size-parameter` (default `1.0`) and `--output` (default `BAM1_32768_FASTMM.dat`), builds the aggregate with `generate_bam1`, writes it to the output file with `write_fastmm`, and prints a summary: monomer count, seed, size parameter, aggregate radius, macro porosity, filling factor (`1 − porosity`) and the output file name



### How it works

`main()` reads the command-line options and calls `generate_bam1(N, seed)`, which grows the aggregate one monomer at a time:
 
1. **Start the cluster.** Monomer 1 is placed at the origin. Monomer 2 is placed touching it, in a direction from `random_unit_vector`. Each monomer's index is stored in a spatial grid with `add_to_grid`, so later neighbor searches with `nearby_indices` only check nearby spheres.
2. **Fire a new monomer.** The cluster's current radius is estimated from its center of mass. `first_collision` picks a random direction and a random aim point on a disk wide enough to cover the cluster, then uses `ray_sphere_first_hit` to find the first sphere the incoming monomer would hit. This gives the first-contact sphere `j` and the contact position `p_first`.
3. **Roll to a second contact.** `choose_migration` looks at every sphere within distance 4 of the first-contact sphere. For each one, `migration_candidates` finds the spots where the new monomer would touch both spheres. The candidates are sorted by rolling distance, and the first one that overlaps no other sphere at its final position, and whose rolling path is clear (`path_is_clear`, sampled with `arc_points`), is chosen.
4. **Retry if needed.** If no valid roll exists, a new trajectory is fired, up to 200 times. If all of them fail, a `RuntimeError` asks you to try a different seed.
5. **Place the monomer** at its final position, add it to the grid, and repeat from step 2 until there are `N` monomers. Progress is printed every 1024 monomers.
6. **Finish.** `main()` computes the porosity with `porosity`, writes the file with `write_fastmm`, and prints a summary.

### How to run

```
pip install numpy
python generate_BAM1.py --N 4096 --seed 7 --output BAM1_4096_FASTMM.dat
```

| Option | Default | Description |
| --- | --- | --- |
| `--N` | `32768` | Number of monomers; must be a power of two ≥ 2 |
| `--seed` | `1` | Random seed; the same seed and `N` always give the same aggregate |
| `--size-parameter` | `1.0` | Value written in the first column of every output line |
| `--output` | `BAM1_32768_FASTMM.dat` | Output file name |
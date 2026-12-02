# Ballistic aggregates (BAM1, BAM2)
 
### Generates BAM1 and BAM2 ballistic aggregates for FASTMM, and visualizes them.
 
The growth rules follow Shen, Draine & Johnson (2008), using equal-size spheres:
 
- BAM1 (one migration): after first contact, monomers 3 and later roll/slide over the first-contact sphere to touch a second sphere, along the shortest path. If more than one second contact is possible, the nearest is chosen.
- BAM2 (two migrations): monomers 2 and 3 are added as in BAM1. Monomers 4 and later do the BAM1 roll, then roll over both contacted spheres to touch a third sphere, again along the shortest path.
Output format:
 
    size_parameter    x    y    z
 
Coordinates are in units of the monomer radius.  Thus the monomer
radius is 1.0 in the generated geometry.  If your FASTMM convention
uses a different length unit, use `--scale` to multiply x,y,z by the
desired monomer radius.
 
The first column is set to SIZE_PARAMETER (default 1.0), as in the
user's FASTMM example.
 
This is an independent implementation of the published growth
rules; it is not a bit-for-bit reproduction of Draine's historical
random realizations.
 
### Files
 
- `server/` : the generators and the export script
  - `data/` : the generated `.dat` files (created on first run)
  - `common.py` : functions shared by both generators (geometry, spatial grid, ballistic arrival, the first migration, porosity and other diagnostics, file I/O)
  - `bam1.py` : generates BAM1 aggregates
  - `bam2.py` : generates BAM2 aggregates; adds the second migration
  - `export_data.py` : reads any FASTMM file, computes its diagnostics, and writes them as JSON for the viewer; it does not need to know how the aggregate was grown
  - `requirements.txt` : the Python libraries needed to run the code
- `client/` : the viewer, a Vite + React + TypeScript app that shows the exported aggregates in 3D
### Functions in `common.py`
 
- `norm(v)` : returns the Euclidean norm (length) of the vector `v`
- `unit(v)` : returns the unit vector of `v` as a float array; if `v` is the zero vector, returns `[1, 0, 0]` instead
- `perpendicular(u)` : returns a unit vector perpendicular to the unit vector `u`
- `random_unit_vector(rng)` : returns a unit vector in $\mathbb{R}^3$ with a direction drawn uniformly at random over the sphere, using the random generator `rng`
- `new_grid()` : returns an empty spatial-hash grid
- `add_to_grid(grid, p, i, cell_size)` : adds index `i` to the spatial-hash grid cell that contains point `p`, where each cell is a cube with side `cell_size`
- `nearby_indices(grid, p, cell_size, reach)` : yields the indices of all spheres stored in grid cells within `reach` of point `p` (a fast neighbor search; it may include some spheres slightly farther than `reach`)
- `overlaps(p, centers, grid, ignore=())` : returns `True` if a sphere placed at `p` would overlap any existing sphere (center distance less than `CONTACT`), skipping the spheres whose indices are in `ignore`
- `ray_sphere_first_hit(origin, direction, center)` : returns the distance $t \ge 0$ along the ray $\text{origin} + t \cdot \text{direction}$ to its first intersection with the sphere of radius `CONTACT` around `center`, or `None` if the ray misses
- `first_collision(centers, rng, com, bounding_radius)` : fires a random straight-line trajectory at the aggregate, aimed uniformly over a disk centered on the center of mass `com` with radius `bounding_radius + CONTACT`, so every monomer can be hit; returns `(j, p)`: the index `j` of the first sphere hit and the contact position `p` of the incoming sphere. Retries up to 20000 times and raises `RuntimeError` if nothing is hit
- `migration_candidates(c1, c2, p_first)` : returns the two points that are distance `CONTACT` from both `c1` and `c2` and lie closest to and farthest from `p_first` on the circle where the two contact spheres intersect (the possible spots where the new sphere touches both); returns `[]` if the spheres are too far apart or coincide
- `arc_points(c1, p0, p1, n)` : returns `n` evenly spaced points along the shorter great-circle arc from `p0` to `p1` on the sphere of radius `CONTACT` around `c1` (spherical linear interpolation, slerp); returns `[p0]` if the two points coincide
- `path_is_clear(c1, p0, p1, centers, grid, first_j, second_j)` : returns `True` if the new sphere can roll along the arc from `p0` to `p1` around `c1` without overlapping any sphere other than `first_j` and `second_j`; the arc is checked at points about 0.08 apart
- `choose_migration(c1_index, p_first, centers, grid)` : the first migration (BAM1). After the first contact with sphere `c1_index` at `p_first`, finds the shortest roll over that sphere that brings the new sphere into contact with a second sphere, with no overlaps at the final position or along the way; returns `(q, j)`, the final position and the second sphere's index, or `(None, None)` if no valid roll exists
- `equivalent_ellipsoid(centers)` : returns the semi-axes `(a, b, c)` of the uniform-density ellipsoid with the same mass and principal moments of inertia as the aggregate
- `porosity(centers)` : returns `(porosity, R_abc, center_of_mass)`, with the porosity $P = 1 - (a_{\text{eff}} / R_{abc})^3$ as defined by Shen, Draine & Johnson (2008); $R_{abc} = (abc)^{1/3}$ from `equivalent_ellipsoid`, and $a_{\text{eff}} = N^{1/3}$ is the radius of a sphere with the same solid volume
- `radius_of_gyration(centers)` : returns the radius of gyration of the monomer centers
- `build_grid(centers)` : returns a spatial-hash grid containing all monomers
- `contact_numbers(centers, tol=1e-6)` : returns the number of touching neighbors of each monomer (center distance $\le 2 + \text{tol}$)
- `min_separation(centers)` : returns the smallest center-to-center distance in the aggregate; it must be $\ge 2$ for a valid aggregate
- `write_fastmm(filename, centers, size_parameter=1.0, scale=1.0)` : writes the monomer centers to `filename` in FaSTMM input format, one line per monomer: `size_parameter x y z`, each field 24 characters wide with 16 decimal places; `x, y, z` are multiplied by `scale`; creates the output folder if it does not exist
- `read_fastmm(filename)` : reads a FaSTMM file and returns `(centers, size_parameter_column)`
- `print_summary(name, centers, seed, size_parameter, output)` : prints the run summary: rule, monomer count, seed, size parameter, $R_{abc}$, radius of gyration, porosity, filling factor ($1 - P$), minimum separation, mean and minimum contact number, and the output file name
### Functions in `bam1.py`
 
- `generate_bam1(N, seed=1)` : builds a BAM1 aggregate of `N` monomers, where $N$ must be a power of two $\ge 2$; each new monomer is fired at the cluster, hits it, then rolls to touch a second monomer; returns an $N \times 3$ array of monomer centers and raises `RuntimeError` if a valid placement can't be found
- `main()` : command-line entry point; reads the options, builds the aggregate with `generate_bam1`, writes it with `write_fastmm`, and prints a summary with `print_summary`
### Functions in `bam2.py`
 
- `contact_circle(c1, c2, q)` : a sphere touching both `c1` and `c2` has its center on the circle $\lbrace x : \lvert x - c_1 \rvert = \lvert x - c_2 \rvert = 2 \rbrace$; returns the circle's center `o`, radius `rho`, and unit vectors `e1, e2` in its plane, with `e1` pointing from `o` to the current position `q`
- `circle_point(o, rho, e1, e2, phi)` : returns the point at angle `phi` on the contact circle
- `third_contact_candidates(o, rho, e1, e2, c3)` : returns the points where a sphere rolling around the contact circle first touches the sphere at `c3`, rolling forward and backward, as a list of `(phi, point)`; a negative `phi` means rolling backward. Returns `[]` if the rolling sphere never touches `c3`
- `circle_path_is_clear(o, rho, e1, e2, phi, centers, grid, ignore)` : returns `True` if the sphere can roll around the contact circle from angle 0 to `phi` without overlapping any sphere other than those in `ignore`; the path is checked at points about 0.08 apart
- `choose_second_migration(c1_index, c2_index, q, centers, grid)` : the second migration (BAM2). The monomer at `q` touches spheres `c1_index` and `c2_index`; finds the shortest roll over both that brings it into contact with a third sphere, with no overlaps at the final position or along the way. Returns `(p, m)`, the final position and the third sphere's index. Returns `(q, m)` without moving if `q` already touches a third sphere, or `(None, None)` if no valid roll exists
- `generate_bam2(N, seed=1, on_fail="stay")` : builds a BAM2 aggregate of `N` monomers, where $N$ must be a power of two $\ge 2$; returns `(centers, n_stay, n_retry)`, where `n_stay` and `n_retry` count monomers whose second migration found no third contact. `on_fail` sets what happens then (see below)
- `main()` : command-line entry point; reads the options, builds the aggregate with `generate_bam2`, writes it with `write_fastmm`, and prints a summary with `print_summary` plus the number of monomers with no third contact
Constants (in `common.py`): `A = 1` (monomer radius), `CONTACT = 2` (center distance of touching monomers), `EPS = 1e-8` (numerical tolerance).
 
### Functions in `export_data.py`
 
- `load(path, scale=1.0)` : reads a FASTMM file and divides the coordinates by `scale`, so they are in monomer radii; warns if monomers overlap, which usually means the file uses other units
- `analyse(path, scale=1.0)` : loads a file and computes the monomer positions and contact numbers that the viewer uses, plus the shape statistics (porosity, filling factor, $R_{abc}$, $a_{\text{eff}}$, radius of gyration, semi-axes, minimum separation) that are printed and saved in the JSON; returns them as a dict
- `update_manifest(outdir, entries)` : adds the exported aggregates to `outdir/manifest.json`, replacing any existing entry with the same name
- `main()` : command-line entry point; reads the options, writes `<name>.json` for each input file with `analyse`, updates the manifest with `update_manifest`, and prints a summary for each file
### Viewer files (`client/src/`)
 
```
src/
├── components/
│   ├── Tex/
│   │   └── Tex.tsx
│   └── Viewer3D/
│       ├── Viewer3D.css
│       └── Viewer3D.tsx
├── App.css
├── App.tsx
└── main.tsx
```
 
- `main.tsx` : app entry point; renders `App`
- `App.tsx` : loads `data/manifest.json`, then loads each aggregate when it is first selected; shows the 3D view, with a menu to pick the aggregate
- `App.css` : makes the 3D view fill the window
- `components/Viewer3D/Viewer3D.tsx` : the interactive 3D view of one aggregate, drawn on a canvas
- `components/Tex/Tex.tsx` : renders LaTeX math (such as $a_0$) with KaTeX
Each component's folder holds its `.tsx` and, if it needs any, a `.css`. The viewer uses the browser's default styling; the CSS only positions and sizes things. `Viewer3D.tsx` exports the type of the data it takes (`ViewerData`), and `App.tsx` builds its data type from it. The only package added to the Vite template is `katex`.
 
### How it works
 
`main()` reads the command-line options and calls `generate_bam1(N, seed)` or `generate_bam2(N, seed, on_fail)`, which grow the aggregate one monomer at a time:
 
1. Start the cluster: Monomer 1 is placed at the origin. Monomer 2 is placed touching it, in a direction from `random_unit_vector`. Each monomer's index is stored in a spatial grid with `add_to_grid`, so later neighbor searches with `nearby_indices` only check nearby spheres.
2. Fire a new monomer: The cluster's center of mass and bounding radius are computed. `first_collision` picks a random direction and a random aim point on a disk centered on the center of mass and wide enough to cover the cluster, then uses `ray_sphere_first_hit` to find the first sphere the incoming monomer would hit. This gives the first-contact sphere `j` and the contact position `p_first`.
3. Roll to a second contact (BAM1 and BAM2): `choose_migration` looks at every sphere within distance 4 of the first-contact sphere. For each one, `migration_candidates` finds the spots where the new monomer would touch both spheres. The candidates are sorted by rolling distance, and the first one that overlaps no other sphere at its final position, and whose rolling path is clear (`path_is_clear`, sampled with `arc_points`), is chosen. If no valid roll exists, a new trajectory is fired, up to 200 times. If all of them fail, a `RuntimeError` asks you to try a different seed.
4. Roll to a third contact (BAM2, monomers 4 and later): `choose_second_migration` uses `contact_circle` to find the circle the monomer can roll along while touching both contacted spheres. For every nearby sphere, `third_contact_candidates` finds where the rolling monomer would first touch it, rolling forward and backward. The candidates are sorted by rolling distance, and the first one that overlaps no other sphere at its final position, and whose rolling path is clear (`circle_path_is_clear`), is chosen. The paper does not say what to do if no third contact can be reached, which happens for about 0.5% of monomers. With `--on-fail stay` (the default), the monomer keeps its BAM1 position with two contacts. With `--on-fail retry`, a new trajectory is fired. Both options give the same porosity within the seed-to-seed scatter.
5. Place the monomer at its final position, add it to the grid, and repeat from step 2 until there are `N` monomers. Progress is printed every 1024 monomers.
6. `main()` writes the file with `write_fastmm` and prints a summary with `print_summary`.
`export_data.py` reads each FASTMM file, computes its diagnostics, and writes `<name>.json` into `--outdir`, along with `manifest.json`, the list of exported aggregates. Point `--outdir` at the viewer's `public/data` folder: Vite serves it at `/data`, where the viewer loads it, so no backend server is needed.
 
The viewer shows one aggregate in 3D:
 
- Aggregate: pick which exported aggregate to show
- drag to rotate, shift-drag to pan, scroll to zoom
- Colour: depth, contacts per monomer, growth order, or distance from the center
- Cut-away: peels off the near side to show the interior
- Monomers: show only the first $n$ monomers
- Play growth: replay the aggregation; Speed sets how many monomers are added per second, from 1 up to the whole aggregate in one second, and can be changed while it plays
- hover over a monomer to see its index, contacts, distance from the center and coordinates
### How to run
 
```
pip install -r server/requirements.txt
python server/bam1.py --N <number_of_monomers> --seed <random_seed> --output <output_file>
python server/bam2.py --N <number_of_monomers> --seed <random_seed> --output <output_file>
python server/export_data.py <fastmm_file> [<fastmm_file> ...] --outdir client/public/data
```
 
For example, `python server/bam1.py --N 4096 --seed 7 --output server/data/BAM1_4096_FASTMM.dat` generates a BAM1 aggregate of 4096 monomers using random seed 7 and writes it to `server/data/BAM1_4096_FASTMM.dat`; then `python server/export_data.py server/data/BAM1_4096_FASTMM.dat --outdir client/public/data` makes it available to the viewer. Keep the `.dat` files in `server/data/`; the generators create it if it does not exist. All options are optional; see the tables below for their defaults. N = 32768 takes about 1 minute for BAM1 and 1.5 minutes for BAM2.
 
To start the viewer, after exporting your aggregates into `client/public/data`:
 
```
cd client
npm install
npm run dev
```
 
Generators (`bam1.py`, `bam2.py`)
 
| Option | Default | Description |
| --- | --- | --- |
| `--N` | `32768` | Number of monomers; must be a power of two $\ge 2$ |
| `--seed` | `1` | Random seed; the same seed and `N` always give the same aggregate |
| `--size-parameter` | `1.0` | Value written in the first column of every output line |
| `--scale` | `1.0` | Multiply `x, y, z` by this (the monomer radius in your units) |
| `--output` | `server/data/BAM1_32768_FASTMM.dat` or `server/data/BAM2_32768_FASTMM.dat` | Output file path; missing folders are created |
| `--on-fail` | `stay` | BAM2 only: `stay` or `retry` when no third contact is reachable |
 
Export (`export_data.py`)
 
| Option | Default | Description |
| --- | --- | --- |
| `files` | | One or more FASTMM files |
| `--outdir` | `data` | Where to write the JSON files and `manifest.json`; uske `client/public/data` |
| `--scale` | `1.0` | Monomer radius in the file's length units |
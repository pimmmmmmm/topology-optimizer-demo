# Furniture topology optimizer

A 3D topology optimization of furniture, running live in the browser. Pick a table, bench, stool, chair, lounge chair, pedestal table or wall shelf, choose a material and a load, set the sizes in millimetres, how much material it may use and the smallest feature. A voxel solver then removes material where it carries little load. Read the result as a three-view drawing or as a 3D model you can turn, and export it as an SVG drawing or an STL file in millimetres.

Live page: https://pimmmmmmm.github.io/furniture-topology-optimizer/ (after GitHub Pages is switched on, see below)

## What it solves

A box the size of the piece, a load and supports. The solver minimizes compliance, the inverse of stiffness, for the material share of the free space you choose.

- Table, bench, stool: solid top layer, uniform load on top, four corner feet
- Chair: seat and back are free design space (no flat plates by default, a skin slider adds them), dished and wrapped by the curve slider, a seat load and a push on the back, four feet. Starts at 25 percent material and Medium detail
- Lounge chair: like the chair, lower and wider
- Pedestal table: solid top on a single central foot
- Wall shelf: solid top, uniform load, the back face fixed to a wall

After each run the page checks that a solid path runs from the supports to the load and warns if it does not.

- SIMP with penalization 3, 8-node hexahedral elements, linear elastic, symmetry in x (and in z for table, bench and stool), so only a half or a quarter is solved and mirrored
- Density filter with reflection at the symmetry planes, then Heaviside projection with beta continuation (1 to 16)
- Optimality criteria update with an exact volume bisection
- Warm-started Jacobi preconditioned conjugate gradients, matrix free
- Runs in a Web Worker, so the page stays responsive
- Surface nets on a trilinearly upsampled density field for the 3D model and the STL, silhouettes for the drawing

Medium detail is about 3,600 elements in the solved part and takes roughly 20 to 40 seconds on a normal computer (CG limited to 150 iterations at 5e-3 tolerance, and the run stops when compliance stops moving). Fine takes a few minutes. Chair features below about two cells wide fall apart, so keep the chair at Medium or Fine.

## Real units

Pick oak, aluminium, steel or nylon and a load in kilograms. The page scales the unit solution to estimate the weight and the largest movement under that load. This is a linear estimate for the optimized shape, with no joints and no safety factor.

## What it leaves out (not shown on the page)

One unit material, so results are relative. No stress, buckling or joint check, and no cutter, printer or overhang constraint. The 3D model is a smoothed surface through the voxel result.

## Files

- `index.html` is the built page, the only file GitHub Pages needs
- `src/page.tpl.html` holds the page markup, styles and UI code
- `src/core3d.js` is the 3D solver, the mesher and the STL writer
- `src/core.js` is the 2D contour code the SVG export uses
- `src/three.min.js` is three.js r147 (MIT license), used for the 3D view
- `build.py` stitches `src/` into `index.html`

## Run and build

Open `index.html` in a browser. After editing anything in `src/`, run `python3 build.py`.

## GitHub Pages

In the repository settings, open Pages, choose "Deploy from a branch", pick `main` and the `/ (root)` folder.

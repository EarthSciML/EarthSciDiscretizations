---
title: "cism_vertex"
description: "The 2-D VERTEX grid of a depth-integrated ice-sheet (CISM-style) momentum balance: the vertices of a structured quadrilateral mesh with a cell-centered variable coefficient and a sigma COLUMN attached at each vertex."
esd_kind: "grid"
families: ["finite_volume"]
ops: ["derivative", "integral", "interpolation", "mask"]
bcs: ["none"]
tags: ["esd:grid", "family:finite_volume", "grid:cism_vertex", "axes:i,j,lev", "esd:stencil", "op:derivative", "op:interpolation", "op:mask", "esd:rule", "axes:i,j", "order:2", "stencil_width:1", "bc:none", "spec:9.6.8", "op:integral"]
source: "grids/cism_vertex/grid.esm"
---

The 2-D VERTEX grid of a depth-integrated ice-sheet (CISM-style) momentum balance: the vertices of a structured quadrilateral mesh with a cell-centered variable coefficient and a sigma COLUMN attached at each vertex. Index sets i (size NX) and j (size NY) count the CELLS of the patch - CISM's unstaggered dimensions nx, ny - and both cell-centered fields (the coefficient) and vertex fields are carried on this one [i, j] shape: with the NE-corner convention of CISM's glissade (cell (i,j) has its north-east corner at vertex (i,j)) the vertices are 1..NX-1 x 1..NY-1, exactly glissade's staggered dimension (nx-1, ny-1) (glissade_grid_operators.F90 glissade_gradient: field dimension(nx,ny), df_dx dimension(nx-1,ny-1)), so the last row/column i = NX, j = NY of a vertex field is padding that every vertex rule sets to 0. The vertex gradients are evaluated at every vertex (stencils/cism_vertex_owned) and the staggered second derivatives at the interior vertices 2..NX-2 x 2..NY-2 that have a full 3x3 vertex neighborhood (stencils/cism_vertex_interior). Under this convention the face of vertex (i,j) in the +x direction passes between the cell centers (i+1,j) and (i+1,j+1), and the east/west/north/south face coefficients of every rule on this grid are the two-point means of the cell-centered coefficient over exactly those two cells. The sigma column rides on the vertices: lev (NLAYERS layers) and lev_nodes (NLAYERS+1 interfaces, interface 1 the surface, NLAYERS+1 the bed) follow the column_nonuniform_1d orientation, so the column integral rules of grids/column_nonuniform_1d apply per vertex with the layer measure rebound to the dimensionless sigma layer widths (dsigma[l] = sigma[l+1] - sigma[l], summing to 1); a physical column integral carries the thickness factor inside the integrand, not in the measure. The column GEOMETRY templates are not re-implemented here: this grid imports grids/column_nonuniform_1d/grid.esm at an esm-spec 9.7.7 edge (NLEV closed by the symbolic binding NLEV = NLAYERS, so the imported lev/lev_nodes axes are deep-equal to the ones declared here and dedupe), and `column_cell_center` / `column_cell_thickness` are one-line applications of the imported templates of the same names (renamed col_center / col_thickness at the edge to free the export names). A consumer holding the sigma interface array derives the dimensionless layer midpoints and widths by applying these two templates with the param binding {ze: sigma} - the CISM sig_mid and dsigma of glissade_velo_higher.F90:5634-5636. Free-name contract (resolved in the consuming model): the vertex spacing free names dx and dy (the horizontal cell size, uniform on this grid) and, for the column integral rules, the layer measure `dz` and the surface/top bound free names z_sfc / z_top. Metaparameters are closed at the import edge (esm-spec 9.7.6): NX/NY/NLAYERS with the defaults of the CISM gris20 reference patch (NX = NY = 9 cells, i.e. 8x8 vertices, 10 sigma layers).

## Metaparameters

| Name | Type | Default | Description |
|---|---|---|---|
| `NLAYERS` | integer | `10` | Number of sigma layers of the column attached at each vertex; the interface axis lev_nodes has NLAYERS+1 members (interface 1 the surface, NLAYERS+1 the bed). |
| `NX` | integer | `9` | Number of cells along x (CISM nx); the vertices along x are 1..NX-1. |
| `NY` | integer | `9` | Number of cells along y (CISM ny); the vertices along y are 1..NY-1. |

All sizes are load-time metaparameters (esm-spec §9.7.6): rebind them at the import edge (or through the loader API) and the same files serve every resolution.

## Consumer-supplied free names

<p class="rule-meta"><code>dx</code> <code>dy</code></p>

These names are supplied by the consuming model's scope at evaluation (the keyed-factor / free-name geometry contract); they are neither metaparameters (load-time integers) nor template parameters (bound per apply site).

## Index sets

| Name | Kind | Size |
|---|---|---|
| `i` | interval | \(\mathit{NX}\) |
| `j` | interval | \(\mathit{NY}\) |
| `lev` | interval | \(\mathit{NLAYERS}\) |
| `lev_nodes` | interval | \(\mathit{NLAYERS} + 1\) |

## Geometry templates

| Template | Parameters | Definition | Description |
|---|---|---|---|
| `column_cell_center` | `ze` | \(\operatorname{col\_center}(\mathit{ze} = \mathit{ze})\) | Sigma layer midpoints from the sigma interface array: sig_mid[l] = (ze[l] + ze[l+1]) / 2 over the lev axis, gathering the NLAYERS+1-node interface array ze (shape [lev_nodes]) - the CISM depth = 0.5d0*(sigma(k)+sigma(k+1)) of glissade_velo_higher.F90:5634, the (s - z)/H factor of the Goldberg (2011) DIVA single integral evaluated at the layer center. One application of the column_nonuniform_1d template of the same name (imported above under the rename col_center), so the layer midpoints have exactly one definition in the library. |
| `column_cell_thickness` | `ze` | \(\operatorname{col\_thickness}(\mathit{ze} = \mathit{ze})\) | Sigma layer widths from the sigma interface array: dsigma[l] = ze[l+1] - ze[l] over the lev axis (the dimensionless layer measure of the imported integral rules, summing to 1) - the Fortran dsigma = sigma(k+1) - sigma(k) of glissade_velo_higher.F90:5636, 5658. One application of the column_nonuniform_1d template of the same name (imported above under the rename col_thickness). |

## Stencils

Interior-only, match-less templates importing `grid.esm`; the rules below wrap them with boundary-condition face regions into complete rewrite rules.

### `cism_edge_mean_gradient`

<p class="rule-meta"><code>op:derivative</code> <code>interior-only (match-less)</code></p>

Source: [`grids/cism_vertex/stencils/cism_edge_mean_gradient.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/stencils/cism_edge_mean_gradient.esm)

Parameters: `fa_p`, `fa_m`, `fb_p`, `fb_m`, `h`

<div class="math-block">$$\frac{0.5 \left(\left(\mathit{fa\_p} - \mathit{fa\_m}\right) + \left(\mathit{fb\_p} - \mathit{fb\_m}\right)\right)}{h}$$</div>

Scalar atom of the CISM vertex gradient of a cell-centered field (glissade_grid_operators.F90 glissade_gradient, the gradient_margin = 0 / all-edges-masked-in branch): grad = 0.5*((fa_p - fa_m) + (fb_p - fb_m))/h, the mean of the two edge gradients that bracket the vertex. For d/dx at vertex (i,j) (NE-corner convention): the north edge (fa_p, fa_m) = (f(i+1,j+1), f(i,j+1)), the south edge (fb_p, fb_m) = (f(i+1,j), f(i,j)), h = dx (df_dx_north, df_dx_south of glissade_gradient); for d/dy: the east edge (fa_p, fa_m) = (f(i+1,j+1), f(i+1,j)), the west edge (fb_p, fb_m) = (f(i,j+1), f(i,j)), h = dy. Applied by the rules cism_vertex_gradient_x and cism_vertex_gradient_y. Pure combination algebra: no faq, no index sets of its own.

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_grid_operators.F90 glissade_gradient (F90:309-468).

### `cism_face_cross_deriv`

<p class="rule-meta"><code>op:derivative</code> <code>interior-only (match-less)</code></p>

Source: [`grids/cism_vertex/stencils/cism_face_cross_deriv.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/stencils/cism_face_cross_deriv.esm)

Parameters: `pa1`, `pa2`, `pb1`, `pb2`, `h`

<div class="math-block">$$\frac{\mathit{pa1} + \mathit{pa2} - \left(\mathit{pb1} + \mathit{pb2}\right)}{4 h}$$</div>

Scalar atom of the cism_vertex mixed-derivative stencils: the 4-point face-centered transverse derivative dpsi = ((pa1 + pa2) - (pb1 + pb2))/(4*h), the mean of the two centered differences (pa1 - pb1)/(2h) and (pa2 - pb2)/(2h) taken at the two vertices that bound the face. For the east face of vertex (i,j) and the y derivative: pa1 = psi(i,j+1), pa2 = psi(i+1,j+1), pb1 = psi(i,j-1), pb2 = psi(i+1,j-1), h = dy; for the north face and the x derivative: pa1 = psi(i+1,j), pa2 = psi(i+1,j+1), pb1 = psi(i-1,j), pb2 = psi(i-1,j+1), h = dx. Applied twice (one per face) by cism_face_cross_flux_diff. Pure combination algebra: no faq, no index sets of its own.

**References**

- LeVeque, R. J. (2007). Finite Difference Methods for Ordinary and Partial Differential Equations. SIAM. Section 2.13 (nonuniform grids and conservative flux forms).

### `cism_face_cross_flux_diff`

<p class="rule-meta"><code>op:derivative</code> <code>interior-only (match-less)</code></p>

Source: [`grids/cism_vertex/stencils/cism_face_cross_flux_diff.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/stencils/cism_face_cross_flux_diff.esm)

Parameters: `kpa`, `kpb`, `kma`, `kmb`, `pa1`, `pa2`, `pb1`, `pb2`, `qa1`, `qa2`, `qb1`, `qb2`, `ht`, `hs`

<div class="math-block">$$\frac{\operatorname{cism\_face\_mean}(\mathit{ka} = \mathit{kpa}, \mathit{kb} = \mathit{kpb}) \operatorname{cism\_face\_cross\_deriv}(h = \mathit{ht}, \mathit{pa1} = \mathit{pa1}, \mathit{pa2} = \mathit{pa2}, \mathit{pb1} = \mathit{pb1}, \mathit{pb2} = \mathit{pb2}) - \operatorname{cism\_face\_mean}(\mathit{ka} = \mathit{kma}, \mathit{kb} = \mathit{kmb}) \operatorname{cism\_face\_cross\_deriv}(h = \mathit{ht}, \mathit{pa1} = \mathit{qa1}, \mathit{pa2} = \mathit{qa2}, \mathit{pb1} = \mathit{qb1}, \mathit{pb2} = \mathit{qb2})}{\mathit{hs}}$$</div>

Scalar atom of the cism_vertex mixed second derivative D(k*D(psi,t),s): the face-flux difference (k_p*dpsi_p - k_m*dpsi_m)/hs with the face coefficients k_p = cism_face_mean(kpa, kpb), k_m = cism_face_mean(kma, kmb) and the face-centered transverse derivatives dpsi_p = cism_face_cross_deriv(pa1, pa2, pb1, pb2, ht), dpsi_m = cism_face_cross_deriv(qa1, qa2, qb1, qb2, ht) on the + and - faces along s. ht is the vertex spacing along the inner (transverse) derivative axis t and hs the spacing along the outer axis s. The x-of-y rule cism_vertex_Dx_Dy binds the east/west faces (s = x, t = y: hs = dx, ht = dy); the y-of-x rule cism_vertex_Dy_Dx binds the north/south faces (s = y, t = x: hs = dy, ht = dx). For constant k the two face fluxes telescope to the standard centered (psi(i+1,j+1) - psi(i+1,j-1) - psi(i-1,j+1) + psi(i-1,j-1))/(4*dx*dy). Pure combination algebra: no faq, no index sets of its own.

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_velo_higher.F90 compute_element_matrix (F90:8171-8181) and the assembly loop (F90:5336-5407).
- LeVeque, R. J. (2007). Finite Difference Methods for Ordinary and Partial Differential Equations. SIAM. Section 2.13 (nonuniform grids and conservative flux forms).

### `cism_face_flux_diff`

<p class="rule-meta"><code>op:derivative</code> <code>interior-only (match-less)</code></p>

Source: [`grids/cism_vertex/stencils/cism_face_flux_diff.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/stencils/cism_face_flux_diff.esm)

Parameters: `kpa`, `kpb`, `kma`, `kmb`, `psi_m`, `psi_c`, `psi_p`, `h`

<div class="math-block">$$\frac{\operatorname{cism\_face\_mean}(\mathit{ka} = \mathit{kpa}, \mathit{kb} = \mathit{kpb}) \left(\psi_{\mathrm{p}} - \psi_{\mathrm{c}}\right) - \operatorname{cism\_face\_mean}(\mathit{ka} = \mathit{kma}, \mathit{kb} = \mathit{kmb}) \left(\psi_{\mathrm{c}} - \psi_{\mathrm{m}}\right)}{h h}$$</div>

Scalar atom of the cism_vertex same-axis second derivative D(k*D(psi,s),s): the conservative face-flux difference (k_p*(psi_p - psi_c) - k_m*(psi_c - psi_m))/h^2 with the face coefficients k_p = cism_face_mean(kpa, kpb) on the + face and k_m = cism_face_mean(kma, kmb) on the - face. psi_m, psi_c, psi_p are the vertex values at s-1, s, s+1 and h the vertex spacing along s. The x-x rule cism_vertex_Dx_Dx binds (kpa, kpb) = k at the east-face cells (i+1,j), (i+1,j+1), (kma, kmb) = k at the west-face cells (i,j), (i,j+1), the psi triple along i and h = dx; the y-y rule cism_vertex_Dy_Dy binds the north-face cells (i,j+1), (i+1,j+1), the south-face cells (i,j), (i+1,j), the psi triple along j and h = dy. Pure combination algebra: no faq, no index sets of its own.

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_velo_higher.F90 compute_element_matrix (F90:8171-8181) and the assembly loop (F90:5336-5407).
- LeVeque, R. J. (2007). Finite Difference Methods for Ordinary and Partial Differential Equations. SIAM. Section 2.13 (nonuniform grids and conservative flux forms).

### `cism_face_mean`

<p class="rule-meta"><code>op:interpolation</code> <code>interior-only (match-less)</code></p>

Source: [`grids/cism_vertex/stencils/cism_face_mean.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/stencils/cism_face_mean.esm)

Parameters: `ka`, `kb`

<div class="math-block">$$0.5 \left(\mathit{ka} + \mathit{kb}\right)$$</div>

Scalar atom of the cism_vertex staggered variable-coefficient stencils: the face coefficient k_face = 0.5*(ka + kb), the two-point mean of the cell-centered coefficient over the two cells a vertex-to-vertex face passes between (NE-corner convention of grids/cism_vertex/grid.esm: the east face of vertex (i,j) runs between cells (i+1,j) and (i+1,j+1), the west face between (i,j) and (i,j+1), the north face between (i,j+1) and (i+1,j+1), the south face between (i,j) and (i+1,j)). The four second-derivative stencils cism_face_flux_diff and cism_face_cross_flux_diff apply it once per face, so the face averaging has exactly one definition. Pure combination algebra: no faq, no index sets of its own.

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_velo_higher.F90 compute_element_matrix (F90:8171-8181) and the assembly loop (F90:5336-5407).

### `cism_vertex_interior`

<p class="rule-meta"><code>op:mask</code> <code>interior-only (match-less)</code></p>

Source: [`grids/cism_vertex/stencils/cism_vertex_interior.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/stencils/cism_vertex_interior.esm)

Parameters: `iv`, `jv`

<div class="math-block">$$\mathit{iv} \ge 2 \land \mathit{iv} \le \mathit{NX} - 2 \land \mathit{jv} \ge 2 \land \mathit{jv} \le \mathit{NY} - 2$$</div>

Interior-vertex predicate of grids/cism_vertex: true when 2 <= iv <= NX-2 and 2 <= jv <= NY-2. The grid's i/j index sets count CELLS (CISM's unstaggered nx, ny); the vertices are 1..NX-1 x 1..NY-1 (glissade: staggered dimension nx-1, ny-1), so this is the set of vertices whose full 3x3 vertex neighborhood (and the four surrounding face cells) exists. The four staggered second-derivative rules (cism_vertex_Dx_Dx, cism_vertex_Dy_Dy, cism_vertex_Dx_Dy, cism_vertex_Dy_Dx) guard their faq body with it and take 0 elsewhere, so the four DIVA momentum terms share one evaluation set and sum consistently. Not a template over arrays: the rules bind (iv, jv) to their faq output indices (i, j).

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_grid_operators.F90 glissade_gradient (F90:309-468): cell fields dimension(nx,ny), vertex fields dimension(nx-1,ny-1).

### `cism_vertex_owned`

<p class="rule-meta"><code>op:mask</code> <code>interior-only (match-less)</code></p>

Source: [`grids/cism_vertex/stencils/cism_vertex_owned.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/stencils/cism_vertex_owned.esm)

Parameters: `iv`, `jv`

<div class="math-block">$$\mathit{iv} \ge 1 \land \mathit{iv} \le \mathit{NX} - 1 \land \mathit{jv} \ge 1 \land \mathit{jv} \le \mathit{NY} - 1$$</div>

Vertex predicate of grids/cism_vertex: true when 1 <= iv <= NX-1 and 1 <= jv <= NY-1, i.e. at every vertex of the patch. The grid's i/j index sets count CELLS (CISM's unstaggered nx, ny) and the vertices are 1..NX-1 x 1..NY-1, so the last index row/column (i = NX or j = NY) of a vertex field is padding and takes 0. The vertex-gradient rules (cism_vertex_gradient_x, cism_vertex_gradient_y) guard their faq body with it: their stencil reads only the four cells f(i:i+1, j:j+1) around vertex (i,j), which exist at every vertex, matching glissade_gradient's do j = 1, ny-1; do i = 1, nx-1 loop. The rules bind (iv, jv) to their faq output indices (i, j).

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_grid_operators.F90 glissade_gradient (F90:309-468): cell fields dimension(nx,ny), vertex fields dimension(nx-1,ny-1).

## Rules

Complete auto-applied rewrite rules on spatial `D`: imported stencil + boundary conditions in one `makearray` (esm-spec §9.6.8). Import a rule and every matching derivative in your model lowers through it.

### `cism_vertex_Dx_Dx`

<p class="rule-meta"><code>op:derivative</code> <code>order:2</code> <code>bc:none</code> <code>axes:i,j</code> <code>stencil width 1</code> <code>priority 10</code></p>

Source: [`grids/cism_vertex/rules/cism_vertex_Dx_Dx.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/rules/cism_vertex_Dx_Dx.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(k \frac{\partial\psi}{\partial x}\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["k", {"op": "partial", "args": ["psi"], "wrt": "x"}]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>psi</code> is a bare field shaped <code>[i, j]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\begin{cases}\operatorname{cism\_face\_flux\_diff}(h = \mathit{dx}, \mathit{kma} = k_{i, j}, \mathit{kmb} = k_{i, j + 1}, \mathit{kpa} = k_{i + 1, j}, \mathit{kpb} = k_{i + 1, j + 1}, \psi_{\mathrm{c}} = \psi_{i, j}, \psi_{\mathrm{m}} = \psi_{i - 1, j}, \psi_{\mathrm{p}} = \psi_{i + 1, j}) &amp; \text{if } \operatorname{cism\_vertex\_interior}(\mathit{iv} = i, \mathit{jv} = j) \\ 0 &amp; \text{otherwise}\end{cases}\right]^{\{\psi, k\}}_{1 \le i \le \mathit{NX}, 1 \le j \le \mathit{NY}}$$</div>

Staggered x-x second derivative with a cell-centered variable coefficient at the vertices: lowers D(k*D(psi,x),x) to the conservative face-flux difference (k_E*(psi(i+1,j) - psi(i,j)) - k_W*(psi(i,j) - psi(i-1,j)))/dx^2, with the east-face coefficient k_E = (k(i+1,j) + k(i+1,j+1))/2 and the west-face coefficient k_W = (k(i,j) + k(i,j+1))/2 - the two cell centers the face of vertex (i,j) passes between. The body is one application of the stencil cism_face_flux_diff (which applies cism_face_mean per face) under the interior-vertex predicate cism_vertex_interior. The DIVA x-momentum term D(4*etaH*D(u,x),x) applies it with psi = u and k = 4*etaH. Interior vertices only (2..NX-2 x 2..NY-2, the vertices 1..NX-1 x 1..NY-1 with their full 3x3 vertex neighborhood; 0 elsewhere, including the padding row/column i = NX, j = NY of the cell-counted index sets). ESD PR candidate: no staggered variable-coefficient rule of this form exists in EarthSciDiscretizations.

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_velo_higher.F90 compute_element_matrix (F90:8171-8181) and the assembly loop (F90:5336-5407).
- Goldberg, D. N. (2011). A variationally derived, depth-integrated approximation for a full-Stokes ice sheet model. Journal of Glaciology, 57(204), 717-728. Eq. 37 (the depth-integrated momentum balance) and eq. 40-41 (the effective basal friction).
- LeVeque, R. J. (2007). Finite Difference Methods for Ordinary and Partial Differential Equations. SIAM. Section 2.13 (nonuniform grids and conservative flux forms).

**Conformance fixtures**

- ast: [`cism_vertex_dxx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/cism_vertex_dxx) — status `active`
- simulation: [`cism_vertex_diva_dxx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxx) — status `active`
- simulation: [`cism_vertex_diva_dxy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxy) — status `active`
- simulation: [`cism_vertex_diva_dyx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyx) — status `active`
- simulation: [`cism_vertex_diva_dyy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyy) — status `active`
- simulation: [`cism_vertex_diva_gradx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_gradx) — status `active`
- simulation: [`cism_vertex_diva_grady`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_grady) — status `active`
- simulation: [`cism_vertex_diva_sigmaint`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_sigmaint) — status `active`

### `cism_vertex_Dx_Dy`

<p class="rule-meta"><code>op:derivative</code> <code>order:2</code> <code>bc:none</code> <code>axes:i,j</code> <code>stencil width 1</code> <code>priority 10</code></p>

Source: [`grids/cism_vertex/rules/cism_vertex_Dx_Dy.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/rules/cism_vertex_Dx_Dy.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(k \frac{\partial\psi}{\partial y}\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["k", {"op": "partial", "args": ["psi"], "wrt": "y"}]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>psi</code> is a bare field shaped <code>[i, j]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\begin{cases}\operatorname{cism\_face\_cross\_flux\_diff}(\mathit{hs} = \mathit{dx}, \mathit{ht} = \mathit{dy}, \mathit{kma} = k_{i, j}, \mathit{kmb} = k_{i, j + 1}, \mathit{kpa} = k_{i + 1, j}, \mathit{kpb} = k_{i + 1, j + 1}, \mathit{pa1} = \psi_{i, j + 1}, \mathit{pa2} = \psi_{i + 1, j + 1}, \mathit{pb1} = \psi_{i, j - 1}, \mathit{pb2} = \psi_{i + 1, j - 1}, \mathit{qa1} = \psi_{i - 1, j + 1}, \mathit{qa2} = \psi_{i, j + 1}, \mathit{qb1} = \psi_{i - 1, j - 1}, \mathit{qb2} = \psi_{i, j - 1}) &amp; \text{if } \operatorname{cism\_vertex\_interior}(\mathit{iv} = i, \mathit{jv} = j) \\ 0 &amp; \text{otherwise}\end{cases}\right]^{\{\psi, k\}}_{1 \le i \le \mathit{NX}, 1 \le j \le \mathit{NY}}$$</div>

Staggered x-of-y mixed second derivative with a cell-centered variable coefficient at the vertices: lowers D(k*D(psi,y),x) to the face-flux difference (k_E*D(psi,y)_E - k_W*D(psi,y)_W)/dx with the east/west face coefficients of cism_vertex_Dx_Dx and the 4-point face-centered inner stencils D(psi,y)_E = (psi(i,j+1) + psi(i+1,j+1) - psi(i,j-1) - psi(i+1,j-1))/(4*dy) and D(psi,y)_W = (psi(i-1,j+1) + psi(i,j+1) - psi(i-1,j-1) - psi(i,j-1))/(4*dy). The body is one application of the stencil cism_face_cross_flux_diff (shared with cism_vertex_Dy_Dx; it applies cism_face_mean and cism_face_cross_deriv per face) under the interior-vertex predicate cism_vertex_interior. The DIVA x-momentum term D(2*etaH*D(v,y),x) applies it with psi = v and k = 2*etaH. For constant k the two face fluxes telescope to the standard centered stencil (psi(i+1,j+1) - psi(i+1,j-1) - psi(i-1,j+1) + psi(i-1,j-1))/(4*dx*dy). Interior vertices only (2..NX-2 x 2..NY-2; 0 elsewhere). ESD PR candidate (see cism_vertex_Dx_Dx).

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_velo_higher.F90 compute_element_matrix (F90:8171-8181) and the assembly loop (F90:5336-5407).
- Goldberg, D. N. (2011). A variationally derived, depth-integrated approximation for a full-Stokes ice sheet model. Journal of Glaciology, 57(204), 717-728. Eq. 37 (the depth-integrated momentum balance) and eq. 40-41 (the effective basal friction).
- LeVeque, R. J. (2007). Finite Difference Methods for Ordinary and Partial Differential Equations. SIAM. Section 2.13 (nonuniform grids and conservative flux forms).

**Conformance fixtures**

- ast: [`cism_vertex_dxy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/cism_vertex_dxy) — status `active`
- simulation: [`cism_vertex_diva_dxx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxx) — status `active`
- simulation: [`cism_vertex_diva_dxy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxy) — status `active`
- simulation: [`cism_vertex_diva_dyx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyx) — status `active`
- simulation: [`cism_vertex_diva_dyy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyy) — status `active`
- simulation: [`cism_vertex_diva_gradx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_gradx) — status `active`
- simulation: [`cism_vertex_diva_grady`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_grady) — status `active`
- simulation: [`cism_vertex_diva_sigmaint`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_sigmaint) — status `active`

### `cism_vertex_Dy_Dx`

<p class="rule-meta"><code>op:derivative</code> <code>order:2</code> <code>bc:none</code> <code>axes:i,j</code> <code>stencil width 1</code> <code>priority 10</code></p>

Source: [`grids/cism_vertex/rules/cism_vertex_Dy_Dx.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/rules/cism_vertex_Dy_Dx.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(k \frac{\partial\psi}{\partial x}\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["k", {"op": "partial", "args": ["psi"], "wrt": "x"}]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>psi</code> is a bare field shaped <code>[i, j]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\begin{cases}\operatorname{cism\_face\_cross\_flux\_diff}(\mathit{hs} = \mathit{dy}, \mathit{ht} = \mathit{dx}, \mathit{kma} = k_{i, j}, \mathit{kmb} = k_{i + 1, j}, \mathit{kpa} = k_{i, j + 1}, \mathit{kpb} = k_{i + 1, j + 1}, \mathit{pa1} = \psi_{i + 1, j}, \mathit{pa2} = \psi_{i + 1, j + 1}, \mathit{pb1} = \psi_{i - 1, j}, \mathit{pb2} = \psi_{i - 1, j + 1}, \mathit{qa1} = \psi_{i + 1, j - 1}, \mathit{qa2} = \psi_{i + 1, j}, \mathit{qb1} = \psi_{i - 1, j - 1}, \mathit{qb2} = \psi_{i - 1, j}) &amp; \text{if } \operatorname{cism\_vertex\_interior}(\mathit{iv} = i, \mathit{jv} = j) \\ 0 &amp; \text{otherwise}\end{cases}\right]^{\{\psi, k\}}_{1 \le i \le \mathit{NX}, 1 \le j \le \mathit{NY}}$$</div>

Staggered y-of-x mixed second derivative with a cell-centered variable coefficient at the vertices: lowers D(k*D(psi,x),y) to the face-flux difference (k_N*D(psi,x)_N - k_S*D(psi,x)_S)/dy with the north/south face coefficients of cism_vertex_Dy_Dy and the 4-point face-centered inner stencils D(psi,x)_N = (psi(i+1,j) + psi(i+1,j+1) - psi(i-1,j) - psi(i-1,j+1))/(4*dx) and D(psi,x)_S = (psi(i+1,j-1) + psi(i+1,j) - psi(i-1,j-1) - psi(i-1,j))/(4*dx). The body is one application of the stencil cism_face_cross_flux_diff (shared with cism_vertex_Dx_Dy, bound to the north/south faces) under the interior-vertex predicate cism_vertex_interior. The DIVA x-momentum term D(etaH*D(v,x),y) applies it with psi = v and k = etaH. For constant k the two face fluxes telescope to the standard centered stencil (psi(i+1,j+1) - psi(i+1,j-1) - psi(i-1,j+1) + psi(i-1,j-1))/(4*dx*dy). Interior vertices only (2..NX-2 x 2..NY-2; 0 elsewhere). ESD PR candidate (see cism_vertex_Dx_Dx).

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_velo_higher.F90 compute_element_matrix (F90:8171-8181) and the assembly loop (F90:5336-5407).
- Goldberg, D. N. (2011). A variationally derived, depth-integrated approximation for a full-Stokes ice sheet model. Journal of Glaciology, 57(204), 717-728. Eq. 37 (the depth-integrated momentum balance) and eq. 40-41 (the effective basal friction).
- LeVeque, R. J. (2007). Finite Difference Methods for Ordinary and Partial Differential Equations. SIAM. Section 2.13 (nonuniform grids and conservative flux forms).

**Conformance fixtures**

- ast: [`cism_vertex_dyx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/cism_vertex_dyx) — status `active`
- simulation: [`cism_vertex_diva_dxx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxx) — status `active`
- simulation: [`cism_vertex_diva_dxy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxy) — status `active`
- simulation: [`cism_vertex_diva_dyx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyx) — status `active`
- simulation: [`cism_vertex_diva_dyy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyy) — status `active`
- simulation: [`cism_vertex_diva_gradx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_gradx) — status `active`
- simulation: [`cism_vertex_diva_grady`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_grady) — status `active`
- simulation: [`cism_vertex_diva_sigmaint`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_sigmaint) — status `active`

### `cism_vertex_Dy_Dy`

<p class="rule-meta"><code>op:derivative</code> <code>order:2</code> <code>bc:none</code> <code>axes:i,j</code> <code>stencil width 1</code> <code>priority 10</code></p>

Source: [`grids/cism_vertex/rules/cism_vertex_Dy_Dy.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/rules/cism_vertex_Dy_Dy.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(k \frac{\partial\psi}{\partial y}\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["k", {"op": "partial", "args": ["psi"], "wrt": "y"}]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>psi</code> is a bare field shaped <code>[i, j]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\begin{cases}\operatorname{cism\_face\_flux\_diff}(h = \mathit{dy}, \mathit{kma} = k_{i, j}, \mathit{kmb} = k_{i + 1, j}, \mathit{kpa} = k_{i, j + 1}, \mathit{kpb} = k_{i + 1, j + 1}, \psi_{\mathrm{c}} = \psi_{i, j}, \psi_{\mathrm{m}} = \psi_{i, j - 1}, \psi_{\mathrm{p}} = \psi_{i, j + 1}) &amp; \text{if } \operatorname{cism\_vertex\_interior}(\mathit{iv} = i, \mathit{jv} = j) \\ 0 &amp; \text{otherwise}\end{cases}\right]^{\{\psi, k\}}_{1 \le i \le \mathit{NX}, 1 \le j \le \mathit{NY}}$$</div>

Staggered y-y second derivative with a cell-centered variable coefficient at the vertices: lowers D(k*D(psi,y),y) to the conservative face-flux difference (k_N*(psi(i,j+1) - psi(i,j)) - k_S*(psi(i,j) - psi(i,j-1)))/dy^2, with the north-face coefficient k_N = (k(i,j+1) + k(i+1,j+1))/2 and the south-face coefficient k_S = (k(i,j) + k(i+1,j))/2. The body is one application of the stencil cism_face_flux_diff (shared with cism_vertex_Dx_Dx, bound along j instead of i) under the interior-vertex predicate cism_vertex_interior. The DIVA x-momentum term D(etaH*D(u,y),y) applies it with psi = u and k = etaH (and the y-momentum term D(4*etaH*D(v,y),y) with psi = v, k = 4*etaH). Interior vertices only (2..NX-2 x 2..NY-2; 0 elsewhere). ESD PR candidate (see cism_vertex_Dx_Dx).

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_velo_higher.F90 compute_element_matrix (F90:8171-8181) and the assembly loop (F90:5336-5407).
- Goldberg, D. N. (2011). A variationally derived, depth-integrated approximation for a full-Stokes ice sheet model. Journal of Glaciology, 57(204), 717-728. Eq. 37 (the depth-integrated momentum balance) and eq. 40-41 (the effective basal friction).
- LeVeque, R. J. (2007). Finite Difference Methods for Ordinary and Partial Differential Equations. SIAM. Section 2.13 (nonuniform grids and conservative flux forms).

**Conformance fixtures**

- ast: [`cism_vertex_dyy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/cism_vertex_dyy) — status `active`
- simulation: [`cism_vertex_diva_dxx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxx) — status `active`
- simulation: [`cism_vertex_diva_dxy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxy) — status `active`
- simulation: [`cism_vertex_diva_dyx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyx) — status `active`
- simulation: [`cism_vertex_diva_dyy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyy) — status `active`
- simulation: [`cism_vertex_diva_gradx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_gradx) — status `active`
- simulation: [`cism_vertex_diva_grady`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_grady) — status `active`
- simulation: [`cism_vertex_diva_sigmaint`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_sigmaint) — status `active`

### `cism_vertex_gradient_x`

<p class="rule-meta"><code>op:derivative</code> <code>order:2</code> <code>bc:none</code> <code>axes:i,j</code> <code>stencil width 1</code> <code>priority 10</code></p>

Source: [`grids/cism_vertex/rules/cism_vertex_gradient_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/rules/cism_vertex_gradient_x.esm)

**Rewrites** \(\operatorname{cism\_vertex\_gradient\_x}(f)\) at priority 10 — match pattern:

```json
{"op": "cism_vertex_gradient_x", "args": ["f"]}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[i, j]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits\begin{cases}\operatorname{cism\_edge\_mean\_gradient}(\mathit{fa\_m} = f_{i, j + 1}, \mathit{fa\_p} = f_{i + 1, j + 1}, \mathit{fb\_m} = f_{i, j}, \mathit{fb\_p} = f_{i + 1, j}, h = \mathit{dx}) &amp; \text{if } \operatorname{cism\_vertex\_owned}(\mathit{iv} = i, \mathit{jv} = j) \\ 0 &amp; \text{otherwise}\end{cases}\right]_{1 \le i \le \mathit{NX}, 1 \le j \le \mathit{NY}}$$</div>

CISM plain vertex gradient of a cell-centered field in x (glissade_grid_operators.F90 glissade_gradient, F90:309-468, as called by glissade_slope_angle_staggered F90:1414-1552): lowers cism_vertex_gradient_x(f) to df_dx(i,j) = 0.5*((f(i+1,j+1) - f(i,j+1)) + (f(i+1,j) - f(i,j)))/dx - the average of the two east-west edge gradients bracketing vertex (i,j) (the NE-corner convention: cell (i,j) has its NE corner at vertex (i,j); the edge north of the vertex runs between cells (i,j+1) and (i+1,j+1), the edge south between (i,j) and (i+1,j)). The body is one application of the stencil cism_edge_mean_gradient (shared with cism_vertex_gradient_y) under the vertex predicate cism_vertex_owned. With every edge masked in (gradient_margin = 0, or gradient_margin = 1 over an all-ice patch, the slope_mask = 1 default of the DIVA call site, glissade_velo_higher.F90:2174-2193) the masked branch reduces to the plain average. Evaluated at EVERY vertex 1..NX-1 x 1..NY-1 (glissade_gradient's do j = 1, ny-1; do i = 1, nx-1: the stencil reads only the four cells f(i:i+1, j:j+1)); the padding row/column i = NX, j = NY of the cell-counted index sets takes 0. The CISM stage-2 DIVA model applies it to z_mean = 0.5*(usrf + lsrf) = usrf - thck/2 for the grounded patch cells. ESD PR candidate (no staggered vertex-gradient rule exists in EarthSciDiscretizations).

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_grid_operators.F90 glissade_gradient (F90:309-468).
- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_velo_higher.F90, the DIVA call site of glissade_slope_angle_staggered (F90:2174-2193).

**Conformance fixtures**

- ast: [`cism_vertex_gradient_x`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/cism_vertex_gradient_x) — status `active`
- simulation: [`cism_vertex_diva_dxx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxx) — status `active`
- simulation: [`cism_vertex_diva_dxy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxy) — status `active`
- simulation: [`cism_vertex_diva_dyx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyx) — status `active`
- simulation: [`cism_vertex_diva_dyy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyy) — status `active`
- simulation: [`cism_vertex_diva_gradx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_gradx) — status `active`
- simulation: [`cism_vertex_diva_grady`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_grady) — status `active`
- simulation: [`cism_vertex_diva_sigmaint`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_sigmaint) — status `active`

### `cism_vertex_gradient_y`

<p class="rule-meta"><code>op:derivative</code> <code>order:2</code> <code>bc:none</code> <code>axes:i,j</code> <code>stencil width 1</code> <code>priority 10</code></p>

Source: [`grids/cism_vertex/rules/cism_vertex_gradient_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/rules/cism_vertex_gradient_y.esm)

**Rewrites** \(\operatorname{cism\_vertex\_gradient\_y}(f)\) at priority 10 — match pattern:

```json
{"op": "cism_vertex_gradient_y", "args": ["f"]}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[i, j]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits\begin{cases}\operatorname{cism\_edge\_mean\_gradient}(\mathit{fa\_m} = f_{i + 1, j}, \mathit{fa\_p} = f_{i + 1, j + 1}, \mathit{fb\_m} = f_{i, j}, \mathit{fb\_p} = f_{i, j + 1}, h = \mathit{dy}) &amp; \text{if } \operatorname{cism\_vertex\_owned}(\mathit{iv} = i, \mathit{jv} = j) \\ 0 &amp; \text{otherwise}\end{cases}\right]_{1 \le i \le \mathit{NX}, 1 \le j \le \mathit{NY}}$$</div>

CISM plain vertex gradient of a cell-centered field in y (glissade_grid_operators.F90 glissade_gradient, F90:309-468, as called by glissade_slope_angle_staggered): lowers cism_vertex_gradient_y(f) to df_dy(i,j) = 0.5*((f(i+1,j+1) - f(i+1,j)) + (f(i,j+1) - f(i,j)))/dy - the average of the two north-south edge gradients bracketing vertex (i,j) (the edge east of the vertex runs between cells (i+1,j) and (i+1,j+1), the edge west between (i,j) and (i,j+1)). The body is one application of the stencil cism_edge_mean_gradient (shared with cism_vertex_gradient_x) under the vertex predicate cism_vertex_owned: evaluated at every vertex 1..NX-1 x 1..NY-1, 0 on the padding row/column. See cism_vertex_gradient_x for the call-site context and the ESD PR candidate note.

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_grid_operators.F90 glissade_gradient (F90:309-468).
- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_velo_higher.F90, the DIVA call site of glissade_slope_angle_staggered (F90:2174-2193).

**Conformance fixtures**

- ast: [`cism_vertex_gradient_y`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/cism_vertex_gradient_y) — status `active`
- simulation: [`cism_vertex_diva_dxx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxx) — status `active`
- simulation: [`cism_vertex_diva_dxy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxy) — status `active`
- simulation: [`cism_vertex_diva_dyx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyx) — status `active`
- simulation: [`cism_vertex_diva_dyy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyy) — status `active`
- simulation: [`cism_vertex_diva_gradx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_gradx) — status `active`
- simulation: [`cism_vertex_diva_grady`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_grady) — status `active`
- simulation: [`cism_vertex_diva_sigmaint`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_sigmaint) — status `active`

### `cism_vertex_sigma_integral`

<p class="rule-meta"><code>op:integral</code> <code>order:2</code> <code>bc:none</code> <code>axes:i,j,lev</code> <code>stencil width 1</code> <code>priority 10</code></p>

Source: [`grids/cism_vertex/rules/cism_vertex_sigma_integral.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/cism_vertex/rules/cism_vertex_sigma_integral.esm)

**Rewrites** \(\operatorname{integral}(f; \mathrm{lower} = z_{\mathrm{sfc}}, \mathrm{upper} = z_{\mathrm{top}}, \mathrm{var} = \mathit{lev})\) at priority 10 — match pattern:

```json
{"op": "integral", "args": ["f"], "lower": "z_sfc", "upper": "z_top", "var": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[lev, i, j]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits_{l = 1}^{\mathit{NLAYERS}} \begin{cases}f_{l, i, j} \mathit{dz}_{l} &amp; \text{if } i \ge 1 \land i \le \mathit{NX} \land j \ge 1 \land j \le \mathit{NY} \\ 0 &amp; \text{otherwise}\end{cases}\right]_{1 \le i \le \mathit{NX}, 1 \le j \le \mathit{NY}}$$</div>

Whole-column sigma integral of a [lev,i,j] field at the cell centers: lowers integral(f, var: lev, lower: z_sfc, upper: z_top) with f a layer field of the 2-D vertex grid to the per-cell composite midpoint sum sum_l f[l,i,j]*dz[l] over the consumer's free-name layer measure dz (the dimensionless sigma layer widths dsigma[l] = sigma[l+1] - sigma[l] of grids/cism_vertex/grid.esm column_cell_thickness). This is the exact stencil of the Fortran vertical average of the effective viscosity at each quadrature point, efvs_qp_vertavg = sum_k efvs_qp(k,p)*(sigma(k+1) - sigma(k)) (glissade_velo_higher.F90:5366-5369, applied per cell to the quad-point-mean layer viscosities by the stage-2 DIVA model); the physical column integral carries the thickness factor in the model (etaH = thck*integral(efvs, ...)), not in the measure, matching the omega integrals of the DIVA model (glissade_velo_higher.F90:5655-5661). The ESD column_nonuniform_1d integral rules cannot lower this node (their where clause requires a [lev]-shaped integrand; the ESD integral rules and the free-name bounds contract are otherwise identical - z_sfc/z_top and the dz measure), so the field form lives here. Implementation notes (probed): the per-cell reduce faq materializes its output over the halo and reads the const-array integrand at the ghost cells, so the body carries the explicit 1-based ranges on ALL axes (i, j and the reduce axis l, the ESD NLEV-style binding convention) and the in-range guard on i/j (a guarded read is not performed, esm-spec 5.5.5; the ghost cells then take the 0 of the guard's false branch, exactly the zero-ghost value the stencil needs). The reduce axis is spelled as the explicit range [1, NLAYERS], NOT the `from` index-set form (probed: the `from` form adds a spurious term in the per-cell reduce). ESD PR candidate: a [lev, i, j] whole-column integral rule for the cartesian grids.

**References**

- CISM (Community Ice Sheet Model) cism_main_3.00.002, libglissade/glissade_velo_higher.F90 compute_element_matrix (F90:8171-8181) and the assembly loop (F90:5336-5407).
- Goldberg, D. N. (2011). A variationally derived, depth-integrated approximation for a full-Stokes ice sheet model. Journal of Glaciology, 57(204), 717-728. Eq. 37 (the depth-integrated momentum balance) and eq. 40-41 (the effective basal friction).
- LeVeque, R. J. (2007). Finite Difference Methods for Ordinary and Partial Differential Equations. SIAM. Section 2.13 (nonuniform grids and conservative flux forms).

**Conformance fixtures**

- ast: [`cism_vertex_sigma_integral`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/cism_vertex_sigma_integral) — status `active`
- simulation: [`cism_vertex_diva_dxx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxx) — status `active`
- simulation: [`cism_vertex_diva_dxy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dxy) — status `active`
- simulation: [`cism_vertex_diva_dyx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyx) — status `active`
- simulation: [`cism_vertex_diva_dyy`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_dyy) — status `active`
- simulation: [`cism_vertex_diva_gradx`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_gradx) — status `active`
- simulation: [`cism_vertex_diva_grady`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_grady) — status `active`
- simulation: [`cism_vertex_diva_sigmaint`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/cism_vertex_diva_sigmaint) — status `active`


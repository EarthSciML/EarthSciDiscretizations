---
title: "wrf_arw_c"
description: "The Arakawa C-grid of the WRF-ARW dynamical core (WRF 4.8 dyn_em) on its hybrid mass (eta) coordinate."
esd_kind: "grid"
families: ["wrf_arw"]
ops: ["advection", "divergence", "gradient", "integral", "interpolation", "mask"]
bcs: ["any", "open", "periodic", "specified", "wall"]
tags: ["esd:grid", "family:wrf_arw", "ndim:3", "spacing:nonuniform", "axis:x", "axis:y", "axis:lev", "esd:stencil", "grid:wrf_arw_c", "op:advection", "order:2", "stencil_width:2", "stencil_width:4", "bc:specified", "order:3", "stencil_width:5", "stencil_width:6", "order:5", "stencil_width:7", "op:interpolation", "bc:any", "axes:x,y,lev", "axes:x_stag,y,lev", "axes:x,y_stag,lev", "bc:open", "axes:x_stag,y", "bc:periodic", "axes:x,y", "axes:x,y,lev_nodes", "axes:x_stag,y_stag", "axes:x_stag,y_stag,lev", "axes:x_stag,y,lev_nodes", "axes:x,y_stag", "axes:x,y_stag,lev_nodes", "op:mask", "stencil_width:1", "bc:wall", "stencil_width:3", "order:1", "order:4", "order:6", "esd:rule", "spec:9.6.8", "op:gradient", "op:divergence", "op:integral"]
source: "grids/wrf_arw_c/grid.esm"
---

The Arakawa C-grid of the WRF-ARW dynamical core (WRF 4.8 dyn_em) on its hybrid mass (eta) coordinate. Mass points (mu, theta, moisture, p', alpha) are the cells (x, y, lev) = WRF (i, j, k) with i = 1..ide-1, j = 1..jde-1, k = 1..kde-1; u lives on the x faces x_stag (NX+1 points, face i the WEST face of cell i), v on the y faces y_stag (NY+1, face j the SOUTH face of cell j), and w, the geopotential and the vertical mass flux ww on the eta interfaces lev_nodes (NLEV+1, node k the BOTTOM face of layer k, node 1 the ground and node NLEV+1 the model top). A cell owns its low faces, which is both WRF's array convention and EarthSciIntegrator's face convention (spec/run-config.md section 6.1). Along a PERIODIC x (or y) axis WRF still dimensions u with NX+1 points and its halo fill makes u[NX+1] = u[1]; the periodic rules here never read a duplicate point NX+1 (of the advected field or of the advecting flux): they wrap every read to 1..NX, so they are conservative whatever the consumer holds there. lev and lev_nodes are declared exactly as grids/column_nonuniform_1d declares them (layer 1 at the bottom, lev increasing upward), and x and y exactly as grids/cartesian_uniform_2d declares them, so a model that also imports column physics or 2-D rules dedupes the shared axes. SPACING: x and y are uniform (scalar rdx, rdy) and the eta levels are stretched (per-layer rdnw, per-interface fnm and fnp), so the grid is tagged spacing:nonuniform. CONSUMER-SUPPLIED GEOMETRY (AGENTS.md section 3: the integers are metaparameters, the reals are the consumer's): the rules read the free names rdx and rdy (WRF's 1/dx and 1/dy, scalars), rdnw [lev] (1/dnw, dnw = eta_w(k+1) - eta_w(k), NEGATIVE since eta falls with height, so (G[k+1] - G[k]) rdnw is the derivative with respect to eta), and fnm, fnp [lev_nodes] (WRF's interpolation weights from the two adjacent layers to interface k: fnm weights layer k, fnp layer k-1). Further free names read by individual rules: rdn [lev_nodes] (WRF's 1/dn, the reciprocal spacing of the mass levels, for the vertical advection of w), dnw [lev] (the layer thickness in eta, for the column integrals), and cf1, cf2, cf3 (WRF's extrapolation weights from the lowest three layers to the ground, read by this file's wrf_ground_extrap, which wrf_interp_lev, wrf_mid_lev and wrf_diff_lev_nodes apply), and cfn, cfn1 (WRF's extrapolation weights from the top two layers to the lid, read by this file's wrf_lid_extrap, which wrf_mid_lev applies). Map factors (msftx, msfty and the u- and v-point factors) and the hybrid-coordinate coefficients (c1h, c2h, c1f, c2f) multiply operators in the consuming component's equations and are not read by these rules. ONE CLOSURE PER AXIS: each axis's _open and _periodic rules (advection, wrf_diff_*, and the wrf_avg_* averages) match the same expressions at the same priority, so a model imports one closure per axis; with both imported the first declared would apply silently. STAGGERED PRODUCTS: a rule is scoped to the exact declared shapes of its operands (esm-spec 9.6.1 where), so an advecting mass flux that WRF averages to another point is the consumer's observed on that point's shape, e.g. (ru[i] + ru[i+1])/2 on [x, y, lev] for the advection of u along x, and a mass-point coefficient of a face term is averaged with wrf_avg_x / wrf_avg_y. WRF writes its advection in flux form on coupled variables: d(mu q)/dt = -m_x d(U q)/dx - m_y d(V q)/dy - d(W q)/deta with U = mu u/m_y (WRF ru), V = mu v/m_x (rv) and W = ww (rom); the advection rules lower the three derivatives of products; the momentum rules lower the same derivatives for u, v and w, with the advecting flux averaged to the faces of the momentum point's control volume.

## Metaparameters

| Name | Type | Default | Description |
|---|---|---|---|
| `NLEV` | integer | `64` | Number of eta layers (WRF kde - 1); the interfaces lev_nodes have NLEV+1 members. The third-order vertical rule needs NLEV >= 4. |
| `NX` | integer | `64` | Number of mass cells along x (WRF ide - 1); the x faces x_stag have NX+1 members. The fifth-order periodic x rule needs NX >= 6. |
| `NY` | integer | `64` | Number of mass cells along y (WRF jde - 1); the y faces y_stag have NY+1 members. The fifth-order periodic y rule needs NY >= 6. |

All sizes are load-time metaparameters (esm-spec §9.7.6): rebind them at the import edge (or through the loader API) and the same files serve every resolution.

## Consumer-supplied free names

<p class="rule-meta"><code>cf1</code> <code>cf2</code> <code>cf3</code> <code>cfn</code> <code>cfn1</code> <code>dnw</code> <code>fnm</code> <code>fnp</code> <code>rdn</code> <code>rdnw</code> <code>rdx</code> <code>rdy</code></p>

These names are supplied by the consuming model's scope at evaluation (the keyed-factor / free-name geometry contract); they are neither metaparameters (load-time integers) nor template parameters (bound per apply site).

## Index sets

| Name | Kind | Size |
|---|---|---|
| `lev` | interval | \(\mathit{NLEV}\) |
| `lev_nodes` | interval | \(\mathit{NLEV} + 1\) |
| `x` | interval | \(\mathit{NX}\) |
| `x_stag` | interval | \(\mathit{NX} + 1\) |
| `y` | interval | \(\mathit{NY}\) |
| `y_stag` | interval | \(\mathit{NY} + 1\) |

## Geometry templates

| Template | Parameters | Definition | Description |
|---|---|---|---|
| `wrf_ground_extrap` | `f_1`, `f_2`, `f_3` | \(\mathit{cf1} f_{\mathrm{1}} + \mathit{cf2} f_{\mathrm{2}} + \mathit{cf3} f_{\mathrm{3}}\) | WRF's extrapolation of a layer field to the ground (interface 1) from the lowest three layers, f_1 the lowest: cf1 f_1 + cf2 f_2 + cf3 f_3, with the consumer's free names cf1, cf2, cf3 (WRF's weights from the lowest three half levels, module_initialize_*.F). wrf_interp_lev, wrf_mid_lev_u, wrf_mid_lev_v and wrf_diff_lev_nodes apply it at k = 1. |
| `wrf_interface_interp` | `f_k`, `f_km1`, `w_k`, `w_km1` | \(w_{\mathrm{k}} f_{\mathrm{k}} + w_{\mathrm{km1}} f_{\mathrm{km1}}\) | WRF's linear interpolation of a layer field to interface k from the two layers that share it, f_k (the layer above) and f_km1 (the layer below), with the consumer's weights w_k = fnm[k] and w_km1 = fnp[k] (module_big_step_utilities_em.F and module_advect_em.F: fnm(k)*f(k) + fnp(k)*f(k-1)). The weights carry the stretching of the eta levels. |
| `wrf_lid_extrap` | `f_n`, `f_nm1` | \(\mathit{cfn} f_{\mathrm{n}} + \mathit{cfn1} f_{\mathrm{nm1}}\) | WRF's extrapolation of a layer field to the model top (interface NLEV+1) from the top two layers, f_n the top one: cfn f_n + cfn1 f_nm1, with the consumer's free names cfn, cfn1 (WRF's weights from the top two half levels). wrf_mid_lev_u and wrf_mid_lev_v apply it at k = NLEV+1. |
| `wrf_two_point_diff` | `r`, `f_hi`, `f_lo` | \(r \left(f_{\mathrm{hi}} - f_{\mathrm{lo}}\right)\) | WRF's two-point difference across a face (or a cell) along one horizontal axis: r (f_hi - f_lo), with f_hi the value on the high-index side, f_lo the one on the low-index side and r the inverse spacing (rdx or rdy). wrf_diff_x_2d_* and wrf_diff_y_2d_* apply it on every face, the periodic edge faces included. |
| `wrf_two_point_mean` | `f_lo`, `f_hi` | \(0.5 \left(f_{\mathrm{lo}} + f_{\mathrm{hi}}\right)\) | WRF's two-point mean of the values on either side of a cell (or a face) along one horizontal axis: 0.5 (f_lo + f_hi), f_lo the low-index side. wrf_avg_x_u_2d and wrf_avg_y_v_2d apply it on every cell. |

## Stencils

Interior-only, match-less templates importing `grid.esm`; the rules below wrap them with boundary-condition face regions into complete rewrite rules.

### `wrf_adv02_lev`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv02_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv02_lev.esm)

Parameters: `W`, `q`, `i`, `j`, `k`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux2\_lev}(f_{\mathrm{k}} = q_{i, j, k + 1}, f_{\mathrm{km1}} = q_{i, j, k}, \mathit{vel} = W_{i, j, k + 1}, w_{\mathrm{k}} = \mathit{fnm}_{k + 1}, w_{\mathrm{km1}} = \mathit{fnp}_{k + 1}), F_{\mathrm{lo}} = 0, \mathit{rd} = \mathit{rdnw}_{k})$$</div>

WRF's vertical flux-form advection at the bottom layer (i, j, k = 1) of a layer field q (module_advect_em.F, vert_order = 3): wrf_flux_div(rdnw[k], 0, wrf_flux2_lev(W[k+1], q[k+1], q[k], fnm[k+1], fnp[k+1])), no flux through the ground (WRF vflux(kts) = 0) and the second-order interpolated flux through the interface above. W is the vertical mass flux on the interfaces lev_nodes. Used by wrf_adv3_lev, wrf_adv3_lev_u and wrf_adv3_lev_v; wrf_adv23_lev, wrf_adv32_lev and wrf_adv20_lev are the next layer up and the two top layers.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv20_lev`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv20_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv20_lev.esm)

Parameters: `W`, `q`, `i`, `j`, `k`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = 0, F_{\mathrm{lo}} = \operatorname{wrf\_flux2\_lev}(f_{\mathrm{k}} = q_{i, j, k}, f_{\mathrm{km1}} = q_{i, j, k - 1}, \mathit{vel} = W_{i, j, k}, w_{\mathrm{k}} = \mathit{fnm}_{k}, w_{\mathrm{km1}} = \mathit{fnp}_{k}), \mathit{rd} = \mathit{rdnw}_{k})$$</div>

WRF's vertical flux-form advection at the top layer (i, j, k = NLEV) of a layer field q (module_advect_em.F, vert_order = 3): wrf_flux_div(rdnw[k], wrf_flux2_lev(W[k], q[k], q[k-1], fnm[k], fnp[k]), 0), the second-order interpolated flux through the interface below and no flux through the model top (WRF vflux(kte) = 0). The mirror of wrf_adv02_lev.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv23_lev`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv23_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv23_lev.esm)

Parameters: `W`, `q`, `i`, `j`, `k`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k + 1}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i, j, k - 1}, q_{\mathrm{p1}} = q_{i, j, k + 2}, s = -1, \mathit{vel} = W_{i, j, k + 1}), F_{\mathrm{lo}} = \operatorname{wrf\_flux2\_lev}(f_{\mathrm{k}} = q_{i, j, k}, f_{\mathrm{km1}} = q_{i, j, k - 1}, \mathit{vel} = W_{i, j, k}, w_{\mathrm{k}} = \mathit{fnm}_{k}, w_{\mathrm{km1}} = \mathit{fnp}_{k}), \mathit{rd} = \mathit{rdnw}_{k})$$</div>

WRF's vertical flux-form advection at the second layer (i, j, k = 2) of a layer field q (module_advect_em.F, vert_order = 3): wrf_flux_div(rdnw[k], wrf_flux2_lev(W[k], q[k], q[k-1], fnm[k], fnp[k]), wrf_flux3(W[k+1], q[k-1], q[k], q[k+1], q[k+2], s = -1)), the second-order interpolated flux through the interface below and the third-order flux through the interface above. See wrf_adv02_lev.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv23_x`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv23_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv23_x.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i + 1, j, k}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i - 1, j, k}, q_{\mathrm{p1}} = q_{i + 2, j, k}, s = 1, \mathit{vel} = V_{i + o_{\mathrm{vhi}}, j, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, \mathit{vel} = V_{i + o_{\mathrm{vlo}}, j, k}), \mathit{rd} = \mathit{rdx})$$</div>

WRF's flux-form advection along x at the point (i, j, k) of a field q, the second point from a low open boundary (module_advect_em.F, open_xs with h_*_adv_order = 5, the degraded orders next to the edge): wrf_flux_div(rdx, wrf_flux2(V[i + o_vlo], q[i-1], q[i]), wrf_flux3(V[i + o_vhi], q[i-1], q[i], q[i+1], q[i+2], s = 1)), second order through the low face, third order through the high face. o_vlo and o_vhi place the advecting mass flux relative to the point (0 and 1 when q is on mass points and V on the x faces; -1 and 0 when q is u and V on mass points). wrf_adv35_x, wrf_adv53_x and wrf_adv32_x are the next point in and the two mirror points at the high boundary, and wrf_adv55_x is the interior.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv23_y`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv23_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv23_y.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j + 1, k}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i, j - 1, k}, q_{\mathrm{p1}} = q_{i, j + 2, k}, s = 1, \mathit{vel} = V_{i, j + o_{\mathrm{vhi}}, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, \mathit{vel} = V_{i, j + o_{\mathrm{vlo}}, k}), \mathit{rd} = \mathit{rdy})$$</div>

WRF's flux-form advection along y at the point (i, j, k) of a field q, the second point from a low open y boundary (module_advect_em.F, open_ys with h_*_adv_order = 5): wrf_flux_div(rdy, wrf_flux2(V[j + o_vlo], q[j-1], q[j]), wrf_flux3(V[j + o_vhi], q[j-1], ..., q[j+2], s = 1)), second order through the low face, third order through the high face. The y twin of wrf_adv23_x; see it for the offsets.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv23s_x`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv23s_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv23s_x.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i + 1, j, k}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i - 1, j, k}, q_{\mathrm{p1}} = q_{i + 2, j, k}, s = 1, \mathit{vel} = V_{i + o_{\mathrm{vhi}}, j, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = \operatorname{wrf\_specified\_upwind}(q_{\mathrm{b}} = q_{i - 1, j, k}, q_{\mathrm{in}} = q_{i, j, k}, s = 1), \mathit{vel} = V_{i + o_{\mathrm{vlo}}, j, k}), \mathit{rd} = \mathit{rdx})$$</div>

wrf_adv23_x for a SPECIFIED lateral boundary along x (advect_u's 'specified uses upstream normal wind at boundaries'): the same flux divergence at the second point from a low boundary, except that the second-order flux through the low face, between the boundary point and this one, carries wrf_specified_upwind of the boundary value instead of the boundary value itself, i.e. this point's own value when the flow here leaves the domain. WRF applies it to the boundary-normal momentum only (u along x, v along y); a specified-boundary consumer imports wrf_adv5_u_x_specified, which places it. See wrf_adv23_x for the stencil and its offsets.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv23s_y`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv23s_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv23s_y.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j + 1, k}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i, j - 1, k}, q_{\mathrm{p1}} = q_{i, j + 2, k}, s = 1, \mathit{vel} = V_{i, j + o_{\mathrm{vhi}}, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = \operatorname{wrf\_specified\_upwind}(q_{\mathrm{b}} = q_{i, j - 1, k}, q_{\mathrm{in}} = q_{i, j, k}, s = 1), \mathit{vel} = V_{i, j + o_{\mathrm{vlo}}, k}), \mathit{rd} = \mathit{rdy})$$</div>

wrf_adv23_y for a SPECIFIED lateral boundary along y (advect_v's 'specified uses upstream normal wind at boundaries'): the same flux divergence at the second point from a low boundary, except that the second-order flux through the low face, between the boundary point and this one, carries wrf_specified_upwind of the boundary value instead of the boundary value itself, i.e. this point's own value when the flow here leaves the domain. WRF applies it to the boundary-normal momentum only (u along x, v along y); a specified-boundary consumer imports wrf_adv5_v_y_specified, which places it. See wrf_adv23_y for the stencil and its offsets.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv32_lev`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv32_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv32_lev.esm)

Parameters: `W`, `q`, `i`, `j`, `k`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux2\_lev}(f_{\mathrm{k}} = q_{i, j, k + 1}, f_{\mathrm{km1}} = q_{i, j, k}, \mathit{vel} = W_{i, j, k + 1}, w_{\mathrm{k}} = \mathit{fnm}_{k + 1}, w_{\mathrm{km1}} = \mathit{fnp}_{k + 1}), F_{\mathrm{lo}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j, k - 1}, q_{\mathrm{m2}} = q_{i, j, k - 2}, q_{\mathrm{p1}} = q_{i, j, k + 1}, s = -1, \mathit{vel} = W_{i, j, k}), \mathit{rd} = \mathit{rdnw}_{k})$$</div>

WRF's vertical flux-form advection at the second layer from the top (i, j, k = NLEV-1) of a layer field q (module_advect_em.F, vert_order = 3): wrf_flux_div(rdnw[k], wrf_flux3(W[k], q[k-2], q[k-1], q[k], q[k+1], s = -1), wrf_flux2_lev(W[k+1], q[k+1], q[k], fnm[k+1], fnp[k+1])), the third-order flux through the interface below and the second-order interpolated flux through the interface above. The mirror of wrf_adv23_lev.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv32_x`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv32_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv32_x.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i + 1, j, k}, q_{\mathrm{m1}} = q_{i, j, k}, \mathit{vel} = V_{i + o_{\mathrm{vhi}}, j, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, s = 1, \mathit{vel} = V_{i + o_{\mathrm{vlo}}, j, k}), \mathit{rd} = \mathit{rdx})$$</div>

WRF's flux-form advection along x at the point (i, j, k) of a field q, the second point from a high open boundary (module_advect_em.F, open_xe with h_*_adv_order = 5, the degraded orders next to the edge): wrf_flux_div(rdx, wrf_flux3(V[i + o_vlo], q[i-2], q[i-1], q[i], q[i+1], s = 1), wrf_flux2(V[i + o_vhi], q[i], q[i+1])), third order through the low face, second order through the high face. The mirror of wrf_adv23_x; see it for the offsets.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv32_y`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv32_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv32_y.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j + 1, k}, q_{\mathrm{m1}} = q_{i, j, k}, \mathit{vel} = V_{i, j + o_{\mathrm{vhi}}, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, s = 1, \mathit{vel} = V_{i, j + o_{\mathrm{vlo}}, k}), \mathit{rd} = \mathit{rdy})$$</div>

WRF's flux-form advection along y at the point (i, j, k) of a field q, the second point from a high open y boundary (module_advect_em.F, open_ye): wrf_flux_div(rdy, wrf_flux3(V[j + o_vlo], q[j-2], ..., q[j+1], s = 1), wrf_flux2(V[j + o_vhi], q[j], q[j+1])). The y twin of wrf_adv32_x.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv32s_x`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv32s_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv32s_x.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = \operatorname{wrf\_specified\_upwind}(q_{\mathrm{b}} = q_{i + 1, j, k}, q_{\mathrm{in}} = q_{i, j, k}, s = -1), q_{\mathrm{m1}} = q_{i, j, k}, \mathit{vel} = V_{i + o_{\mathrm{vhi}}, j, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, s = 1, \mathit{vel} = V_{i + o_{\mathrm{vlo}}, j, k}), \mathit{rd} = \mathit{rdx})$$</div>

wrf_adv32_x for a SPECIFIED lateral boundary along x (advect_u's 'specified uses upstream normal wind at boundaries'): the same flux divergence at the second point from a high boundary, except that the second-order flux through the high face, between the boundary point and this one, carries wrf_specified_upwind of the boundary value instead of the boundary value itself, i.e. this point's own value when the flow here leaves the domain. WRF applies it to the boundary-normal momentum only (u along x, v along y); a specified-boundary consumer imports wrf_adv5_u_x_specified, which places it. See wrf_adv32_x for the stencil and its offsets.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv32s_y`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv32s_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv32s_y.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = \operatorname{wrf\_specified\_upwind}(q_{\mathrm{b}} = q_{i, j + 1, k}, q_{\mathrm{in}} = q_{i, j, k}, s = -1), q_{\mathrm{m1}} = q_{i, j, k}, \mathit{vel} = V_{i, j + o_{\mathrm{vhi}}, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, s = 1, \mathit{vel} = V_{i, j + o_{\mathrm{vlo}}, k}), \mathit{rd} = \mathit{rdy})$$</div>

wrf_adv32_y for a SPECIFIED lateral boundary along y (advect_v's 'specified uses upstream normal wind at boundaries'): the same flux divergence at the second point from a high boundary, except that the second-order flux through the high face, between the boundary point and this one, carries wrf_specified_upwind of the boundary value instead of the boundary value itself, i.e. this point's own value when the flow here leaves the domain. WRF applies it to the boundary-normal momentum only (u along x, v along y); a specified-boundary consumer imports wrf_adv5_v_y_specified, which places it. See wrf_adv32_y for the stencil and its offsets.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv33_lev`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>stencil width 5</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv33_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv33_lev.esm)

Parameters: `W`, `q`, `i`, `j`, `k`, `rd`, `o_wlo`, `o_whi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k + 1}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i, j, k - 1}, q_{\mathrm{p1}} = q_{i, j, k + 2}, s = -1, \mathit{vel} = W_{i, j, k + o_{\mathrm{whi}}}), F_{\mathrm{lo}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j, k - 1}, q_{\mathrm{m2}} = q_{i, j, k - 2}, q_{\mathrm{p1}} = q_{i, j, k + 1}, s = -1, \mathit{vel} = W_{i, j, k + o_{\mathrm{wlo}}}), \mathit{rd} = \mathit{rd})$$</div>

WRF's third-order vertical flux-form advection at the point (i, j, k) of a field q (module_advect_em.F, vert_order = 3, the interior of the column): wrf_flux_div(rd, wrf_flux3(W[k + o_wlo], q[k-2], q[k-1], q[k], q[k+1], s = -1), wrf_flux3(W[k + o_whi], q[k-1], q[k], q[k+1], q[k+2], s = -1)), with s = -1 because eta falls with height, so WRF's upwind side is reversed. o_wlo and o_whi place the vertical mass flux through the point's low and high interfaces (0 and 1 when q is on layers and W on the interfaces lev_nodes; -1 and 0 when q is w on the interfaces and W is the flux averaged to layers), and rd is the point's reciprocal eta spacing (rdnw[k] on layers, rdn[k] on interfaces). Used by wrf_adv3_lev, wrf_adv3_lev_u, wrf_adv3_lev_v and wrf_adv3_lev_w.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv35_x`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>stencil width 6</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv35_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv35_x.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i + 1, j, k}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i - 1, j, k}, q_{\mathrm{m3}} = q_{i - 2, j, k}, q_{\mathrm{p1}} = q_{i + 2, j, k}, q_{\mathrm{p2}} = q_{i + 3, j, k}, \mathit{vel} = V_{i + o_{\mathrm{vhi}}, j, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, s = 1, \mathit{vel} = V_{i + o_{\mathrm{vlo}}, j, k}), \mathit{rd} = \mathit{rdx})$$</div>

WRF's flux-form advection along x at the point (i, j, k) of a field q, the third point from a low open boundary (module_advect_em.F, open_xs with h_*_adv_order = 5, the degraded orders next to the edge): wrf_flux_div(rdx, wrf_flux3(V[i + o_vlo], q[i-2], q[i-1], q[i], q[i+1], s = 1), wrf_flux5(V[i + o_vhi], q[i-2], ..., q[i+3])), third order through the low face, fifth order through the high face. See wrf_adv23_x for the offsets.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv35_y`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>stencil width 6</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv35_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv35_y.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j + 1, k}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i, j - 1, k}, q_{\mathrm{m3}} = q_{i, j - 2, k}, q_{\mathrm{p1}} = q_{i, j + 2, k}, q_{\mathrm{p2}} = q_{i, j + 3, k}, \mathit{vel} = V_{i, j + o_{\mathrm{vhi}}, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, s = 1, \mathit{vel} = V_{i, j + o_{\mathrm{vlo}}, k}), \mathit{rd} = \mathit{rdy})$$</div>

WRF's flux-form advection along y at the point (i, j, k) of a field q, the third point from a low open y boundary (module_advect_em.F, open_ys): wrf_flux_div(rdy, wrf_flux3(V[j + o_vlo], q[j-2], ..., q[j+1], s = 1), wrf_flux5(V[j + o_vhi], q[j-2], ..., q[j+3])). The y twin of wrf_adv35_x.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv53_x`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>stencil width 6</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv53_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv53_x.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i + 1, j, k}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i - 1, j, k}, q_{\mathrm{p1}} = q_{i + 2, j, k}, s = 1, \mathit{vel} = V_{i + o_{\mathrm{vhi}}, j, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{m3}} = q_{i - 3, j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, q_{\mathrm{p2}} = q_{i + 2, j, k}, \mathit{vel} = V_{i + o_{\mathrm{vlo}}, j, k}), \mathit{rd} = \mathit{rdx})$$</div>

WRF's flux-form advection along x at the point (i, j, k) of a field q, the third point from a high open boundary (module_advect_em.F, open_xe with h_*_adv_order = 5, the degraded orders next to the edge): wrf_flux_div(rdx, wrf_flux5(V[i + o_vlo], q[i-3], ..., q[i+2]), wrf_flux3(V[i + o_vhi], q[i-1], q[i], q[i+1], q[i+2], s = 1)), fifth order through the low face, third order through the high face. The mirror of wrf_adv35_x; see wrf_adv23_x for the offsets.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv53_y`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>stencil width 6</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv53_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv53_y.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j + 1, k}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i, j - 1, k}, q_{\mathrm{p1}} = q_{i, j + 2, k}, s = 1, \mathit{vel} = V_{i, j + o_{\mathrm{vhi}}, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{m3}} = q_{i, j - 3, k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, q_{\mathrm{p2}} = q_{i, j + 2, k}, \mathit{vel} = V_{i, j + o_{\mathrm{vlo}}, k}), \mathit{rd} = \mathit{rdy})$$</div>

WRF's flux-form advection along y at the point (i, j, k) of a field q, the third point from a high open y boundary (module_advect_em.F, open_ye): wrf_flux_div(rdy, wrf_flux5(V[j + o_vlo], q[j-3], ..., q[j+2]), wrf_flux3(V[j + o_vhi], q[j-1], ..., q[j+2], s = 1)). The y twin of wrf_adv53_x.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv55_x`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>stencil width 7</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv55_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv55_x.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`, `o_m3`, `o_m2`, `o_m1`, `o_p1`, `o_p2`, `o_p3`

<div class="math-block">$$\operatorname{wrf\_adv5\_cell}(U_{\mathrm{hi}} = V_{i + o_{\mathrm{vhi}}, j, k}, U_{\mathrm{lo}} = V_{i + o_{\mathrm{vlo}}, j, k}, q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i + o_{\mathrm{m1}}, j, k}, q_{\mathrm{m2}} = q_{i + o_{\mathrm{m2}}, j, k}, q_{\mathrm{m3}} = q_{i + o_{\mathrm{m3}}, j, k}, q_{\mathrm{p1}} = q_{i + o_{\mathrm{p1}}, j, k}, q_{\mathrm{p2}} = q_{i + o_{\mathrm{p2}}, j, k}, q_{\mathrm{p3}} = q_{i + o_{\mathrm{p3}}, j, k}, \mathit{rd} = \mathit{rdx})$$</div>

WRF's fifth-order flux-form advection along x at the point (i, j, k) of a field q (module_advect_em.F, h_*_adv_order = 5), with both of the point's flux faces fifth order: wrf_adv5_cell(rdx, V[i + o_vlo], V[i + o_vhi], q[i + o_m3], q[i + o_m2], q[i + o_m1], q[i], q[i + o_p1], q[i + o_p2], q[i + o_p3]). The offsets say where along x each operand sits relative to the point: o_vlo and o_vhi the advecting mass flux through the point's low and high flux faces (0 and 1 when q is on mass points and V on the x faces; -1 and 0 when q is u on the x faces and V on mass points), and o_m3..o_p3 the neighbours, -3..3 in the interior. A periodic rule binds the ends' neighbours wrapped (o_m3 = NX - 3 at i = 1 reads q[NX - 2]), so the interior and every wrapped end point of every field apply this one stencil. A rule applies it inside an faq over the region's points.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv55_y`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>stencil width 7</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv55_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv55_y.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `o_vlo`, `o_vhi`, `o_m3`, `o_m2`, `o_m1`, `o_p1`, `o_p2`, `o_p3`

<div class="math-block">$$\operatorname{wrf\_adv5\_cell}(U_{\mathrm{hi}} = V_{i, j + o_{\mathrm{vhi}}, k}, U_{\mathrm{lo}} = V_{i, j + o_{\mathrm{vlo}}, k}, q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j + o_{\mathrm{m1}}, k}, q_{\mathrm{m2}} = q_{i, j + o_{\mathrm{m2}}, k}, q_{\mathrm{m3}} = q_{i, j + o_{\mathrm{m3}}, k}, q_{\mathrm{p1}} = q_{i, j + o_{\mathrm{p1}}, k}, q_{\mathrm{p2}} = q_{i, j + o_{\mathrm{p2}}, k}, q_{\mathrm{p3}} = q_{i, j + o_{\mathrm{p3}}, k}, \mathit{rd} = \mathit{rdy})$$</div>

WRF's fifth-order flux-form advection along y at the point (i, j, k) of a field q (module_advect_em.F, h_*_adv_order = 5), with both of the point's flux faces fifth order: wrf_adv5_cell(rdy, V[j + o_vlo], V[j + o_vhi], q[j + o_m3], q[j + o_m2], q[j + o_m1], q[j], q[j + o_p1], q[j + o_p2], q[j + o_p3]). The offsets say where along y each operand sits relative to the point: o_vlo and o_vhi the advecting mass flux through the point's low and high flux faces (0 and 1 when q is on mass points and V on the y faces; -1 and 0 when q is v on the y faces and V on mass points), and o_m3..o_p3 the neighbours, -3..3 in the interior. A periodic rule binds the ends' neighbours wrapped (o_m3 = NY - 3 at j = 1 reads q[NY - 2]). The y twin of wrf_adv55_x.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_adv5_cell`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>stencil width 7</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_adv5_cell.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_adv5_cell.esm)

Parameters: `rd`, `U_lo`, `U_hi`, `q_m3`, `q_m2`, `q_m1`, `q_0`, `q_p1`, `q_p2`, `q_p3`

<div class="math-block">$$\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{\mathrm{p1}}, q_{\mathrm{m1}} = q_{\mathrm{0}}, q_{\mathrm{m2}} = q_{\mathrm{m1}}, q_{\mathrm{m3}} = q_{\mathrm{m2}}, q_{\mathrm{p1}} = q_{\mathrm{p2}}, q_{\mathrm{p2}} = q_{\mathrm{p3}}, \mathit{vel} = U_{\mathrm{hi}}), F_{\mathrm{lo}} = \operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{\mathrm{0}}, q_{\mathrm{m1}} = q_{\mathrm{m1}}, q_{\mathrm{m2}} = q_{\mathrm{m2}}, q_{\mathrm{m3}} = q_{\mathrm{m3}}, q_{\mathrm{p1}} = q_{\mathrm{p1}}, q_{\mathrm{p2}} = q_{\mathrm{p2}}, \mathit{vel} = U_{\mathrm{lo}}), \mathit{rd} = \mathit{rd})$$</div>

WRF's fifth-order flux-form advection at one cell along one horizontal axis (module_advect_em.F advect_scalar, h_sca_adv_order = 5): wrf_flux_div(rd, F_lo, F_hi) with F_lo = wrf_flux5(U_lo, q_m3, ..., q_p2) the flux through the cell's low face and F_hi = wrf_flux5(U_hi, q_m2, ..., q_p3) through its high face. q_0 is the cell, q_m3..q_m1 and q_p1..q_p3 its neighbours toward the low and the high end, U_lo and U_hi the face mass fluxes, rd the reciprocal spacing (rdx or rdy). wrf_adv55_x and wrf_adv55_y bind it at a grid point, with the neighbours at plain offsets in the interior and wrapped at the ends of a periodic axis, so every point of either axis spells the same scheme.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_lev`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_lev.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits0.5 \left(f_{i, j, k} + f_{i, j, k + 1}\right)\right]_{i \in x, j \in y, k \in \mathit{lev}}$$</div>

The WRF-ARW mean of an interface field over each layer: wrf_avg_lev(f) for f [x, y, lev_nodes] is (f[k] + f[k+1])/2 on layer k, shape [x, y, lev]. It is the layer-mean geopotential of horizontal_pressure_gradient, whose geopotential term (ph(i,k+1)-ph(i-1,k+1) + ph(i,k)-ph(i-1,k))*0.5*rdx is partial(wrf_avg_lev(ph), x): the same number up to the order of two floating-point additions.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_lev_u`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_lev_u.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_lev_u.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits\operatorname{wrf\_two\_point\_mean}(f_{\mathrm{hi}} = f_{i, j, k + 1}, f_{\mathrm{lo}} = f_{i, j, k})\right]_{i \in x_{\mathrm{stag}}, j \in y, k \in \mathit{lev}}$$</div>

The equal-weight average of an interface field at the u points onto the layers: wrf_avg_lev(f) for f [x_stag, y, lev_nodes] is (f[k] + f[k+1])/2, shape [x_stag, y, lev]. One of the overloads of wrf_avg_lev, scoped by the exact shape of its operand. Uses (module_diffusion_em.F): the terrain slope z_x at a u point, 0.5*(zx(i,k,j) + zx(i,k+1,j)) in horizontal_diffusion_u_2 and horizontal_diffusion_s; the deformation D13 and the vertical velocity's x average at a u point (cal_deform_and_div's 0.25*(hat(i,k)+hat(i,k+1)+hat(i-1,k)+hat(i-1,k+1)), this of wrf_avg_x), and D13^2's four-point mean at a mass point (tke_shear). No boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_lev_v`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_lev_v.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_lev_v.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits\operatorname{wrf\_two\_point\_mean}(f_{\mathrm{hi}} = f_{i, j, k + 1}, f_{\mathrm{lo}} = f_{i, j, k})\right]_{i \in x, j \in y_{\mathrm{stag}}, k \in \mathit{lev}}$$</div>

The equal-weight average of an interface field at the v points onto the layers: wrf_avg_lev(f) for f [x, y_stag, lev_nodes] is (f[k] + f[k+1])/2, shape [x, y_stag, lev]. One of the overloads of wrf_avg_lev, scoped by the exact shape of its operand. The y twin of wrf_avg_lev_u. No boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_x_2d_open`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_2d_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_2d_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i - 1, j} + f_{i, j}\right)\right]_{2 \le i \le \mathit{NX}, j \in y} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \\ \left[\sum\limits f_{1, j}\right]_{1 \le i \le 1, j \in y} &amp; [1, 1] \times [1, \mathit{NY}] \\ \left[\sum\limits f_{\mathit{NX}, j}\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \end{array}\right]$$</div>

The WRF-ARW C-grid average along x of a horizontal (column) field onto the x faces: wrf_avg_x(f) for f [x, y] is (f[i-1] + f[i])/2 on face i, shape [x_stag, y]. One of the overloads of wrf_avg_x, scoped by the exact shape of its operand. Uses: the Coriolis parameters at the faces of the momentum they turn (module_big_step_utilities_em.F coriolis: 0.5*(f(i,j)+f(i-1,j)), 0.5*(e(i,j)+e(i-1,j)) and 0.5*(cosa(i,j)+cosa(i-1,j)) at a u face, the same along y at a v face). OPEN or specified boundaries: an edge face takes the value of the one cell it touches (calc_mu_uv's convention), as wrf_avg_x_open does for a 3-D field. WRF's Coriolis term, the use here, skips the edge faces of an open boundary.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_x_2d_periodic`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_2d_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_2d_periodic.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i - 1, j} + f_{i, j}\right)\right]_{2 \le i \le \mathit{NX}, j \in y} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \\ \left[\sum\limits0.5 \left(f_{\mathit{NX}, j} + f_{1, j}\right)\right]_{1 \le i \le 1, j \in y} &amp; [1, 1] \times [1, \mathit{NY}] \\ \left[\sum\limits0.5 \left(f_{\mathit{NX}, j} + f_{1, j}\right)\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \end{array}\right]$$</div>

The WRF-ARW C-grid average along x of a horizontal (column) field onto the x faces: wrf_avg_x(f) for f [x, y] is (f[i-1] + f[i])/2 on face i, shape [x_stag, y]. One of the overloads of wrf_avg_x, scoped by the exact shape of its operand. Uses: the Coriolis parameters at the faces of the momentum they turn (module_big_step_utilities_em.F coriolis: 0.5*(f(i,j)+f(i-1,j)), 0.5*(e(i,j)+e(i-1,j)) and 0.5*(cosa(i,j)+cosa(i-1,j)) at a u face, the same along y at a v face). PERIODIC: the edge faces 1 and NX+1 (the same face) average cells NX and 1, as WRF's halo makes them.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_x_e`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_e.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_e.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits\operatorname{wrf\_two\_point\_mean}(f_{\mathrm{hi}} = f_{i + 1, j, k}, f_{\mathrm{lo}} = f_{i, j, k})\right]_{i \in x, j \in y_{\mathrm{stag}}, k \in \mathit{lev}}$$</div>

The WRF-ARW C-grid average along x of a field on the horizontal corners [x_stag, y_stag, lev] onto the v points: wrf_avg_x(f) is (f[i] + f[i+1])/2, shape [x, y_stag, lev]. One of the overloads of wrf_avg_x, scoped by the exact shape of its operand. The x twin of wrf_avg_y_e (titau12 at a v point in horizontal_diffusion_v_2, the eight-point mean of z_x about a v point). No boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_x_open`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i - 1, j, k} + f_{i, j, k}\right)\right]_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits f_{1, j, k}\right]_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits f_{\mathit{NX}, j, k}\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid average along x of a field on the cells along x onto the x faces: wrf_avg_x(f) for f [x, y, lev] is (f[i-1] + f[i])/2 on face i, shape [x_stag, y, lev]. One of the overloads of wrf_avg_x, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). OPEN or specified boundaries: an edge face takes the value of the one cell it touches (WRF's calc_mu_uv convention for mu on an edge face). Where WRF reads a halo value instead, the edge face is one WRF does not prognose with this average on an open edge.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_x_periodic`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_periodic.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i - 1, j, k} + f_{i, j, k}\right)\right]_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits0.5 \left(f_{\mathit{NX}, j, k} + f_{1, j, k}\right)\right]_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits0.5 \left(f_{\mathit{NX}, j, k} + f_{1, j, k}\right)\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid average along x of a field on the cells along x onto the x faces: wrf_avg_x(f) for f [x, y, lev] is (f[i-1] + f[i])/2 on face i, shape [x_stag, y, lev]. One of the overloads of wrf_avg_x, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). PERIODIC: the edge faces 1 and NX+1 (the same face) average cells NX and 1, as WRF's halo makes them.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_x_u`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_u.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_u.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits0.5 \left(f_{i, j, k} + f_{i + 1, j, k}\right)\right]_{1 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}}$$</div>

The WRF-ARW C-grid average along x of a field on the x faces onto the cells: wrf_avg_x(f) for f [x_stag, y, lev] is (f[i] + f[i+1])/2 on cell i, shape [x, y, lev]. One of the overloads of wrf_avg_x, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). Every cell has both of its faces, so no boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_x_u_2d`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_u_2d.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_u_2d.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits\operatorname{wrf\_two\_point\_mean}(f_{\mathrm{hi}} = f_{i + 1, j}, f_{\mathrm{lo}} = f_{i, j})\right]_{1 \le i \le \mathit{NX}, j \in y}$$</div>

The WRF-ARW C-grid average along x of a horizontal (column) field on the x faces onto the cells: wrf_avg_x(f) for f [x_stag, y] is (f[i] + f[i+1])/2 on cell i, shape [x, y]. One of the overloads of wrf_avg_x, scoped by the exact shape of its operand; the 2-D counterpart of wrf_avg_x_u. Use: the terrain slope in WRF's kinematic lower boundary condition on w, w(i,1,j) = msftx 0.5 rdx [ (ht(i+1)-ht(i)) u_g(i+1) + (ht(i)-ht(i-1)) u_g(i) ] + msfty 0.5 rdy [ ... v_g ... ] (module_small_step_em.F advance_w and module_bc_em.F set_w_surface, u_g the cf1-cf3 extrapolation of u to the ground), which is wrf_avg_x(partial(ht, x) * u_g) + wrf_avg_y(partial(ht, y) * v_g) with the map factors. Every cell has both of its faces, so no boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_x_uw`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_uw.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_uw.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits\operatorname{wrf\_two\_point\_mean}(f_{\mathrm{hi}} = f_{i + 1, j, k}, f_{\mathrm{lo}} = f_{i, j, k})\right]_{i \in x, j \in y, k \in \mathit{lev\_nodes}}$$</div>

The WRF-ARW C-grid average along x of a field on the x faces at the interfaces onto the w points: wrf_avg_x(f) for f [x_stag, y, lev_nodes] is (f[i] + f[i+1])/2, shape [x, y, lev_nodes]. One of the overloads of wrf_avg_x, scoped by the exact shape of its operand. Uses (module_diffusion_em.F): the terrain slope z_x at a w point, 0.5*(zx(i,k,j) + zx(i+1,k,j)) in horizontal_diffusion_w_2, and at a mass point as wrf_avg_lev of it (the four-point tmpzx of cal_deform_and_div and horizontal_diffusion_s); the u-w stress titau13 at a w point (horizontal_diffusion_w_2's titau1avg, with wrf_avg_lev) and the deformation D13 there (tke_shear's surface term). Every point has both of its faces, so no boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_x_v_2d_open`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_v_2d_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_v_2d_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_mean2\_cell}(f_{\mathrm{hi}} = f_{i, j}, f_{\mathrm{lo}} = f_{i - 1, j})\right]_{2 \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY} + 1] \\ \left[\sum\limits f_{1, j}\right]_{1 \le i \le 1, j \in y_{\mathrm{stag}}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \\ \left[\sum\limits f_{\mathit{NX}, j}\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y_{\mathrm{stag}}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid average along x of a horizontal field on the v points onto the corners of the horizontal grid: wrf_avg_x(f) for f [x, y_stag] is (f[i-1] + f[i])/2 on corner i, shape [x_stag, y_stag]. One of the overloads of wrf_avg_x, scoped by the exact shape of its operand. Use: the map-factor ratio at a corner in WRF's constant-K diffusion of v (module_big_step_utilities_em.F horizontal_diffusion 'v': (msfvx(i,j)+msfvx(i-1,j))/(msfvy(i,j)+msfvy(i-1,j)), the ratio of two such averages). OPEN or specified boundaries: an edge face takes the value of the one point it touches, as wrf_avg_x_2d_open does; WRF's diffusion, the use here, does not diffuse the points next to an open edge, so it never reads them. The interior faces apply the two-point mean wrf_mean2_cell.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_x_v_2d_periodic`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_v_2d_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_v_2d_periodic.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_mean2\_cell}(f_{\mathrm{hi}} = f_{i, j}, f_{\mathrm{lo}} = f_{i - 1, j})\right]_{2 \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY} + 1] \\ \left[\sum\limits\operatorname{wrf\_mean2\_cell}(f_{\mathrm{hi}} = f_{i, j}, f_{\mathrm{lo}} = f_{i + \left(\mathit{NX} - 1\right), j})\right]_{1 \le i \le 1, j \in y_{\mathrm{stag}}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \\ \left[\sum\limits\operatorname{wrf\_mean2\_cell}(f_{\mathrm{hi}} = f_{i - \mathit{NX}, j}, f_{\mathrm{lo}} = f_{i - 1, j})\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y_{\mathrm{stag}}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid average along x of a horizontal field on the v points onto the corners of the horizontal grid: wrf_avg_x(f) for f [x, y_stag] is (f[i-1] + f[i])/2 on corner i, shape [x_stag, y_stag]. One of the overloads of wrf_avg_x, scoped by the exact shape of its operand. Use: the map-factor ratio at a corner in WRF's constant-K diffusion of v (module_big_step_utilities_em.F horizontal_diffusion 'v': (msfvx(i,j)+msfvx(i-1,j))/(msfvy(i,j)+msfvy(i-1,j)), the ratio of two such averages). PERIODIC (periodic_x): the edge faces 1 and NX+1 are the same face, (f[NX] + f[1])/2. Every face applies the two-point mean wrf_mean2_cell; the seam faces bind the wrapped neighbour by offset from the loop index, f[i + NX - 1] at face 1 and f[i - NX] at face NX+1.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_x_v_open`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_v_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_v_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i - 1, j, k} + f_{i, j, k}\right)\right]_{2 \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits f_{1, j, k}\right]_{1 \le i \le 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits f_{\mathit{NX}, j, k}\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid average along x of a field on the cells along x onto the x faces: wrf_avg_x(f) for f [x, y_stag, lev] is (f[i-1] + f[i])/2 on face i, shape [x_stag, y_stag, lev]. One of the overloads of wrf_avg_x, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). OPEN or specified boundaries: an edge face takes the value of the one cell it touches (WRF's calc_mu_uv convention for mu on an edge face). Where WRF reads a halo value instead, the edge face is one WRF does not prognose with this average on an open edge.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_x_v_periodic`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_v_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_v_periodic.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i - 1, j, k} + f_{i, j, k}\right)\right]_{2 \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits0.5 \left(f_{\mathit{NX}, j, k} + f_{1, j, k}\right)\right]_{1 \le i \le 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits0.5 \left(f_{\mathit{NX}, j, k} + f_{1, j, k}\right)\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid average along x of a field on the cells along x onto the x faces: wrf_avg_x(f) for f [x, y_stag, lev] is (f[i-1] + f[i])/2 on face i, shape [x_stag, y_stag, lev]. One of the overloads of wrf_avg_x, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). PERIODIC: the edge faces 1 and NX+1 (the same face) average cells NX and 1, as WRF's halo makes them.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_x_w_open`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_w_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_w_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i - 1, j, k} + f_{i, j, k}\right)\right]_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev\_nodes}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits f_{1, j, k}\right]_{1 \le i \le 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits f_{\mathit{NX}, j, k}\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid average along x of a field on the cells along x onto the x faces: wrf_avg_x(f) for f [x, y, lev_nodes] is (f[i-1] + f[i])/2 on face i, shape [x_stag, y, lev_nodes]. One of the overloads of wrf_avg_x, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). OPEN or specified boundaries: an edge face takes the value of the one cell it touches (WRF's calc_mu_uv convention for mu on an edge face). Where WRF reads a halo value instead, the edge face is one WRF does not prognose with this average on an open edge.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_x_w_periodic`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_x_w_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_x_w_periodic.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i - 1, j, k} + f_{i, j, k}\right)\right]_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev\_nodes}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits0.5 \left(f_{\mathit{NX}, j, k} + f_{1, j, k}\right)\right]_{1 \le i \le 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits0.5 \left(f_{\mathit{NX}, j, k} + f_{1, j, k}\right)\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid average along x of a field on the cells along x onto the x faces: wrf_avg_x(f) for f [x, y, lev_nodes] is (f[i-1] + f[i])/2 on face i, shape [x_stag, y, lev_nodes]. One of the overloads of wrf_avg_x, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). PERIODIC: the edge faces 1 and NX+1 (the same face) average cells NX and 1, as WRF's halo makes them.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_y_2d_open`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_2d_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_2d_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j - 1} + f_{i, j}\right)\right]_{i \in x, 2 \le j \le \mathit{NY}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \\ \left[\sum\limits f_{i, 1}\right]_{i \in x, 1 \le j \le 1} &amp; [1, \mathit{NX}] \times [1, 1] \\ \left[\sum\limits f_{i, \mathit{NY}}\right]_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid average along y of a horizontal (column) field onto the y faces: wrf_avg_y(f) for f [x, y] is (f[j-1] + f[j])/2 on face j, shape [x, y_stag]. One of the overloads of wrf_avg_y, scoped by the exact shape of its operand. Uses: the Coriolis parameters at the faces of the momentum they turn (module_big_step_utilities_em.F coriolis: 0.5*(f(i,j)+f(i-1,j)), 0.5*(e(i,j)+e(i-1,j)) and 0.5*(cosa(i,j)+cosa(i-1,j)) at a u face, the same along y at a v face). OPEN or specified boundaries: an edge face takes the value of the one cell it touches (calc_mu_uv's convention), as wrf_avg_y_open does for a 3-D field. WRF's Coriolis term, the use here, skips the edge faces of an open boundary.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_y_2d_periodic`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_2d_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_2d_periodic.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j - 1} + f_{i, j}\right)\right]_{i \in x, 2 \le j \le \mathit{NY}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \\ \left[\sum\limits0.5 \left(f_{i, \mathit{NY}} + f_{i, 1}\right)\right]_{i \in x, 1 \le j \le 1} &amp; [1, \mathit{NX}] \times [1, 1] \\ \left[\sum\limits0.5 \left(f_{i, \mathit{NY}} + f_{i, 1}\right)\right]_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid average along y of a horizontal (column) field onto the y faces: wrf_avg_y(f) for f [x, y] is (f[j-1] + f[j])/2 on face j, shape [x, y_stag]. One of the overloads of wrf_avg_y, scoped by the exact shape of its operand. Uses: the Coriolis parameters at the faces of the momentum they turn (module_big_step_utilities_em.F coriolis: 0.5*(f(i,j)+f(i-1,j)), 0.5*(e(i,j)+e(i-1,j)) and 0.5*(cosa(i,j)+cosa(i-1,j)) at a u face, the same along y at a v face). PERIODIC: the edge faces 1 and NY+1 (the same face) average cells NY and 1, as WRF's halo makes them.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_y_e`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_e.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_e.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits\operatorname{wrf\_two\_point\_mean}(f_{\mathrm{hi}} = f_{i, j + 1, k}, f_{\mathrm{lo}} = f_{i, j, k})\right]_{i \in x_{\mathrm{stag}}, j \in y, k \in \mathit{lev}}$$</div>

The WRF-ARW C-grid average along y of a field on the horizontal corners (the u-v points [x_stag, y_stag, lev]) onto the u points: wrf_avg_y(f) is (f[j] + f[j+1])/2, shape [x_stag, y, lev]. One of the overloads of wrf_avg_y, scoped by the exact shape of its operand. Uses (module_diffusion_em.F): the horizontal stress titau12 at a u point (horizontal_diffusion_u_2's titau2avg before its vertical interpolation), the eight-point mean of the terrain slope z_y about a u point (zy_at_u, with wrf_avg_lev and wrf_avg_x), and with wrf_avg_x_u the four-corner mean of D12^2 at a mass point (tke_shear). No boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_y_open`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j - 1, k} + f_{i, j, k}\right)\right]_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits f_{i, 1, k}\right]_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits f_{i, \mathit{NY}, k}\right]_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid average along y of a field on the cells along y onto the y faces: wrf_avg_y(f) for f [x, y, lev] is (f[j-1] + f[j])/2 on face j, shape [x, y_stag, lev]. One of the overloads of wrf_avg_y, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). OPEN or specified boundaries: an edge face takes the value of the one cell it touches (WRF's calc_mu_uv convention for mu on an edge face). Where WRF reads a halo value instead, the edge face is one WRF does not prognose with this average on an open edge.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_y_periodic`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_periodic.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j - 1, k} + f_{i, j, k}\right)\right]_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits0.5 \left(f_{i, \mathit{NY}, k} + f_{i, 1, k}\right)\right]_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits0.5 \left(f_{i, \mathit{NY}, k} + f_{i, 1, k}\right)\right]_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid average along y of a field on the cells along y onto the y faces: wrf_avg_y(f) for f [x, y, lev] is (f[j-1] + f[j])/2 on face j, shape [x, y_stag, lev]. One of the overloads of wrf_avg_y, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). PERIODIC: the edge faces 1 and NY+1 (the same face) average cells NY and 1, as WRF's halo makes them.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_y_u_2d_open`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_u_2d_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_u_2d_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_mean2\_cell}(f_{\mathrm{hi}} = f_{i, j}, f_{\mathrm{lo}} = f_{i, j - 1})\right]_{i \in x_{\mathrm{stag}}, 2 \le j \le \mathit{NY}} &amp; [1, \mathit{NX} + 1] \times [2, \mathit{NY}] \\ \left[\sum\limits f_{i, 1}\right]_{i \in x_{\mathrm{stag}}, 1 \le j \le 1} &amp; [1, \mathit{NX} + 1] \times [1, 1] \\ \left[\sum\limits f_{i, \mathit{NY}}\right]_{i \in x_{\mathrm{stag}}, \mathit{NY} + 1 \le j \le \mathit{NY} + 1} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} + 1, \mathit{NY} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid average along y of a horizontal field on the u points onto the corners of the horizontal grid: wrf_avg_y(f) for f [x_stag, y] is (f[j-1] + f[j])/2 on corner j, shape [x_stag, y_stag]. One of the overloads of wrf_avg_y, scoped by the exact shape of its operand. Use: the map-factor ratio at a corner in WRF's constant-K diffusion of u (module_big_step_utilities_em.F horizontal_diffusion 'u': (msfuy(i,j)+msfuy(i,j-1))/(msfux(i,j)+msfux(i,j-1)), the ratio of two such averages). OPEN or specified boundaries: an edge face takes the value of the one point it touches, as wrf_avg_y_2d_open does; WRF's diffusion, the use here, does not diffuse the points next to an open edge, so it never reads them. The interior faces apply the two-point mean wrf_mean2_cell.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_y_u_2d_periodic`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_u_2d_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_u_2d_periodic.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_mean2\_cell}(f_{\mathrm{hi}} = f_{i, j}, f_{\mathrm{lo}} = f_{i, j - 1})\right]_{i \in x_{\mathrm{stag}}, 2 \le j \le \mathit{NY}} &amp; [1, \mathit{NX} + 1] \times [2, \mathit{NY}] \\ \left[\sum\limits\operatorname{wrf\_mean2\_cell}(f_{\mathrm{hi}} = f_{i, j}, f_{\mathrm{lo}} = f_{i, j + \left(\mathit{NY} - 1\right)})\right]_{i \in x_{\mathrm{stag}}, 1 \le j \le 1} &amp; [1, \mathit{NX} + 1] \times [1, 1] \\ \left[\sum\limits\operatorname{wrf\_mean2\_cell}(f_{\mathrm{hi}} = f_{i, j - \mathit{NY}}, f_{\mathrm{lo}} = f_{i, j - 1})\right]_{i \in x_{\mathrm{stag}}, \mathit{NY} + 1 \le j \le \mathit{NY} + 1} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} + 1, \mathit{NY} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid average along y of a horizontal field on the u points onto the corners of the horizontal grid: wrf_avg_y(f) for f [x_stag, y] is (f[j-1] + f[j])/2 on corner j, shape [x_stag, y_stag]. One of the overloads of wrf_avg_y, scoped by the exact shape of its operand. Use: the map-factor ratio at a corner in WRF's constant-K diffusion of u (module_big_step_utilities_em.F horizontal_diffusion 'u': (msfuy(i,j)+msfuy(i,j-1))/(msfux(i,j)+msfux(i,j-1)), the ratio of two such averages). PERIODIC (periodic_y): the edge faces 1 and NY+1 are the same face, (f[NY] + f[1])/2. Every face applies the two-point mean wrf_mean2_cell; the seam faces bind the wrapped neighbour by offset from the loop index, f[j + NY - 1] at face 1 and f[j - NY] at face NY+1.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_y_u_open`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_u_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_u_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j - 1, k} + f_{i, j, k}\right)\right]_{i \in x_{\mathrm{stag}}, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits f_{i, 1, k}\right]_{i \in x_{\mathrm{stag}}, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits f_{i, \mathit{NY}, k}\right]_{i \in x_{\mathrm{stag}}, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid average along y of a field on the cells along y onto the y faces: wrf_avg_y(f) for f [x_stag, y, lev] is (f[j-1] + f[j])/2 on face j, shape [x_stag, y_stag, lev]. One of the overloads of wrf_avg_y, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). OPEN or specified boundaries: an edge face takes the value of the one cell it touches (WRF's calc_mu_uv convention for mu on an edge face). Where WRF reads a halo value instead, the edge face is one WRF does not prognose with this average on an open edge.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_y_u_periodic`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_u_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_u_periodic.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j - 1, k} + f_{i, j, k}\right)\right]_{i \in x_{\mathrm{stag}}, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits0.5 \left(f_{i, \mathit{NY}, k} + f_{i, 1, k}\right)\right]_{i \in x_{\mathrm{stag}}, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits0.5 \left(f_{i, \mathit{NY}, k} + f_{i, 1, k}\right)\right]_{i \in x_{\mathrm{stag}}, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid average along y of a field on the cells along y onto the y faces: wrf_avg_y(f) for f [x_stag, y, lev] is (f[j-1] + f[j])/2 on face j, shape [x_stag, y_stag, lev]. One of the overloads of wrf_avg_y, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). PERIODIC: the edge faces 1 and NY+1 (the same face) average cells NY and 1, as WRF's halo makes them.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_y_v`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_v.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_v.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits0.5 \left(f_{i, j, k} + f_{i, j + 1, k}\right)\right]_{i \in x, 1 \le j \le \mathit{NY}, k \in \mathit{lev}}$$</div>

The WRF-ARW C-grid average along y of a field on the y faces onto the cells: wrf_avg_y(f) for f [x, y_stag, lev] is (f[j] + f[j+1])/2 on cell j, shape [x, y, lev]. One of the overloads of wrf_avg_y, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). Every cell has both of its faces, so no boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_y_v_2d`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_v_2d.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_v_2d.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits\operatorname{wrf\_two\_point\_mean}(f_{\mathrm{hi}} = f_{i, j + 1}, f_{\mathrm{lo}} = f_{i, j})\right]_{i \in x, 1 \le j \le \mathit{NY}}$$</div>

The WRF-ARW C-grid average along y of a horizontal (column) field on the y faces onto the cells: wrf_avg_y(f) for f [x, y_stag] is (f[j] + f[j+1])/2 on cell j, shape [x, y]. One of the overloads of wrf_avg_y, scoped by the exact shape of its operand; the 2-D counterpart of wrf_avg_y_v. Use: the terrain slope in WRF's kinematic lower boundary condition on w, w(i,1,j) = msftx 0.5 rdx [ (ht(i+1)-ht(i)) u_g(i+1) + (ht(i)-ht(i-1)) u_g(i) ] + msfty 0.5 rdy [ ... v_g ... ] (module_small_step_em.F advance_w and module_bc_em.F set_w_surface, u_g the cf1-cf3 extrapolation of u to the ground), which is wrf_avg_x(partial(ht, x) * u_g) + wrf_avg_y(partial(ht, y) * v_g) with the map factors. Every cell has both of its faces, so no boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_y_vw`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_vw.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_vw.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum\limits\operatorname{wrf\_two\_point\_mean}(f_{\mathrm{hi}} = f_{i, j + 1, k}, f_{\mathrm{lo}} = f_{i, j, k})\right]_{i \in x, j \in y, k \in \mathit{lev\_nodes}}$$</div>

The WRF-ARW C-grid average along y of a field on the y faces at the interfaces onto the w points: wrf_avg_y(f) for f [x, y_stag, lev_nodes] is (f[j] + f[j+1])/2, shape [x, y, lev_nodes]. One of the overloads of wrf_avg_y, scoped by the exact shape of its operand. The y twin of wrf_avg_x_uw (the terrain slope z_y, the v-w stress titau23 and the deformation D23 at the w and mass points). No boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_avg_y_w_open`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_w_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_w_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j - 1, k} + f_{i, j, k}\right)\right]_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits f_{i, 1, k}\right]_{i \in x, 1 \le j \le 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits f_{i, \mathit{NY}, k}\right]_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid average along y of a field on the cells along y onto the y faces: wrf_avg_y(f) for f [x, y, lev_nodes] is (f[j-1] + f[j])/2 on face j, shape [x, y_stag, lev_nodes]. One of the overloads of wrf_avg_y, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). OPEN or specified boundaries: an edge face takes the value of the one cell it touches (WRF's calc_mu_uv convention for mu on an edge face). Where WRF reads a halo value instead, the edge face is one WRF does not prognose with this average on an open edge.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_avg_y_w_periodic`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_avg_y_w_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_avg_y_w_periodic.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j - 1, k} + f_{i, j, k}\right)\right]_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits0.5 \left(f_{i, \mathit{NY}, k} + f_{i, 1, k}\right)\right]_{i \in x, 1 \le j \le 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits0.5 \left(f_{i, \mathit{NY}, k} + f_{i, 1, k}\right)\right]_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid average along y of a field on the cells along y onto the y faces: wrf_avg_y(f) for f [x, y, lev_nodes] is (f[j-1] + f[j])/2 on face j, shape [x, y_stag, lev_nodes]. One of the overloads of wrf_avg_y, each scoped to the exact shape of its operand (esm-spec 9.6.1 where). Uses: a mass-point coefficient of a face term, as in WRF's 0.5*(alt(i)+alt(i-1))*(p(i)-p(i-1))*rdx in horizontal_pressure_gradient, which is wrf_avg_x(alt) * partial(p, x); and the advecting mass flux of a momentum component, averaged to the faces of that component's control volume (module_advect_em.F: 0.5*(ru(i)+ru(i-1)) for u along x, 0.5*(rv(i)+rv(i-1)) for u along y, 0.5*(rom(i)+rom(i-1)) for u along eta, and so on). PERIODIC: the edge faces 1 and NY+1 (the same face) average cells NY and 1, as WRF's halo makes them.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_flux2`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_flux2.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_flux2.esm)

Parameters: `vel`, `q_m1`, `q_0`

<div class="math-block">$$\mathit{vel} \frac{q_{\mathrm{m1}} + q_{\mathrm{0}}}{2}$$</div>

WRF's second-order centred face flux, used next to an open boundary, and next to the ground and the lid for w (a layer field's flux there is wrf_flux2_lev): vel (q_m1 + q_0)/2 through the face between q_m1 (the low side) and q_0 (the high side), with the mass flux vel through that face (module_advect_em.F: 0.5*ru(i)*(q(i)+q(i-1)) for a scalar, 0.25*(ru(i)+ru(i-1))*(u(i)+u(i-1)) for u, whose advecting flux the consumer has already averaged to the mass point, and 0.25*(rom(k)+rom(k-1))*(w(k)+w(k-1)) for w).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_flux2_lev`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_flux2_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_flux2_lev.esm)

Parameters: `vel`, `f_k`, `f_km1`, `w_k`, `w_km1`

<div class="math-block">$$\mathit{vel} \operatorname{wrf\_interface\_interp}(f_{\mathrm{k}} = f_{\mathrm{k}}, f_{\mathrm{km1}} = f_{\mathrm{km1}}, w_{\mathrm{k}} = w_{\mathrm{k}}, w_{\mathrm{km1}} = w_{\mathrm{km1}})$$</div>

WRF's second-order interface flux of a layer field next to a vertical boundary (module_advect_em.F advect_scalar, vflux(k) = rom(k)*(fnm(k)*field(k) + fnp(k)*field(k-1)) at k = kts+1 and k = ktf): the mass flux vel through interface k times the layer field interpolated to that interface by the grid's wrf_interface_interp, f_k the layer above, f_km1 the layer below, with the consumer's weights w_k = fnm[k] and w_km1 = fnp[k]. Not to be confused with wrf_flux2, the centred flux with equal weights that the horizontal open boundaries and the vertical advection of w use.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_flux3`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_flux3.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_flux3.esm)

Parameters: `vel`, `q_m2`, `q_m1`, `q_0`, `q_p1`, `s`

<div class="math-block">$$\mathit{vel} \frac{7 \left(q_{\mathrm{0}} + q_{\mathrm{m1}}\right) - \left(q_{\mathrm{p1}} + q_{\mathrm{m2}}\right)}{12} + \frac{s \left|\mathit{vel}\right| \left(q_{\mathrm{p1}} - q_{\mathrm{m2}} - 3 \left(q_{\mathrm{0}} - q_{\mathrm{m1}}\right)\right)}{12}$$</div>

WRF's third-order upwind-biased face flux (module_advect_em.F, flux4 and flux3, fq = vel*flux3(q_{i-2}, q_{i-1}, q_i, q_{i+1}, s*vel)) through the face between q_m1 and q_0: vel (7 (q_0 + q_m1) - (q_p1 + q_m2))/12 + s |vel| ((q_p1 - q_m2) - 3 (q_0 - q_m1))/12, the fourth-order centred flux plus its upwind dissipation. s = +1 along a horizontal axis, where a positive mass flux blows from the low cell q_m1 to the high cell q_0; s = -1 along eta: WRF's vertical sweep calls flux3(q_{k-2}, q_{k-1}, q_k, q_{k+1}, -rom), because ww > 0 is DOWNWARD motion (eta increases toward the ground), so the upwind cell of interface k is the layer above it, q_0. vel s sign(1., s vel) = s |vel|.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_flux5`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>stencil width 6</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_flux5.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_flux5.esm)

Parameters: `vel`, `q_m3`, `q_m2`, `q_m1`, `q_0`, `q_p1`, `q_p2`

<div class="math-block">$$\mathit{vel} \frac{37 \left(q_{\mathrm{0}} + q_{\mathrm{m1}}\right) + -8 \left(q_{\mathrm{p1}} + q_{\mathrm{m2}}\right) + \left(q_{\mathrm{p2}} + q_{\mathrm{m3}}\right)}{60} - \frac{\left|\mathit{vel}\right| \left(\left(q_{\mathrm{p2}} - q_{\mathrm{m3}}\right) + -5 \left(q_{\mathrm{p1}} - q_{\mathrm{m2}}\right) + 10 \left(q_{\mathrm{0}} - q_{\mathrm{m1}}\right)\right)}{60}$$</div>

WRF's fifth-order upwind-biased face flux (module_advect_em.F, the statement functions flux6 and flux5 and their use fq = vel*flux5(q_{i-3}, ..., q_{i+2}, vel)) through the face between q_m1 (the cell on the low side) and q_0 (the high side), with the mass flux vel through that face: vel (37 (q_0 + q_m1) - 8 (q_p1 + q_m2) + (q_p2 + q_m3))/60 - |vel| ((q_p2 - q_m3) - 5 (q_p1 - q_m2) + 10 (q_0 - q_m1))/60. The first term is the sixth-order centred flux and the second its upwind dissipation: WRF writes the dissipation as sign(1., vel) * (...) inside flux5 and multiplies by vel outside, and vel sign(1, vel) = |vel| (at vel = 0 both are zero), so the upwind bias needs no branch.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_flux_div`

<p class="rule-meta"><code>op:advection</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_flux_div.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_flux_div.esm)

Parameters: `rd`, `F_lo`, `F_hi`

<div class="math-block">$$\mathit{rd} \left(F_{\mathrm{hi}} - F_{\mathrm{lo}}\right)$$</div>

The flux-form divergence WRF applies at every cell of every advection sweep (module_advect_em.F: tendency -= rd*(fq(i+1) - fq(i)), and the same for j and for the vertical with rdzw): rd (F_hi - F_lo), the difference of the face fluxes through a cell's high face F_hi and low face F_lo times the reciprocal spacing rd (rdx, rdy, or rdnw[k] along eta). A boundary face with no flux (WRF's vflux(kts) = vflux(kte) = 0) is a literal 0.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_flux_lev`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>stencil width 4</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_flux_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_flux_lev.esm)

Parameters: `W`, `q`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j, k - 1}, q_{\mathrm{m2}} = q_{i, j, k - 2}, q_{\mathrm{p1}} = q_{i, j, k + 1}, s = -1, \mathit{vel} = W_{i, j, k})\right]^{\{W, q\}}_{i \in x, j \in y, 3 \le k \le \mathit{NLEV} - 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [3, \mathit{NLEV} - 1] \\ \left[\sum\operatorname{wrf\_flux2\_lev}(f_{\mathrm{k}} = q_{i, j, k}, f_{\mathrm{km1}} = q_{i, j, k - 1}, \mathit{vel} = W_{i, j, k}, w_{\mathrm{k}} = \mathit{fnm}_{k}, w_{\mathrm{km1}} = \mathit{fnp}_{k})\right]^{\{W, q\}}_{i \in x, j \in y, 2 \le k \le 2} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [2, 2] \\ \left[\sum\operatorname{wrf\_flux2\_lev}(f_{\mathrm{k}} = q_{i, j, k}, f_{\mathrm{km1}} = q_{i, j, k - 1}, \mathit{vel} = W_{i, j, k}, w_{\mathrm{k}} = \mathit{fnm}_{k}, w_{\mathrm{km1}} = \mathit{fnp}_{k})\right]^{\{W, q\}}_{i \in x, j \in y, \mathit{NLEV} \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV}, \mathit{NLEV}] \\ \left[\sum0\right]^{\{W, q\}}_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum0\right]^{\{W, q\}}_{i \in x, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW's high-order vertical face flux of a mass-point field q carried by the eta mass flux W = ww on the interfaces (module_advect_em.F advect_scalar and advect_scalar_pd, v_sca_adv_order = 3): wrf_flux_lev(W, q) for W [x, y, lev_nodes] and q [x, y, lev], shape [x, y, lev_nodes]. wrf_flux3 with s = -1 (ww > 0 is downward, so the upwind side of interface k is the layer above it) on the interfaces 3..NLEV-1, the second-order wrf_flux2_lev(W[k], q[k], q[k-1], fnm[k], fnp[k]) on the interfaces 2 and NLEV, and 0 at the ground and the lid (k = 1, NLEV+1), where WRF sets vflux = 0. fnm and fnp are the consumer's free names over lev_nodes. The face values of wrf_adv3_lev: rdnw[k] (wrf_flux_lev(W, q)[k+1] - wrf_flux_lev(W, q)[k]) is that rule on every layer. NLEV >= 4.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_flux_x_open`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>stencil width 6</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_flux_x_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_flux_x_open.esm)

Parameters: `V`, `q`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{m3}} = q_{i - 3, j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, q_{\mathrm{p2}} = q_{i + 2, j, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 2, j \in y, k \in \mathit{lev}} &amp; [4, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, s = 1, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{3 \le i \le 3, j \in y, k \in \mathit{lev}} &amp; [3, 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, s = 1, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{2 \le i \le 2, j \in y, k \in \mathit{lev}} &amp; [2, 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW's high-order face flux of a mass-point field q carried by the face mass flux V along x (module_advect_em.F advect_scalar_pd, h_sca_adv_order = 5: the fqx/fqy of its x sweep before the low-order flux is taken out): wrf_flux_x(V, q) for V [x_stag, y, lev] and q [x, y, lev] is the flux through every x face, shape [x_stag, y, lev]. wrf_flux5 (upwind-biased fifth order) on the faces 4..NX-2, where the stencil fits; OPEN BOUNDARIES (open_xs, open_xe) degrade it as WRF does next to the edge: wrf_flux3 (s = +1) on the faces 3 and NX-1, wrf_flux2 on the faces 2 and NX, and the two boundary faces 1 and NX+1 carry 0 (WRF never computes them: the edge cells take the outflow form, which reads no face flux). The face values are the ones whose differences make the flux-form divergence wrf_adv5_x_open: rd (wrf_flux_x(V, q)[p+1] - wrf_flux_x(V, q)[p]) equals that rule at every point 2..NX-1. A consumer that needs the face values themselves, as the positive-definite limiter does (it scales each cell's outgoing high-order correction), reads them here. One of the overloads of wrf_flux_x; wrf_flux_x_periodic is its periodic twin. NX >= 6.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_flux_x_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>stencil width 6</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_flux_x_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_flux_x_periodic.esm)

Parameters: `V`, `q`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{m3}} = q_{i - 3, j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, q_{\mathrm{p2}} = q_{i + 2, j, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 2, j \in y, k \in \mathit{lev}} &amp; [4, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i + \left(\mathit{NX} + -1\right), j, k}, q_{\mathrm{m2}} = q_{i + \left(\mathit{NX} + -2\right), j, k}, q_{\mathrm{m3}} = q_{i + \left(\mathit{NX} + -3\right), j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, q_{\mathrm{p2}} = q_{i + 2, j, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i + \left(\mathit{NX} + -2\right), j, k}, q_{\mathrm{m3}} = q_{i + \left(\mathit{NX} + -3\right), j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, q_{\mathrm{p2}} = q_{i + 2, j, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{2 \le i \le 2, j \in y, k \in \mathit{lev}} &amp; [2, 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{m3}} = q_{i + \left(\mathit{NX} + -3\right), j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, q_{\mathrm{p2}} = q_{i + 2, j, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{3 \le i \le 3, j \in y, k \in \mathit{lev}} &amp; [3, 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{m3}} = q_{i - 3, j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, q_{\mathrm{p2}} = q_{i + \left(2 - \mathit{NX}\right), j, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{m3}} = q_{i - 3, j, k}, q_{\mathrm{p1}} = q_{i + \left(1 - \mathit{NX}\right), j, k}, q_{\mathrm{p2}} = q_{i + \left(2 - \mathit{NX}\right), j, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i + \left(0 - \mathit{NX}\right), j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, q_{\mathrm{m2}} = q_{i - 2, j, k}, q_{\mathrm{m3}} = q_{i - 3, j, k}, q_{\mathrm{p1}} = q_{i + \left(1 - \mathit{NX}\right), j, k}, q_{\mathrm{p2}} = q_{i + \left(2 - \mathit{NX}\right), j, k}, \mathit{vel} = V_{i + \left(0 - \mathit{NX}\right), j, k})\right]^{\{V, q\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The PERIODIC twin of wrf_flux_x_open: wrf_flux_x(V, q), WRF-ARW's fifth-order face flux wrf_flux5 of a mass-point field q carried by V along x, on every x face, the cells near the seam read across it (q[c + NX] = q[c]; WRF's halo fill makes the full stencil apply everywhere). Face NX+1 is face 1 seen from the other side: it reads V[1] and the same six cells, so the two copies of the seam face are equal for any V and the divergence of the face fields telescopes to zero along x. NX >= 6.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_flux_y_open`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>stencil width 6</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_flux_y_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_flux_y_open.esm)

Parameters: `V`, `q`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{m3}} = q_{i, j - 3, k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, q_{\mathrm{p2}} = q_{i, j + 2, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, 4 \le j \le \mathit{NY} - 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, s = 1, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, 3 \le j \le 3, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [3, 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, s = 1, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, 2 \le j \le 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW's high-order face flux of a mass-point field q carried by the face mass flux V along y (module_advect_em.F advect_scalar_pd, h_sca_adv_order = 5: the fqx/fqy of its y sweep before the low-order flux is taken out): wrf_flux_y(V, q) for V [x, y_stag, lev] and q [x, y, lev] is the flux through every y face, shape [x, y_stag, lev]. wrf_flux5 (upwind-biased fifth order) on the faces 4..NY-2, where the stencil fits; OPEN BOUNDARIES (open_ys, open_ye) degrade it as WRF does next to the edge: wrf_flux3 (s = +1) on the faces 3 and NY-1, wrf_flux2 on the faces 2 and NY, and the two boundary faces 1 and NY+1 carry 0 (WRF never computes them: the edge cells take the outflow form, which reads no face flux). The face values are the ones whose differences make the flux-form divergence wrf_adv5_y_open: rd (wrf_flux_y(V, q)[p+1] - wrf_flux_y(V, q)[p]) equals that rule at every point 2..NY-1. A consumer that needs the face values themselves, as the positive-definite limiter does (it scales each cell's outgoing high-order correction), reads them here. One of the overloads of wrf_flux_y; wrf_flux_y_periodic is its periodic twin. NY >= 6.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_flux_y_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>stencil width 6</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_flux_y_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_flux_y_periodic.esm)

Parameters: `V`, `q`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{m3}} = q_{i, j - 3, k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, q_{\mathrm{p2}} = q_{i, j + 2, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, 4 \le j \le \mathit{NY} - 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j + \left(\mathit{NY} + -1\right), k}, q_{\mathrm{m2}} = q_{i, j + \left(\mathit{NY} + -2\right), k}, q_{\mathrm{m3}} = q_{i, j + \left(\mathit{NY} + -3\right), k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, q_{\mathrm{p2}} = q_{i, j + 2, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j + \left(\mathit{NY} + -2\right), k}, q_{\mathrm{m3}} = q_{i, j + \left(\mathit{NY} + -3\right), k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, q_{\mathrm{p2}} = q_{i, j + 2, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, 2 \le j \le 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{m3}} = q_{i, j + \left(\mathit{NY} + -3\right), k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, q_{\mathrm{p2}} = q_{i, j + 2, k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, 3 \le j \le 3, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [3, 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{m3}} = q_{i, j - 3, k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, q_{\mathrm{p2}} = q_{i, j + \left(2 - \mathit{NY}\right), k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{m3}} = q_{i, j - 3, k}, q_{\mathrm{p1}} = q_{i, j + \left(1 - \mathit{NY}\right), k}, q_{\mathrm{p2}} = q_{i, j + \left(2 - \mathit{NY}\right), k}, \mathit{vel} = V_{i, j, k})\right]^{\{V, q\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux5}(q_{\mathrm{0}} = q_{i, j + \left(0 - \mathit{NY}\right), k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, q_{\mathrm{m2}} = q_{i, j - 2, k}, q_{\mathrm{m3}} = q_{i, j - 3, k}, q_{\mathrm{p1}} = q_{i, j + \left(1 - \mathit{NY}\right), k}, q_{\mathrm{p2}} = q_{i, j + \left(2 - \mathit{NY}\right), k}, \mathit{vel} = V_{i, j + \left(0 - \mathit{NY}\right), k})\right]^{\{V, q\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The PERIODIC twin of wrf_flux_y_open: wrf_flux_y(V, q), WRF-ARW's fifth-order face flux wrf_flux5 of a mass-point field q carried by V along y, on every y face, the cells near the seam read across it (q[c + NY] = q[c]; WRF's halo fill makes the full stencil apply everywhere). Face NY+1 is face 1 seen from the other side: it reads V[1] and the same six cells, so the two copies of the seam face are equal for any V and the divergence of the face fields telescopes to zero along y. NY >= 6.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_interior_x_e_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_x_e_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_x_e_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{2 \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) x boundary leaves out of a process WRF does not apply at the edge, on the horizontal corners [x_stag, y_stag, lev]: wrf_interior_x(f) is f with the first and last point along x set to 0 (faces 1 and NX+1 of x_stag), the rest unchanged. One of the overloads of wrf_interior_x_open, scoped by the exact shape of the operand; an open-boundary consumer imports every overload it applies. The deformation of WRF's diff_opt 2 (module_diffusion_em.F cal_deform_and_div) is evaluated on these points only inside the open edge ring (defor12 on corners 2..NX and 2..NY, defor13 and defor23 from face 2) and copied outward, and every stress it forms is multiplied by an eddy viscosity that is 0 on the edge ring (calculate_km_kh); the copies therefore feed nothing, and a consumer that carries the deformation on the interior points alone applies this mask. The periodic twin wrf_interior_x_periodic is the identity for every shape.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_x_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_x_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_x_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{2 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev}} &amp; [2, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) x boundary leaves out of a process WRF does not apply at the edge, on the mass points [x, y, lev]: wrf_interior_x(f) is f with the first and last point along x set to 0 (points 1 and NX of x), the rest unchanged. One of the overloads of wrf_interior_x_open, scoped by the exact shape of the operand; the others are wrf_interior_x_u_open, wrf_interior_x_v_open, wrf_interior_x_w_open, wrf_interior_x_e_open, wrf_interior_x_uw_open, wrf_interior_x_vw_open. An open-boundary consumer imports every overload it applies. This is the loop range WRF's constant-K diffusion takes on such a boundary (module_big_step_utilities_em.F horizontal_diffusion and horizontal_diffusion_3dmp: i_start = ids+1 and i_end = ide-2 for a mass point, ide-1 for a u face, when open_xs/open_xe or specified; the same along y; vertical_diffusion_u restricts x and vertical_diffusion_v y in the same way): the edge cells are not diffused at all, not merely given a zero flux through the boundary face. The periodic twin wrf_interior_x_periodic is the identity for every shape; import either the open overloads or the periodic twin, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_x_periodic`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_x_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_x_periodic.esm)

Parameters: `f`

<div class="math-block">$$f$$</div>

The points a PERIODIC x boundary leaves out of a process that WRF skips at the edge points of an open or specified boundary: none. wrf_interior_x(f) is f itself, for f of any shape. The periodic twin of the shape overloads wrf_interior_x_open, wrf_interior_x_u_open, wrf_interior_x_v_open, wrf_interior_x_w_open, wrf_interior_x_e_open, wrf_interior_x_uw_open and wrf_interior_x_vw_open; see there.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_x_u_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_x_u_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_x_u_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) x boundary leaves out of a process WRF does not apply at the edge, on the u points [x_stag, y, lev]: wrf_interior_x(f) is f with the first and last point along x set to 0 (faces 1 and NX+1 of x_stag), the rest unchanged. One of the overloads of wrf_interior_x_open, scoped by the exact shape of the operand; the others are wrf_interior_x_open, wrf_interior_x_v_open, wrf_interior_x_w_open, wrf_interior_x_e_open, wrf_interior_x_uw_open, wrf_interior_x_vw_open. An open-boundary consumer imports every overload it applies. This is the loop range WRF's constant-K diffusion takes on such a boundary (module_big_step_utilities_em.F horizontal_diffusion and horizontal_diffusion_3dmp: i_start = ids+1 and i_end = ide-2 for a mass point, ide-1 for a u face, when open_xs/open_xe or specified; the same along y; vertical_diffusion_u restricts x and vertical_diffusion_v y in the same way): the edge cells are not diffused at all, not merely given a zero flux through the boundary face. The periodic twin wrf_interior_x_periodic is the identity for every shape; import either the open overloads or the periodic twin, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_x_uw_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_x_uw_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_x_uw_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev\_nodes}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) x boundary leaves out of a process WRF does not apply at the edge, on the u-w points [x_stag, y, lev_nodes]: wrf_interior_x(f) is f with the first and last point along x set to 0 (faces 1 and NX+1 of x_stag), the rest unchanged. One of the overloads of wrf_interior_x_open, scoped by the exact shape of the operand; an open-boundary consumer imports every overload it applies. The deformation of WRF's diff_opt 2 (module_diffusion_em.F cal_deform_and_div) is evaluated on these points only inside the open edge ring (defor12 on corners 2..NX and 2..NY, defor13 and defor23 from face 2) and copied outward, and every stress it forms is multiplied by an eddy viscosity that is 0 on the edge ring (calculate_km_kh); the copies therefore feed nothing, and a consumer that carries the deformation on the interior points alone applies this mask. The periodic twin wrf_interior_x_periodic is the identity for every shape.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_x_v_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_x_v_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_x_v_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{2 \le i \le \mathit{NX} - 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [2, \mathit{NX} - 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) x boundary leaves out of a process WRF does not apply at the edge, on the v points [x, y_stag, lev]: wrf_interior_x(f) is f with the first and last point along x set to 0 (points 1 and NX of x), the rest unchanged. One of the overloads of wrf_interior_x_open, scoped by the exact shape of the operand; the others are wrf_interior_x_open, wrf_interior_x_u_open, wrf_interior_x_w_open, wrf_interior_x_e_open, wrf_interior_x_uw_open, wrf_interior_x_vw_open. An open-boundary consumer imports every overload it applies. This is the loop range WRF's constant-K diffusion takes on such a boundary (module_big_step_utilities_em.F horizontal_diffusion and horizontal_diffusion_3dmp: i_start = ids+1 and i_end = ide-2 for a mass point, ide-1 for a u face, when open_xs/open_xe or specified; the same along y; vertical_diffusion_u restricts x and vertical_diffusion_v y in the same way): the edge cells are not diffused at all, not merely given a zero flux through the boundary face. The periodic twin wrf_interior_x_periodic is the identity for every shape; import either the open overloads or the periodic twin, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_x_vw_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_x_vw_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_x_vw_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{2 \le i \le \mathit{NX} - 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev\_nodes}} &amp; [2, \mathit{NX} - 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev\_nodes}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) x boundary leaves out of a process WRF does not apply at the edge, on the v-w points [x, y_stag, lev_nodes]: wrf_interior_x(f) is f with the first and last point along x set to 0 (cells 1 and NX of x), the rest unchanged. One of the overloads of wrf_interior_x_open, scoped by the exact shape of the operand; an open-boundary consumer imports every overload it applies. The deformation of WRF's diff_opt 2 (module_diffusion_em.F cal_deform_and_div) is evaluated on these points only inside the open edge ring (defor12 on corners 2..NX and 2..NY, defor13 and defor23 from face 2) and copied outward, and every stress it forms is multiplied by an eddy viscosity that is 0 on the edge ring (calculate_km_kh); the copies therefore feed nothing, and a consumer that carries the deformation on the interior points alone applies this mask. The periodic twin wrf_interior_x_periodic is the identity for every shape.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_x_w_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_x_w_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_x_w_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{2 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [2, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) x boundary leaves out of a process WRF does not apply at the edge, on the w points [x, y, lev_nodes]: wrf_interior_x(f) is f with the first and last point along x set to 0 (points 1 and NX of x), the rest unchanged. One of the overloads of wrf_interior_x_open, scoped by the exact shape of the operand; the others are wrf_interior_x_open, wrf_interior_x_u_open, wrf_interior_x_v_open, wrf_interior_x_e_open, wrf_interior_x_uw_open, wrf_interior_x_vw_open. An open-boundary consumer imports every overload it applies. This is the loop range WRF's constant-K diffusion takes on such a boundary (module_big_step_utilities_em.F horizontal_diffusion and horizontal_diffusion_3dmp: i_start = ids+1 and i_end = ide-2 for a mass point, ide-1 for a u face, when open_xs/open_xe or specified; the same along y; vertical_diffusion_u restricts x and vertical_diffusion_v y in the same way): the edge cells are not diffused at all, not merely given a zero flux through the boundary face. The periodic twin wrf_interior_x_periodic is the identity for every shape; import either the open overloads or the periodic twin, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_y_e_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_y_e_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_y_e_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{i \in x_{\mathrm{stag}}, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) y boundary leaves out of a process WRF does not apply at the edge, on the horizontal corners [x_stag, y_stag, lev]: wrf_interior_y(f) is f with the first and last point along y set to 0 (faces 1 and NY+1 of y_stag), the rest unchanged. One of the overloads of wrf_interior_y_open, scoped by the exact shape of the operand; an open-boundary consumer imports every overload it applies. The deformation of WRF's diff_opt 2 (module_diffusion_em.F cal_deform_and_div) is evaluated on these points only inside the open edge ring (defor12 on corners 2..NX and 2..NY, defor13 and defor23 from face 2) and copied outward, and every stress it forms is multiplied by an eddy viscosity that is 0 on the edge ring (calculate_km_kh); the copies therefore feed nothing, and a consumer that carries the deformation on the interior points alone applies this mask. The periodic twin wrf_interior_y_periodic is the identity for every shape.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_y_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_y_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_y_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{i \in x, 2 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) y boundary leaves out of a process WRF does not apply at the edge, on the mass points [x, y, lev]: wrf_interior_y(f) is f with the first and last point along y set to 0 (points 1 and NY of y), the rest unchanged. One of the overloads of wrf_interior_y_open, scoped by the exact shape of the operand; the others are wrf_interior_y_u_open, wrf_interior_y_v_open, wrf_interior_y_w_open, wrf_interior_y_e_open, wrf_interior_y_uw_open, wrf_interior_y_vw_open. An open-boundary consumer imports every overload it applies. This is the loop range WRF's constant-K diffusion takes on such a boundary (module_big_step_utilities_em.F horizontal_diffusion and horizontal_diffusion_3dmp: i_start = ids+1 and i_end = ide-2 for a mass point, ide-1 for a u face, when open_xs/open_xe or specified; the same along y; vertical_diffusion_u restricts x and vertical_diffusion_v y in the same way): the edge cells are not diffused at all, not merely given a zero flux through the boundary face. The periodic twin wrf_interior_y_periodic is the identity for every shape; import either the open overloads or the periodic twin, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_y_periodic`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_y_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_y_periodic.esm)

Parameters: `f`

<div class="math-block">$$f$$</div>

The points a PERIODIC y boundary leaves out of a process that WRF skips at the edge points of an open or specified boundary: none. wrf_interior_y(f) is f itself, for f of any shape. The periodic twin of the shape overloads wrf_interior_y_open, wrf_interior_y_u_open, wrf_interior_y_v_open, wrf_interior_y_w_open, wrf_interior_y_e_open, wrf_interior_y_uw_open and wrf_interior_y_vw_open; see there.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_y_u_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_y_u_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_y_u_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{i \in x_{\mathrm{stag}}, 2 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [2, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) y boundary leaves out of a process WRF does not apply at the edge, on the u points [x_stag, y, lev]: wrf_interior_y(f) is f with the first and last point along y set to 0 (points 1 and NY of y), the rest unchanged. One of the overloads of wrf_interior_y_open, scoped by the exact shape of the operand; the others are wrf_interior_y_open, wrf_interior_y_v_open, wrf_interior_y_w_open, wrf_interior_y_e_open, wrf_interior_y_uw_open, wrf_interior_y_vw_open. An open-boundary consumer imports every overload it applies. This is the loop range WRF's constant-K diffusion takes on such a boundary (module_big_step_utilities_em.F horizontal_diffusion and horizontal_diffusion_3dmp: i_start = ids+1 and i_end = ide-2 for a mass point, ide-1 for a u face, when open_xs/open_xe or specified; the same along y; vertical_diffusion_u restricts x and vertical_diffusion_v y in the same way): the edge cells are not diffused at all, not merely given a zero flux through the boundary face. The periodic twin wrf_interior_y_periodic is the identity for every shape; import either the open overloads or the periodic twin, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_y_uw_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_y_uw_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_y_uw_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{i \in x_{\mathrm{stag}}, 2 \le j \le \mathit{NY} - 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX} + 1] \times [2, \mathit{NY} - 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, 1 \le j \le 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX} + 1] \times [1, 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) y boundary leaves out of a process WRF does not apply at the edge, on the u-w points [x_stag, y, lev_nodes]: wrf_interior_y(f) is f with the first and last point along y set to 0 (cells 1 and NY of y), the rest unchanged. One of the overloads of wrf_interior_y_open, scoped by the exact shape of the operand; an open-boundary consumer imports every overload it applies. The deformation of WRF's diff_opt 2 (module_diffusion_em.F cal_deform_and_div) is evaluated on these points only inside the open edge ring (defor12 on corners 2..NX and 2..NY, defor13 and defor23 from face 2) and copied outward, and every stress it forms is multiplied by an eddy viscosity that is 0 on the edge ring (calculate_km_kh); the copies therefore feed nothing, and a consumer that carries the deformation on the interior points alone applies this mask. The periodic twin wrf_interior_y_periodic is the identity for every shape.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_y_v_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_y_v_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_y_v_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) y boundary leaves out of a process WRF does not apply at the edge, on the v points [x, y_stag, lev]: wrf_interior_y(f) is f with the first and last point along y set to 0 (faces 1 and NY+1 of y_stag), the rest unchanged. One of the overloads of wrf_interior_y_open, scoped by the exact shape of the operand; the others are wrf_interior_y_open, wrf_interior_y_u_open, wrf_interior_y_w_open, wrf_interior_y_e_open, wrf_interior_y_uw_open, wrf_interior_y_vw_open. An open-boundary consumer imports every overload it applies. This is the loop range WRF's constant-K diffusion takes on such a boundary (module_big_step_utilities_em.F horizontal_diffusion and horizontal_diffusion_3dmp: i_start = ids+1 and i_end = ide-2 for a mass point, ide-1 for a u face, when open_xs/open_xe or specified; the same along y; vertical_diffusion_u restricts x and vertical_diffusion_v y in the same way): the edge cells are not diffused at all, not merely given a zero flux through the boundary face. The periodic twin wrf_interior_y_periodic is the identity for every shape; import either the open overloads or the periodic twin, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_y_vw_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_y_vw_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_y_vw_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) y boundary leaves out of a process WRF does not apply at the edge, on the v-w points [x, y_stag, lev_nodes]: wrf_interior_y(f) is f with the first and last point along y set to 0 (faces 1 and NY+1 of y_stag), the rest unchanged. One of the overloads of wrf_interior_y_open, scoped by the exact shape of the operand; an open-boundary consumer imports every overload it applies. The deformation of WRF's diff_opt 2 (module_diffusion_em.F cal_deform_and_div) is evaluated on these points only inside the open edge ring (defor12 on corners 2..NX and 2..NY, defor13 and defor23 from face 2) and copied outward, and every stress it forms is multiplied by an eddy viscosity that is 0 on the edge ring (calculate_km_kh); the copies therefore feed nothing, and a consumer that carries the deformation on the interior points alone applies this mask. The periodic twin wrf_interior_y_periodic is the identity for every shape.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interior_y_w_open`

<p class="rule-meta"><code>op:mask</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interior_y_w_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interior_y_w_open.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits f_{i, j, k}\right]_{i \in x, 2 \le j \le \mathit{NY} - 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY} - 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The points an OPEN (or specified, or nested) y boundary leaves out of a process WRF does not apply at the edge, on the w points [x, y, lev_nodes]: wrf_interior_y(f) is f with the first and last point along y set to 0 (points 1 and NY of y), the rest unchanged. One of the overloads of wrf_interior_y_open, scoped by the exact shape of the operand; the others are wrf_interior_y_open, wrf_interior_y_u_open, wrf_interior_y_v_open, wrf_interior_y_e_open, wrf_interior_y_uw_open, wrf_interior_y_vw_open. An open-boundary consumer imports every overload it applies. This is the loop range WRF's constant-K diffusion takes on such a boundary (module_big_step_utilities_em.F horizontal_diffusion and horizontal_diffusion_3dmp: i_start = ids+1 and i_end = ide-2 for a mass point, ide-1 for a u face, when open_xs/open_xe or specified; the same along y; vertical_diffusion_u restricts x and vertical_diffusion_v y in the same way): the edge cells are not diffused at all, not merely given a zero flux through the boundary face. The periodic twin wrf_interior_y_periodic is the identity for every shape; import either the open overloads or the periodic twin, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interp_flux_lev_u`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interp_flux_lev_u.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interp_flux_lev_u.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_interface\_interp}(f_{\mathrm{k}} = f_{i, j, k}, f_{\mathrm{km1}} = f_{i, j, k - 1}, w_{\mathrm{k}} = \mathit{fnm}_{k}, w_{\mathrm{km1}} = \mathit{fnp}_{k})\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, j \in y, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [2, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum\left(\left(2 - \mathit{fnm}_{\mathit{NLEV}}\right) f_{i, j, \mathit{NLEV}} - \mathit{fnp}_{\mathit{NLEV}} f_{i, j, \mathit{NLEV} - 1}\right)\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW interpolation of a horizontal mass flux from the layers to the w levels, the advecting flux of module_advect_em.F advect_w: wrf_interp_flux_lev(f) for f [x_stag, y, lev] gives fnm[k] f[k] + fnp[k] f[k-1] on the interior interfaces k = 2..NLEV (WRF vel = fzm(k)*ru(i,k,j)+fzp(k)*ru(i,k-1,j)), WRF's linear extrapolation (2 - fnm[NLEV]) f[NLEV] - fnp[NLEV] f[NLEV-1] to the model top k = NLEV+1, and 0 at the ground (k = 1, where WRF does not advect w), shape [x_stag, y, lev_nodes]. One of the overloads of wrf_interp_flux_lev, scoped by the exact shape of its operand.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_interp_flux_lev_v`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interp_flux_lev_v.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interp_flux_lev_v.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_interface\_interp}(f_{\mathrm{k}} = f_{i, j, k}, f_{\mathrm{km1}} = f_{i, j, k - 1}, w_{\mathrm{k}} = \mathit{fnm}_{k}, w_{\mathrm{km1}} = \mathit{fnp}_{k})\right]^{\{f\}}_{i \in x, j \in y_{\mathrm{stag}}, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [2, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x, j \in y_{\mathrm{stag}}, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, 1] \\ \left[\sum\left(\left(2 - \mathit{fnm}_{\mathit{NLEV}}\right) f_{i, j, \mathit{NLEV}} - \mathit{fnp}_{\mathit{NLEV}} f_{i, j, \mathit{NLEV} - 1}\right)\right]^{\{f\}}_{i \in x, j \in y_{\mathrm{stag}}, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW interpolation of a horizontal mass flux from the layers to the w levels, the advecting flux of module_advect_em.F advect_w: wrf_interp_flux_lev(f) for f [x, y_stag, lev] gives fnm[k] f[k] + fnp[k] f[k-1] on the interior interfaces k = 2..NLEV (WRF vel = fzm(k)*ru(i,k,j)+fzp(k)*ru(i,k-1,j)), WRF's linear extrapolation (2 - fnm[NLEV]) f[NLEV] - fnp[NLEV] f[NLEV-1] to the model top k = NLEV+1, and 0 at the ground (k = 1, where WRF does not advect w), shape [x, y_stag, lev_nodes]. One of the overloads of wrf_interp_flux_lev, scoped by the exact shape of its operand.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_interp_lev`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 3</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interp_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interp_lev.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_interface\_interp}(f_{\mathrm{k}} = f_{i, j, k}, f_{\mathrm{km1}} = f_{i, j, k - 1}, w_{\mathrm{k}} = \mathit{fnm}_{k}, w_{\mathrm{km1}} = \mathit{fnp}_{k})\right]^{\{f\}}_{i \in x, j \in y, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [2, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_ground\_extrap}(f_{\mathrm{1}} = f_{i, j, 1}, f_{\mathrm{2}} = f_{i, j, 2}, f_{\mathrm{3}} = f_{i, j, 3})\right]_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum0\right]^{\{f\}}_{i \in x, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW interpolation of a layer field to the interfaces with WRF's closures: wrf_interp_lev(f) for f [x, y, lev] gives, on interface k of lev_nodes, fnm[k] f[k] + fnp[k] f[k-1] for k = 2..NLEV (wrf_interface_interp), the extrapolation wrf_ground_extrap (grid.esm), cf1 f[1] + cf2 f[2] + cf3 f[3], to the ground (k = 1; cf1, cf2, cf3 are the consumer's free names, WRF's cf1/cf2/cf3 from the lowest three half levels), and 0 at the model top (k = NLEV+1), as horizontal_pressure_gradient's dpn has it for a pressure field without top_lid (with top_lid WRF extrapolates there with cfn, cfn1; a separate variant when needed). The x average of the dpn of horizontal_pressure_gradient is wrf_avg_x of the vertical derivative of this field, wrf_avg_x(partial(wrf_interp_lev(p), lev)), equal up to the order of the floating-point operations.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_interp_lev_lid_mass`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 3</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interp_lev_lid_mass.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interp_lev_lid_mass.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_interface\_interp}(f_{\mathrm{k}} = f_{i, j, k}, f_{\mathrm{km1}} = f_{i, j, k - 1}, w_{\mathrm{k}} = \mathit{fnm}_{k}, w_{\mathrm{km1}} = \mathit{fnp}_{k})\right]^{\{f\}}_{i \in x, j \in y, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [2, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_ground\_extrap}(f_{\mathrm{1}} = f_{i, j, 1}, f_{\mathrm{2}} = f_{i, j, 2}, f_{\mathrm{3}} = f_{i, j, 3})\right]_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum\limits\operatorname{wrf\_lid\_extrap}(f_{\mathrm{n}} = f_{i, j, \mathit{NLEV}}, f_{\mathrm{nm1}} = f_{i, j, \mathit{NLEV} - 1})\right]_{i \in x, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW interpolation of a layer field at the mass points [x, y, lev] to the interfaces with the thickness weights and WRF's closures at BOTH ends: wrf_interp_lev_lid(f) gives, on interface k of lev_nodes, fnm[k] f[k] + fnp[k] f[k-1] for k = 2..NLEV (wrf_interface_interp, grid.esm), the ground extrapolation wrf_ground_extrap, cf1 f[1] + cf2 f[2] + cf3 f[3], at k = 1, and the lid extrapolation wrf_lid_extrap, cfn f[NLEV] + cfn1 f[NLEV-1], at k = NLEV+1. This is the 'hatavg' of WRF's diff_opt 2 (module_diffusion_em.F cal_deform_and_div, the vertical half of the chain rule d/dx|z = d/dx|eta - z_x d/dz: hatavg(k) = 0.5*(fnm(k)*(hat(i,k)+hat(i+1,k)) + fnp(k)*(hat(i,k-1)+hat(i+1,k-1))), cf1-cf3 at kts and cft1*hat(kte-1) + cft2*hat(kte-2) at kte with cft2 = -0.5 dnw(kte-1)/dn(kte-1) = cfn1 and cft1 = 1 - cft2 = cfn) and of its scalar twin horizontal_diffusion_s (the same closures, the lid one written var(kte-1) + (var(kte-1) - var(kte-2))*0.5*dnw(kte-1)/dn(kte-1)); the horizontal average WRF folds in is wrf_avg_x / wrf_avg_y of this field, equal up to the order of the floating-point operations. It differs from wrf_interp_lev only at the lid (0 there) and from wrf_mid_lev only in the interior weights (1/2 there). fnm, fnp, cf1-cf3, cfn and cfn1 are the consumer's free names. Shape ['x', 'y', 'lev_nodes']. One of the overloads of wrf_interp_lev_lid, scoped by the exact shape of its operand.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interp_lev_lid_u`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 3</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interp_lev_lid_u.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interp_lev_lid_u.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_interface\_interp}(f_{\mathrm{k}} = f_{i, j, k}, f_{\mathrm{km1}} = f_{i, j, k - 1}, w_{\mathrm{k}} = \mathit{fnm}_{k}, w_{\mathrm{km1}} = \mathit{fnp}_{k})\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, j \in y, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [2, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_ground\_extrap}(f_{\mathrm{1}} = f_{i, j, 1}, f_{\mathrm{2}} = f_{i, j, 2}, f_{\mathrm{3}} = f_{i, j, 3})\right]_{i \in x_{\mathrm{stag}}, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum\limits\operatorname{wrf\_lid\_extrap}(f_{\mathrm{n}} = f_{i, j, \mathit{NLEV}}, f_{\mathrm{nm1}} = f_{i, j, \mathit{NLEV} - 1})\right]_{i \in x_{\mathrm{stag}}, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW interpolation of a layer field at the u points [x_stag, y, lev] to the interfaces with the thickness weights and WRF's closures at BOTH ends: wrf_interp_lev_lid(f) gives, on interface k of lev_nodes, fnm[k] f[k] + fnp[k] f[k-1] for k = 2..NLEV (wrf_interface_interp, grid.esm), the ground extrapolation wrf_ground_extrap, cf1 f[1] + cf2 f[2] + cf3 f[3], at k = 1, and the lid extrapolation wrf_lid_extrap, cfn f[NLEV] + cfn1 f[NLEV-1], at k = NLEV+1. This is the 'hatavg' of WRF's diff_opt 2 (module_diffusion_em.F cal_deform_and_div, the vertical half of the chain rule d/dx|z = d/dx|eta - z_x d/dz: hatavg(k) = 0.5*(fnm(k)*(hat(i,k)+hat(i+1,k)) + fnp(k)*(hat(i,k-1)+hat(i+1,k-1))), cf1-cf3 at kts and cft1*hat(kte-1) + cft2*hat(kte-2) at kte with cft2 = -0.5 dnw(kte-1)/dn(kte-1) = cfn1 and cft1 = 1 - cft2 = cfn) and of its scalar twin horizontal_diffusion_s (the same closures, the lid one written var(kte-1) + (var(kte-1) - var(kte-2))*0.5*dnw(kte-1)/dn(kte-1)); the horizontal average WRF folds in is wrf_avg_x / wrf_avg_y of this field, equal up to the order of the floating-point operations. It differs from wrf_interp_lev only at the lid (0 there) and from wrf_mid_lev only in the interior weights (1/2 there). fnm, fnp, cf1-cf3, cfn and cfn1 are the consumer's free names. Shape ['x_stag', 'y', 'lev_nodes']. One of the overloads of wrf_interp_lev_lid, scoped by the exact shape of its operand.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_interp_lev_lid_v`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 3</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_interp_lev_lid_v.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_interp_lev_lid_v.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_interface\_interp}(f_{\mathrm{k}} = f_{i, j, k}, f_{\mathrm{km1}} = f_{i, j, k - 1}, w_{\mathrm{k}} = \mathit{fnm}_{k}, w_{\mathrm{km1}} = \mathit{fnp}_{k})\right]^{\{f\}}_{i \in x, j \in y_{\mathrm{stag}}, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [2, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_ground\_extrap}(f_{\mathrm{1}} = f_{i, j, 1}, f_{\mathrm{2}} = f_{i, j, 2}, f_{\mathrm{3}} = f_{i, j, 3})\right]_{i \in x, j \in y_{\mathrm{stag}}, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, 1] \\ \left[\sum\limits\operatorname{wrf\_lid\_extrap}(f_{\mathrm{n}} = f_{i, j, \mathit{NLEV}}, f_{\mathrm{nm1}} = f_{i, j, \mathit{NLEV} - 1})\right]_{i \in x, j \in y_{\mathrm{stag}}, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW interpolation of a layer field at the v points [x, y_stag, lev] to the interfaces with the thickness weights and WRF's closures at BOTH ends: wrf_interp_lev_lid(f) gives, on interface k of lev_nodes, fnm[k] f[k] + fnp[k] f[k-1] for k = 2..NLEV (wrf_interface_interp, grid.esm), the ground extrapolation wrf_ground_extrap, cf1 f[1] + cf2 f[2] + cf3 f[3], at k = 1, and the lid extrapolation wrf_lid_extrap, cfn f[NLEV] + cfn1 f[NLEV-1], at k = NLEV+1. This is the 'hatavg' of WRF's diff_opt 2 (module_diffusion_em.F cal_deform_and_div, the vertical half of the chain rule d/dx|z = d/dx|eta - z_x d/dz: hatavg(k) = 0.5*(fnm(k)*(hat(i,k)+hat(i+1,k)) + fnp(k)*(hat(i,k-1)+hat(i+1,k-1))), cf1-cf3 at kts and cft1*hat(kte-1) + cft2*hat(kte-2) at kte with cft2 = -0.5 dnw(kte-1)/dn(kte-1) = cfn1 and cft1 = 1 - cft2 = cfn) and of its scalar twin horizontal_diffusion_s (the same closures, the lid one written var(kte-1) + (var(kte-1) - var(kte-2))*0.5*dnw(kte-1)/dn(kte-1)); the horizontal average WRF folds in is wrf_avg_x / wrf_avg_y of this field, equal up to the order of the floating-point operations. It differs from wrf_interp_lev only at the lid (0 there) and from wrf_mid_lev only in the interior weights (1/2 there). fnm, fnp, cf1-cf3, cfn and cfn1 are the consumer's free names. Shape ['x', 'y_stag', 'lev_nodes']. One of the overloads of wrf_interp_lev_lid, scoped by the exact shape of its operand.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Section 4.2.3 (1.5-order TKE closure) and section 4.2.2 (the stress-tensor form of the diffusion on the terrain-following coordinate). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_mean2_cell`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_mean2_cell.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_mean2_cell.esm)

Parameters: `f_lo`, `f_hi`

<div class="math-block">$$0.5 \left(f_{\mathrm{lo}} + f_{\mathrm{hi}}\right)$$</div>

The equal-weight two-point mean WRF takes to move a coefficient half a cell along one horizontal axis (module_big_step_utilities_em.F horizontal_diffusion: 0.5*(msfuy(i,j)+msfuy(i,j-1)) and the like): (f_lo + f_hi)/2 of the values f_lo and f_hi on either side of the target point, written 0.5 (f_lo + f_hi). The C-grid averaging operators bind it at a grid point; a periodic seam binds the wrapped neighbour.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_mid_lev_mass`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 3</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_mid_lev_mass.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_mid_lev_mass.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j, k - 1} + f_{i, j, k}\right)\right]_{i \in x, j \in y, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [2, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_ground\_extrap}(f_{\mathrm{1}} = f_{i, j, 1}, f_{\mathrm{2}} = f_{i, j, 2}, f_{\mathrm{3}} = f_{i, j, 3})\right]_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum\limits\operatorname{wrf\_lid\_extrap}(f_{\mathrm{n}} = f_{i, j, \mathit{NLEV}}, f_{\mathrm{nm1}} = f_{i, j, \mathit{NLEV} - 1})\right]_{i \in x, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW interpolation of a layer field at the mass points to the interfaces with equal weights: wrf_mid_lev(f) for f [x, y, lev] gives (f[k-1] + f[k])/2 on the interior interfaces k = 2..NLEV, and the closures of the u- and v-point overloads (wrf_mid_lev_u, wrf_mid_lev_v) at the ends: wrf_ground_extrap (cf1 f[1] + cf2 f[2] + cf3 f[3]) at the ground and wrf_lid_extrap (cfn f[NLEV] + cfn1 f[NLEV-1]) at the model top, shape [x, y, lev_nodes]. The mass-point overload of wrf_mid_lev. Uses: the inverse density and the diffusivity at an interface in WRF's constant-K diffusion (module_big_step_utilities_em.F vertical_diffusion 'm' and vertical_diffusion_3dmp: 0.5*(alt(i,k,j)+alt(i,k+1,j)); vertical_diffusion 'w': 0.5*(alt(i,k,j)+alt(i,k-1,j)); vertical_diffusion_u/_v: the four-cell mean of alt, this mean averaged along x or y; horizontal_diffusion 'w': the four-cell mean of K, likewise), all of which read only the interior interfaces. It is NOT wrf_interp_lev, which weights by the layer thicknesses (fnm, fnp).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_mid_lev_u`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 3</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_mid_lev_u.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_mid_lev_u.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j, k - 1} + f_{i, j, k}\right)\right]_{i \in x_{\mathrm{stag}}, j \in y, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [2, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_ground\_extrap}(f_{\mathrm{1}} = f_{i, j, 1}, f_{\mathrm{2}} = f_{i, j, 2}, f_{\mathrm{3}} = f_{i, j, 3})\right]_{i \in x_{\mathrm{stag}}, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum\limits\operatorname{wrf\_lid\_extrap}(f_{\mathrm{n}} = f_{i, j, \mathit{NLEV}}, f_{\mathrm{nm1}} = f_{i, j, \mathit{NLEV} - 1})\right]_{i \in x_{\mathrm{stag}}, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW interpolation of a horizontal velocity from the layers to the interfaces with equal weights, as rhs_ph has it (module_big_step_utilities_em.F: (u(i,k,j) + u(i,k-1,j)) times 0.25 = the mean times 0.5): wrf_mid_lev(f) for f [x_stag, y, lev] gives (f[k-1] + f[k])/2 on the interior interfaces k = 2..NLEV, WRF's linear extrapolation wrf_lid_extrap (grid.esm), cfn f[NLEV] + cfn1 f[NLEV-1], to the model top k = NLEV+1 (rhs_ph's k = kte rows: cfn*u(k-1) + cfn1*u(k-2)), and wrf_ground_extrap (grid.esm), cf1 f[1] + cf2 f[2] + cf3 f[3], at the ground (k = 1), the extrapolation wrf_interp_lev uses there; WRF applies no geopotential tendency at the ground, so that end is a closure for completeness. cf1-cf3, cfn and cfn1 are the consumer's free names. Note the interior weights are 1/2, not fnm/fnp: rhs_ph's horizontal transport and its vertical transport interpolate differently. Shape [x_stag, y, lev_nodes]. One of the overloads of wrf_mid_lev, scoped by the exact shape of its operand.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_mid_lev_v`

<p class="rule-meta"><code>op:interpolation</code> <code>order:2</code> <code>stencil width 3</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_mid_lev_v.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_mid_lev_v.esm)

Parameters: `f`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits0.5 \left(f_{i, j, k - 1} + f_{i, j, k}\right)\right]_{i \in x, j \in y_{\mathrm{stag}}, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [2, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_ground\_extrap}(f_{\mathrm{1}} = f_{i, j, 1}, f_{\mathrm{2}} = f_{i, j, 2}, f_{\mathrm{3}} = f_{i, j, 3})\right]_{i \in x, j \in y_{\mathrm{stag}}, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, 1] \\ \left[\sum\limits\operatorname{wrf\_lid\_extrap}(f_{\mathrm{n}} = f_{i, j, \mathit{NLEV}}, f_{\mathrm{nm1}} = f_{i, j, \mathit{NLEV} - 1})\right]_{i \in x, j \in y_{\mathrm{stag}}, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW interpolation of a horizontal velocity from the layers to the interfaces with equal weights, as rhs_ph has it (module_big_step_utilities_em.F: (u(i,k,j) + u(i,k-1,j)) times 0.25 = the mean times 0.5): wrf_mid_lev(f) for f [x, y_stag, lev] gives (f[k-1] + f[k])/2 on the interior interfaces k = 2..NLEV, WRF's linear extrapolation wrf_lid_extrap (grid.esm), cfn f[NLEV] + cfn1 f[NLEV-1], to the model top k = NLEV+1 (rhs_ph's k = kte rows: cfn*u(k-1) + cfn1*u(k-2)), and wrf_ground_extrap (grid.esm), cf1 f[1] + cf2 f[2] + cf3 f[3], at the ground (k = 1), the extrapolation wrf_interp_lev uses there; WRF applies no geopotential tendency at the ground, so that end is a closure for completeness. cf1-cf3, cfn and cfn1 are the consumer's free names. Note the interior weights are 1/2, not fnm/fnp: rhs_ph's horizontal transport and its vertical transport interpolate differently. Shape [x, y_stag, lev_nodes]. One of the overloads of wrf_mid_lev, scoped by the exact shape of its operand.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

### `wrf_outflow_hi`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_outflow_hi.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_outflow_hi.esm)

Parameters: `rd`, `vel`, `U_lo`, `U_hi`, `q_m1`, `q_0`

<div class="math-block">$$\mathit{rd} \left(\max(\mathit{vel}, 0) \left(q_{\mathrm{0}} - q_{\mathrm{m1}}\right) + q_{\mathrm{0}} \left(U_{\mathrm{hi}} - U_{\mathrm{lo}}\right)\right)$$</div>

WRF's advection at the edge point of a high open boundary (module_advect_em.F, open_xe / open_ye: the advective, not flux, form at the boundary point): rd (max(vel, 0) (q_0 - q_m1) + q_0 (U_hi - U_lo)). The first term upwinds outflow only (vel > 0 leaves through the high boundary; inflow contributes nothing), and the second is the divergence of the advecting mass flux U_lo, U_hi through the point's low and high flux faces times the point's value. vel is the outflow speed, rd the reciprocal spacing (rdx or rdy). The mirror of wrf_outflow_lo.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_outflow_hi_x`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_outflow_hi_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_outflow_hi_x.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `a_lo`, `a_hi`

<div class="math-block">$$\operatorname{wrf\_outflow\_hi}(U_{\mathrm{hi}} = V_{i + 1, j, k}, U_{\mathrm{lo}} = V_{i, j, k}, q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i - 1, j, k}, \mathit{rd} = \mathit{rdx}, \mathit{vel} = a_{\mathrm{lo}} V_{i, j, k} + a_{\mathrm{hi}} V_{i + 1, j, k})$$</div>

WRF's advection along x at the point (i, j, k) of a field q on the high open x boundary (module_advect_em.F, open_xe): wrf_outflow_hi(rdx, a_lo V[i] + a_hi V[i+1], V[i], V[i+1], q[i-1], q[i]), with V[i] and V[i+1] the advecting mass flux through the point's low and high flux faces. The outflow speed is a_lo V[i] + a_hi V[i+1]: a_lo = a_hi = 1/2 for a mass-point field and for w (WRF's mean of the two faces), and a_lo = 0, a_hi = 1 for v, whose advecting flux the consumer has averaged to the boundary face itself. The mirror of wrf_outflow_lo_x.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_outflow_hi_y`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_outflow_hi_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_outflow_hi_y.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `a_lo`, `a_hi`

<div class="math-block">$$\operatorname{wrf\_outflow\_hi}(U_{\mathrm{hi}} = V_{i, j + 1, k}, U_{\mathrm{lo}} = V_{i, j, k}, q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j - 1, k}, \mathit{rd} = \mathit{rdy}, \mathit{vel} = a_{\mathrm{lo}} V_{i, j, k} + a_{\mathrm{hi}} V_{i, j + 1, k})$$</div>

WRF's advection along y at the point (i, j, k) of a field q on the high open y boundary (module_advect_em.F, open_ye): wrf_outflow_hi(rdy, a_lo V[j] + a_hi V[j+1], V[j], V[j+1], q[j-1], q[j]). The outflow speed is a_lo V[j] + a_hi V[j+1]: a_lo = a_hi = 1/2 for a mass-point field and for w, and a_lo = 0, a_hi = 1 for u, whose advecting flux the consumer has averaged to the boundary face itself. The y twin of wrf_outflow_hi_x.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_outflow_lo`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_outflow_lo.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_outflow_lo.esm)

Parameters: `rd`, `vel`, `U_lo`, `U_hi`, `q_0`, `q_p1`

<div class="math-block">$$\mathit{rd} \left(\min(\mathit{vel}, 0) \left(q_{\mathrm{p1}} - q_{\mathrm{0}}\right) + q_{\mathrm{0}} \left(U_{\mathrm{hi}} - U_{\mathrm{lo}}\right)\right)$$</div>

WRF's advection at the edge point of a low open boundary (module_advect_em.F, open_xs / open_ys: the advective, not flux, form at the boundary point): rd (min(vel, 0) (q_p1 - q_0) + q_0 (U_hi - U_lo)). The first term upwinds outflow only (vel < 0 leaves through the low boundary; inflow has no interior upwind neighbour and contributes nothing), and the second is the divergence of the advecting mass flux U_lo, U_hi through the point's low and high flux faces times the point's value. vel is the outflow speed, rd the reciprocal spacing (rdx or rdy). The mirror of wrf_outflow_hi.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_outflow_lo_x`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_outflow_lo_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_outflow_lo_x.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `a_lo`, `a_hi`

<div class="math-block">$$\operatorname{wrf\_outflow\_lo}(U_{\mathrm{hi}} = V_{i + 1, j, k}, U_{\mathrm{lo}} = V_{i, j, k}, q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{p1}} = q_{i + 1, j, k}, \mathit{rd} = \mathit{rdx}, \mathit{vel} = a_{\mathrm{lo}} V_{i, j, k} + a_{\mathrm{hi}} V_{i + 1, j, k})$$</div>

WRF's advection along x at the point (i, j, k) of a field q on the low open x boundary (module_advect_em.F, open_xs): wrf_outflow_lo(rdx, a_lo V[i] + a_hi V[i+1], V[i], V[i+1], q[i], q[i+1]), with V[i] and V[i+1] the advecting mass flux through the point's low and high flux faces. The outflow speed is a_lo V[i] + a_hi V[i+1]: a_lo = a_hi = 1/2 for a mass-point field and for w, whose speed WRF takes as the mean of the two faces, and a_lo = 1, a_hi = 0 for v, whose advecting flux the consumer has averaged to the boundary face itself (WRF's vw at the face).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_outflow_lo_y`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_outflow_lo_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_outflow_lo_y.esm)

Parameters: `V`, `q`, `i`, `j`, `k`, `a_lo`, `a_hi`

<div class="math-block">$$\operatorname{wrf\_outflow\_lo}(U_{\mathrm{hi}} = V_{i, j + 1, k}, U_{\mathrm{lo}} = V_{i, j, k}, q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{p1}} = q_{i, j + 1, k}, \mathit{rd} = \mathit{rdy}, \mathit{vel} = a_{\mathrm{lo}} V_{i, j, k} + a_{\mathrm{hi}} V_{i, j + 1, k})$$</div>

WRF's advection along y at the point (i, j, k) of a field q on the low open y boundary (module_advect_em.F, open_ys): wrf_outflow_lo(rdy, a_lo V[j] + a_hi V[j+1], V[j], V[j+1], q[j], q[j+1]), with V[j] and V[j+1] the advecting mass flux through the point's low and high flux faces. The outflow speed is a_lo V[j] + a_hi V[j+1]: a_lo = a_hi = 1/2 for a mass-point field and for w (WRF's mean of the two faces), and a_lo = 1, a_hi = 0 for u, whose advecting flux the consumer has averaged to the boundary face itself (WRF's vw at the face). The y twin of wrf_outflow_lo_x.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_specified_upwind`

<p class="rule-meta"><code>op:advection</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_specified_upwind.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_specified_upwind.esm)

Parameters: `q_b`, `q_in`, `s`

<div class="math-block">$$\begin{cases}q_{\mathrm{in}} &amp; \text{if } s q_{\mathrm{in}} &lt; 0 \\ q_{\mathrm{b}} &amp; \text{otherwise}\end{cases}$$</div>

The boundary value of the boundary-normal momentum that WRF's second-order flux next to a SPECIFIED lateral boundary uses (module_advect_em.F advect_u along x and advect_v along y, every h_mom_adv_order, under config_flags%specified or nested: 'specified uses upstream normal wind at boundaries'). q_b is the momentum on the boundary face, q_in the first interior face, s = +1 at a low boundary (xs, ys) and -1 at a high one (xe, ye): the boundary value q_b when the flow at q_in enters the domain or is at rest (s q_in >= 0), and q_in itself when it leaves (s q_in < 0), so that the face flux between them is upstream. An open boundary uses q_b unconditionally.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_upwind`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_upwind.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_upwind.esm)

Parameters: `vel`, `c_m`, `c_p`

<div class="math-block">$$\max(\mathit{vel}, 0) c_{\mathrm{m}} + \min(\mathit{vel}, 0) c_{\mathrm{p}}$$</div>

The donor-cell (first-order upwind) flux through one face: wrf_upwind(vel, c_m, c_p) = max(vel, 0) c_m + min(vel, 0) c_p, the face mass flux vel times the value of the cell it leaves: c_m, the cell a POSITIVE vel blows from, or c_p, the cell a negative one blows from. Along x and y c_m is the low cell; along eta it is the layer ABOVE the interface (ww > 0 is downward). Exactly vel c_m or vel c_p (the other product is an exact 0), which makes it both the low-order flux of a positive-definite scheme (c the tracer) and the selection of the donor cell's factor for a flux (c a per-cell limiter, module_advect_em.F advect_scalar_pd: a face's outgoing correction is scaled by the cell it leaves).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_upwind_lev`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_upwind_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_upwind_lev.esm)

Parameters: `W`, `c`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_upwind}(c_{\mathrm{m}} = c_{i, j, k}, c_{\mathrm{p}} = c_{i, j, k - 1}, \mathit{vel} = W_{i, j, k})\right]^{\{W, c\}}_{i \in x, j \in y, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [2, \mathit{NLEV}] \\ \left[\sum0\right]^{\{W, c\}}_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum0\right]^{\{W, c\}}_{i \in x, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The donor-cell flux along eta on every interface: wrf_upwind_lev(W, c) for an eta mass flux W [x, y, lev_nodes] and a layer field c [x, y, lev] is wrf_upwind(W[k], c[k], c[k-1]) = W[k] times the value of the layer W leaves: the layer above interface k when W > 0 (ww > 0 is downward, toward the ground), the layer below when W < 0; 0 at the ground and the lid (k = 1, NLEV+1), where ww is 0 and WRF sets the flux to 0. Shape [x, y, lev_nodes]. Uses as wrf_upwind_x (module_advect_em.F advect_scalar_pd's fqzl and its limited fqz).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_upwind_x_open`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_upwind_x_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_upwind_x_open.esm)

Parameters: `W`, `c`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_upwind}(c_{\mathrm{m}} = c_{i - 1, j, k}, c_{\mathrm{p}} = c_{i, j, k}, \mathit{vel} = W_{i, j, k})\right]^{\{W, c\}}_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{W, c\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{W, c\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The donor-cell flux along x on every x face: wrf_upwind_x(W, c) for a face mass flux W [x_stag, y, lev] and a cell field c [x, y, lev] is wrf_upwind(W[p], c[p-1], c[p]) = W[p] times the value of the cell W leaves, shape [x_stag, y, lev]. OPEN BOUNDARIES: 0 on the boundary faces 1 and NX+1, which WRF's positive-definite scheme never computes (its edge cells take the outflow form). Uses (module_advect_em.F advect_scalar_pd): the low-order flux, with c the step's starting mixing ratio and W the mass flux clamped by the Courant limit, and the limited high-order correction, with W the correction and c the per-cell scale factor. One of the overloads of wrf_upwind_x; wrf_upwind_x_periodic is its periodic twin.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_upwind_x_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_upwind_x_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_upwind_x_periodic.esm)

Parameters: `W`, `c`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_upwind}(c_{\mathrm{m}} = c_{i - 1, j, k}, c_{\mathrm{p}} = c_{i, j, k}, \mathit{vel} = W_{i, j, k})\right]^{\{W, c\}}_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_upwind}(c_{\mathrm{m}} = c_{i + \left(\mathit{NX} - 1\right), j, k}, c_{\mathrm{p}} = c_{i, j, k}, \mathit{vel} = W_{i, j, k})\right]^{\{W, c\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_upwind}(c_{\mathrm{m}} = c_{i - 1, j, k}, c_{\mathrm{p}} = c_{i + \left(0 - \mathit{NX}\right), j, k}, \mathit{vel} = W_{i + \left(0 - \mathit{NX}\right), j, k})\right]^{\{W, c\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The PERIODIC twin of wrf_upwind_x_open: wrf_upwind(W[p], c[p-1], c[p]) on every x face, face 1 reading cell NX as its low neighbour across the seam; face NX+1 is face 1 seen from the other side (W[1], cells NX and 1), so both copies of the seam face are equal.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_upwind_y_open`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_upwind_y_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_upwind_y_open.esm)

Parameters: `W`, `c`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_upwind}(c_{\mathrm{m}} = c_{i, j - 1, k}, c_{\mathrm{p}} = c_{i, j, k}, \mathit{vel} = W_{i, j, k})\right]^{\{W, c\}}_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{W, c\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{W, c\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The donor-cell flux along y on every y face: wrf_upwind_y(W, c) for a face mass flux W [x, y_stag, lev] and a cell field c [x, y, lev] is wrf_upwind(W[p], c[p-1], c[p]) = W[p] times the value of the cell W leaves, shape [x, y_stag, lev]. OPEN BOUNDARIES: 0 on the boundary faces 1 and NY+1, which WRF's positive-definite scheme never computes (its edge cells take the outflow form). Uses (module_advect_em.F advect_scalar_pd): the low-order flux, with c the step's starting mixing ratio and W the mass flux clamped by the Courant limit, and the limited high-order correction, with W the correction and c the per-cell scale factor. One of the overloads of wrf_upwind_y; wrf_upwind_y_periodic is its periodic twin.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_upwind_y_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:1</code> <code>stencil width 2</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_upwind_y_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_upwind_y_periodic.esm)

Parameters: `W`, `c`

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_upwind}(c_{\mathrm{m}} = c_{i, j - 1, k}, c_{\mathrm{p}} = c_{i, j, k}, \mathit{vel} = W_{i, j, k})\right]^{\{W, c\}}_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_upwind}(c_{\mathrm{m}} = c_{i, j + \left(\mathit{NY} - 1\right), k}, c_{\mathrm{p}} = c_{i, j, k}, \mathit{vel} = W_{i, j, k})\right]^{\{W, c\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_upwind}(c_{\mathrm{m}} = c_{i, j - 1, k}, c_{\mathrm{p}} = c_{i, j + \left(0 - \mathit{NY}\right), k}, \mathit{vel} = W_{i, j + \left(0 - \mathit{NY}\right), k})\right]^{\{W, c\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The PERIODIC twin of wrf_upwind_y_open: wrf_upwind(W[p], c[p-1], c[p]) on every y face, face 1 reading cell NY as its low neighbour across the seam; face NY+1 is face 1 seen from the other side (W[1], cells NY and 1), so both copies of the seam face are equal.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Skamarock, W. C. (2006). Positive-definite and monotonic limiters for unrestricted-time-step transport schemes. Monthly Weather Review, 134(8), 2241-2250. [`doi:10.1175/MWR3170.1`](https://doi.org/10.1175/MWR3170.1)

### `wrf_vgrad2_cell`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 3</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_vgrad2_cell.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_vgrad2_cell.esm)

Parameters: `rd`, `V_lo`, `V_hi`, `f_m1`, `f_0`, `f_p1`

<div class="math-block">$$0.5 \mathit{rd} \left(V_{\mathrm{hi}} \left(f_{\mathrm{p1}} - f_{\mathrm{0}}\right) + V_{\mathrm{lo}} \left(f_{\mathrm{0}} - f_{\mathrm{m1}}\right)\right)$$</div>

WRF's second-order advective-form transport of an interface field at one point along one horizontal axis, the degraded order rhs_ph (module_big_step_utilities_em.F, h_sca_adv_order 5 or 6) uses at the second point from an open boundary: the mean of the two one-sided products, (rd/2)(V_hi (f_p1 - f_0) + V_lo (f_0 - f_m1)). V_lo and V_hi are the mass-weighted velocity on the point's low and high faces, f_m1, f_0 and f_p1 the field at the point and its two neighbours, rd the reciprocal spacing (rdx or rdy). wrf_vgrad2_x and wrf_vgrad2_y bind it at a grid point.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_vgrad2_x`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 3</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_vgrad2_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_vgrad2_x.esm)

Parameters: `V`, `f`, `i`, `j`, `k`

<div class="math-block">$$\operatorname{wrf\_vgrad2\_cell}(V_{\mathrm{hi}} = V_{i + 1, j, k}, V_{\mathrm{lo}} = V_{i, j, k}, f_{\mathrm{0}} = f_{i, j, k}, f_{\mathrm{m1}} = f_{i - 1, j, k}, f_{\mathrm{p1}} = f_{i + 1, j, k}, \mathit{rd} = \mathit{rdx})$$</div>

WRF's second-order advective transport along x at the point (i, j, k) of an interface field f [x, y, lev_nodes] by the face velocity V [x_stag, y, lev_nodes], the second point from an open x boundary in rhs_ph: wrf_vgrad2_cell(rdx, V[i], V[i+1], f[i-1], f[i], f[i+1]).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_vgrad2_y`

<p class="rule-meta"><code>op:advection</code> <code>order:2</code> <code>stencil width 3</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_vgrad2_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_vgrad2_y.esm)

Parameters: `V`, `f`, `i`, `j`, `k`

<div class="math-block">$$\operatorname{wrf\_vgrad2\_cell}(V_{\mathrm{hi}} = V_{i, j + 1, k}, V_{\mathrm{lo}} = V_{i, j, k}, f_{\mathrm{0}} = f_{i, j, k}, f_{\mathrm{m1}} = f_{i, j - 1, k}, f_{\mathrm{p1}} = f_{i, j + 1, k}, \mathit{rd} = \mathit{rdy})$$</div>

WRF's second-order advective transport along y at the point (i, j, k) of an interface field f [x, y, lev_nodes] by the face velocity V [x, y_stag, lev_nodes], the second point from an open y boundary in rhs_ph: wrf_vgrad2_cell(rdy, V[j], V[j+1], f[j-1], f[j], f[j+1]).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_vgrad4_cell`

<p class="rule-meta"><code>op:advection</code> <code>order:4</code> <code>stencil width 5</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_vgrad4_cell.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_vgrad4_cell.esm)

Parameters: `rd`, `V_lo`, `V_hi`, `f_m2`, `f_m1`, `f_p1`, `f_p2`

<div class="math-block">$$\mathit{rd} \left(0.5 \left(V_{\mathrm{lo}} + V_{\mathrm{hi}}\right)\right) \left(\frac{1}{12} \left(8 \left(f_{\mathrm{p1}} - f_{\mathrm{m1}}\right) - \left(f_{\mathrm{p2}} - f_{\mathrm{m2}}\right)\right)\right)$$</div>

WRF's fourth-order advective-form transport of an interface field at one point along one horizontal axis, the degraded order rhs_ph (module_big_step_utilities_em.F, h_sca_adv_order 5 or 6) uses at the third point from an open boundary: rd (V_lo + V_hi)/2 times the centred difference (1/12)(8 (f_p1 - f_m1) - (f_p2 - f_m2)). The operands are as in wrf_vgrad6_cell. wrf_vgrad4_x and wrf_vgrad4_y bind it at a grid point.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_vgrad4_x`

<p class="rule-meta"><code>op:advection</code> <code>order:4</code> <code>stencil width 5</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_vgrad4_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_vgrad4_x.esm)

Parameters: `V`, `f`, `i`, `j`, `k`

<div class="math-block">$$\operatorname{wrf\_vgrad4\_cell}(V_{\mathrm{hi}} = V_{i + 1, j, k}, V_{\mathrm{lo}} = V_{i, j, k}, f_{\mathrm{m1}} = f_{i - 1, j, k}, f_{\mathrm{m2}} = f_{i - 2, j, k}, f_{\mathrm{p1}} = f_{i + 1, j, k}, f_{\mathrm{p2}} = f_{i + 2, j, k}, \mathit{rd} = \mathit{rdx})$$</div>

WRF's fourth-order advective transport along x at the point (i, j, k) of an interface field f [x, y, lev_nodes] by the face velocity V [x_stag, y, lev_nodes], the third point from an open x boundary in rhs_ph: wrf_vgrad4_cell(rdx, V[i], V[i+1], f[i-2], f[i-1], f[i+1], f[i+2]).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_vgrad4_y`

<p class="rule-meta"><code>op:advection</code> <code>order:4</code> <code>stencil width 5</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_vgrad4_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_vgrad4_y.esm)

Parameters: `V`, `f`, `i`, `j`, `k`

<div class="math-block">$$\operatorname{wrf\_vgrad4\_cell}(V_{\mathrm{hi}} = V_{i, j + 1, k}, V_{\mathrm{lo}} = V_{i, j, k}, f_{\mathrm{m1}} = f_{i, j - 1, k}, f_{\mathrm{m2}} = f_{i, j - 2, k}, f_{\mathrm{p1}} = f_{i, j + 1, k}, f_{\mathrm{p2}} = f_{i, j + 2, k}, \mathit{rd} = \mathit{rdy})$$</div>

WRF's fourth-order advective transport along y at the point (i, j, k) of an interface field f [x, y, lev_nodes] by the face velocity V [x, y_stag, lev_nodes], the third point from an open y boundary in rhs_ph: wrf_vgrad4_cell(rdy, V[j], V[j+1], f[j-2], f[j-1], f[j+1], f[j+2]).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_vgrad6_cell`

<p class="rule-meta"><code>op:advection</code> <code>order:6</code> <code>stencil width 7</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_vgrad6_cell.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_vgrad6_cell.esm)

Parameters: `rd`, `V_lo`, `V_hi`, `f_m3`, `f_m2`, `f_m1`, `f_p1`, `f_p2`, `f_p3`

<div class="math-block">$$\mathit{rd} \left(0.5 \left(V_{\mathrm{lo}} + V_{\mathrm{hi}}\right)\right) \left(\frac{1}{60} \left(45 \left(f_{\mathrm{p1}} - f_{\mathrm{m1}}\right) + -9 \left(f_{\mathrm{p2}} - f_{\mathrm{m2}}\right) + \left(f_{\mathrm{p3}} - f_{\mathrm{m3}}\right)\right)\right)$$</div>

WRF's sixth-order advective-form transport of an interface field at one point along one horizontal axis (module_big_step_utilities_em.F rhs_ph, h_sca_adv_order 5 or 6, the term of the geopotential equation): rd (V_lo + V_hi)/2 times the centred difference (1/60)(45 (f_p1 - f_m1) - 9 (f_p2 - f_m2) + (f_p3 - f_m3)). V_lo and V_hi are the mass-weighted velocity on the point's low and high faces, f_m3..f_m1 and f_p1..f_p3 the field's neighbours toward the low and the high end, rd the reciprocal spacing (rdx or rdy). WRF writes 0.25 rd (U(+1) + U(0)) with U twice the face velocity, the same mean. wrf_vgrad6_x and wrf_vgrad6_y bind it at a grid point, with the neighbours at plain offsets in the interior and wrapped at the ends of a periodic axis.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_vgrad6_x`

<p class="rule-meta"><code>op:advection</code> <code>order:6</code> <code>stencil width 7</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_vgrad6_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_vgrad6_x.esm)

Parameters: `V`, `f`, `i`, `j`, `k`, `o_vhi`, `o_m3`, `o_m2`, `o_m1`, `o_p1`, `o_p2`, `o_p3`

<div class="math-block">$$\operatorname{wrf\_vgrad6\_cell}(V_{\mathrm{hi}} = V_{i + o_{\mathrm{vhi}}, j, k}, V_{\mathrm{lo}} = V_{i, j, k}, f_{\mathrm{m1}} = f_{i + o_{\mathrm{m1}}, j, k}, f_{\mathrm{m2}} = f_{i + o_{\mathrm{m2}}, j, k}, f_{\mathrm{m3}} = f_{i + o_{\mathrm{m3}}, j, k}, f_{\mathrm{p1}} = f_{i + o_{\mathrm{p1}}, j, k}, f_{\mathrm{p2}} = f_{i + o_{\mathrm{p2}}, j, k}, f_{\mathrm{p3}} = f_{i + o_{\mathrm{p3}}, j, k}, \mathit{rd} = \mathit{rdx})$$</div>

WRF's sixth-order advective transport along x at the point (i, j, k) of an interface field f [x, y, lev_nodes] by the face velocity V [x_stag, y, lev_nodes] (rhs_ph): wrf_vgrad6_cell(rdx, V[i], V[i + o_vhi], f[i + o_m3], f[i + o_m2], f[i + o_m1], f[i + o_p1], f[i + o_p2], f[i + o_p3]). The offsets say where along x each operand sits relative to the point: o_vhi the high face (1 in the interior) and o_m3..o_p3 the neighbours (-3..3 in the interior). A periodic rule binds the ends' operands wrapped (o_m3 = NX - 3 at i = 1 reads f[NX - 2]; o_vhi = 1 - NX at i = NX reads V[1]), so the interior and every wrapped end point apply this one stencil. A rule applies it inside an faq over the region's points.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

### `wrf_vgrad6_y`

<p class="rule-meta"><code>op:advection</code> <code>order:6</code> <code>stencil width 7</code> <code>interior-only (match-less)</code></p>

Source: [`grids/wrf_arw_c/stencils/wrf_vgrad6_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/stencils/wrf_vgrad6_y.esm)

Parameters: `V`, `f`, `i`, `j`, `k`, `o_vhi`, `o_m3`, `o_m2`, `o_m1`, `o_p1`, `o_p2`, `o_p3`

<div class="math-block">$$\operatorname{wrf\_vgrad6\_cell}(V_{\mathrm{hi}} = V_{i, j + o_{\mathrm{vhi}}, k}, V_{\mathrm{lo}} = V_{i, j, k}, f_{\mathrm{m1}} = f_{i, j + o_{\mathrm{m1}}, k}, f_{\mathrm{m2}} = f_{i, j + o_{\mathrm{m2}}, k}, f_{\mathrm{m3}} = f_{i, j + o_{\mathrm{m3}}, k}, f_{\mathrm{p1}} = f_{i, j + o_{\mathrm{p1}}, k}, f_{\mathrm{p2}} = f_{i, j + o_{\mathrm{p2}}, k}, f_{\mathrm{p3}} = f_{i, j + o_{\mathrm{p3}}, k}, \mathit{rd} = \mathit{rdy})$$</div>

WRF's sixth-order advective transport along y at the point (i, j, k) of an interface field f [x, y, lev_nodes] by the face velocity V [x, y_stag, lev_nodes] (rhs_ph): wrf_vgrad6_cell(rdy, V[j], V[j + o_vhi], f[j + o_m3], f[j + o_m2], f[j + o_m1], f[j + o_p1], f[j + o_p2], f[j + o_p3]). The offsets say where along y each operand sits relative to the point: o_vhi the high face (1 in the interior) and o_m3..o_p3 the neighbours (-3..3 in the interior). A periodic rule binds the ends' operands wrapped (o_m3 = NY - 3 at j = 1 reads f[NY - 2]; o_vhi = 1 - NY at j = NY reads V[1]), so the interior and every wrapped end point apply this one stencil. A rule applies it inside an faq over the region's points.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

## Rules

Complete auto-applied rewrite rules on spatial `D`: imported stencil + boundary conditions in one `makearray` (esm-spec §9.6.8). Import a rule and every matching derivative in your model lowers through it.

### `wrf_adv3_lev`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>bc:wall</code> <code>axes:x,y,lev</code> <code>stencil width 4</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv3_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv3_lev.esm)

**Rewrites** \(\frac{\partial}{\partial\mathit{lev}} \left(W q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["W", "q"]}], "wrt": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>W</code> is a bare field shaped <code>[x, y, lev_nodes]</code>; <code>q</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv02\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum\operatorname{wrf\_adv23\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x, j \in y, 2 \le k \le 2} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [2, 2] \\ \left[\sum\operatorname{wrf\_adv33\_lev}(W = W, i = i, j = j, k = k, o_{\mathrm{whi}} = 1, o_{\mathrm{wlo}} = 0, q = q, \mathit{rd} = \mathit{rdnw}_{k})\right]^{\{W, q\}}_{i \in x, j \in y, 3 \le k \le \mathit{NLEV} - 2} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [3, \mathit{NLEV} - 2] \\ \left[\sum\operatorname{wrf\_adv32\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x, j \in y, \mathit{NLEV} - 1 \le k \le \mathit{NLEV} - 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV} - 1, \mathit{NLEV} - 1] \\ \left[\sum\operatorname{wrf\_adv20\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x, j \in y, \mathit{NLEV} \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV}, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW vertical flux-form advection of a mass-point field on the eta interfaces (module_advect_em.F advect_scalar, v_sca_adv_order = 3): matches partial(W*q, lev) for q [x, y, lev] and W = ww (WRF rom, coupled: mu times the contravariant eta velocity), the vertical mass flux on the interfaces [x, y, lev_nodes], and lowers it to wrf_flux_div(rdnw[k], G[k], G[k+1]) = (G[k+1] - G[k]) rdnw[k] at every layer, the derivative with respect to eta (rdnw = 1/dnw < 0, the consumer's free name). A consuming component writes WRF's term as -partial(W*q, lev) (WRF: tendency -= rdzw(k)*(vflux(k+1) - vflux(k)) with rdzw = rdnw). The interface fluxes are WRF's: G[k] = wrf_flux3(W[k], q[k-2], q[k-1], q[k], q[k+1], s = -1), third order, on the interfaces k = 3..NLEV-1; second order G[k] = wrf_flux2_lev(W[k], q[k], q[k-1], fnm[k], fnp[k]) = W[k] (fnm[k] q[k] + fnp[k] q[k-1]) on the interfaces k = 2 and k = NLEV next to the boundaries, with the consumer's interpolation weights fnm, fnp [lev_nodes]; and G = 0 at the ground (k = 1) and the model top (k = NLEV+1), WRF's vflux(kts) = vflux(kte) = 0. The five regions are the five distinct combinations of those face fluxes, each a per-point stencil shared with wrf_adv3_lev_u and wrf_adv3_lev_v: layer 1 (wrf_adv02_lev, G[2] - 0), layer 2 (wrf_adv23_lev, third-order G[3] - second-order G[2]), layers 3..NLEV-2 (wrf_adv33_lev, both third order), layer NLEV-1 (wrf_adv32_lev, second-order G[NLEV] - third-order G[NLEV-1]) and layer NLEV (wrf_adv20_lev, 0 - G[NLEV]). The column sum of dnw times the result telescopes to zero, so the scheme conserves the column mass of q exactly. NLEV >= 4 (at NLEV = 4 the third region folds empty). ORDER: the third-order claim holds for uniformly spaced eta levels, where wrf_flux3's fixed weights are exact for cell averages; tests/conformance/convergence/wrf_advection_lev measures it (q as layer averages, W vanishing at the ground and the lid like WRF's ww). On stretched levels the fixed weights carry an O(dnw^2) interpolation error, as in WRF itself, and the order falls toward 2 as the grid is refined.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv3_lev`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv3_lev) — status `active`
- convergence: [`wrf_advection_lev`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_advection_lev) — status `active`
- simulation: [`wrf_advection_lev`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_advection_lev) — status `active`

#### Convergence — case [`wrf_advection_lev`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_advection_lev)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_advection_lev/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_advection_lev/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 5.219e-03 | — | 1.876e-02 | — |
| 16 | 7.272e-04 | 2.84 | 2.871e-03 | 2.71 |
| 32 | 9.162e-05 | 2.99 | 3.820e-04 | 2.91 |
| 64 | 1.149e-05 | 3.00 | 4.841e-05 | 2.98 |

Expected order: **3** (± 0.3).

![Convergence of wrf_advection_lev (log-log)](/plots/convergence/wrf_advection_lev.png)

### `wrf_adv3_lev_u`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>bc:wall</code> <code>axes:x_stag,y,lev</code> <code>stencil width 4</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv3_lev_u.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv3_lev_u.esm)

**Rewrites** \(\frac{\partial}{\partial\mathit{lev}} \left(W q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["W", "q"]}], "wrt": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>W</code> is a bare field shaped <code>[x_stag, y, lev_nodes]</code>; <code>q</code> is a bare field shaped <code>[x_stag, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv02\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x_{\mathrm{stag}}, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum\operatorname{wrf\_adv23\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x_{\mathrm{stag}}, j \in y, 2 \le k \le 2} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [2, 2] \\ \left[\sum\operatorname{wrf\_adv33\_lev}(W = W, i = i, j = j, k = k, o_{\mathrm{whi}} = 1, o_{\mathrm{wlo}} = 0, q = q, \mathit{rd} = \mathit{rdnw}_{k})\right]^{\{W, q\}}_{i \in x_{\mathrm{stag}}, j \in y, 3 \le k \le \mathit{NLEV} - 2} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [3, \mathit{NLEV} - 2] \\ \left[\sum\operatorname{wrf\_adv32\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x_{\mathrm{stag}}, j \in y, \mathit{NLEV} - 1 \le k \le \mathit{NLEV} - 1} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [\mathit{NLEV} - 1, \mathit{NLEV} - 1] \\ \left[\sum\operatorname{wrf\_adv20\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x_{\mathrm{stag}}, j \in y, \mathit{NLEV} \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [\mathit{NLEV}, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW vertical flux-form advection of u (on the x faces; WRF advect_u) on the eta interfaces (module_advect_em.F, v_mom_adv_order = 3): matches partial(W*q, lev) for q [x_stag, y, lev] and W = (ww[i-1] + ww[i])/2, the consumer's average of ww to the u columns [x_stag, y, lev_nodes] (WRF vel = 0.5*(rom(i-1,k,j)+rom(i,k,j))) [x_stag, y, lev_nodes], and lowers it to (G[k+1] - G[k]) rdnw[k] at every layer, the derivative with respect to eta (rdnw = 1/dnw < 0, the consumer's free name). A consuming component writes WRF's term as -partial(W*q, lev). The interface fluxes are WRF's: G[k] = wrf_flux3(W[k], q[k-2], q[k-1], q[k], q[k+1], s = -1), third order, on the interfaces k = 3..NLEV-1; second order G[k] = wrf_flux2_lev(W[k], q[k], q[k-1], fnm[k], fnp[k]) = W[k] (fnm[k] q[k] + fnp[k] q[k-1]) on the interfaces k = 2 and k = NLEV next to the boundaries, with the consumer's interpolation weights fnm, fnp [lev_nodes]; and G = 0 at the ground (k = 1) and the model top (k = NLEV+1), WRF's vflux(kts) = vflux(kte) = 0. The five regions are the five distinct combinations of those face fluxes, the per-point stencils wrf_adv02_lev, wrf_adv23_lev, wrf_adv33_lev, wrf_adv32_lev and wrf_adv20_lev shared with wrf_adv3_lev: layer 1 (G[2] - 0), layer 2 (third-order G[3] - second-order G[2]), layers 3..NLEV-2 (both third order), layer NLEV-1 (second-order G[NLEV] - third-order G[NLEV-1]) and layer NLEV (0 - G[NLEV]). The column sum of dnw times the result telescopes to zero, so the scheme conserves the column mass of q exactly. NLEV >= 4 (at NLEV = 4 the third region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv3_lev_u`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv3_lev_u) — status `active`

### `wrf_adv3_lev_v`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>bc:wall</code> <code>axes:x,y_stag,lev</code> <code>stencil width 4</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv3_lev_v.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv3_lev_v.esm)

**Rewrites** \(\frac{\partial}{\partial\mathit{lev}} \left(W q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["W", "q"]}], "wrt": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>W</code> is a bare field shaped <code>[x, y_stag, lev_nodes]</code>; <code>q</code> is a bare field shaped <code>[x, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv02\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x, j \in y_{\mathrm{stag}}, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, 1] \\ \left[\sum\operatorname{wrf\_adv23\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x, j \in y_{\mathrm{stag}}, 2 \le k \le 2} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [2, 2] \\ \left[\sum\operatorname{wrf\_adv33\_lev}(W = W, i = i, j = j, k = k, o_{\mathrm{whi}} = 1, o_{\mathrm{wlo}} = 0, q = q, \mathit{rd} = \mathit{rdnw}_{k})\right]^{\{W, q\}}_{i \in x, j \in y_{\mathrm{stag}}, 3 \le k \le \mathit{NLEV} - 2} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [3, \mathit{NLEV} - 2] \\ \left[\sum\operatorname{wrf\_adv32\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x, j \in y_{\mathrm{stag}}, \mathit{NLEV} - 1 \le k \le \mathit{NLEV} - 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [\mathit{NLEV} - 1, \mathit{NLEV} - 1] \\ \left[\sum\operatorname{wrf\_adv20\_lev}(W = W, i = i, j = j, k = k, q = q)\right]^{\{W, q\}}_{i \in x, j \in y_{\mathrm{stag}}, \mathit{NLEV} \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [\mathit{NLEV}, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW vertical flux-form advection of v (on the y faces; WRF advect_v) on the eta interfaces (module_advect_em.F, v_mom_adv_order = 3): matches partial(W*q, lev) for q [x, y_stag, lev] and W = (ww[j-1] + ww[j])/2, the consumer's average of ww to the v columns [x, y_stag, lev_nodes] [x, y_stag, lev_nodes], and lowers it to (G[k+1] - G[k]) rdnw[k] at every layer, the derivative with respect to eta (rdnw = 1/dnw < 0, the consumer's free name). A consuming component writes WRF's term as -partial(W*q, lev). The interface fluxes are WRF's: G[k] = wrf_flux3(W[k], q[k-2], q[k-1], q[k], q[k+1], s = -1), third order, on the interfaces k = 3..NLEV-1; second order G[k] = wrf_flux2_lev(W[k], q[k], q[k-1], fnm[k], fnp[k]) = W[k] (fnm[k] q[k] + fnp[k] q[k-1]) on the interfaces k = 2 and k = NLEV next to the boundaries, with the consumer's interpolation weights fnm, fnp [lev_nodes]; and G = 0 at the ground (k = 1) and the model top (k = NLEV+1), WRF's vflux(kts) = vflux(kte) = 0. The five regions are the five distinct combinations of those face fluxes, the per-point stencils wrf_adv02_lev, wrf_adv23_lev, wrf_adv33_lev, wrf_adv32_lev and wrf_adv20_lev shared with wrf_adv3_lev: layer 1 (G[2] - 0), layer 2 (third-order G[3] - second-order G[2]), layers 3..NLEV-2 (both third order), layer NLEV-1 (second-order G[NLEV] - third-order G[NLEV-1]) and layer NLEV (0 - G[NLEV]). The column sum of dnw times the result telescopes to zero, so the scheme conserves the column mass of q exactly. NLEV >= 4 (at NLEV = 4 the third region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv3_lev_v`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv3_lev_v) — status `active`

### `wrf_adv3_lev_w`

<p class="rule-meta"><code>op:advection</code> <code>order:3</code> <code>bc:wall</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 4</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv3_lev_w.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv3_lev_w.esm)

**Rewrites** \(\frac{\partial}{\partial\mathit{lev}} \left(W q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["W", "q"]}], "wrt": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>W</code> is a bare field shaped <code>[x, y, lev]</code>; <code>q</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum0\right]^{\{W, q\}}_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k + 1}, q_{\mathrm{m1}} = q_{i, j, k}, q_{\mathrm{m2}} = q_{i, j, k - 1}, q_{\mathrm{p1}} = q_{i, j, k + 2}, s = -1, \mathit{vel} = W_{i, j, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j, k - 1}, \mathit{vel} = W_{i, j, k - 1}), \mathit{rd} = \mathit{rdn}_{k})\right]^{\{W, q\}}_{i \in x, j \in y, 2 \le k \le 2} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [2, 2] \\ \left[\sum\operatorname{wrf\_adv33\_lev}(W = W, i = i, j = j, k = k, o_{\mathrm{whi}} = 0, o_{\mathrm{wlo}} = -1, q = q, \mathit{rd} = \mathit{rdn}_{k})\right]^{\{W, q\}}_{i \in x, j \in y, 3 \le k \le \mathit{NLEV} - 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [3, \mathit{NLEV} - 1] \\ \left[\sum\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k + 1}, q_{\mathrm{m1}} = q_{i, j, k}, \mathit{vel} = W_{i, j, k}), F_{\mathrm{lo}} = \operatorname{wrf\_flux3}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j, k - 1}, q_{\mathrm{m2}} = q_{i, j, k - 2}, q_{\mathrm{p1}} = q_{i, j, k + 1}, s = -1, \mathit{vel} = W_{i, j, k - 1}), \mathit{rd} = \mathit{rdn}_{k})\right]^{\{W, q\}}_{i \in x, j \in y, \mathit{NLEV} \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV}, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = 0, F_{\mathrm{lo}} = \operatorname{wrf\_flux2}(q_{\mathrm{0}} = q_{i, j, k}, q_{\mathrm{m1}} = q_{i, j, k - 1}, \mathit{vel} = W_{i, j, k - 1}), \mathit{rd} = 2 \mathit{rdn}_{k - 1})\right]^{\{W, q\}}_{i \in x, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW vertical flux-form advection of w on the eta levels (module_advect_em.F advect_w, v_mom_adv_order = 3): matches partial(W*q, lev) for q = w on the interfaces [x, y, lev_nodes] and W = (ww[k] + ww[k+1])/2, the consumer's average of ww to the mass layers [x, y, lev] (WRF vel = 0.5*(rom(i,k,j)+rom(i,k-1,j)) for the flux between w(k-1) and w(k)), and lowers it to (G[k+1] - G[k]) rdn[k] at the interior levels k = 2..NLEV, with G[k] the flux between levels k-1 and k carried by layer k-1: second order wrf_flux2 (WRF 0.25*(rom(k)+rom(k-1))*(w(k)+w(k-1))) for the bottom layer (G[2]) and the top layer (G[NLEV+1]), third order wrf_flux3(..., s = -1) between (the per-point stencil wrf_adv33_lev that the layer rules also use, with the flux offsets shifted down one and rd = rdn[k]); the other regions apply wrf_flux_div to these fluxes. rdn [lev_nodes] = 1/dn, the consumer's reciprocal spacing of the mass levels (WRF rdn, rdzu inside advect_w). A consuming component writes WRF's term as -partial(W*q, lev). BOUNDARIES: 0 at level 1 (the ground; w there is set by the kinematic lower boundary condition and WRF does not advect it), and at the lid (level NLEV+1) WRF's one-sided half-cell form -2 rdn[NLEV] G[NLEV+1], written wrf_flux_div(2 rdn[NLEV], G[NLEV+1], 0) (tendency += 2*rdzu(k-1)*vflux(k), with WRF's spacing rdn of the top layer pair, reproduced as written). NLEV >= 3: below that the regions overlap.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv3_lev_w`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv3_lev_w) — status `active`

### `wrf_adv5_u_x_open`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:open</code> <code>axes:x_stag,y,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_u_x_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_u_x_open.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y, lev]</code>; <code>q</code> is a bare field shaped <code>[x_stag, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 2, j \in y, k \in \mathit{lev}} &amp; [4, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv23\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{2 \le i \le 2, j \in y, k \in \mathit{lev}} &amp; [2, 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv35\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{3 \le i \le 3, j \in y, k \in \mathit{lev}} &amp; [3, 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv53\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv32\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of u along x (module_advect_em.F advect_u, h_mom_adv_order = 5): matches partial(V*q, x) for q [x_stag, y, lev] and the advecting mass flux V [x, y, lev], U = (ru[i] + ru[i+1])/2, the consumer's average of ru to the MASS points [x, y, lev] (WRF: vel = 0.5*(ru(i,k,j)+ru(i-1,k,j)) for the flux between u(i-1) and u(i)), and lowers it to rdx (phi[r+1] - phi[r]) at the points r of q along x, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_x (fifth order through both flux faces) in the interior, wrf_adv23_x, wrf_adv35_x, wrf_adv53_x and wrf_adv32_x (the degraded orders) at the second and third points from each edge, and wrf_outflow_lo_x / wrf_outflow_hi_x on the edge points. A consuming component writes WRF's term as -m partial(V*q, x) with the map factor of the point (WRF msfux*rdx); the map factor stays in the component's equation. OPEN BOUNDARIES (open_xs, open_xe): WRF degrades the flux next to the boundary, second order (wrf_flux2) for the flux between the first two and the last two points, third order (wrf_flux3) for the next one in, fifth order inside (module_advect_em.F, degrade_xs / degrade_xe). The boundary points 1 and NX+1 (the u faces on the domain edge) are not advected by WRF: they evolve by the radiation condition -rdx min(V_b - c_b (c1 mu + c2), 0) du/dx (phase speed c_b, WRF's cb), which is a boundary forcing the consuming component adds, not part of this derivative; the rule gives 0 there. WRF also skips the advection of these faces along the OTHER axes when x is open, which this rule (along x only) cannot see; the consumer masks them. NX >= 5: below that the regions overlap (at NX = 5 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_u_x_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_u_x_open) — status `active`
- ast: [`wrf_momentum_pg_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_momentum_pg_open) — status `active`

### `wrf_adv5_u_x_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:periodic</code> <code>axes:x_stag,y,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_u_x_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_u_x_periodic.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y, lev]</code>; <code>q</code> is a bare field shaped <code>[x_stag, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 3, j \in y, k \in \mathit{lev}} &amp; [4, \mathit{NX} - 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = \mathit{NX} - 1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = \mathit{NX} - 1, q = q)\right]^{\{V, q\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{2 \le i \le 2, j \in y, k \in \mathit{lev}} &amp; [2, 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{3 \le i \le 3, j \in y, k \in \mathit{lev}} &amp; [3, 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 2 \le i \le \mathit{NX} - 2, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} - 2, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2 - \mathit{NX}, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1 - \mathit{NX}, o_{\mathrm{p2}} = 2 - \mathit{NX}, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i - \mathit{NX}, j = j, k = k, o_{\mathrm{m1}} = \mathit{NX} - 1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = \mathit{NX} - 1, q = q)\right]^{\{V, q\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of u along x (module_advect_em.F advect_u, h_mom_adv_order = 5): matches partial(V*q, x) for q [x_stag, y, lev] and the advecting mass flux V [x, y, lev], U = (ru[i] + ru[i+1])/2, the consumer's average of ru to the MASS points [x, y, lev] (WRF: vel = 0.5*(ru(i,k,j)+ru(i-1,k,j)) for the flux between u(i-1) and u(i)), and lowers it to rdx (phi[r+1] - phi[r]) at the points r of q along x, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_x (fifth order through both flux faces) in the interior and at the wrapped end points, which bind their neighbours' wrapped offsets. A consuming component writes WRF's term as -m partial(V*q, x) with the map factor of the point (WRF msfux*rdx); the map factor stays in the component's equation. PERIODIC CLOSURE (periodic_x): WRF's halo fill makes the full stencil apply at every point; here the points near the ends read their wrapped neighbours explicitly (q[r + NX] = q[r]; esm-spec 9.6.8, the boundary condition inside the rule). q is a face field along x with NX+1 points whose last duplicates the first; the rule reads only points 1..NX of q and of V (wrapping V[0] to V[NX]) and returns point NX+1 equal to point 1 (its region applies point 1's stencil, at i - NX). Exactly conservative: the sum over points 1..NX telescopes to zero. NX >= 6: below that the regions overlap (at NX = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_u_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_u_x_periodic) — status `active`
- ast: [`wrf_momentum_pg_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_momentum_pg_periodic) — status `active`
- convergence: [`wrf_advection_u_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_advection_u_x_periodic) — status `active`
- simulation: [`wrf_advection_u_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_advection_u_x_periodic) — status `active`

#### Convergence — case [`wrf_advection_u_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_advection_u_x_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_advection_u_x_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_advection_u_x_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 2.913e-03 | — | 2.762e-03 | — |
| 16 | 9.513e-05 | 4.94 | 9.350e-05 | 4.88 |
| 32 | 3.002e-06 | 4.99 | 2.988e-06 | 4.97 |
| 64 | 9.398e-08 | 5.00 | 9.374e-08 | 4.99 |

Expected order: **5** (± 0.3).

![Convergence of wrf_advection_u_x_periodic (log-log)](/plots/convergence/wrf_advection_u_x_periodic.png)

### `wrf_adv5_u_x_specified`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:specified</code> <code>axes:x_stag,y,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_u_x_specified.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_u_x_specified.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y, lev]</code>; <code>q</code> is a bare field shaped <code>[x_stag, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 2, j \in y, k \in \mathit{lev}} &amp; [4, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv23s\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{2 \le i \le 2, j \in y, k \in \mathit{lev}} &amp; [2, 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv35\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{3 \le i \le 3, j \in y, k \in \mathit{lev}} &amp; [3, 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv53\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv32s\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of u along x next to a SPECIFIED (or nested) lateral boundary (advect_u with config_flags%specified, h_mom_adv_order = 5). It is wrf_adv5_u_x_open except at the second points from each edge, 2 and NX: there WRF's second-order flux between the boundary face and the first interior face takes the boundary-normal momentum UPSTREAM ('specified uses upstream normal wind at boundaries'), the boundary value when the flow at the interior face enters the domain and the interior value when it leaves, where an open boundary always takes the boundary value (wrf_adv23s_x and wrf_adv32s_x, built on wrf_specified_upwind). Everything else, the match, the shapes, the degraded orders (wrf_flux3 one point further in, wrf_flux5 inside) and the 0 on the boundary points 1 and NX+1 (the specified ring, which the consumer masks and sets from the lateral boundary data), is wrf_adv5_u_x_open's; see it for the stencil layout. Only the boundary-normal momentum is upwinded: u along the other axis, the scalars and w use their open rules under a specified boundary too.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_u_x_specified`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_u_x_specified) — status `active`

### `wrf_adv5_u_y_open`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:open</code> <code>axes:x_stag,y,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_u_y_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_u_y_open.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y_stag, lev]</code>; <code>q</code> is a bare field shaped <code>[x_stag, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, 4 \le j \le \mathit{NY} - 3, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [4, \mathit{NY} - 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv23\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, 2 \le j \le 2, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [2, 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv35\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, 3 \le j \le 3, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [3, 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv53\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, \mathit{NY} - 2 \le j \le \mathit{NY} - 2, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} - 2, \mathit{NY} - 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv32\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_outflow\_lo\_y}(V = V, a_{\mathrm{hi}} = 0, a_{\mathrm{lo}} = 1, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_outflow\_hi\_y}(V = V, a_{\mathrm{hi}} = 1, a_{\mathrm{lo}} = 0, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of u along y (module_advect_em.F advect_u, h_mom_adv_order = 5): matches partial(V*q, y) for q [x_stag, y, lev] and the advecting mass flux V [x_stag, y_stag, lev], V = (rv[i-1, j] + rv[i, j])/2, the consumer's average of rv to the u columns on the y faces [x_stag, y_stag, lev] (WRF: 0.5*(rv(i,k,j)+rv(i-1,k,j))), and lowers it to rdy (phi[r+1] - phi[r]) at the points r of q along y, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_y (fifth order through both flux faces) in the interior, wrf_adv23_y, wrf_adv35_y, wrf_adv53_y and wrf_adv32_y (the degraded orders) at the second and third points from each edge, and wrf_outflow_lo_y / wrf_outflow_hi_y on the edge points. A consuming component writes WRF's term as -m partial(V*q, y) with the map factor of the point (WRF msfuy*rdy); the map factor stays in the component's equation. OPEN BOUNDARIES (open_ys, open_ye): WRF degrades the flux next to the boundary, second order (wrf_flux2) for the flux between the first two and the last two points, third order (wrf_flux3) for the next one in, fifth order inside (module_advect_em.F, degrade_ys / degrade_ye). At the boundary points themselves WRF switches to the advective form with outflow upwinding (the 'radiation boundary conditions that do not require cb' block): at point 1, rd ((min(V[1], 0) (q[2] - q[1]) + q[1] (V[2] - V[1])), and at the last point N, rd (max(V[N+1], 0) (q[N] - q[N-1]) + q[N] (V[N+1] - V[N])), i.e. q dV/dx plus the outflow part of V dq/dx; inflow contributes nothing to V dq/dx. The outflow speed is the advecting flux on the edge face itself, as WRF's advect_u has it (a scalar and w use the mean of the edge cell's two faces instead). WRF evaluates the upwind difference at the step's starting state (field_old); rk_tendency passes the current state for both, so this is exact there. WRF keeps the map factor on these points (mrd = msf*rd), as the consumer's -m partial(V*q, x) does. NY >= 6: below that the regions overlap (at NY = 6 the interior region folds empty). MIXED BOUNDARIES: on the edge points the outflow speed is the consumer's V on the edge face. WRF builds it from rv with its x index clamped to the domain (ip = MIN(ide-1, i), im = MAX(ids, i-1)), so on the faces 1 and NX+1 of the other axis it uses the one adjacent column of rv. With an open x axis, wrf_avg_x_open gives the same thing; with a PERIODIC x axis (open y, periodic x), a consumer that averages rv with the periodic wrap gets a different outflow speed than WRF at those two corner points of each edge row.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_u_y_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_u_y_open) — status `active`

### `wrf_adv5_u_y_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:periodic</code> <code>axes:x_stag,y,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_u_y_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_u_y_periodic.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y_stag, lev]</code>; <code>q</code> is a bare field shaped <code>[x_stag, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, 4 \le j \le \mathit{NY} - 3, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [4, \mathit{NY} - 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = \mathit{NY} - 1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, 2 \le j \le 2, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [2, 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, 3 \le j \le 3, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [3, 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, \mathit{NY} - 2 \le j \le \mathit{NY} - 2, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} - 2, \mathit{NY} - 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2 - \mathit{NY}, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1 - \mathit{NY}, o_{\mathrm{p2}} = 2 - \mathit{NY}, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1 - \mathit{NY}, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x_{\mathrm{stag}}, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of u along y (module_advect_em.F advect_u, h_mom_adv_order = 5): matches partial(V*q, y) for q [x_stag, y, lev] and the advecting mass flux V [x_stag, y_stag, lev], V = (rv[i-1, j] + rv[i, j])/2, the consumer's average of rv to the u columns on the y faces [x_stag, y_stag, lev] (WRF: 0.5*(rv(i,k,j)+rv(i-1,k,j))), and lowers it to rdy (phi[r+1] - phi[r]) at the points r of q along y, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_y (fifth order through both flux faces) in the interior and at the wrapped end points, which bind their neighbours' wrapped offsets. A consuming component writes WRF's term as -m partial(V*q, y) with the map factor of the point (WRF msfuy*rdy); the map factor stays in the component's equation. PERIODIC CLOSURE (periodic_y): WRF's halo fill makes the full stencil apply at every point; here the points near the ends read their wrapped neighbours explicitly (q[r + NY] = q[r]; esm-spec 9.6.8, the boundary condition inside the rule). The last point NY reads its high flux face from V[1], the face it shares with point 1 across the seam, so the rule never reads V[NY+1] and is flux-conservative for any V: the sum of the result along y telescopes to zero. WRF's halo makes V[NY+1] = V[1], so this is WRF's result. NY >= 6: below that the regions overlap (at NY = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_u_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_u_y_periodic) — status `active`

### `wrf_adv5_v_x_open`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:open</code> <code>axes:x,y_stag,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_v_x_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_v_x_open.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y_stag, lev]</code>; <code>q</code> is a bare field shaped <code>[x, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 3, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [4, \mathit{NX} - 3] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv23\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{2 \le i \le 2, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [2, 2] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv35\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{3 \le i \le 3, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [3, 3] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv53\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 2 \le i \le \mathit{NX} - 2, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX} - 2, \mathit{NX} - 2] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv32\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_outflow\_lo\_x}(V = V, a_{\mathrm{hi}} = 0, a_{\mathrm{lo}} = 1, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{1 \le i \le 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_outflow\_hi\_x}(V = V, a_{\mathrm{hi}} = 1, a_{\mathrm{lo}} = 0, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of v along x (module_advect_em.F advect_v, h_mom_adv_order = 5): matches partial(V*q, x) for q [x, y_stag, lev] and the advecting mass flux V [x_stag, y_stag, lev], U = (ru[i, j-1] + ru[i, j])/2, the consumer's average of ru to the v rows on the x faces [x_stag, y_stag, lev] (WRF: 0.5*(ru(i,k,j)+ru(i,k,j-1))), and lowers it to rdx (phi[r+1] - phi[r]) at the points r of q along x, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_x (fifth order through both flux faces) in the interior, wrf_adv23_x, wrf_adv35_x, wrf_adv53_x and wrf_adv32_x (the degraded orders) at the second and third points from each edge, and wrf_outflow_lo_x / wrf_outflow_hi_x on the edge points. A consuming component writes WRF's term as -m partial(V*q, x) with the map factor of the point (WRF msfvx*rdx); the map factor stays in the component's equation. OPEN BOUNDARIES (open_xs, open_xe): WRF degrades the flux next to the boundary, second order (wrf_flux2) for the flux between the first two and the last two points, third order (wrf_flux3) for the next one in, fifth order inside (module_advect_em.F, degrade_xs / degrade_xe). At the boundary points themselves WRF switches to the advective form with outflow upwinding (the 'radiation boundary conditions that do not require cb' block): at point 1, rd ((min(V[1], 0) (q[2] - q[1]) + q[1] (V[2] - V[1])), and at the last point N, rd (max(V[N+1], 0) (q[N] - q[N-1]) + q[N] (V[N+1] - V[N])), i.e. q dV/dx plus the outflow part of V dq/dx; inflow contributes nothing to V dq/dx. The outflow speed is the advecting flux on the edge face itself, as WRF's advect_v has it (a scalar and w use the mean of the edge cell's two faces instead). WRF evaluates the upwind difference at the step's starting state (field_old); rk_tendency passes the current state for both, so this is exact there. WRF keeps the map factor on these points (mrd = msf*rd), as the consumer's -m partial(V*q, x) does. NX >= 6: below that the regions overlap (at NX = 6 the interior region folds empty). MIXED BOUNDARIES: on the edge points the outflow speed is the consumer's V on the edge face. WRF builds it from ru with its y index clamped to the domain (jp = MIN(jde-1, j), jm = MAX(jds, j-1)), so on the faces 1 and NY+1 of the other axis it uses the one adjacent column of ru. With an open y axis, wrf_avg_y_open gives the same thing; with a PERIODIC y axis (open x, periodic y), a consumer that averages ru with the periodic wrap gets a different outflow speed than WRF at those two corner points of each edge row.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_v_x_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_v_x_open) — status `active`

### `wrf_adv5_v_x_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:periodic</code> <code>axes:x,y_stag,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_v_x_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_v_x_periodic.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y_stag, lev]</code>; <code>q</code> is a bare field shaped <code>[x, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 3, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [4, \mathit{NX} - 3] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = \mathit{NX} - 1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{1 \le i \le 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{2 \le i \le 2, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [2, 2] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{3 \le i \le 3, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [3, 3] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 2 \le i \le \mathit{NX} - 2, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX} - 2, \mathit{NX} - 2] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2 - \mathit{NX}, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1 - \mathit{NX}, o_{\mathrm{p2}} = 2 - \mathit{NX}, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1 - \mathit{NX}, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of v along x (module_advect_em.F advect_v, h_mom_adv_order = 5): matches partial(V*q, x) for q [x, y_stag, lev] and the advecting mass flux V [x_stag, y_stag, lev], U = (ru[i, j-1] + ru[i, j])/2, the consumer's average of ru to the v rows on the x faces [x_stag, y_stag, lev] (WRF: 0.5*(ru(i,k,j)+ru(i,k,j-1))), and lowers it to rdx (phi[r+1] - phi[r]) at the points r of q along x, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_x (fifth order through both flux faces) in the interior and at the wrapped end points, which bind their neighbours' wrapped offsets. A consuming component writes WRF's term as -m partial(V*q, x) with the map factor of the point (WRF msfvx*rdx); the map factor stays in the component's equation. PERIODIC CLOSURE (periodic_x): WRF's halo fill makes the full stencil apply at every point; here the points near the ends read their wrapped neighbours explicitly (q[r + NX] = q[r]; esm-spec 9.6.8, the boundary condition inside the rule). The last point NX reads its high flux face from V[1], the face it shares with point 1 across the seam, so the rule never reads V[NX+1] and is flux-conservative for any V: the sum of the result along x telescopes to zero. WRF's halo makes V[NX+1] = V[1], so this is WRF's result. NX >= 6: below that the regions overlap (at NX = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_v_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_v_x_periodic) — status `active`

### `wrf_adv5_v_y_open`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:open</code> <code>axes:x,y_stag,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_v_y_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_v_y_open.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y, lev]</code>; <code>q</code> is a bare field shaped <code>[x, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, 4 \le j \le \mathit{NY} - 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv23\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, 2 \le j \le 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv35\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, 3 \le j \le 3, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [3, 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv53\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv32\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of v along y (module_advect_em.F advect_v, h_mom_adv_order = 5): matches partial(V*q, y) for q [x, y_stag, lev] and the advecting mass flux V [x, y, lev], V = (rv[j] + rv[j+1])/2, the consumer's average of rv to the MASS points [x, y, lev] (WRF: 0.5*(rv(i,k,j)+rv(i,k,j-1)) for the flux between v(j-1) and v(j)), and lowers it to rdy (phi[r+1] - phi[r]) at the points r of q along y, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_y (fifth order through both flux faces) in the interior, wrf_adv23_y, wrf_adv35_y, wrf_adv53_y and wrf_adv32_y (the degraded orders) at the second and third points from each edge, and wrf_outflow_lo_y / wrf_outflow_hi_y on the edge points. A consuming component writes WRF's term as -m partial(V*q, y) with the map factor of the point (WRF msfvy*rdy); the map factor stays in the component's equation. OPEN BOUNDARIES (open_ys, open_ye): WRF degrades the flux next to the boundary, second order (wrf_flux2) for the flux between the first two and the last two points, third order (wrf_flux3) for the next one in, fifth order inside (module_advect_em.F, degrade_ys / degrade_ye). The boundary points 1 and NY+1 (the v faces on the domain edge) are not advected by WRF: they evolve by the radiation condition -rdy min(V_b - c_b (c1 mu + c2), 0) dv/dy (phase speed c_b, WRF's cb), which is a boundary forcing the consuming component adds, not part of this derivative; the rule gives 0 there. WRF also skips the advection of these faces along the OTHER axes when y is open, which this rule (along y only) cannot see; the consumer masks them. NY >= 5: below that the regions overlap (at NY = 5 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_v_y_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_v_y_open) — status `active`

### `wrf_adv5_v_y_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:periodic</code> <code>axes:x,y_stag,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_v_y_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_v_y_periodic.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y, lev]</code>; <code>q</code> is a bare field shaped <code>[x, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, 4 \le j \le \mathit{NY} - 3, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = \mathit{NY} - 1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = \mathit{NY} - 1, q = q)\right]^{\{V, q\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, 2 \le j \le 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, 3 \le j \le 3, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [3, 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 2 \le j \le \mathit{NY} - 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 2, \mathit{NY} - 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2 - \mathit{NY}, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1 - \mathit{NY}, o_{\mathrm{p2}} = 2 - \mathit{NY}, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j - \mathit{NY}, k = k, o_{\mathrm{m1}} = \mathit{NY} - 1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = \mathit{NY} - 1, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of v along y (module_advect_em.F advect_v, h_mom_adv_order = 5): matches partial(V*q, y) for q [x, y_stag, lev] and the advecting mass flux V [x, y, lev], V = (rv[j] + rv[j+1])/2, the consumer's average of rv to the MASS points [x, y, lev] (WRF: 0.5*(rv(i,k,j)+rv(i,k,j-1)) for the flux between v(j-1) and v(j)), and lowers it to rdy (phi[r+1] - phi[r]) at the points r of q along y, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_y (fifth order through both flux faces) in the interior and at the wrapped end points, which bind their neighbours' wrapped offsets. A consuming component writes WRF's term as -m partial(V*q, y) with the map factor of the point (WRF msfvy*rdy); the map factor stays in the component's equation. PERIODIC CLOSURE (periodic_y): WRF's halo fill makes the full stencil apply at every point; here the points near the ends read their wrapped neighbours explicitly (q[r + NY] = q[r]; esm-spec 9.6.8, the boundary condition inside the rule). q is a face field along y with NY+1 points whose last duplicates the first; the rule reads only points 1..NY of q and of V (wrapping V[0] to V[NY]) and returns point NY+1 equal to point 1 (its region applies point 1's stencil, at j - NY). Exactly conservative: the sum over points 1..NY telescopes to zero. NY >= 6: below that the regions overlap (at NY = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_v_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_v_y_periodic) — status `active`

### `wrf_adv5_v_y_specified`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:specified</code> <code>axes:x,y_stag,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_v_y_specified.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_v_y_specified.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y, lev]</code>; <code>q</code> is a bare field shaped <code>[x, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, 4 \le j \le \mathit{NY} - 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv23s\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, 2 \le j \le 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv35\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, 3 \le j \le 3, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [3, 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv53\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv32s\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 0, o_{\mathrm{vlo}} = -1, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{V, q\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of v along y next to a SPECIFIED (or nested) lateral boundary (advect_v with config_flags%specified, h_mom_adv_order = 5). It is wrf_adv5_v_y_open except at the second points from each edge, 2 and NY: there WRF's second-order flux between the boundary face and the first interior face takes the boundary-normal momentum UPSTREAM ('specified uses upstream normal wind at boundaries'), the boundary value when the flow at the interior face enters the domain and the interior value when it leaves, where an open boundary always takes the boundary value (wrf_adv23s_y and wrf_adv32s_y, built on wrf_specified_upwind). Everything else, the match, the shapes, the degraded orders (wrf_flux3 one point further in, wrf_flux5 inside) and the 0 on the boundary points 1 and NY+1 (the specified ring, which the consumer masks and sets from the lateral boundary data), is wrf_adv5_v_y_open's; see it for the stencil layout. Only the boundary-normal momentum is upwinded: v along the other axis, the scalars and w use their open rules under a specified boundary too.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_v_y_specified`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_v_y_specified) — status `active`

### `wrf_adv5_w_x_open`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:open</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_w_x_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_w_x_open.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y, lev_nodes]</code>; <code>q</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 3, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [4, \mathit{NX} - 3] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv23\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{2 \le i \le 2, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [2, 2] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv35\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{3 \le i \le 3, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [3, 3] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv53\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 2 \le i \le \mathit{NX} - 2, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [\mathit{NX} - 2, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv32\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_outflow\_lo\_x}(V = V, a_{\mathrm{hi}} = 0.5, a_{\mathrm{lo}} = 0.5, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{1 \le i \le 1, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, 1] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_outflow\_hi\_x}(V = V, a_{\mathrm{hi}} = 0.5, a_{\mathrm{lo}} = 0.5, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum0\right]_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of w along x (module_advect_em.F advect_w, h_mom_adv_order = 5): matches partial(V*q, x) for q [x, y, lev_nodes] and the advecting mass flux V [x_stag, y, lev_nodes], U = fnm[k] ru[k] + fnp[k] ru[k-1], the consumer's interpolation of ru to the w levels [x_stag, y, lev_nodes] (WRF: vel = fzm(k)*ru(i,k,j)+fzp(k)*ru(i,k-1,j), and the extrapolation (2-fzm(k-1))*ru(k-1) - fzp(k-1)*ru(k-2) at the top level k = NLEV+1), and lowers it to rdx (phi[r+1] - phi[r]) at the points r of q along x, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_x (fifth order through both flux faces) in the interior, wrf_adv23_x, wrf_adv35_x, wrf_adv53_x and wrf_adv32_x (the degraded orders) at the second and third points from each edge, and wrf_outflow_lo_x / wrf_outflow_hi_x on the edge points. A consuming component writes WRF's term as -m partial(V*q, x) with the map factor of the point (WRF msftx*rdx); the map factor stays in the component's equation. The w levels: the rule covers lev_nodes 2..NLEV+1 and gives 0 at lev_nodes 1, the ground, where WRF does not advect w (w there is set by the kinematic lower boundary condition). OPEN BOUNDARIES (open_xs, open_xe): WRF degrades the flux next to the boundary, second order (wrf_flux2) for the flux between the first two and the last two points, third order (wrf_flux3) for the next one in, fifth order inside (module_advect_em.F, degrade_xs / degrade_xe). At the boundary points themselves WRF switches to the advective form with outflow upwinding (the 'radiation boundary conditions that do not require cb' block): at point 1, rd ((min((V[1] + V[2])/2, 0) (q[2] - q[1]) + q[1] (V[2] - V[1])), and at the last point N, rd (max((V[N] + V[N+1])/2, 0) (q[N] - q[N-1]) + q[N] (V[N+1] - V[N])), i.e. q dV/dx plus the outflow part of V dq/dx; inflow contributes nothing to V dq/dx. The outflow speed is the mean of the edge cell's two faces. WRF evaluates the upwind difference at the step's starting state (field_old); rk_tendency passes the current state for both, so this is exact there. WRF omits the map factor on these two points (it multiplies by rd alone): the identity in idealized cases, a discrepancy on a real map projection that the consumer reproduces only by masking. NX >= 6: below that the regions overlap (at NX = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_w_x_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_w_x_open) — status `active`

### `wrf_adv5_w_x_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:periodic</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_w_x_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_w_x_periodic.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y, lev_nodes]</code>; <code>q</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 3, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [4, \mathit{NX} - 3] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = \mathit{NX} - 1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{1 \le i \le 1, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, 1] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{2 \le i \le 2, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [2, 2] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{3 \le i \le 3, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [3, 3] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 2 \le i \le \mathit{NX} - 2, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [\mathit{NX} - 2, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2 - \mathit{NX}, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1 - \mathit{NX}, o_{\mathrm{p2}} = 2 - \mathit{NX}, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1 - \mathit{NX}, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, 2 \le k \le \mathit{NLEV} + 1} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum0\right]_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of w along x (module_advect_em.F advect_w, h_mom_adv_order = 5): matches partial(V*q, x) for q [x, y, lev_nodes] and the advecting mass flux V [x_stag, y, lev_nodes], U = fnm[k] ru[k] + fnp[k] ru[k-1], the consumer's interpolation of ru to the w levels [x_stag, y, lev_nodes] (WRF: vel = fzm(k)*ru(i,k,j)+fzp(k)*ru(i,k-1,j), and the extrapolation (2-fzm(k-1))*ru(k-1) - fzp(k-1)*ru(k-2) at the top level k = NLEV+1), and lowers it to rdx (phi[r+1] - phi[r]) at the points r of q along x, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_x (fifth order through both flux faces) in the interior and at the wrapped end points, which bind their neighbours' wrapped offsets. A consuming component writes WRF's term as -m partial(V*q, x) with the map factor of the point (WRF msftx*rdx); the map factor stays in the component's equation. The w levels: the rule covers lev_nodes 2..NLEV+1 and gives 0 at lev_nodes 1, the ground, where WRF does not advect w (w there is set by the kinematic lower boundary condition). PERIODIC CLOSURE (periodic_x): WRF's halo fill makes the full stencil apply at every point; here the points near the ends read their wrapped neighbours explicitly (q[r + NX] = q[r]; esm-spec 9.6.8, the boundary condition inside the rule). The last point NX reads its high flux face from V[1], the face it shares with point 1 across the seam, so the rule never reads V[NX+1] and is flux-conservative for any V: the sum of the result along x telescopes to zero. WRF's halo makes V[NX+1] = V[1], so this is WRF's result. NX >= 6: below that the regions overlap (at NX = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_w_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_w_x_periodic) — status `active`

### `wrf_adv5_w_y_open`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:open</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_w_y_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_w_y_open.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y_stag, lev_nodes]</code>; <code>q</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 4 \le j \le \mathit{NY} - 3, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 3] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv23\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 2 \le j \le 2, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [2, 2] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv35\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 3 \le j \le 3, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [3, 3] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv53\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 2 \le j \le \mathit{NY} - 2, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 2, \mathit{NY} - 2] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv32\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_outflow\_lo\_y}(V = V, a_{\mathrm{hi}} = 0.5, a_{\mathrm{lo}} = 0.5, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{i \in x, 1 \le j \le 1, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, 1] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_outflow\_hi\_y}(V = V, a_{\mathrm{hi}} = 0.5, a_{\mathrm{lo}} = 0.5, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum0\right]_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of w along y (module_advect_em.F advect_w, h_mom_adv_order = 5): matches partial(V*q, y) for q [x, y, lev_nodes] and the advecting mass flux V [x, y_stag, lev_nodes], V = fnm[k] rv[k] + fnp[k] rv[k-1], the consumer's interpolation of rv to the w levels [x, y_stag, lev_nodes] (with WRF's extrapolation at the top level, as for U along x), and lowers it to rdy (phi[r+1] - phi[r]) at the points r of q along y, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_y (fifth order through both flux faces) in the interior, wrf_adv23_y, wrf_adv35_y, wrf_adv53_y and wrf_adv32_y (the degraded orders) at the second and third points from each edge, and wrf_outflow_lo_y / wrf_outflow_hi_y on the edge points. A consuming component writes WRF's term as -m partial(V*q, y) with the map factor of the point (WRF msfty*rdy); the map factor stays in the component's equation. The w levels: the rule covers lev_nodes 2..NLEV+1 and gives 0 at lev_nodes 1, the ground, where WRF does not advect w (w there is set by the kinematic lower boundary condition). OPEN BOUNDARIES (open_ys, open_ye): WRF degrades the flux next to the boundary, second order (wrf_flux2) for the flux between the first two and the last two points, third order (wrf_flux3) for the next one in, fifth order inside (module_advect_em.F, degrade_ys / degrade_ye). At the boundary points themselves WRF switches to the advective form with outflow upwinding (the 'radiation boundary conditions that do not require cb' block): at point 1, rd ((min((V[1] + V[2])/2, 0) (q[2] - q[1]) + q[1] (V[2] - V[1])), and at the last point N, rd (max((V[N] + V[N+1])/2, 0) (q[N] - q[N-1]) + q[N] (V[N+1] - V[N])), i.e. q dV/dx plus the outflow part of V dq/dx; inflow contributes nothing to V dq/dx. The outflow speed is the mean of the edge cell's two faces. WRF evaluates the upwind difference at the step's starting state (field_old); rk_tendency passes the current state for both, so this is exact there. WRF omits the map factor on these two points (it multiplies by rd alone): the identity in idealized cases, a discrepancy on a real map projection that the consumer reproduces only by masking. NY >= 6: below that the regions overlap (at NY = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_w_y_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_w_y_open) — status `active`

### `wrf_adv5_w_y_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:periodic</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_w_y_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_w_y_periodic.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y_stag, lev_nodes]</code>; <code>q</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 4 \le j \le \mathit{NY} - 3, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 3] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = \mathit{NY} - 1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 1 \le j \le 1, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, 1] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 2 \le j \le 2, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [2, 2] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 3 \le j \le 3, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [3, 3] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 2 \le j \le \mathit{NY} - 2, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 2, \mathit{NY} - 2] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2 - \mathit{NY}, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [2, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1 - \mathit{NY}, o_{\mathrm{p2}} = 2 - \mathit{NY}, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1 - \mathit{NY}, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, 2 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [2, \mathit{NLEV} + 1] \\ \left[\sum0\right]_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of w along y (module_advect_em.F advect_w, h_mom_adv_order = 5): matches partial(V*q, y) for q [x, y, lev_nodes] and the advecting mass flux V [x, y_stag, lev_nodes], V = fnm[k] rv[k] + fnp[k] rv[k-1], the consumer's interpolation of rv to the w levels [x, y_stag, lev_nodes] (with WRF's extrapolation at the top level, as for U along x), and lowers it to rdy (phi[r+1] - phi[r]) at the points r of q along y, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_y (fifth order through both flux faces) in the interior and at the wrapped end points, which bind their neighbours' wrapped offsets. A consuming component writes WRF's term as -m partial(V*q, y) with the map factor of the point (WRF msfty*rdy); the map factor stays in the component's equation. The w levels: the rule covers lev_nodes 2..NLEV+1 and gives 0 at lev_nodes 1, the ground, where WRF does not advect w (w there is set by the kinematic lower boundary condition). PERIODIC CLOSURE (periodic_y): WRF's halo fill makes the full stencil apply at every point; here the points near the ends read their wrapped neighbours explicitly (q[r + NY] = q[r]; esm-spec 9.6.8, the boundary condition inside the rule). The last point NY reads its high flux face from V[1], the face it shares with point 1 across the seam, so the rule never reads V[NY+1] and is flux-conservative for any V: the sum of the result along y telescopes to zero. WRF's halo makes V[NY+1] = V[1], so this is WRF's result. NY >= 6: below that the regions overlap (at NY = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_w_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_w_y_periodic) — status `active`

### `wrf_adv5_x_open`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:open</code> <code>axes:x,y,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_x_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_x_open.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y, lev]</code>; <code>q</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 3, j \in y, k \in \mathit{lev}} &amp; [4, \mathit{NX} - 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv23\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{2 \le i \le 2, j \in y, k \in \mathit{lev}} &amp; [2, 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv35\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{3 \le i \le 3, j \in y, k \in \mathit{lev}} &amp; [3, 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv53\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 2 \le i \le \mathit{NX} - 2, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} - 2, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv32\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_outflow\_lo\_x}(V = V, a_{\mathrm{hi}} = 0.5, a_{\mathrm{lo}} = 0.5, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_outflow\_hi\_x}(V = V, a_{\mathrm{hi}} = 0.5, a_{\mathrm{lo}} = 0.5, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of a mass-point field (theta, moisture, any scalar) along x (module_advect_em.F advect_scalar, h_sca_adv_order = 5): matches partial(V*q, x) for q [x, y, lev] and the advecting mass flux V [x_stag, y, lev], U = ru, the face mass flux mu u/m_y on the x faces, and lowers it to rdx (phi[r+1] - phi[r]) at the points r of q along x, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_x (fifth order through both flux faces) in the interior, wrf_adv23_x, wrf_adv35_x, wrf_adv53_x and wrf_adv32_x (the degraded orders) at the second and third points from each edge, and wrf_outflow_lo_x / wrf_outflow_hi_x on the edge points. A consuming component writes WRF's term as -m partial(V*q, x) with the map factor of the point (WRF msftx*rdx); the map factor stays in the component's equation. OPEN BOUNDARIES (open_xs, open_xe): WRF degrades the flux next to the boundary, second order (wrf_flux2) for the flux between the first two and the last two points, third order (wrf_flux3) for the next one in, fifth order inside (module_advect_em.F, degrade_xs / degrade_xe). At the boundary points themselves WRF switches to the advective form with outflow upwinding (the 'radiation boundary conditions that do not require cb' block): at point 1, rd ((min((V[1] + V[2])/2, 0) (q[2] - q[1]) + q[1] (V[2] - V[1])), and at the last point N, rd (max((V[N] + V[N+1])/2, 0) (q[N] - q[N-1]) + q[N] (V[N+1] - V[N])), i.e. q dV/dx plus the outflow part of V dq/dx; inflow contributes nothing to V dq/dx. The outflow speed is the mean of the edge cell's two faces. WRF evaluates the upwind difference at the step's starting state (field_old); rk_tendency passes the current state for both, so this is exact there. WRF omits the map factor on these two points (it multiplies by rd alone): the identity in idealized cases, a discrepancy on a real map projection that the consumer reproduces only by masking. NX >= 6: below that the regions overlap (at NX = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_x_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_x_open) — status `active`

### `wrf_adv5_x_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:periodic</code> <code>axes:x,y,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_x_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_x_periodic.esm)

**Rewrites** \(\frac{\partial}{\partial x} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y, lev]</code>; <code>q</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{4 \le i \le \mathit{NX} - 3, j \in y, k \in \mathit{lev}} &amp; [4, \mathit{NX} - 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = \mathit{NX} - 1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{2 \le i \le 2, j \in y, k \in \mathit{lev}} &amp; [2, 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{3 \le i \le 3, j \in y, k \in \mathit{lev}} &amp; [3, 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 2 \le i \le \mathit{NX} - 2, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} - 2, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2 - \mathit{NX}, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_x}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1 - \mathit{NX}, o_{\mathrm{p2}} = 2 - \mathit{NX}, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1 - \mathit{NX}, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of a mass-point field (theta, moisture, any scalar) along x (module_advect_em.F advect_scalar, h_sca_adv_order = 5): matches partial(V*q, x) for q [x, y, lev] and the advecting mass flux V [x_stag, y, lev], U = ru, the face mass flux mu u/m_y on the x faces, and lowers it to rdx (phi[r+1] - phi[r]) at the points r of q along x, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_x (fifth order through both flux faces) in the interior and at the wrapped end points, which bind their neighbours' wrapped offsets. A consuming component writes WRF's term as -m partial(V*q, x) with the map factor of the point (WRF msftx*rdx); the map factor stays in the component's equation. PERIODIC CLOSURE (periodic_x): WRF's halo fill makes the full stencil apply at every point; here the points near the ends read their wrapped neighbours explicitly (q[r + NX] = q[r]; esm-spec 9.6.8, the boundary condition inside the rule). The last point NX reads its high flux face from V[1], the face it shares with point 1 across the seam, so the rule never reads V[NX+1] and is flux-conservative for any V: the sum of the result along x telescopes to zero. WRF's halo makes V[NX+1] = V[1], so this is WRF's result. NX >= 6: below that the regions overlap (at NX = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_x_periodic) — status `active`
- convergence: [`wrf_advection_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_advection_xy_periodic) — status `active`
- simulation: [`wrf_advection_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_advection_xy_periodic) — status `active`

#### Convergence — case [`wrf_advection_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_advection_xy_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_advection_xy_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_advection_xy_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 2.788e-03 | — | 5.394e-03 | — |
| 16 | 9.387e-05 | 4.89 | 1.867e-04 | 4.85 |
| 32 | 2.988e-06 | 4.97 | 5.950e-06 | 4.97 |
| 64 | 9.380e-08 | 4.99 | 1.876e-07 | 4.99 |

Expected order: **5** (± 0.3).

![Convergence of wrf_advection_xy_periodic (log-log)](/plots/convergence/wrf_advection_xy_periodic.png)

### `wrf_adv5_y_open`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:open</code> <code>axes:x,y,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_y_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_y_open.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y_stag, lev]</code>; <code>q</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 4 \le j \le \mathit{NY} - 3, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv23\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 2 \le j \le 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv35\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 3 \le j \le 3, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [3, 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv53\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 2 \le j \le \mathit{NY} - 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 2, \mathit{NY} - 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv32\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_outflow\_lo\_y}(V = V, a_{\mathrm{hi}} = 0.5, a_{\mathrm{lo}} = 0.5, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_outflow\_hi\_y}(V = V, a_{\mathrm{hi}} = 0.5, a_{\mathrm{lo}} = 0.5, i = i, j = j, k = k, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of a mass-point field (theta, moisture, any scalar) along y (module_advect_em.F advect_scalar, h_sca_adv_order = 5): matches partial(V*q, y) for q [x, y, lev] and the advecting mass flux V [x, y_stag, lev], V = rv, the face mass flux mu v/m_x on the y faces, and lowers it to rdy (phi[r+1] - phi[r]) at the points r of q along y, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_y (fifth order through both flux faces) in the interior, wrf_adv23_y, wrf_adv35_y, wrf_adv53_y and wrf_adv32_y (the degraded orders) at the second and third points from each edge, and wrf_outflow_lo_y / wrf_outflow_hi_y on the edge points. A consuming component writes WRF's term as -m partial(V*q, y) with the map factor of the point (WRF msfty*rdy); the map factor stays in the component's equation. OPEN BOUNDARIES (open_ys, open_ye): WRF degrades the flux next to the boundary, second order (wrf_flux2) for the flux between the first two and the last two points, third order (wrf_flux3) for the next one in, fifth order inside (module_advect_em.F, degrade_ys / degrade_ye). At the boundary points themselves WRF switches to the advective form with outflow upwinding (the 'radiation boundary conditions that do not require cb' block): at point 1, rd ((min((V[1] + V[2])/2, 0) (q[2] - q[1]) + q[1] (V[2] - V[1])), and at the last point N, rd (max((V[N] + V[N+1])/2, 0) (q[N] - q[N-1]) + q[N] (V[N+1] - V[N])), i.e. q dV/dx plus the outflow part of V dq/dx; inflow contributes nothing to V dq/dx. The outflow speed is the mean of the edge cell's two faces. WRF evaluates the upwind difference at the step's starting state (field_old); rk_tendency passes the current state for both, so this is exact there. WRF omits the map factor on these two points (it multiplies by rd alone): the identity in idealized cases, a discrepancy on a real map projection that the consumer reproduces only by masking. NY >= 6: below that the regions overlap (at NY = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_y_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_y_open) — status `active`

### `wrf_adv5_y_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:5</code> <code>bc:periodic</code> <code>axes:x,y,lev</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_adv5_y_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_adv5_y_periodic.esm)

**Rewrites** \(\frac{\partial}{\partial y} \left(V q\right)\) at priority 10 — match pattern:

```json
{"op": "partial", "args": [{"op": "*", "args": ["V", "q"]}], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y_stag, lev]</code>; <code>q</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 4 \le j \le \mathit{NY} - 3, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = \mathit{NY} - 1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 2 \le j \le 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, 3 \le j \le 3, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [3, 3] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 2 \le j \le \mathit{NY} - 2, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 2, \mathit{NY} - 2] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2 - \mathit{NY}, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV}] \\ \left[\sum\operatorname{wrf\_adv55\_y}(V = V, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1 - \mathit{NY}, o_{\mathrm{p2}} = 2 - \mathit{NY}, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1 - \mathit{NY}, o_{\mathrm{vlo}} = 0, q = q)\right]^{\{V, q\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

WRF-ARW fifth-order flux-form advection of a mass-point field (theta, moisture, any scalar) along y (module_advect_em.F advect_scalar, h_sca_adv_order = 5): matches partial(V*q, y) for q [x, y, lev] and the advecting mass flux V [x, y_stag, lev], V = rv, the face mass flux mu v/m_x on the y faces, and lowers it to rdy (phi[r+1] - phi[r]) at the points r of q along y, phi[r] the flux between points r-1 and r: wrf_flux5 (WRF flux5, upwind-biased fifth order) wherever the stencil fits. Every region applies one per-point stencil (grids/wrf_arw_c/stencils), so the scheme is written once and the rule only says where each piece applies: wrf_adv55_y (fifth order through both flux faces) in the interior and at the wrapped end points, which bind their neighbours' wrapped offsets. A consuming component writes WRF's term as -m partial(V*q, y) with the map factor of the point (WRF msfty*rdy); the map factor stays in the component's equation. PERIODIC CLOSURE (periodic_y): WRF's halo fill makes the full stencil apply at every point; here the points near the ends read their wrapped neighbours explicitly (q[r + NY] = q[r]; esm-spec 9.6.8, the boundary condition inside the rule). The last point NY reads its high flux face from V[1], the face it shares with point 1 across the seam, so the rule never reads V[NY+1] and is flux-conservative for any V: the sum of the result along y telescopes to zero. WRF's halo makes V[NY+1] = V[1], so this is WRF's result. NY >= 6: below that the regions overlap (at NY = 6 the interior region folds empty).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_adv5_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_adv5_y_periodic) — status `active`
- convergence: [`wrf_advection_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_advection_xy_periodic) — status `active`
- simulation: [`wrf_advection_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_advection_xy_periodic) — status `active`

#### Convergence — case [`wrf_advection_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_advection_xy_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_advection_xy_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_advection_xy_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 2.788e-03 | — | 5.394e-03 | — |
| 16 | 9.387e-05 | 4.89 | 1.867e-04 | 4.85 |
| 32 | 2.988e-06 | 4.97 | 5.950e-06 | 4.97 |
| 64 | 9.380e-08 | 4.99 | 1.876e-07 | 4.99 |

Expected order: **5** (± 0.3).

![Convergence of wrf_advection_xy_periodic (log-log)](/plots/convergence/wrf_advection_xy_periodic.png)

### `wrf_diff_lev`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:any</code> <code>axes:x,y,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_lev.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_lev.esm)

**Rewrites** \(\frac{\partial f}{\partial\mathit{lev}}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\mathit{rdnw}_{k} \left(f_{i, j, k + 1} - f_{i, j, k}\right)\right]^{\{f\}}_{i \in x, j \in y, k \in \mathit{lev}}$$</div>

The WRF-ARW derivative with respect to eta of an interface field onto the layers: matches partial(f, lev) for f [x, y, lev_nodes] and lowers it to rdnw[k] (f[k+1] - f[k]) on layer k, shape [x, y, lev] (rdnw = 1/dnw, the consumer's free name, negative). It is the rdnw(k)*(dpn(i,k+1)-dpn(i,k)) of horizontal_pressure_gradient's non-hydrostatic term, with dpn the pressure interpolated to the interfaces by wrf_interp_lev, and the vertical part of the acoustic step's divergence. Both ends of every layer are interfaces, so no boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_diff_lev`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_lev) — status `active`

### `wrf_diff_lev_nodes`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:wall</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 3</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_lev_nodes.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_lev_nodes.esm)

**Rewrites** \(\frac{\partial f}{\partial\mathit{lev}}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\mathit{rdn}_{k} \left(f_{i, j, k} - f_{i, j, k - 1}\right)\right]^{\{f\}}_{i \in x, j \in y, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [2, \mathit{NLEV}] \\ \left[\sum2 \mathit{rdnw}_{1} \left(f_{i, j, 1} - \operatorname{wrf\_ground\_extrap}(f_{\mathrm{1}} = f_{i, j, 1}, f_{\mathrm{2}} = f_{i, j, 2}, f_{\mathrm{3}} = f_{i, j, 3})\right)\right]^{\{f\}}_{i \in x, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum2 \mathit{rdnw}_{\mathit{NLEV}} \left(0 - f_{i, j, \mathit{NLEV}}\right)\right]^{\{f\}}_{i \in x, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW derivative with respect to eta of a layer field onto the interfaces: matches partial(f, lev) for f [x, y, lev] and lowers it to rdn[k] (f[k] - f[k-1]) on the interior interfaces k = 2..NLEV (rdn = 1/(eta_u(k) - eta_u(k-1)), the consumer's free name over lev_nodes, negative), shape [x, y, lev_nodes]. It is the vertical pressure gradient of the w equation (module_big_step_utilities_em.F pg_buoy_w: rdn(k)*(p(i,k,j) - p(i,k-1,j))). The two ends take the boundary values wrf_interp_lev puts there: at the model top (k = NLEV+1) the field is 0 (a perturbation pressure without top_lid) and the derivative is the half-layer difference 2 rdnw[NLEV] (0 - f[NLEV]), which is pg_buoy_w's k = kde row; at the ground (k = 1) the field is extrapolated with wrf_ground_extrap (grid.esm), cf1 f[1] + cf2 f[2] + cf3 f[3], and the derivative is 2 rdnw[1] (f[1] - that value). WRF applies no w tendency at the ground, so that end is a closure for completeness. rdnw [lev] and cf1-cf3 are the consumer's free names.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_diff_lev_nodes`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_lev_nodes) — status `active`

### `wrf_diff_lev_nodes_u`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:wall</code> <code>axes:x_stag,y,lev_nodes</code> <code>stencil width 3</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_lev_nodes_u.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_lev_nodes_u.esm)

**Rewrites** \(\frac{\partial f}{\partial\mathit{lev}}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x_stag, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\mathit{rdn}_{k} \left(f_{i, j, k} - f_{i, j, k - 1}\right)\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, j \in y, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [2, \mathit{NLEV}] \\ \left[\sum2 \mathit{rdnw}_{1} \left(f_{i, j, 1} - \operatorname{wrf\_ground\_extrap}(f_{\mathrm{1}} = f_{i, j, 1}, f_{\mathrm{2}} = f_{i, j, 2}, f_{\mathrm{3}} = f_{i, j, 3})\right)\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, j \in y, 1 \le k \le 1} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, 1] \\ \left[\sum2 \mathit{rdnw}_{\mathit{NLEV}} \left(0 - f_{i, j, \mathit{NLEV}}\right)\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, j \in y, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW derivative with respect to eta of a layer field on the u points onto the interfaces: matches partial(f, lev) for f [x_stag, y, lev] and lowers it to rdn[k] (f[k] - f[k-1]) on the interior interfaces k = 2..NLEV (rdn, the consumer's free name over lev_nodes, negative), shape [x_stag, y, lev_nodes]. The u-point overload of wrf_diff_lev_nodes, with the same closures at the two ends: 2 rdnw[NLEV] (0 - f[NLEV]) at the model top and 2 rdnw[1] (f[1] - wrf_ground_extrap) at the ground. The interior is the gradient in WRF's vertical diffusion of u (module_big_step_utilities_em.F vertical_diffusion_u: rdn(k+1)*(field(i,k+1,j)-field(i,k,j)) for the flux through interface k+1); that routine sets its own end fluxes (a frozen lowest layer and an undiffused top layer), so a consumer of the ends there overrides them.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_lev_nodes_u`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_lev_nodes_u) — status `active`

### `wrf_diff_lev_nodes_v`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:wall</code> <code>axes:x,y_stag,lev_nodes</code> <code>stencil width 3</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_lev_nodes_v.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_lev_nodes_v.esm)

**Rewrites** \(\frac{\partial f}{\partial\mathit{lev}}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\mathit{rdn}_{k} \left(f_{i, j, k} - f_{i, j, k - 1}\right)\right]^{\{f\}}_{i \in x, j \in y_{\mathrm{stag}}, 2 \le k \le \mathit{NLEV}} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [2, \mathit{NLEV}] \\ \left[\sum2 \mathit{rdnw}_{1} \left(f_{i, j, 1} - \operatorname{wrf\_ground\_extrap}(f_{\mathrm{1}} = f_{i, j, 1}, f_{\mathrm{2}} = f_{i, j, 2}, f_{\mathrm{3}} = f_{i, j, 3})\right)\right]^{\{f\}}_{i \in x, j \in y_{\mathrm{stag}}, 1 \le k \le 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, 1] \\ \left[\sum2 \mathit{rdnw}_{\mathit{NLEV}} \left(0 - f_{i, j, \mathit{NLEV}}\right)\right]^{\{f\}}_{i \in x, j \in y_{\mathrm{stag}}, \mathit{NLEV} + 1 \le k \le \mathit{NLEV} + 1} &amp; [1, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [\mathit{NLEV} + 1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW derivative with respect to eta of a layer field on the v points onto the interfaces: matches partial(f, lev) for f [x, y_stag, lev] and lowers it to rdn[k] (f[k] - f[k-1]) on the interior interfaces k = 2..NLEV (rdn, the consumer's free name over lev_nodes, negative), shape [x, y_stag, lev_nodes]. The v-point overload of wrf_diff_lev_nodes, with the same closures at the two ends: 2 rdnw[NLEV] (0 - f[NLEV]) at the model top and 2 rdnw[1] (f[1] - wrf_ground_extrap) at the ground. The interior is the gradient in WRF's vertical diffusion of v (module_big_step_utilities_em.F vertical_diffusion_v: rdn(k+1)*(field(i,k+1,j)-field(i,k,j)) for the flux through interface k+1); that routine sets its own end fluxes (a frozen lowest layer and an undiffused top layer), so a consumer of the ends there overrides them.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_lev_nodes_v`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_lev_nodes_v) — status `active`

### `wrf_diff_lev_u`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:any</code> <code>axes:x_stag,y,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_lev_u.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_lev_u.esm)

**Rewrites** \(\frac{\partial f}{\partial\mathit{lev}}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x_stag, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\mathit{rdnw}_{k} \left(f_{i, j, k + 1} - f_{i, j, k}\right)\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, j \in y, k \in \mathit{lev}}$$</div>

The WRF-ARW derivative with respect to eta of an interface field on the u points onto the layers: matches partial(f, lev) for f [x_stag, y, lev_nodes] and lowers it to rdnw[k] (f[k+1] - f[k]) on layer k, shape [x_stag, y, lev] (rdnw = 1/dnw, the consumer's free name, negative). The u-point overload of wrf_diff_lev. It is the outer derivative of WRF's vertical diffusion of u (module_big_step_utilities_em.F vertical_diffusion_u: rdnw(k)*(vflux(i,k)-vflux(i,k-1)), with vflux(k) the flux through the top of layer k, i.e. interface k+1 here). Both ends of every layer are interfaces, so no boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_lev_u`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_lev_u) — status `active`

### `wrf_diff_lev_v`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:any</code> <code>axes:x,y_stag,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_lev_v.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_lev_v.esm)

**Rewrites** \(\frac{\partial f}{\partial\mathit{lev}}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y_stag, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\mathit{rdnw}_{k} \left(f_{i, j, k + 1} - f_{i, j, k}\right)\right]^{\{f\}}_{i \in x, j \in y_{\mathrm{stag}}, k \in \mathit{lev}}$$</div>

The WRF-ARW derivative with respect to eta of an interface field on the v points onto the layers: matches partial(f, lev) for f [x, y_stag, lev_nodes] and lowers it to rdnw[k] (f[k+1] - f[k]) on layer k, shape [x, y_stag, lev] (rdnw = 1/dnw, the consumer's free name, negative). The v-point overload of wrf_diff_lev. It is the outer derivative of WRF's vertical diffusion of v (module_big_step_utilities_em.F vertical_diffusion_v: rdnw(k)*(vflux(i,k)-vflux(i,k-1)), with vflux(k) the flux through the top of layer k, i.e. interface k+1 here). Both ends of every layer are interfaces, so no boundary condition is involved.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_lev_v`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_lev_v) — status `active`

### `wrf_diff_x_2d_open`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:open</code> <code>axes:x_stag,y</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_x_2d_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_x_2d_open.esm)

**Rewrites** \(\frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_two\_point\_diff}(f_{\mathrm{hi}} = f_{i, j}, f_{\mathrm{lo}} = f_{i - 1, j}, r = \mathit{rdx})\right]_{2 \le i \le \mathit{NX}, j \in y} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y} &amp; [1, 1] \times [1, \mathit{NY}] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along x of a horizontal (column) field on the cells onto the x faces: matches partial(f, x) for f [x, y] and lowers it to rdx (f[i] - f[i-1]) on face i of x_stag (the face between cells i-1 and i), shape [x_stag, y]. The 2-D counterpart of wrf_diff_x_open. Use: the terrain slope in WRF's kinematic lower boundary condition on w, w(i,1,j) = msftx 0.5 rdx [ (ht(i+1)-ht(i)) u_g(i+1) + (ht(i)-ht(i-1)) u_g(i) ] + msfty 0.5 rdy [ ... v_g ... ] (module_small_step_em.F advance_w and module_bc_em.F set_w_surface, u_g the cf1-cf3 extrapolation of u to the ground), which is wrf_avg_x(partial(ht, x) * u_g) + wrf_avg_y(partial(ht, y) * v_g) with the map factors. OPEN or specified boundaries: 0 on the edge faces 1 and NX+1. WRF reads the terrain height one point beyond the edge cell from a halo that start_em fills by copying the edge cell (set_physical_bc2d(ht, 'r'), zero gradient), and set_w_surface clamps the neighbour index to the edge cell on a non-periodic axis, so the difference across an edge face is exactly 0 in both. Import either this rule or wrf_diff_x_2d_periodic for a model, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_diff_x_2d_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_x_2d_open) — status `active`

### `wrf_diff_x_2d_periodic`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:periodic</code> <code>axes:x_stag,y</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_x_2d_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_x_2d_periodic.esm)

**Rewrites** \(\frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_two\_point\_diff}(f_{\mathrm{hi}} = f_{i, j}, f_{\mathrm{lo}} = f_{i - 1, j}, r = \mathit{rdx})\right]_{2 \le i \le \mathit{NX}, j \in y} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \\ \left[\sum\limits\operatorname{wrf\_two\_point\_diff}(f_{\mathrm{hi}} = f_{1, j}, f_{\mathrm{lo}} = f_{\mathit{NX}, j}, r = \mathit{rdx})\right]_{1 \le i \le 1, j \in y} &amp; [1, 1] \times [1, \mathit{NY}] \\ \left[\sum\limits\operatorname{wrf\_two\_point\_diff}(f_{\mathrm{hi}} = f_{1, j}, f_{\mathrm{lo}} = f_{\mathit{NX}, j}, r = \mathit{rdx})\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along x of a horizontal (column) field on the cells onto the x faces: matches partial(f, x) for f [x, y] and lowers it to rdx (f[i] - f[i-1]) on face i of x_stag (the face between cells i-1 and i), shape [x_stag, y]. The 2-D counterpart of wrf_diff_x_periodic. Use: the terrain slope in WRF's kinematic lower boundary condition on w, w(i,1,j) = msftx 0.5 rdx [ (ht(i+1)-ht(i)) u_g(i+1) + (ht(i)-ht(i-1)) u_g(i) ] + msfty 0.5 rdy [ ... v_g ... ] (module_small_step_em.F advance_w and module_bc_em.F set_w_surface, u_g the cf1-cf3 extrapolation of u to the ground), which is wrf_avg_x(partial(ht, x) * u_g) + wrf_avg_y(partial(ht, y) * v_g) with the map factors. PERIODIC: the edge faces 1 and NX+1 (the same face) difference cells 1 and NX, as WRF's halo makes them. Import either this rule or wrf_diff_x_2d_open for a model, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_diff_x_2d_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_x_2d_periodic) — status `active`

### `wrf_diff_x_open`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:open</code> <code>axes:x_stag,y,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_x_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_x_open.esm)

**Rewrites** \(\frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\mathit{rdx} \left(f_{i, j, k} - f_{i - 1, j, k}\right)\right]_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along x of a mass-point field onto the x faces: matches partial(f, x) for f [x, y, lev] and lowers it to rdx (f[i] - f[i-1]) on face i of x_stag (the face between cells i-1 and i), shape [x_stag, y, lev]. This is every horizontal difference of WRF's large-step pressure gradient (module_big_step_utilities_em.F horizontal_pressure_gradient: p, pb, the layer-mean geopotential and php, each differenced across the face and multiplied by a face-averaged coefficient, see wrf_avg_x_open) and of the acoustic step's (module_small_step_em.F advance_uv). OPEN or specified boundaries: 0 on the edge faces 1 and NX+1, where WRF applies no pressure gradient (horizontal_pressure_gradient starts at its+1 and stops at ite-1 on an open, specified or nested edge; the normal velocity there evolves by the boundary condition). Import either this rule or wrf_diff_x_periodic for a model, not both: they match the same derivative at the same priority, so with both imported the first declared would apply silently.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_diff_x_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_x_open) — status `active`

### `wrf_diff_x_periodic`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:periodic</code> <code>axes:x_stag,y,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_x_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_x_periodic.esm)

**Rewrites** \(\frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\mathit{rdx} \left(f_{i, j, k} - f_{i - 1, j, k}\right)\right]_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits\mathit{rdx} \left(f_{1, j, k} - f_{\mathit{NX}, j, k}\right)\right]_{1 \le i \le 1, j \in y, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits\mathit{rdx} \left(f_{1, j, k} - f_{\mathit{NX}, j, k}\right)\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along x of a mass-point field onto the x faces: matches partial(f, x) for f [x, y, lev] and lowers it to rdx (f[i] - f[i-1]) on face i of x_stag (the face between cells i-1 and i), shape [x_stag, y, lev]. This is every horizontal difference of WRF's large-step pressure gradient (module_big_step_utilities_em.F horizontal_pressure_gradient: p, pb, the layer-mean geopotential and php, each differenced across the face and multiplied by a face-averaged coefficient, see wrf_avg_x_periodic) and of the acoustic step's (module_small_step_em.F advance_uv). PERIODIC (periodic_x): the edge faces 1 and NX+1 are the same face, rdx (f[1] - f[NX]). Import either this rule or wrf_diff_x_open for a model, not both: they match the same derivative at the same priority, so with both imported the first declared would apply silently.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_diff_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_x_periodic) — status `active`

### `wrf_diff_x_v_open`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:open</code> <code>axes:x_stag,y_stag,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_x_v_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_x_v_open.esm)

**Rewrites** \(\frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i - 1, j, k}, \mathit{rd} = \mathit{rdx})\right]_{2 \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along x of a field on the v points onto the corners of the horizontal grid (the v faces along x, x_stag x y_stag): matches partial(f, x) for f [x, y_stag, lev] and lowers it to rdx (f[i] - f[i-1]) on face i (the face between points i-1 and i), shape [x_stag, y_stag, lev]. It is the cross-derivative of v in WRF's horizontal diffusion of v (horizontal_diffusion 'v': field(i,k,j)-field(i-1,k,j) times the four-cell mean of (c1 mu + c2) and K at the corner); WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). OPEN or specified boundaries: 0 on the edge faces 1 and NX+1, which only feed the edge points WRF does not diffuse there (horizontal_diffusion starts at ids+1 and stops one short of the last point on an open, specified or nested edge; see wrf_interior_x). Import either this rule or its periodic twin for a model, not both: they match the same derivative at the same priority. The interior faces apply the two-point difference wrf_flux_div (stencils/).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_x_v_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_x_v_open) — status `active`

### `wrf_diff_x_v_periodic`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:periodic</code> <code>axes:x_stag,y_stag,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_x_v_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_x_v_periodic.esm)

**Rewrites** \(\frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i - 1, j, k}, \mathit{rd} = \mathit{rdx})\right]_{2 \le i \le \mathit{NX}, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i + \left(\mathit{NX} - 1\right), j, k}, \mathit{rd} = \mathit{rdx})\right]_{1 \le i \le 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [1, 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i - \mathit{NX}, j, k}, F_{\mathrm{lo}} = f_{i - 1, j, k}, \mathit{rd} = \mathit{rdx})\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y_{\mathrm{stag}}, k \in \mathit{lev}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along x of a field on the v points onto the corners of the horizontal grid (the v faces along x, x_stag x y_stag): matches partial(f, x) for f [x, y_stag, lev] and lowers it to rdx (f[i] - f[i-1]) on face i (the face between points i-1 and i), shape [x_stag, y_stag, lev]. It is the cross-derivative of v in WRF's horizontal diffusion of v (horizontal_diffusion 'v': field(i,k,j)-field(i-1,k,j) times the four-cell mean of (c1 mu + c2) and K at the corner); WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). PERIODIC (periodic_x): the edge faces 1 and NX+1 are the same face, rdx (f[1] - f[NX]). Import either this rule or its open twin for a model, not both: they match the same derivative at the same priority. Every face applies the two-point difference wrf_flux_div (stencils/); the seam faces bind the wrapped neighbour by offset from the loop index, f[i + NX - 1] at face 1 and f[i - NX] at face NX+1, so the formula is written once.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_x_v_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_x_v_periodic) — status `active`
- convergence: [`wrf_diffusion_v_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_v_x_periodic) — status `active`
- simulation: [`wrf_diffusion_v_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_diffusion_v_x_periodic) — status `active`

#### Convergence — case [`wrf_diffusion_v_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_v_x_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_diffusion_v_x_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_diffusion_v_x_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 5.178e-02 | — | 4.784e-02 | — |
| 16 | 1.269e-02 | 2.03 | 1.244e-02 | 1.94 |
| 32 | 3.156e-03 | 2.01 | 3.141e-03 | 1.99 |
| 64 | 7.880e-04 | 2.00 | 7.871e-04 | 2.00 |

Expected order: **2** (± 0.2).

![Convergence of wrf_diffusion_v_x_periodic (log-log)](/plots/convergence/wrf_diffusion_v_x_periodic.png)

### `wrf_diff_x_w_open`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:open</code> <code>axes:x_stag,y,lev_nodes</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_x_w_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_x_w_open.esm)

**Rewrites** \(\frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i - 1, j, k}, \mathit{rd} = \mathit{rdx})\right]_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev\_nodes}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along x of a field on the w points (mass columns at the interfaces) onto the x faces at the interfaces: matches partial(f, x) for f [x, y, lev_nodes] and lowers it to rdx (f[i] - f[i-1]) on face i (the face between points i-1 and i), shape [x_stag, y, lev_nodes]. It is the horizontal diffusion of w (horizontal_diffusion 'w': field(i,k,j)-field(i-1,k,j) on the x faces, likewise along y, times the face mean of (c1f mu + c2f) and of K at the interface); WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). OPEN or specified boundaries: 0 on the edge faces 1 and NX+1, which only feed the edge points WRF does not diffuse there (horizontal_diffusion starts at ids+1 and stops one short of the last point on an open, specified or nested edge; see wrf_interior_x). Import either this rule or its periodic twin for a model, not both: they match the same derivative at the same priority. The interior faces apply the two-point difference wrf_flux_div (stencils/).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_x_w_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_x_w_open) — status `active`

### `wrf_diff_x_w_periodic`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:periodic</code> <code>axes:x_stag,y,lev_nodes</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_x_w_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_x_w_periodic.esm)

**Rewrites** \(\frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i - 1, j, k}, \mathit{rd} = \mathit{rdx})\right]_{2 \le i \le \mathit{NX}, j \in y, k \in \mathit{lev\_nodes}} &amp; [2, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i + \left(\mathit{NX} - 1\right), j, k}, \mathit{rd} = \mathit{rdx})\right]_{1 \le i \le 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i - \mathit{NX}, j, k}, F_{\mathrm{lo}} = f_{i - 1, j, k}, \mathit{rd} = \mathit{rdx})\right]_{\mathit{NX} + 1 \le i \le \mathit{NX} + 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX} + 1, \mathit{NX} + 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along x of a field on the w points (mass columns at the interfaces) onto the x faces at the interfaces: matches partial(f, x) for f [x, y, lev_nodes] and lowers it to rdx (f[i] - f[i-1]) on face i (the face between points i-1 and i), shape [x_stag, y, lev_nodes]. It is the horizontal diffusion of w (horizontal_diffusion 'w': field(i,k,j)-field(i-1,k,j) on the x faces, likewise along y, times the face mean of (c1f mu + c2f) and of K at the interface); WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). PERIODIC (periodic_x): the edge faces 1 and NX+1 are the same face, rdx (f[1] - f[NX]). Import either this rule or its open twin for a model, not both: they match the same derivative at the same priority. Every face applies the two-point difference wrf_flux_div (stencils/); the seam faces bind the wrapped neighbour by offset from the loop index, f[i + NX - 1] at face 1 and f[i - NX] at face NX+1, so the formula is written once.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_x_w_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_x_w_periodic) — status `active`
- convergence: [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic) — status `active`
- simulation: [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_diffusion_w_xy_periodic) — status `active`

#### Convergence — case [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_diffusion_w_xy_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 5.178e-02 | — | 9.568e-02 | — |
| 16 | 1.269e-02 | 2.03 | 2.489e-02 | 1.94 |
| 32 | 3.156e-03 | 2.01 | 6.282e-03 | 1.99 |
| 64 | 7.880e-04 | 2.00 | 1.574e-03 | 2.00 |

Expected order: **2** (± 0.2).

![Convergence of wrf_diffusion_w_xy_periodic (log-log)](/plots/convergence/wrf_diffusion_w_xy_periodic.png)

### `wrf_diff_y_2d_open`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:open</code> <code>axes:x,y_stag</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_y_2d_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_y_2d_open.esm)

**Rewrites** \(\frac{\partial f}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_two\_point\_diff}(f_{\mathrm{hi}} = f_{i, j}, f_{\mathrm{lo}} = f_{i, j - 1}, r = \mathit{rdy})\right]_{i \in x, 2 \le j \le \mathit{NY}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \\ \left[\sum0\right]^{\{f\}}_{i \in x, 1 \le j \le 1} &amp; [1, \mathit{NX}] \times [1, 1] \\ \left[\sum0\right]^{\{f\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along y of a horizontal (column) field on the cells onto the y faces: matches partial(f, y) for f [x, y] and lowers it to rdy (f[j] - f[j-1]) on face j of y_stag (the face between cells j-1 and j), shape [x, y_stag]. The 2-D counterpart of wrf_diff_y_open. Use: the terrain slope in WRF's kinematic lower boundary condition on w, w(i,1,j) = msftx 0.5 rdx [ (ht(i+1)-ht(i)) u_g(i+1) + (ht(i)-ht(i-1)) u_g(i) ] + msfty 0.5 rdy [ ... v_g ... ] (module_small_step_em.F advance_w and module_bc_em.F set_w_surface, u_g the cf1-cf3 extrapolation of u to the ground), which is wrf_avg_x(partial(ht, x) * u_g) + wrf_avg_y(partial(ht, y) * v_g) with the map factors. OPEN or specified boundaries: 0 on the edge faces 1 and NY+1. WRF reads the terrain height one point beyond the edge cell from a halo that start_em fills by copying the edge cell (set_physical_bc2d(ht, 'r'), zero gradient), and set_w_surface clamps the neighbour index to the edge cell on a non-periodic axis, so the difference across an edge face is exactly 0 in both. Import either this rule or wrf_diff_y_2d_periodic for a model, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_diff_y_2d_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_y_2d_open) — status `active`

### `wrf_diff_y_2d_periodic`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:periodic</code> <code>axes:x,y_stag</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_y_2d_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_y_2d_periodic.esm)

**Rewrites** \(\frac{\partial f}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_two\_point\_diff}(f_{\mathrm{hi}} = f_{i, j}, f_{\mathrm{lo}} = f_{i, j - 1}, r = \mathit{rdy})\right]_{i \in x, 2 \le j \le \mathit{NY}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \\ \left[\sum\limits\operatorname{wrf\_two\_point\_diff}(f_{\mathrm{hi}} = f_{i, 1}, f_{\mathrm{lo}} = f_{i, \mathit{NY}}, r = \mathit{rdy})\right]_{i \in x, 1 \le j \le 1} &amp; [1, \mathit{NX}] \times [1, 1] \\ \left[\sum\limits\operatorname{wrf\_two\_point\_diff}(f_{\mathrm{hi}} = f_{i, 1}, f_{\mathrm{lo}} = f_{i, \mathit{NY}}, r = \mathit{rdy})\right]_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along y of a horizontal (column) field on the cells onto the y faces: matches partial(f, y) for f [x, y] and lowers it to rdy (f[j] - f[j-1]) on face j of y_stag (the face between cells j-1 and j), shape [x, y_stag]. The 2-D counterpart of wrf_diff_y_periodic. Use: the terrain slope in WRF's kinematic lower boundary condition on w, w(i,1,j) = msftx 0.5 rdx [ (ht(i+1)-ht(i)) u_g(i+1) + (ht(i)-ht(i-1)) u_g(i) ] + msfty 0.5 rdy [ ... v_g ... ] (module_small_step_em.F advance_w and module_bc_em.F set_w_surface, u_g the cf1-cf3 extrapolation of u to the ground), which is wrf_avg_x(partial(ht, x) * u_g) + wrf_avg_y(partial(ht, y) * v_g) with the map factors. PERIODIC: the edge faces 1 and NY+1 (the same face) difference cells 1 and NY, as WRF's halo makes them. Import either this rule or wrf_diff_y_2d_open for a model, not both.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_diff_y_2d_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_y_2d_periodic) — status `active`

### `wrf_diff_y_open`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:open</code> <code>axes:x,y_stag,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_y_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_y_open.esm)

**Rewrites** \(\frac{\partial f}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\mathit{rdy} \left(f_{i, j, k} - f_{i, j - 1, k}\right)\right]_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along y of a mass-point field onto the y faces: matches partial(f, y) for f [x, y, lev] and lowers it to rdy (f[j] - f[j-1]) on face j of y_stag (the face between cells j-1 and j), shape [x, y_stag, lev]. This is every horizontal difference of WRF's large-step pressure gradient (module_big_step_utilities_em.F horizontal_pressure_gradient: p, pb, the layer-mean geopotential and php, each differenced across the face and multiplied by a face-averaged coefficient, see wrf_avg_y_open) and of the acoustic step's (module_small_step_em.F advance_uv). OPEN or specified boundaries: 0 on the edge faces 1 and NY+1, where WRF applies no pressure gradient (horizontal_pressure_gradient starts at its+1 and stops at ite-1 on an open, specified or nested edge; the normal velocity there evolves by the boundary condition). Import either this rule or wrf_diff_y_periodic for a model, not both: they match the same derivative at the same priority, so with both imported the first declared would apply silently.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_diff_y_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_y_open) — status `active`

### `wrf_diff_y_periodic`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:periodic</code> <code>axes:x,y_stag,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_y_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_y_periodic.esm)

**Rewrites** \(\frac{\partial f}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\mathit{rdy} \left(f_{i, j, k} - f_{i, j - 1, k}\right)\right]_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits\mathit{rdy} \left(f_{i, 1, k} - f_{i, \mathit{NY}, k}\right)\right]_{i \in x, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits\mathit{rdy} \left(f_{i, 1, k} - f_{i, \mathit{NY}, k}\right)\right]_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along y of a mass-point field onto the y faces: matches partial(f, y) for f [x, y, lev] and lowers it to rdy (f[j] - f[j-1]) on face j of y_stag (the face between cells j-1 and j), shape [x, y_stag, lev]. This is every horizontal difference of WRF's large-step pressure gradient (module_big_step_utilities_em.F horizontal_pressure_gradient: p, pb, the layer-mean geopotential and php, each differenced across the face and multiplied by a face-averaged coefficient, see wrf_avg_y_periodic) and of the acoustic step's (module_small_step_em.F advance_uv). PERIODIC (periodic_y): the edge faces 1 and NY+1 are the same face, rdy (f[1] - f[NY]). Import either this rule or wrf_diff_y_open for a model, not both: they match the same derivative at the same priority, so with both imported the first declared would apply silently.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_diff_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_y_periodic) — status `active`

### `wrf_diff_y_u_open`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:open</code> <code>axes:x_stag,y_stag,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_y_u_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_y_u_open.esm)

**Rewrites** \(\frac{\partial f}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x_stag, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i, j - 1, k}, \mathit{rd} = \mathit{rdy})\right]_{i \in x_{\mathrm{stag}}, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum0\right]^{\{f\}}_{i \in x_{\mathrm{stag}}, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along y of a field on the u points onto the corners of the horizontal grid (the u faces along y, x_stag x y_stag): matches partial(f, y) for f [x_stag, y, lev] and lowers it to rdy (f[j] - f[j-1]) on face j (the face between points j-1 and j), shape [x_stag, y_stag, lev]. It is the cross-derivative of u in WRF's horizontal diffusion of u (horizontal_diffusion 'u': field(i,k,j)-field(i,k,j-1) times the four-cell mean of (c1 mu + c2) and K at the corner); WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). OPEN or specified boundaries: 0 on the edge faces 1 and NY+1, which only feed the edge points WRF does not diffuse there (horizontal_diffusion starts at ids+1 and stops one short of the last point on an open, specified or nested edge; see wrf_interior_y). Import either this rule or its periodic twin for a model, not both: they match the same derivative at the same priority. The interior faces apply the two-point difference wrf_flux_div (stencils/).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_y_u_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_y_u_open) — status `active`
- ast: [`wrf_diffusion_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diffusion_open) — status `active`

### `wrf_diff_y_u_periodic`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:periodic</code> <code>axes:x_stag,y_stag,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_y_u_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_y_u_periodic.esm)

**Rewrites** \(\frac{\partial f}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x_stag, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i, j - 1, k}, \mathit{rd} = \mathit{rdy})\right]_{i \in x_{\mathrm{stag}}, 2 \le j \le \mathit{NY}, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [2, \mathit{NY}] \times [1, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i, j + \left(\mathit{NY} - 1\right), k}, \mathit{rd} = \mathit{rdy})\right]_{i \in x_{\mathrm{stag}}, 1 \le j \le 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [1, 1] \times [1, \mathit{NLEV}] \\ \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j - \mathit{NY}, k}, F_{\mathrm{lo}} = f_{i, j - 1, k}, \mathit{rd} = \mathit{rdy})\right]_{i \in x_{\mathrm{stag}}, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev}} &amp; [1, \mathit{NX} + 1] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV}] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along y of a field on the u points onto the corners of the horizontal grid (the u faces along y, x_stag x y_stag): matches partial(f, y) for f [x_stag, y, lev] and lowers it to rdy (f[j] - f[j-1]) on face j (the face between points j-1 and j), shape [x_stag, y_stag, lev]. It is the cross-derivative of u in WRF's horizontal diffusion of u (horizontal_diffusion 'u': field(i,k,j)-field(i,k,j-1) times the four-cell mean of (c1 mu + c2) and K at the corner); WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). PERIODIC (periodic_y): the edge faces 1 and NY+1 are the same face, rdy (f[1] - f[NY]). Import either this rule or its open twin for a model, not both: they match the same derivative at the same priority. Every face applies the two-point difference wrf_flux_div (stencils/); the seam faces bind the wrapped neighbour by offset from the loop index, f[j + NY - 1] at face 1 and f[j - NY] at face NY+1, so the formula is written once.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_y_u_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_y_u_periodic) — status `active`
- ast: [`wrf_diffusion_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diffusion_periodic) — status `active`
- convergence: [`wrf_diffusion_u_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_u_y_periodic) — status `active`
- simulation: [`wrf_diffusion_u_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_diffusion_u_y_periodic) — status `active`

#### Convergence — case [`wrf_diffusion_u_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_u_y_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_diffusion_u_y_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_diffusion_u_y_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 5.178e-02 | — | 4.784e-02 | — |
| 16 | 1.269e-02 | 2.03 | 1.244e-02 | 1.94 |
| 32 | 3.156e-03 | 2.01 | 3.141e-03 | 1.99 |
| 64 | 7.880e-04 | 2.00 | 7.871e-04 | 2.00 |

Expected order: **2** (± 0.2).

![Convergence of wrf_diffusion_u_y_periodic (log-log)](/plots/convergence/wrf_diffusion_u_y_periodic.png)

### `wrf_diff_y_w_open`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:open</code> <code>axes:x,y_stag,lev_nodes</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_y_w_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_y_w_open.esm)

**Rewrites** \(\frac{\partial f}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i, j - 1, k}, \mathit{rd} = \mathit{rdy})\right]_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum0\right]^{\{f\}}_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along y of a field on the w points (mass columns at the interfaces) onto the y faces at the interfaces: matches partial(f, y) for f [x, y, lev_nodes] and lowers it to rdy (f[j] - f[j-1]) on face j (the face between points j-1 and j), shape [x, y_stag, lev_nodes]. It is the horizontal diffusion of w (horizontal_diffusion 'w': field(i,k,j)-field(i-1,k,j) on the x faces, likewise along y, times the face mean of (c1f mu + c2f) and of K at the interface); WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). OPEN or specified boundaries: 0 on the edge faces 1 and NY+1, which only feed the edge points WRF does not diffuse there (horizontal_diffusion starts at ids+1 and stops one short of the last point on an open, specified or nested edge; see wrf_interior_y). Import either this rule or its periodic twin for a model, not both: they match the same derivative at the same priority. The interior faces apply the two-point difference wrf_flux_div (stencils/).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_y_w_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_y_w_open) — status `active`

### `wrf_diff_y_w_periodic`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:periodic</code> <code>axes:x,y_stag,lev_nodes</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_diff_y_w_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_diff_y_w_periodic.esm)

**Rewrites** \(\frac{\partial f}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["f"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i, j - 1, k}, \mathit{rd} = \mathit{rdy})\right]_{i \in x, 2 \le j \le \mathit{NY}, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [2, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j, k}, F_{\mathrm{lo}} = f_{i, j + \left(\mathit{NY} - 1\right), k}, \mathit{rd} = \mathit{rdy})\right]_{i \in x, 1 \le j \le 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\limits\operatorname{wrf\_flux\_div}(F_{\mathrm{hi}} = f_{i, j - \mathit{NY}, k}, F_{\mathrm{lo}} = f_{i, j - 1, k}, \mathit{rd} = \mathit{rdy})\right]_{i \in x, \mathit{NY} + 1 \le j \le \mathit{NY} + 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY} + 1, \mathit{NY} + 1] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

The WRF-ARW C-grid two-point derivative along y of a field on the w points (mass columns at the interfaces) onto the y faces at the interfaces: matches partial(f, y) for f [x, y, lev_nodes] and lowers it to rdy (f[j] - f[j-1]) on face j (the face between points j-1 and j), shape [x, y_stag, lev_nodes]. It is the horizontal diffusion of w (horizontal_diffusion 'w': field(i,k,j)-field(i-1,k,j) on the x faces, likewise along y, times the face mean of (c1f mu + c2f) and of K at the interface); WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). PERIODIC (periodic_y): the edge faces 1 and NY+1 are the same face, rdy (f[1] - f[NY]). Import either this rule or its open twin for a model, not both: they match the same derivative at the same priority. Every face applies the two-point difference wrf_flux_div (stencils/); the seam faces bind the wrapped neighbour by offset from the loop index, f[j + NY - 1] at face 1 and f[j - NY] at face NY+1, so the formula is written once.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_diff_y_w_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_diff_y_w_periodic) — status `active`
- convergence: [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic) — status `active`
- simulation: [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_diffusion_w_xy_periodic) — status `active`

#### Convergence — case [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_diffusion_w_xy_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 5.178e-02 | — | 9.568e-02 | — |
| 16 | 1.269e-02 | 2.03 | 2.489e-02 | 1.94 |
| 32 | 3.156e-03 | 2.01 | 6.282e-03 | 1.99 |
| 64 | 7.880e-04 | 2.00 | 1.574e-03 | 2.00 |

Expected order: **2** (± 0.2).

![Convergence of wrf_diffusion_w_xy_periodic (log-log)](/plots/convergence/wrf_diffusion_w_xy_periodic.png)

### `wrf_div_x`

<p class="rule-meta"><code>op:divergence</code> <code>order:2</code> <code>bc:any</code> <code>axes:x,y,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_div_x.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_div_x.esm)

**Rewrites** \(\frac{\partial U}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["U"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>U</code> is a bare field shaped <code>[x_stag, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits\mathit{rdx} \left(U_{i + 1, j, k} - U_{i, j, k}\right)\right]_{i \in x, j \in y, k \in \mathit{lev}}$$</div>

The WRF-ARW C-grid flux divergence along x: matches partial(U, x) for a face field U [x_stag, y, lev] (a mass flux such as ru = mu u/m_y) and lowers it to rdx (U[i+1] - U[i]) at the mass points [x, y, lev]. Every cell has both of its faces, so no boundary condition is involved. This is the divergence of calc_ww_cp (module_big_step_utilities_em.F) and of the acoustic step's mass and theta updates (module_small_step_em.F advance_mu_t: rdx*(ru(i+1)-ru(i)) + rdy*(rv(j+1)-rv(j))), and the x part of the flux-form advection at second order. A consuming component multiplies by the mass-point map factor.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_div_x`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_div_x) — status `active`

### `wrf_div_x_2d`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:any</code> <code>axes:x,y</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_div_x_2d.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_div_x_2d.esm)

**Rewrites** \(\frac{\partial U}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["U"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>U</code> is a bare field shaped <code>[x_stag, y]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits\left(U_{i + 1, j} - U_{i, j}\right) \mathit{rdx}\right]_{i \in x, j \in y}$$</div>

The WRF-ARW C-grid difference along x of a horizontal (column) field on the x faces onto the cells: matches partial(U, x) for U [x_stag, y] and lowers it to rdx (U[i+1] - U[i]) at the mass points, shape [x, y]. Every cell has both of its faces, so no boundary condition is involved. Use: the gradients of the map factors in WRF's curvature term (module_big_step_utilities_em.F curvature, vxgm: (msfvx(i,j+1)-msfvx(i,j))*rdy and (msfuy(i+1,j)-msfuy(i,j))*rdx). The 2-D counterpart of wrf_div_x.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_div_x_2d`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_div_x_2d) — status `active`

### `wrf_div_x_v`

<p class="rule-meta"><code>op:divergence</code> <code>order:2</code> <code>bc:any</code> <code>axes:x,y_stag,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_div_x_v.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_div_x_v.esm)

**Rewrites** \(\frac{\partial U}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["U"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>U</code> is a bare field shaped <code>[x_stag, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits\mathit{rdx} \left(U_{i + 1, j, k} - U_{i, j, k}\right)\right]_{i \in x, j \in y_{\mathrm{stag}}, k \in \mathit{lev}}$$</div>

The WRF-ARW C-grid flux divergence along x of a flux on the corners (x_stag x y_stag) onto the v points: matches partial(U, x) for U [x_stag, y_stag, lev] and lowers it to rdx (U[i+1] - U[i]), shape [x, y_stag, lev]. Every point has both of its faces, so no boundary condition is involved. It is the outer derivative of the cross term of v's horizontal diffusion (horizontal_diffusion 'v': mrdx*(mkrdxp*(...) - mkrdxm*(...)), the corner fluxes at i+1 and i); WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). A consuming component multiplies by the map factors of the point.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_div_x_v`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_div_x_v) — status `active`
- convergence: [`wrf_diffusion_v_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_v_x_periodic) — status `active`
- simulation: [`wrf_diffusion_v_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_diffusion_v_x_periodic) — status `active`

#### Convergence — case [`wrf_diffusion_v_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_v_x_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_diffusion_v_x_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_diffusion_v_x_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 5.178e-02 | — | 4.784e-02 | — |
| 16 | 1.269e-02 | 2.03 | 1.244e-02 | 1.94 |
| 32 | 3.156e-03 | 2.01 | 3.141e-03 | 1.99 |
| 64 | 7.880e-04 | 2.00 | 7.871e-04 | 2.00 |

Expected order: **2** (± 0.2).

![Convergence of wrf_diffusion_v_x_periodic (log-log)](/plots/convergence/wrf_diffusion_v_x_periodic.png)

### `wrf_div_x_w`

<p class="rule-meta"><code>op:divergence</code> <code>order:2</code> <code>bc:any</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_div_x_w.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_div_x_w.esm)

**Rewrites** \(\frac{\partial U}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["U"], "wrt": "x"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>U</code> is a bare field shaped <code>[x_stag, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits\mathit{rdx} \left(U_{i + 1, j, k} - U_{i, j, k}\right)\right]_{i \in x, j \in y, k \in \mathit{lev\_nodes}}$$</div>

The WRF-ARW C-grid flux divergence along x of a flux on the x faces at the interfaces onto the w points (mass columns at the interfaces): matches partial(U, x) for U [x_stag, y, lev_nodes] and lowers it to rdx (U[i+1] - U[i]), shape [x, y, lev_nodes]. Every point has both of its faces, so no boundary condition is involved. It is the outer derivative of w's horizontal diffusion along x; WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). A consuming component multiplies by the map factors of the point.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_div_x_w`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_div_x_w) — status `active`
- convergence: [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic) — status `active`
- simulation: [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_diffusion_w_xy_periodic) — status `active`

#### Convergence — case [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_diffusion_w_xy_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 5.178e-02 | — | 9.568e-02 | — |
| 16 | 1.269e-02 | 2.03 | 2.489e-02 | 1.94 |
| 32 | 3.156e-03 | 2.01 | 6.282e-03 | 1.99 |
| 64 | 7.880e-04 | 2.00 | 1.574e-03 | 2.00 |

Expected order: **2** (± 0.2).

![Convergence of wrf_diffusion_w_xy_periodic (log-log)](/plots/convergence/wrf_diffusion_w_xy_periodic.png)

### `wrf_div_y`

<p class="rule-meta"><code>op:divergence</code> <code>order:2</code> <code>bc:any</code> <code>axes:x,y,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_div_y.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_div_y.esm)

**Rewrites** \(\frac{\partial U}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["U"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>U</code> is a bare field shaped <code>[x, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits\mathit{rdy} \left(U_{i, j + 1, k} - U_{i, j, k}\right)\right]_{i \in x, j \in y, k \in \mathit{lev}}$$</div>

The WRF-ARW C-grid flux divergence along y: matches partial(U, y) for a face field U [x, y_stag, lev] (a mass flux such as ru = mu u/m_y) and lowers it to rdy (U[j+1] - U[j]) at the mass points [x, y, lev]. Every cell has both of its faces, so no boundary condition is involved. This is the divergence of calc_ww_cp (module_big_step_utilities_em.F) and of the acoustic step's mass and theta updates (module_small_step_em.F advance_mu_t: rdx*(ru(i+1)-ru(i)) + rdy*(rv(j+1)-rv(j))), and the y part of the flux-form advection at second order. A consuming component multiplies by the mass-point map factor.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_div_y`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_div_y) — status `active`

### `wrf_div_y_2d`

<p class="rule-meta"><code>op:gradient</code> <code>order:2</code> <code>bc:any</code> <code>axes:x,y</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_div_y_2d.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_div_y_2d.esm)

**Rewrites** \(\frac{\partial U}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["U"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>U</code> is a bare field shaped <code>[x, y_stag]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits\left(U_{i, j + 1} - U_{i, j}\right) \mathit{rdy}\right]_{i \in x, j \in y}$$</div>

The WRF-ARW C-grid difference along y of a horizontal (column) field on the y faces onto the cells: matches partial(U, y) for U [x, y_stag] and lowers it to rdy (U[j+1] - U[j]) at the mass points, shape [x, y]. Every cell has both of its faces, so no boundary condition is involved. Use: the gradients of the map factors in WRF's curvature term (module_big_step_utilities_em.F curvature, vxgm: (msfvx(i,j+1)-msfvx(i,j))*rdy and (msfuy(i+1,j)-msfuy(i,j))*rdx). The 2-D counterpart of wrf_div_y.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_div_y_2d`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_div_y_2d) — status `active`

### `wrf_div_y_u`

<p class="rule-meta"><code>op:divergence</code> <code>order:2</code> <code>bc:any</code> <code>axes:x_stag,y,lev</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_div_y_u.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_div_y_u.esm)

**Rewrites** \(\frac{\partial U}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["U"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>U</code> is a bare field shaped <code>[x_stag, y_stag, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits\mathit{rdy} \left(U_{i, j + 1, k} - U_{i, j, k}\right)\right]_{i \in x_{\mathrm{stag}}, j \in y, k \in \mathit{lev}}$$</div>

The WRF-ARW C-grid flux divergence along y of a flux on the corners (x_stag x y_stag) onto the u points: matches partial(U, y) for U [x_stag, y_stag, lev] and lowers it to rdy (U[j+1] - U[j]), shape [x_stag, y, lev]. Every point has both of its faces, so no boundary condition is involved. It is the outer derivative of the cross term of u's horizontal diffusion (horizontal_diffusion 'u': mrdy*(mkrdyp*(...) - mkrdym*(...)), the corner fluxes at j+1 and j); WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). A consuming component multiplies by the map factors of the point.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_div_y_u`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_div_y_u) — status `active`
- convergence: [`wrf_diffusion_u_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_u_y_periodic) — status `active`
- simulation: [`wrf_diffusion_u_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_diffusion_u_y_periodic) — status `active`

#### Convergence — case [`wrf_diffusion_u_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_u_y_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_diffusion_u_y_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_diffusion_u_y_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 5.178e-02 | — | 4.784e-02 | — |
| 16 | 1.269e-02 | 2.03 | 1.244e-02 | 1.94 |
| 32 | 3.156e-03 | 2.01 | 3.141e-03 | 1.99 |
| 64 | 7.880e-04 | 2.00 | 7.871e-04 | 2.00 |

Expected order: **2** (± 0.2).

![Convergence of wrf_diffusion_u_y_periodic (log-log)](/plots/convergence/wrf_diffusion_u_y_periodic.png)

### `wrf_div_y_w`

<p class="rule-meta"><code>op:divergence</code> <code>order:2</code> <code>bc:any</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 2</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_div_y_w.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_div_y_w.esm)

**Rewrites** \(\frac{\partial U}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "partial", "args": ["U"], "wrt": "y"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>U</code> is a bare field shaped <code>[x, y_stag, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum\limits\mathit{rdy} \left(U_{i, j + 1, k} - U_{i, j, k}\right)\right]_{i \in x, j \in y, k \in \mathit{lev\_nodes}}$$</div>

The WRF-ARW C-grid flux divergence along y of a flux on the y faces at the interfaces onto the w points (mass columns at the interfaces): matches partial(U, y) for U [x, y_stag, lev_nodes] and lowers it to rdy (U[j+1] - U[j]), shape [x, y, lev_nodes]. Every point has both of its faces, so no boundary condition is involved. It is the outer derivative of w's horizontal diffusion along y; WRF's constant-K diffusion on eta surfaces (diff_opt 1, module_big_step_utilities_em.F horizontal_diffusion: the tendency of a field is m m [ d/dx( K (c1 mu + c2) (m/m) df/dx ) + d/dy( ... ) ] with every coefficient taken at the point of the flux). A consuming component multiplies by the map factors of the point.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection) and section 4.2 (explicit spatial diffusion). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)

**Conformance fixtures**

- ast: [`wrf_div_y_w`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_div_y_w) — status `active`
- convergence: [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic) — status `active`
- simulation: [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_diffusion_w_xy_periodic) — status `active`

#### Convergence — case [`wrf_diffusion_w_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_diffusion_w_xy_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_diffusion_w_xy_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 5.178e-02 | — | 9.568e-02 | — |
| 16 | 1.269e-02 | 2.03 | 2.489e-02 | 1.94 |
| 32 | 3.156e-03 | 2.01 | 6.282e-03 | 1.99 |
| 64 | 7.880e-04 | 2.00 | 1.574e-03 | 2.00 |

Expected order: **2** (± 0.2).

![Convergence of wrf_diffusion_w_xy_periodic (log-log)](/plots/convergence/wrf_diffusion_w_xy_periodic.png)

### `wrf_integral_lev_nodes_cumulative_from_bottom`

<p class="rule-meta"><code>op:integral</code> <code>order:1</code> <code>bc:any</code> <code>axes:x,y,lev_nodes</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_integral_lev_nodes_cumulative_from_bottom.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_integral_lev_nodes_cumulative_from_bottom.esm)

**Rewrites** \(\operatorname{integral}(f; \mathrm{lower} = z_{\mathrm{sfc}}, \mathrm{upper} = \mathit{lev\_nodes}, \mathrm{var} = \mathit{lev})\) at priority 10 — match pattern:

```json
{"op": "integral", "args": ["f"], "lower": "z_sfc", "upper": "lev_nodes", "var": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum_{\substack{m \in \mathit{lev} \\ m &lt; k}} f_{i, j, m} \mathit{dnw}_{m}\right]^{\{f\}}_{i \in x, j \in y, k \in \mathit{lev\_nodes}}$$</div>

Cumulative integral in eta from the ground to each interface on the WRF-ARW grid: matches integral(f, var: lev, lower: z_sfc, upper: lev_nodes) for f [x, y, lev] and lowers it to F[k] = sum over the layers m < k of f[m] dnw[m] on the interfaces k of lev_nodes, shape [x, y, lev_nodes] (F[1] = 0 at the ground, F[NLEV+1] the whole column). dnw [lev] is the consumer's layer thickness in eta (negative). It is the bottom-up sweep of calc_ww_cp, ww(k) = ww(k-1) - dnw(k-1)*(c1h(k-1) dmdt + divv(k-1)/dnw(k-1)), which unrolls to ww = -integral(c1h dmdt + m_x div, lev, z_sfc, lev_nodes): a prefix sum of the ORIGINAL layer values, so no recurrence is needed. AT THE LID the result at node NLEV+1 is the whole-column integral. WRF instead sets ww(kte) = 0 outright; the two agree analytically (the column sum of c1h dnw is -1, so the dmdt term cancels the column divergence), but this rule's value carries the roundoff of the sum. A consumer that needs ww to be exactly zero at the lid sets that node itself.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_integral_lev_nodes_cumulative_from_bottom`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_integral_lev_nodes_cumulative_from_bottom) — status `active`

### `wrf_integral_lev_whole`

<p class="rule-meta"><code>op:integral</code> <code>order:1</code> <code>bc:any</code> <code>axes:x,y</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_integral_lev_whole.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_integral_lev_whole.esm)

**Rewrites** \(\operatorname{integral}(f; \mathrm{lower} = z_{\mathrm{sfc}}, \mathrm{upper} = z_{\mathrm{top}}, \mathrm{var} = \mathit{lev})\) at priority 10 — match pattern:

```json
{"op": "integral", "args": ["f"], "lower": "z_sfc", "upper": "z_top", "var": "lev"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[x, y, lev]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum_{m \in \mathit{lev}} f_{i, j, m} \mathit{dnw}_{m}\right]^{\{f\}}_{i \in x, j \in y}$$</div>

Whole-column integral in eta on the WRF-ARW grid: matches integral(f, var: lev, lower: z_sfc, upper: z_top) for f [x, y, lev] and lowers it to the sum over the layers of f[m] dnw[m], shape [x, y], with dnw [lev] = eta_w(m+1) - eta_w(m) the consumer's layer thickness in eta (negative: eta falls from 1 at the ground to 0 at the top, so this is the integral from the ground up). It is WRF's dmdt = sum dnw*divv of calc_ww_cp and advance_mu_t. z_sfc and z_top are the ground names of the column bounds (as in grids/column_nonuniform_1d).

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_integral_lev_whole`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_integral_lev_whole) — status `active`

### `wrf_vgrad6_x_open`

<p class="rule-meta"><code>op:advection</code> <code>order:6</code> <code>bc:open</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_vgrad6_x_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_vgrad6_x_open.esm)

**Rewrites** \(V \frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "*", "args": ["V", {"op": "partial", "args": ["f"], "wrt": "x"}]}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y, lev_nodes]</code>; <code>f</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_vgrad6\_x}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{4 \le i \le \mathit{NX} - 3, j \in y, k \in \mathit{lev\_nodes}} &amp; [4, \mathit{NX} - 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad4\_x}(V = V, f = f, i = i, j = j, k = k)\right]^{\{V, f\}}_{3 \le i \le 3, j \in y, k \in \mathit{lev\_nodes}} &amp; [3, 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad4\_x}(V = V, f = f, i = i, j = j, k = k)\right]^{\{V, f\}}_{\mathit{NX} - 2 \le i \le \mathit{NX} - 2, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX} - 2, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad2\_x}(V = V, f = f, i = i, j = j, k = k)\right]^{\{V, f\}}_{2 \le i \le 2, j \in y, k \in \mathit{lev\_nodes}} &amp; [2, 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad2\_x}(V = V, f = f, i = i, j = j, k = k)\right]^{\{V, f\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ 0 &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ 0 &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW advective-form transport of an interface field along x, the horizontal part of the geopotential equation (module_big_step_utilities_em.F rhs_ph, h_sca_adv_order 5 or 6): matches V * partial(f, x) for f [x, y, lev_nodes] (the geopotential phb + ph) and V [x_stag, y, lev_nodes] (the mass-weighted velocity on the x faces at the interfaces, (c1f mu + c2f) u m_u, which the consumer builds with wrf_mid_lev) and lowers it, at the points of f, to the stencil wrf_vgrad6_x: rdx (V[i] + V[i+1])/2 times the centred sixth-order difference (1/60)(45 (f[i+1] - f[i-1]) - 9 (f[i+2] - f[i-2]) + (f[i+3] - f[i-3])), shape [x, y, lev_nodes]. WRF's 0.25*rdx*(U(+1) + U(0)) with U = (c1f mu + c2f)(u(k) + u(k-1)) m_u is this mean of V, since WRF's U carries twice the interface velocity. Every interface is computed; the consumer keeps the ground interface (k = 1) fixed, where WRF applies no geopotential tendency, and divides by the map factor of the point, as WRF's 1/msfty. OPEN boundaries (open_xs/open_xe): WRF lowers the order next to the edge, fourth order (wrf_vgrad4_x: (1/12)(8 (f[i+1] - f[i-1]) - (f[i+2] - f[i-2])) with the same mean V) at points 3 and NX-2, and at points 2 and NX-1 the second-order form (wrf_vgrad2_x: (rdx/2) (V[i+1] (f[i+1] - f[i]) + V[i] (f[i] - f[i-1]))), the mean of the two face products rather than the mean V times a centred difference. At the edge points 1 and NX the rule returns 0: WRF replaces the advection there by an outflow radiation condition on the perturbation geopotential with a differently interpolated speed (rhs_ph's last four blocks), which the consuming component writes. A specified or nested boundary degrades the same way except that WRF's 4th-order row is gated on open_xs/open_xe alone, which leaves points 3 and NX-2 with no x transport; wrf_vgrad6_x_specified reproduces that.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_geopotential_rotation_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_geopotential_rotation_open) — status `active`
- ast: [`wrf_vgrad6_x_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_vgrad6_x_open) — status `active`

### `wrf_vgrad6_x_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:6</code> <code>bc:periodic</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_vgrad6_x_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_vgrad6_x_periodic.esm)

**Rewrites** \(V \frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "*", "args": ["V", {"op": "partial", "args": ["f"], "wrt": "x"}]}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y, lev_nodes]</code>; <code>f</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_vgrad6\_x}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{4 \le i \le \mathit{NX} - 3, j \in y, k \in \mathit{lev\_nodes}} &amp; [4, \mathit{NX} - 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_x}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = \mathit{NX} - 1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{1 \le i \le 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_x}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = \mathit{NX} - 2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{2 \le i \le 2, j \in y, k \in \mathit{lev\_nodes}} &amp; [2, 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_x}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = \mathit{NX} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{3 \le i \le 3, j \in y, k \in \mathit{lev\_nodes}} &amp; [3, 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_x}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{\mathit{NX} - 2 \le i \le \mathit{NX} - 2, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX} - 2, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_x}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2 - \mathit{NX}, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_x}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1 - \mathit{NX}, o_{\mathrm{p2}} = 2 - \mathit{NX}, o_{\mathrm{p3}} = 3 - \mathit{NX}, o_{\mathrm{vhi}} = 1 - \mathit{NX})\right]^{\{V, f\}}_{\mathit{NX} \le i \le \mathit{NX}, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW advective-form transport of an interface field along x, the horizontal part of the geopotential equation (module_big_step_utilities_em.F rhs_ph, h_sca_adv_order 5 or 6): matches V * partial(f, x) for f [x, y, lev_nodes] (the geopotential phb + ph) and V [x_stag, y, lev_nodes] (the mass-weighted velocity on the x faces at the interfaces, (c1f mu + c2f) u m_u, which the consumer builds with wrf_mid_lev) and lowers it, at the points of f, to the stencil wrf_vgrad6_x: rdx (V[i] + V[i+1])/2 times the centred sixth-order difference (1/60)(45 (f[i+1] - f[i-1]) - 9 (f[i+2] - f[i-2]) + (f[i+3] - f[i-3])), shape [x, y, lev_nodes]. WRF's 0.25*rdx*(U(+1) + U(0)) with U = (c1f mu + c2f)(u(k) + u(k-1)) m_u is this mean of V, since WRF's U carries twice the interface velocity. Every interface is computed; the consumer keeps the ground interface (k = 1) fixed, where WRF applies no geopotential tendency, and divides by the map factor of the point, as WRF's 1/msfty. PERIODIC (periodic_x): WRF's halo makes the sixth-order stencil apply at every point; here every point applies wrf_vgrad6_x, and the points within three of an end bind their neighbours wrapped (f[i + NX] = f[i]). At i = NX the high face is wrapped too (V[NX+1] is read as V[1]), so, as grids/wrf_arw_c/grid.esm promises of its periodic rules, the duplicate face NX+1 is never read.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_geopotential_rotation_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_geopotential_rotation_periodic) — status `active`
- ast: [`wrf_vgrad6_x_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_vgrad6_x_periodic) — status `active`
- convergence: [`wrf_vgrad6_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_vgrad6_xy_periodic) — status `active`
- simulation: [`wrf_vgrad6_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_vgrad6_xy_periodic) — status `active`

#### Convergence — case [`wrf_vgrad6_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_vgrad6_xy_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_vgrad6_xy_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_vgrad6_xy_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 9.190e-04 | — | 1.832e-03 | — |
| 16 | 1.571e-05 | 5.87 | 3.121e-05 | 5.88 |
| 32 | 2.511e-07 | 5.97 | 5.021e-07 | 5.96 |
| 64 | 3.945e-09 | 5.99 | 7.887e-09 | 5.99 |

Expected order: **6** (± 0.3).

![Convergence of wrf_vgrad6_xy_periodic (log-log)](/plots/convergence/wrf_vgrad6_xy_periodic.png)

### `wrf_vgrad6_x_specified`

<p class="rule-meta"><code>op:advection</code> <code>order:6</code> <code>bc:specified</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_vgrad6_x_specified.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_vgrad6_x_specified.esm)

**Rewrites** \(V \frac{\partial f}{\partial x}\) at priority 10 — match pattern:

```json
{"op": "*", "args": ["V", {"op": "partial", "args": ["f"], "wrt": "x"}]}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x_stag, y, lev_nodes]</code>; <code>f</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_vgrad6\_x}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{4 \le i \le \mathit{NX} - 3, j \in y, k \in \mathit{lev\_nodes}} &amp; [4, \mathit{NX} - 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ 0 &amp; [3, 3] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ 0 &amp; [\mathit{NX} - 2, \mathit{NX} - 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad2\_x}(V = V, f = f, i = i, j = j, k = k)\right]^{\{V, f\}}_{2 \le i \le 2, j \in y, k \in \mathit{lev\_nodes}} &amp; [2, 2] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad2\_x}(V = V, f = f, i = i, j = j, k = k)\right]^{\{V, f\}}_{\mathit{NX} - 1 \le i \le \mathit{NX} - 1, j \in y, k \in \mathit{lev\_nodes}} &amp; [\mathit{NX} - 1, \mathit{NX} - 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ 0 &amp; [1, 1] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \\ 0 &amp; [\mathit{NX}, \mathit{NX}] \times [1, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW advective-form transport of an interface field along x under SPECIFIED (or nested) lateral boundaries (module_big_step_utilities_em.F rhs_ph, h_sca_adv_order 5 or 6): wrf_vgrad6_x_open, except at the points 3 and NX-2, where this rule returns 0. rhs_ph degrades the order next to the edge the same way for every non-periodic boundary EXCEPT at those two points: its sixth-order x loop starts at ids+3 and ends at ide-4 for open_xs/open_xe or specified, and its second-order row at ids+1 / ide-2 is gated on open_xs/open_xe or specified, but its fourth-order row at ids+2 / ide-3 is gated on open_xs/open_xe ALONE. On a specified boundary no branch writes those two columns, so the geopotential there gets no x transport at all (rows of every j, the corner rows included). This is almost certainly an omission in WRF (its comment over that row says 'for open and specified conditions'); the rule reproduces it on purpose, to match WRF. A consumer that wants the scheme WRF evidently intended should import wrf_vgrad6_x_open, which is exactly that scheme under a specified boundary. The y direction (wrf_vgrad6_y_open) has the specified gate on all three rows and needs no variant. Elsewhere identical to wrf_vgrad6_x_open: sixth order on 4..NX-3, second order (wrf_vgrad2_x) at 2 and NX-1, 0 at the edge points 1 and NX, where the consumer writes the specified boundary.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_vgrad6_x_specified`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_vgrad6_x_specified) — status `active`

### `wrf_vgrad6_y_open`

<p class="rule-meta"><code>op:advection</code> <code>order:6</code> <code>bc:open</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_vgrad6_y_open.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_vgrad6_y_open.esm)

**Rewrites** \(V \frac{\partial f}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "*", "args": ["V", {"op": "partial", "args": ["f"], "wrt": "y"}]}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y_stag, lev_nodes]</code>; <code>f</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_vgrad6\_y}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{i \in x, 4 \le j \le \mathit{NY} - 3, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 3] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad4\_y}(V = V, f = f, i = i, j = j, k = k)\right]^{\{V, f\}}_{i \in x, 3 \le j \le 3, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [3, 3] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad4\_y}(V = V, f = f, i = i, j = j, k = k)\right]^{\{V, f\}}_{i \in x, \mathit{NY} - 2 \le j \le \mathit{NY} - 2, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 2, \mathit{NY} - 2] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad2\_y}(V = V, f = f, i = i, j = j, k = k)\right]^{\{V, f\}}_{i \in x, 2 \le j \le 2, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [2, 2] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad2\_y}(V = V, f = f, i = i, j = j, k = k)\right]^{\{V, f\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV} + 1] \\ 0 &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV} + 1] \\ 0 &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW advective-form transport of an interface field along y, the horizontal part of the geopotential equation (module_big_step_utilities_em.F rhs_ph, h_sca_adv_order 5 or 6): matches V * partial(f, y) for f [x, y, lev_nodes] (the geopotential phb + ph) and V [x, y_stag, lev_nodes] (the mass-weighted velocity on the y faces at the interfaces, (c1f mu + c2f) v m_v, which the consumer builds with wrf_mid_lev) and lowers it, at the points of f, to the stencil wrf_vgrad6_y: rdy (V[j] + V[j+1])/2 times the centred sixth-order difference (1/60)(45 (f[j+1] - f[j-1]) - 9 (f[j+2] - f[j-2]) + (f[j+3] - f[j-3])), shape [x, y, lev_nodes]. WRF's 0.25*rdy*(V(+1) + V(0)) with V = (c1f mu + c2f)(v(k) + v(k-1)) m_v is this mean of V, since WRF's V carries twice the interface velocity. Every interface is computed; the consumer keeps the ground interface (k = 1) fixed, where WRF applies no geopotential tendency, and divides by the map factor of the point, as WRF's 1/msfty. OPEN boundaries (open_ys/open_ye): WRF lowers the order next to the edge, fourth order (wrf_vgrad4_y: (1/12)(8 (f[j+1] - f[j-1]) - (f[j+2] - f[j-2])) with the same mean V) at points 3 and NY-2, and at points 2 and NY-1 the second-order form (wrf_vgrad2_y: (rdy/2) (V[j+1] (f[j+1] - f[j]) + V[j] (f[j] - f[j-1]))), the mean of the two face products rather than the mean V times a centred difference. At the edge points 1 and NY the rule returns 0: WRF replaces the advection there by an outflow radiation condition on the perturbation geopotential with a differently interpolated speed (rhs_ph's last four blocks), which the consuming component writes. A specified or nested boundary degrades the same way, but WRF's 4th-order row there is gated on open_ys/open_ye alone; a separate variant when needed.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_vgrad6_y_open`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_vgrad6_y_open) — status `active`

### `wrf_vgrad6_y_periodic`

<p class="rule-meta"><code>op:advection</code> <code>order:6</code> <code>bc:periodic</code> <code>axes:x,y,lev_nodes</code> <code>stencil width 7</code> <code>priority 10</code></p>

Source: [`grids/wrf_arw_c/rules/wrf_vgrad6_y_periodic.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/wrf_arw_c/rules/wrf_vgrad6_y_periodic.esm)

**Rewrites** \(V \frac{\partial f}{\partial y}\) at priority 10 — match pattern:

```json
{"op": "*", "args": ["V", {"op": "partial", "args": ["f"], "wrt": "y"}]}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>V</code> is a bare field shaped <code>[x, y_stag, lev_nodes]</code>; <code>f</code> is a bare field shaped <code>[x, y, lev_nodes]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Discretization** — one `makearray` tiling the output axes; boundary conditions live in the face regions of this same rule (esm-spec §9.6.8; later regions overwrite earlier, §4.3.2). Imported stencils appear as template applications `name<param=value, ...>`, defined in the Stencils section of this page:

<div class="math-block">$$\left[\begin{array}{l|l} \left[\sum\operatorname{wrf\_vgrad6\_y}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{i \in x, 4 \le j \le \mathit{NY} - 3, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [4, \mathit{NY} - 3] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_y}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = \mathit{NY} - 1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{i \in x, 1 \le j \le 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [1, 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_y}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = \mathit{NY} - 2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{i \in x, 2 \le j \le 2, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [2, 2] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_y}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = \mathit{NY} - 3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{i \in x, 3 \le j \le 3, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [3, 3] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_y}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{i \in x, \mathit{NY} - 2 \le j \le \mathit{NY} - 2, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 2, \mathit{NY} - 2] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_y}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1, o_{\mathrm{p2}} = 2 - \mathit{NY}, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1)\right]^{\{V, f\}}_{i \in x, \mathit{NY} - 1 \le j \le \mathit{NY} - 1, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY} - 1, \mathit{NY} - 1] \times [1, \mathit{NLEV} + 1] \\ \left[\sum\operatorname{wrf\_vgrad6\_y}(V = V, f = f, i = i, j = j, k = k, o_{\mathrm{m1}} = -1, o_{\mathrm{m2}} = -2, o_{\mathrm{m3}} = -3, o_{\mathrm{p1}} = 1 - \mathit{NY}, o_{\mathrm{p2}} = 2 - \mathit{NY}, o_{\mathrm{p3}} = 3 - \mathit{NY}, o_{\mathrm{vhi}} = 1 - \mathit{NY})\right]^{\{V, f\}}_{i \in x, \mathit{NY} \le j \le \mathit{NY}, k \in \mathit{lev\_nodes}} &amp; [1, \mathit{NX}] \times [\mathit{NY}, \mathit{NY}] \times [1, \mathit{NLEV} + 1] \end{array}\right]$$</div>

WRF-ARW advective-form transport of an interface field along y, the horizontal part of the geopotential equation (module_big_step_utilities_em.F rhs_ph, h_sca_adv_order 5 or 6): matches V * partial(f, y) for f [x, y, lev_nodes] (the geopotential phb + ph) and V [x, y_stag, lev_nodes] (the mass-weighted velocity on the y faces at the interfaces, (c1f mu + c2f) v m_v, which the consumer builds with wrf_mid_lev) and lowers it, at the points of f, to the stencil wrf_vgrad6_y: rdy (V[j] + V[j+1])/2 times the centred sixth-order difference (1/60)(45 (f[j+1] - f[j-1]) - 9 (f[j+2] - f[j-2]) + (f[j+3] - f[j-3])), shape [x, y, lev_nodes]. WRF's 0.25*rdy*(V(+1) + V(0)) with V = (c1f mu + c2f)(v(k) + v(k-1)) m_v is this mean of V, since WRF's V carries twice the interface velocity. Every interface is computed; the consumer keeps the ground interface (k = 1) fixed, where WRF applies no geopotential tendency, and divides by the map factor of the point, as WRF's 1/msfty. PERIODIC (periodic_y): WRF's halo makes the sixth-order stencil apply at every point; here every point applies wrf_vgrad6_y, and the points within three of an end bind their neighbours wrapped (f[j + NY] = f[j]). At j = NY the high face is wrapped too (V[NY+1] is read as V[1]), so, as grids/wrf_arw_c/grid.esm promises of its periodic rules, the duplicate face NY+1 is never read.

**References**

- Skamarock, W. C., et al. (2021). A Description of the Advanced Research WRF Model Version 4.3. NCAR Technical Note NCAR/TN-556+STR. Chapter 3 (temporal and spatial discretization, advection). [`doi:10.5065/1dfh-6p97`](https://doi.org/10.5065/1dfh-6p97)
- Wicker, L. J., and W. C. Skamarock (2002). Time-splitting methods for elastic models using forward time schemes. Monthly Weather Review, 130(8), 2088-2097. [`doi:10.1175/1520-0493(2002)130<2088:TSMFEM>2.0.CO;2`](https://doi.org/10.1175/1520-0493%282002%29130%3C2088%3ATSMFEM%3E2.0.CO%3B2)

**Conformance fixtures**

- ast: [`wrf_vgrad6_y_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/wrf_vgrad6_y_periodic) — status `active`
- convergence: [`wrf_vgrad6_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_vgrad6_xy_periodic) — status `active`
- simulation: [`wrf_vgrad6_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/wrf_vgrad6_xy_periodic) — status `active`

#### Convergence — case [`wrf_vgrad6_xy_periodic`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/convergence/wrf_vgrad6_xy_periodic)

Error norms read from the committed golden [`tests/conformance/convergence/wrf_vgrad6_xy_periodic/golden/errors.json`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/tests/conformance/convergence/wrf_vgrad6_xy_periodic/golden/errors.json) (binding: `julia`; nothing recomputed for display).

| n | L2_error | observed order | Linf_error | observed order |
|---|---|---|---|---|
| 8 | 9.190e-04 | — | 1.832e-03 | — |
| 16 | 1.571e-05 | 5.87 | 3.121e-05 | 5.88 |
| 32 | 2.511e-07 | 5.97 | 5.021e-07 | 5.96 |
| 64 | 3.945e-09 | 5.99 | 7.887e-09 | 5.99 |

Expected order: **6** (± 0.3).

![Convergence of wrf_vgrad6_xy_periodic (log-log)](/plots/convergence/wrf_vgrad6_xy_periodic.png)


---
title: "unstructured_cells"
description: "Unstructured mesh of traced cells for the CMEPS mediator budget integrals (stage-2 EqESM cmeps_diag.esm): one index set `cells` (an interval of NCELL traced mesh elements in the dump's local order) plus the optional field axis `fld` (an interval of NFIELD budget fields, declared here so the field-axis integral rule's `where` shape constraint and the body's `from` ranges resolve)."
esd_kind: "grid"
families: ["finite_volume", "mesh"]
ops: ["integral"]
bcs: ["none"]
tags: ["esd:grid", "family:mesh", "ndim:1", "unstructured:cells", "axis:cells", "axis:fld", "esd:stencil", "family:finite_volume", "grid:unstructured_cells", "op:integral", "order:1", "stencil_width:1", "axes:fld", "esd:rule", "bc:none", "axes:none", "spec:9.6.8"]
source: "grids/unstructured_cells/grid.esm"
---

Unstructured mesh of traced cells for the CMEPS mediator budget integrals (stage-2 EqESM cmeps_diag.esm): one index set `cells` (an interval of NCELL traced mesh elements in the dump's local order) plus the optional field axis `fld` (an interval of NFIELD budget fields, declared here so the field-axis integral rule's `where` shape constraint and the body's `from` ranges resolve). The INDEX STRUCTURE is this file: the `cells` and `fld` index sets with their counts as load-time metaparameters. The mesh DATA -- the per-cell area measure and the per-cell coordinates -- is NOT baked in: per the repo's extent convention those are consumer-supplied free names (the same contract by which x0/dx are free on cartesian grids and areaCell/dvEdge on MPAS), resolved in the consuming component's scope at evaluation. The rules of grids/unstructured_cells/rules/ spell the contract: the area measure is the free name `area` (shaped [cells], in the consumer's area units) carried inside the rule bodies like `dz` in grids/column_nonuniform_1d/stencils/integral_lev_total.esm, and the ground integral bound names are `cell_lo`/`cell_hi` (measure-free, esm-spec 4.2, spelling 'the whole traced-cell span'). The CMEPS budget law behind the rules: each med_phases_diag_* budget term is the area integral over the traced cells of the flux times its fraction, budget(f,c) = sum_j area(j) frac_fc(j) flux_fc(j), where the dumps of stage1 (cmeps_diag_*.csv) carry the per-cell factors (area, the phase's fractions, the bundle-field values) and the per-cell contribution columns.

## Metaparameters

| Name | Type | Default | Description |
|---|---|---|---|
| `NCELL` | integer | `24` | Number of traced mesh elements of one dump phase (the traced cells of a cmeps_diag_*.csv step), in the dump's local (per-step selection) order. |
| `NFIELD` | integer | `1` | Number of budget fields of the field-axis form (the fld axis; closed per phase at the cmeps_diag.esm mount). |

All sizes are load-time metaparameters (esm-spec §9.7.6): rebind them at the import edge (or through the loader API) and the same files serve every resolution.

## Consumer-supplied free names

<p class="rule-meta"><code>area</code></p>

These names are supplied by the consuming model's scope at evaluation (the keyed-factor / free-name geometry contract); they are neither metaparameters (load-time integers) nor template parameters (bound per apply site).

## Index sets

| Name | Kind | Size |
|---|---|---|
| `cells` | interval | \(\mathit{NCELL}\) |
| `fld` | interval | \(\mathit{NFIELD}\) |

## Geometry templates

| Template | Parameters | Definition | Description |
|---|---|---|---|
| `mesh_area_total` | — | \(\sum_{j \in \mathit{cells}} \mathit{area}_{j}\) | Total traced-cell area A = sum_j area[j], a SCALAR (a full reduction): the sum of the phase's per-cell area column, useful on its own for checking a dump's traced subset against the grid and as the normalization of any per-area-mean check. area is a free name resolved in the consuming component's scope (the same contract as the rule files of grids/unstructured_cells/rules/). |

## Stencils

Interior-only, match-less templates importing `grid.esm`; the rules below wrap them with boundary-condition face regions into complete rewrite rules.

### `integral_mesh_area_fields_total`

<p class="rule-meta"><code>op:integral</code> <code>order:1</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/unstructured_cells/stencils/integral_mesh_area_fields_total.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/unstructured_cells/stencils/integral_mesh_area_fields_total.esm)

Parameters: `f`

<div class="math-block">$$\left[\sum_{j \in \mathit{cells}} f_{i, j} \mathit{area}_{j}\right]^{\{f\}}_{i \in \mathit{fld}}$$</div>

FIELD-BUNDLE whole-traced-cell area integral on the unstructured mesh grid: the per-field sums F[f] = sum_j f[f,j] area[j] of a [fld, cells] integrand, shaped [fld] (one reduction per field, output_idx [i]). The field-axis sibling of stencils/integral_mesh_area_total.esm: rules/integral_mesh_area_fields wraps it as the whole-domain `integral` lowering for a [fld, cells] integrand. The field axis f rides the faq's own ranges (output_idx [i] with a second range index f, the same axis-riding pattern as conservative_overlap_apply_fields of regridding/conservative_overlap.esm, whose output_idx [f, j] also carries the field axis as a range), so one application integrates every budget field of a phase in a single aggregate. `area` is the consumer's free-name per-cell area observed (grids/unstructured_cells/grid.esm). The CMEPS budget law: budget[f] = sum_j area(j) w[f,j] over the phase's traced cells, with w the per-(budget field, cell) flux x fraction integrand.

**References**

- EqESM stage 2: stage2/cmeps_diag.esm -- the med_phases_diag budget terms as field-axis area integrals over the traced cells of the CMEPS diag dumps.

### `integral_mesh_area_total`

<p class="rule-meta"><code>op:integral</code> <code>order:1</code> <code>stencil width 1</code> <code>interior-only (match-less)</code></p>

Source: [`grids/unstructured_cells/stencils/integral_mesh_area_total.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/unstructured_cells/stencils/integral_mesh_area_total.esm)

Parameters: `f`

<div class="math-block">$$\sum_{j \in \mathit{cells}}^{\{f\}} f_{j} \mathit{area}_{j}$$</div>

Whole-traced-cell area sum of a cell field on the unstructured mesh grid: sum over j in cells of f[j] area[j], a SCALAR (a full reduction, output_idx []). The one definition of the traced-subdomain area integral in the library: rules/integral_mesh_area wraps it as the whole-domain `integral` lowering. Match-less named template. `area` is the consumer's free-name per-cell area observed (grids/unstructured_cells/grid.esm), the same measure contract as `dz` in grids/column_nonuniform_1d/stencils/integral_lev_total.esm. The CMEPS budget terms are exactly this sum over the phase's traced cells of area x fraction x flux (the diag dump's contribution columns are the per-cell area-weighted values, so the law is the integral of the per-cell flux x fraction).

**References**

- EqESM stage 2: stage2/cmeps_diag.esm -- the med_phases_diag budget terms as area integrals over the traced cells of the CMEPS diag dumps.

## Rules

Complete auto-applied rewrite rules on spatial `D`: imported stencil + boundary conditions in one `makearray` (esm-spec §9.6.8). Import a rule and every matching derivative in your model lowers through it.

### `integral_mesh_area`

<p class="rule-meta"><code>op:integral</code> <code>order:1</code> <code>bc:none</code> <code>axes:none</code> <code>stencil width 1</code></p>

Source: [`grids/unstructured_cells/rules/integral_mesh_area.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/unstructured_cells/rules/integral_mesh_area.esm)

**Rewrites** \(\operatorname{integral}(f; \mathrm{lower} = \mathit{cell\_lo}, \mathrm{upper} = \mathit{cell\_hi}, \mathrm{var} = \mathit{cells})\) — match pattern:

```json
{"op": "integral", "args": ["f"], "lower": "cell_lo", "upper": "cell_hi", "var": "cells"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[cells]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\operatorname{integral\_mesh\_area\_total}(f = f)$$</div>

The whole-traced-cell area integral of a cell field on the unstructured mesh grid: lowers integral(f, var: cells, lower: cell_lo, upper: cell_hi) -- the integral over the traced cells, the two ground bound names spelling 'the whole traced-cell span' -- to the per-cell area-weighted sum F = sum_j f[j] area[j], the stencils/integral_mesh_area_total.esm faq with the area measure as the consumer's free-name observed (grids/unstructured_cells/grid.esm). The CMEPS budget law this rule serves: every med_phases_diag_* budget term is the area integral over the phase's traced cells of the flux times its fraction, budget = integral(flux x frac, cells, cell_lo, cell_hi), exactly the sum the stage-1 diag dumps' totals row carries (the totals row n=0 of each step is the traced-subset sum of the per-cell contribution columns, and each contribution column is area x frac x flux at the cell). The bound names carry no numeric weight (esm-spec 4.2 leaves the bounds measure-free); the integrand must be a bare [cells]-shaped reference (esm-spec 9.6.3; where {f: {shape: [cells]}}), so a compound integrand (a flux x fraction product, a sum over the bundle fields that feed one budget field) binds to a declared [cells] observed first. The field-axis sibling rules/integral_mesh_area_fields.esm serves a [fld, cells] integrand with the same bound names. One rule serves every dump phase via import-edge renaming (esm-spec 9.7.7): rename {cells: <phase cell axis>, fld: <phase field axis>} and rebind the area free name and the ground bounds onto the consumer's names, as the cmeps_diag.esm mounts do.

**References**

- EqESM stage 2: stage2/cmeps_diag.esm of github.com/earthsciml/EqESM -- the med_phases_diag budget terms of the CMEPS mediator as area integrals over the traced cells; the stage-1 dumps cmeps_diag_*.csv of the C_JRA_t62_cice_inst_diag run.

**Conformance fixtures**

- ast: [`integral_mesh_area`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/integral_mesh_area) — status `active`
- simulation: [`integral_mesh_area`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/integral_mesh_area) — status `active`
- simulation: [`integral_mesh_area_fields`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/integral_mesh_area_fields) — status `active`

### `integral_mesh_area_fields`

<p class="rule-meta"><code>op:integral</code> <code>order:1</code> <code>bc:none</code> <code>axes:fld</code> <code>stencil width 1</code></p>

Source: [`grids/unstructured_cells/rules/integral_mesh_area_fields.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/unstructured_cells/rules/integral_mesh_area_fields.esm)

**Rewrites** \(\operatorname{integral}(f; \mathrm{lower} = \mathit{cell\_lo}, \mathrm{upper} = \mathit{cell\_hi}, \mathrm{var} = \mathit{cells})\) — match pattern:

```json
{"op": "integral", "args": ["f"], "lower": "cell_lo", "upper": "cell_hi", "var": "cells"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[fld, cells]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\operatorname{integral\_mesh\_area\_fields\_total}(f = f)$$</div>

The FIELD-BUNDLE whole-traced-cell area integral on the unstructured mesh grid: lowers integral(f, var: cells, lower: cell_lo, upper: cell_hi) for a [fld, cells] integrand -- the integral over the traced cells of every budget field at once, the two ground bound names spelling 'the whole traced-cell span' -- to the per-field area-weighted sums F[f] = sum_j f[f,j] area[j], the stencils/integral_mesh_area_fields_total.esm faq with the area measure as the consumer's free-name observed (grids/unstructured_cells/grid.esm). This is the form the CMEPS budget law uses: every med_phases_diag_* budget term is the area integral of the flux times its fraction, and the phase's budget vector is ONE application of this rule to the per-(budget field, cell) integrand w[f,j] (the flux x fraction construction of the phase's law table), so no per-field aggregate sums appear -- the field axis rides the faq's own ranges exactly as conservative_overlap_apply_fields of regridding/conservative_overlap.esm rides its f axis (output_idx [f] with the field axis as a second range). The stage-1 diag dumps' totals rows (n=0 of each step) are the traced-subset sums the rule reproduces, and the per-cell contribution columns are area x frac x flux at the cell. The bound names carry no numeric weight (esm-spec 4.2); the integrand must be a bare [fld, cells]-shaped reference (esm-spec 9.6.3; where {f: {shape: [fld, cells]}}), so a compound integrand binds to a declared [fld, cells] observed first. One rule serves every dump phase via import-edge renaming (esm-spec 9.7.7): rename {cells: <phase cell axis>, fld: <phase field axis>} and rebind the area free name and the ground bounds onto the consumer's names, as the cmeps_diag.esm mounts do. The scalar sibling rules/integral_mesh_area.esm serves a [cells] integrand with the same bound names.

**References**

- EqESM stage 2: stage2/cmeps_diag.esm of github.com/earthsciml/EqESM -- the med_phases_diag budget terms of the CMEPS mediator as field-axis area integrals over the traced cells; the stage-1 dumps cmeps_diag_*.csv of the C_JRA_t62_cice_inst_diag run.

**Conformance fixtures**

- ast: [`integral_mesh_area_fields`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/integral_mesh_area_fields) — status `active`
- simulation: [`integral_mesh_area`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/integral_mesh_area) — status `active`
- simulation: [`integral_mesh_area_fields`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/integral_mesh_area_fields) — status `active`


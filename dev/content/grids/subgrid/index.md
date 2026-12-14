---
title: "subgrid"
description: "Generic child->parent subgrid hierarchy for land-surface aggregation: an interval of N_CHILD children partitioned among N_PARENT parents, exactly the CLM nesting (patches pft in columns col in gridcells grc -- p2c, c2g -- and landunits lun in gridcells -- l2g -- of the subgridAveMod family, plus the c2l/p2l/p2g intermediate levels)."
esd_kind: "grid"
families: ["aggregation", "subgrid"]
ops: ["integral"]
bcs: ["none"]
tags: ["esd:grid", "family:subgrid", "ndim:1", "hierarchy:child-parent", "axis:child", "axis:parent", "esd:rule", "family:aggregation", "grid:subgrid", "op:integral", "order:1", "stencil_width:1", "bc:none", "axes:parent", "spec:9.6.8"]
source: "grids/subgrid/grid.esm"
---

Generic child->parent subgrid hierarchy for land-surface aggregation: an interval of N_CHILD children partitioned among N_PARENT parents, exactly the CLM nesting (patches pft in columns col in gridcells grc -- p2c, c2g -- and landunits lun in gridcells -- l2g -- of the subgridAveMod family, plus the c2l/p2l/p2g intermediate levels). The hierarchy's INDEX STRUCTURE is this file: the index sets `child` and `parent` with their counts as load-time metaparameters. The hierarchy's DATA -- the membership map (the parent of each child, e.g. CLM's col%gridcell) and the child weights (the area fractions CLM's subgrid averaging sums against, e.g. col%wtgcell, patch%wtcol, lun%wtgcell) -- is NOT baked in: per the repo's extent convention those are consumer-supplied free names (the same contract by which x0/dx are free on cartesian grids and areaCell/dvEdge on MPAS), resolved in the consuming component's scope at evaluation. The rules of grids/subgrid/rules/ spell the contract: the membership map is the free name `parent_of_child` (shaped [child], parent index per child), the ground integral bound names `child_lo`/`child_hi` (measure-free, esm-spec 4.2), and any child weight is an ordinary [child]-shaped free name (rebind each at the import edge, esm-spec 9.7.7). One library therefore serves every level of the CLM nesting: import the rule under rename {child: col, parent: grc} for c2g, {child: pft, parent: col} for p2c, {child: lun, parent: grc} for l2g (esm-spec 9.7.7 -- the rename walks the match's `var`, the `where` shape constraint and the body's `from` ranges together), with the consumer's own names rebound onto the membership map and bounds.

## Metaparameters

| Name | Type | Default | Description |
|---|---|---|---|
| `N_CHILD` | integer | `57` | Number of children of the hierarchy (the columns of the 7 pinned gridcells of the stage-2 clm_runoff.esm c2g exemplar, 57 total). |
| `N_PARENT` | integer | `7` | Number of parents (the 7 pinned gridcells 1981/1620/1757/3670/1593/4945/9 of the stage-2 clm_runoff.esm c2g exemplar). |

All sizes are load-time metaparameters (esm-spec §9.7.6): rebind them at the import edge (or through the loader API) and the same files serve every resolution.

## Consumer-supplied free names

<p class="rule-meta"><code>parent_of_child</code></p>

These names are supplied by the consuming model's scope at evaluation (the keyed-factor / free-name geometry contract); they are neither metaparameters (load-time integers) nor template parameters (bound per apply site).

## Index sets

| Name | Kind | Size |
|---|---|---|
| `child` | interval | \(N_{\mathrm{CHILD}}\) |
| `parent` | interval | \(N_{\mathrm{PARENT}}\) |

## Geometry templates

| Template | Parameters | Definition | Description |
|---|---|---|---|
| `subgrid_n_children` | — | \(\left[\sum_{\substack{j \in \mathit{child} \\ \mathit{parent\_of\_child}_{j} = i}} 1\right]_{i \in \mathit{parent}}\) | Per-parent child count N(g) = sum_c [parent_of_child[c] = g], shape [parent]: the pure-hierarchy quantity (how many children each parent aggregates), useful on its own for checking a membership map against the CLM decomposition (e.g. the column counts per gridcell of a CLM land surface) and as the 'unity'-normalized sibling of the subgrid_parent_integral rule's weighted sums. parent_of_child is a free name resolved in the consuming component's scope (the same contract as the rule files of grids/subgrid/rules/). |

## Rules

Complete auto-applied rewrite rules on spatial `D`: imported stencil + boundary conditions in one `makearray` (esm-spec §9.6.8). Import a rule and every matching derivative in your model lowers through it.

### `subgrid_parent_integral`

<p class="rule-meta"><code>op:integral</code> <code>order:1</code> <code>bc:none</code> <code>axes:parent</code> <code>stencil width 1</code></p>

Source: [`grids/subgrid/rules/subgrid_parent_integral.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/subgrid/rules/subgrid_parent_integral.esm)

**Rewrites** \(\operatorname{integral}(f; \mathrm{lower} = \mathit{child\_lo}, \mathrm{upper} = \mathit{child\_hi}, \mathrm{var} = \mathit{child})\) — match pattern:

```json
{"op": "integral", "args": ["f"], "lower": "child_lo", "upper": "child_hi", "var": "child"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[child]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum_{\substack{j \in \mathit{child} \\ \mathit{parent\_of\_child}_{j} = i}} f_{j}\right]^{\{f, \mathit{parent\_of\_child}\}}_{i \in \mathit{parent}}$$</div>

The child->parent subgrid integral of grids/subgrid: lowers integral(f, var: child, lower: child_lo, upper: child_hi) -- the integral over the children of each parent, the two ground bound names spelling 'the whole child span of the parent' -- to the per-parent membership-filtered sum F(g) = sum_{c : parent_of_child[c] = g} f[c], the flat filter-faq form of the CLM subgridAveMod accumulators (c2g_1d, subgridAveMod.F90:761-818: the garr(g) += carr(c)*scale*wtgcell(c) loop over the columns with g = col%gridcell(c); the same loop shape is p2c_1d :180-241 with c = patch%column(p), patch%wtcol, and l2g_1d :900-965 with l = lun%gridcell(l), lun%wtgcell). The measure dW and the CLM scale factors are carried IN the integrand factor (the consumer's [child]-shaped weight and scale observeds, e.g. the c2g weighted flux f*urbanf_scale*wtgcell of the EqESM clm_runoff component), so the TWO scale-type options of subgridAveMod are both this one lowering: the UNITY integral (scale_c2l = 1, set_c2l_scale subgridAveMod.F90:122-124, and the p2c 'unity' :191-196) is the rule as written on an unweighted integrand, and the AREA-weighted integral (the wtgcell measure every accumulator carries, subgridAveMod.F90:799-800/210-214) is the same rule applied to the weighted integrand and -- for the mean, exported = sum_c(scale*wtgcell*flux_c)/sum_c(wtgcell) at :799-810 -- normalized by the rule applied to the weight; the consumer spells that mean as the quotient of two named [parent] variables, each bound to one integral (M = S / W with S = integral(f) and W = integral(w), as the models of problems/subgrid_parent_integral.esm do). The integrand must be a bare [child]-shaped reference (esm-spec 9.6.3; where {f: {shape: [child]}}), so a compound integrand binds to a declared [child] observed first. ONE rule serves every level of the CLM nesting via import-edge renaming (esm-spec 9.7.7): rename {child: col, parent: grc} for c2g, {child: pft, parent: col} for p2c, {child: lun, parent: grc} for l2g -- the rename walks the match's `var`, the where shape constraint and the body's from ranges together -- and rebind the two free-name ground bounds and the membership free name `parent_of_child` onto the consumer's names (col_lo/col_hi and col_grc in the EqESM c2g usage). The bound names carry no numeric weight (esm-spec 4.2 leaves the bounds measure-free). A parent with no children reduces over the empty set (the semiring additive identity), matching the CLM spval/zero-weight exclusion of subgridAveMod.F90:794/856.

**References**

- CESM CTSM components/clm/src/main/subgridAveMod.F90: c2g_1d :761-818 (the accumulator garr(g) += carr(c)*scale_c2l(c)*scale_l2g(l)*col%wtgcell(c), sumwt(g) += col%wtgcell(c), and the normalization garr(g) = garr(g)/sumwt(g) :799-810); p2c_1d :180-241 (patch%wtcol measure); set_c2l_scale :104-165 (the c2l scale types 'unity' :122-124, 'urbanf' :126-160); build_scale_l2g :998-1030 (the l2g scale types).
- EqESM stage 2: stage2/clm_runoff.esm of github.com/earthsciml/EqESM -- the c2g area-weighted mean of the land->river runoff exports, previously lowered by the local rule clm_c2g_column_integral of stage2/clm_runoff_discretization.esm; this rule is the ESD home of that lowering.

**Conformance fixtures**

- ast: [`subgrid_parent_integral`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/subgrid_parent_integral) — status `active`
- simulation: [`subgrid_parent_integral_c2g`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/subgrid_parent_integral_c2g) — status `active`
- simulation: [`subgrid_parent_integral_l2g`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/subgrid_parent_integral_l2g) — status `active`
- simulation: [`subgrid_parent_integral_p2c`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/subgrid_parent_integral_p2c) — status `active`


---
title: "coupling_window"
description: "The TIME-AGGREGATION grid of a coupling window: the discrete export steps of one coupling interval of a coupled-model mediator."
esd_kind: "grid"
families: ["aggregation"]
ops: ["integral"]
bcs: ["none"]
tags: ["esd:grid", "family:aggregation", "grid:coupling_window", "axes:comp,src_cells,step", "esd:rule", "op:integral", "axes:step", "order:1", "stencil_width:1", "bc:none", "spec:9.6.8"]
source: "grids/coupling_window/grid.esm"
---

The TIME-AGGREGATION grid of a coupling window: the discrete export steps of one coupling interval of a coupled-model mediator. Index set step (N_STEP steps of the window, the time axis the integral rules integrate over), src_cells (NSRC source cells of the traced domain, the horizontal axes of the aggregated fields), and comp (N_COMP field components of the bundle, the leading axis that carries a whole equation over the component dimension). The arrangement is the coupling-window accumulation of the CESM CMEPS mediator (med_phases_prep_rof_mod.F90 fldbun_accum :261 and the window mean :332-340: each export field of each source cell accumulates one value per coupling step, and the window average is the measure-weighted sum over the steps divided by the window length T = N_STEP*dt). Metaparameters are closed at the import edge (esm-spec 9.7.6); the free-name contract of the rule on this grid (resolved in the consuming model) is the step interval `dt` (the integral measure, esm-spec 4.2) and the two window bound free names t_lo / t_hi. The bounds are match tokens only: the rule never reads their values, so ANY integral over step whose bounds are named t_lo / t_hi lowers to the FULL-window sum over all N_STEP steps, whatever t_lo / t_hi hold. Partial windows (a sub-span of the steps) are NOT supported on this grid; a consumer needing one must spell its own sum.

## Metaparameters

| Name | Type | Default | Description |
|---|---|---|---|
| `NSRC` | integer | `1` | Number of source cells of the traced domain (the src_cells axis). |
| `N_COMP` | integer | `1` | Number of field components of the aggregated bundle (the leading comp axis). |
| `N_STEP` | integer | `6` | Number of export steps per coupling window (the step axis; the window length is N_STEP*dt). |

All sizes are load-time metaparameters (esm-spec §9.7.6): rebind them at the import edge (or through the loader API) and the same files serve every resolution.

## Index sets

| Name | Kind | Size |
|---|---|---|
| `comp` | interval | \(N_{\mathrm{COMP}}\) |
| `src_cells` | interval | \(\mathit{NSRC}\) |
| `step` | interval | \(N_{\mathrm{STEP}}\) |

## Geometry templates

| Template | Parameters | Definition | Description |
|---|---|---|---|
| `coupling_window_length` | `dt` | \(N_{\mathrm{STEP}} \mathit{dt}\) | The length T = N_STEP*dt of the coupling window in the measure's units: the divisor of the CMEPS window mean (med_phases_prep_rof_mod.F90:332-340, avg6 = F/T with T = n_cpl_steps*dt), a consumer equation built from the window accumulator rule's measure `dt` and this grid's N_STEP. |

## Rules

Complete auto-applied rewrite rules on spatial `D`: imported stencil + boundary conditions in one `makearray` (esm-spec §9.6.8). Import a rule and every matching derivative in your model lowers through it.

### `coupling_window_integral`

<p class="rule-meta"><code>op:integral</code> <code>order:1</code> <code>bc:none</code> <code>axes:step</code> <code>stencil width 1</code> <code>priority 10</code></p>

Source: [`grids/coupling_window/rules/coupling_window_integral.esm`](https://github.com/EarthSciML/earthscidiscretizations/blob/main/grids/coupling_window/rules/coupling_window_integral.esm)

**Rewrites** \(\operatorname{integral}(f; \mathrm{lower} = t_{\mathrm{lo}}, \mathrm{upper} = t_{\mathrm{hi}}, \mathrm{var} = \mathit{step})\) at priority 10 — match pattern:

```json
{"op": "integral", "args": ["f"], "lower": "t_lo", "upper": "t_hi", "var": "step"}
```

<div class="callout callout-scope"><strong>Match scope</strong> (esm-spec §9.6.1 <code>where</code>): fires only when <code>f</code> is a bare field shaped <code>[comp, src_cells, step]</code>. Under import-edge renaming (§9.7.7) the <code>wrt</code> literal and this shape follow the renamed axis together, so the rule can be imported more than once (each instance scoped to its own grid) without a first-declared-wins collision. A consumer differentiating a compound inline expression must bind it to a declared shaped observed first.</div>

**Definition:**

<div class="math-block">$$\left[\sum_{k \in \mathit{step}} f_{c, i, k} \mathit{dt}\right]^{\{f, \mathit{dt}\}}_{c \in \mathit{comp}, i \in \mathit{src\_cells}}$$</div>

Whole-window time integral of a coupling-window field bundle: lowers integral(f, var: step, lower: t_lo, upper: t_hi) with f a [comp, src_cells, step] field to the per-(component, source-cell) measure-weighted sum F[c,i] = sum_k f[c,i,k] * dt over the steps k of the window (shape [comp, src_cells]) -- the flat faq form of the coupling-window accumulator of a coupled-model mediator: the CESM CMEPS fldbun_accum accumulation of the lnd->rof exports (med_phases_prep_rof_mod.F90:261, one export value per coupling step) whose window mean is the sequential sum divided by the window length (the average :332-340: avg6 = F/T with T = n_cpl_steps*dt, a consumer equation, not part of this lowering -- the rule stays the pure measure-weighted sum so the division by T lives where the model spells it). FULL WINDOW ONLY: the bound names t_lo / t_hi are match tokens, never read by the lowering, so any integral over step with bounds named t_lo / t_hi lowers to the sum over ALL N_STEP steps regardless of the values t_lo / t_hi carry. Partial windows (a sub-span of the steps) are NOT supported; a consumer that sets t_lo / t_hi to anything other than the window ends still gets the full-window sum. The step interval `dt` is the integral's measure. The integrand must be a bare [comp, src_cells, step]-shaped reference (esm-spec 9.6.3). Free-name contract (resolved in the consuming model, esm-spec 9.6.8): `dt` (REBINDABLE at the import edge, e.g. {dt: dt_lnd} for the 1800 s land export interval of the CESM lnd->rof window) and the bound names t_lo / t_hi; the comp / src_cells / step index sets with their metaparameter sizes are closed at the import edge (bindings, esm-spec 9.7.6).

**References**

- CESM CMEPS med_phases_prep_rof_mod.F90: fldbun_accum :261 (the per-step accumulation) and the window average :332-340 of the lnd->rof coupling window.

**Conformance fixtures**

- ast: [`coupling_window_integral`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/ast/coupling_window_integral) — status `active`
- simulation: [`coupling_window_integral`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/coupling_window_integral) — status `active`
- simulation: [`coupling_window_integral_rebind`](https://github.com/EarthSciML/earthscidiscretizations/tree/main/tests/conformance/simulation/coupling_window_integral_rebind) — status `active`


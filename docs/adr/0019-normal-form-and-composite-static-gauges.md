# ADR 0019: Unified `StaticSlotContext`, Normal-Form Gauges, and `CompositeGauge`

## Status

Accepted

## Context

Beyond free-algebra `(L, f)` gauges (`VanVleck`, `FloquetMagnus`, `BrillouinWigner`,
`DesCloizeaux`, `Cayley`) and observable alignment (`ObservableGauge`), many driven quantum
workflows require algebra-aware static similarities that impose structural constraints on the
effective generator:

- Eliminating non-resonant terms with respect to a semisimple grading operator (Birkhoff–Gustavson
  normal form, e.g. total photon number conservation or secular open-system normal form).
- Decoupling a slow or target subspace `P` from its complement `Q = I - P` (Floquet
  Schrieffer–Wolff block diagonalization in closed systems; Kessler/Macieszczak Floquet
  adiabatic elimination in open systems).
- Composing two static gauges sequentially (`W = W_outer W_inner`), both at the public
  `Gauge` level and inside the native recurrence (`src/native/recurrence.jl`).

## Decision

1. Generalize `static_slot!` in `src/native/recurrence.jl` to accept a concrete
   `StaticSlotContext(Vhat, offset, kick_osc)` and add `CompositeSlot(outer, inner)` so native
   static slots compose inside both `HoriDeprit` and `BlochFeshbach` recurrences without
   affecting `GKSLSlot` or `VanVleckSlot`.
2. Add three public static-similarity gauges implemented in `src/native/normal_forms.jl`:
   - `BirkhoffNormalForm(grading=nothing)`: cutoff-free semisimple grading normal form
     eliminating `im(ad_grading)` terms using exact `ad_{H_0}` (closed) or coherent `ad_{L_0}`
     (open) denominators, throwing `ArgumentError` on resonant terms.
   - `BlockDiagonal(projector)`: block-diagonalizing static gauge using cutoff-free semisimple
     division when `H_0` is semisimple, exact rational Sylvester solving (`ExactSpectrahedra.exact_solve`)
     when `H_0` has non-diagonal intra-block couplings, and exact slow–fast Sylvester decoupling
     preserving trace annihilation and Hermiticity for open finite-level systems.
   - `CompositeGauge(outer, inner)`: computes the `inner` expansion and applies `outer` through
     a shared `apply_static_gauge` hook supported by `ObservableGauge`, `BirkhoffNormalForm`,
     `BlockDiagonal`, and nested `CompositeGauge` values.

## Consequences

- `GKSLNormalForm` and `PeriodMap` keep their exact existing behavior while sharing the
  generalized `StaticSlotContext` recurrence seam.
- All new gauges work with both `HoriDeprit` and `BlochFeshbach`, require no matrix
  diagonalization, and stay type-stable under JET.

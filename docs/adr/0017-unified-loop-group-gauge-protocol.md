# 0017: Unified `(L, f)` loop-group gauge protocol

## Status

Accepted

## Context

After adding `FloquetMagnus(t0)` and `BrillouinWigner()` alongside `VanVleck()`, each new universal gauge duplicated word-normalization logic in `src/words/van_vleck_words.jl`, dispatch unions in `src/expansion/floquet_expansion.jl`, and step handlers in `src/expansion/hori_deprit.jl` and `src/expansion/bloch_feshbach.jl`. Adding `DesCloizeaux()` and `Cayley()` (or custom measure/function gauges) under that pattern would multiply boilerplate across four files.

Mathematically, every algebra-agnostic gauge on the formal micromotion loop $\mathcal{M}(t) = e^{\mathcal{K}(t)}$ is an instance of a single two-parameter condition

```math
L\bigl[f(\mathcal{K})\bigr] = 0,
```

where $L[X] = \sum_m w_m e^{-im\omega t_0} X_m$ ($w_0 = 1$) is a normalized linear time functional and $f(x) = x + \sum_{p \ge 2} f_p x^p$ (with conjugate series $g(1+u) = f(\log(1+u)) = u + \sum_{p \ge 2} g_p u^p$) fixes the nonlinear framing of $\mathcal{K}$.

## Decision

1. Replace closed gauge unions (`LieTransformGauge`, `SeriesGauge`) with an internal trait protocol on `Gauge`:
   - `gauge_series_kind(::Gauge)` returns `LieSeriesGauge()`, `AssociativeSeriesGauge()`, or `NonSeriesGauge()`.
   - `gauge_function_kind(::Gauge)` returns `LinearGaugeFunction()` or `NonlinearGaugeFunction()`.
   - `gauge_time_origin`, `gauge_harmonic_weight`, `gauge_f_coeff`, and `gauge_g_coeff` specify $(L, f)$ in exact `Rational{Int}` arithmetic.
2. Replace all per-gauge word normalizers in `src/words/van_vleck_words.jl` with a single `normalize_bloch_solution(solution, functional, g_coeff)` that takes two callable arguments, preserving the layering rule (`words/` does not reference `Gauge`).
3. Implement `DesCloizeaux()` ($f(x) = \sinh x$, $g_p = (-1)^{p-1}/2$ for $p \ge 2$, equivalent to $N = \langle \Omega^{-1} \rangle^{1/2}$ without requiring an adjoint or separate left Bloch solve) and `Cayley()` ($f(x) = 2\tanh(x/2)$, $g_p = (-1/2)^{p-1}$) purely through the trait protocol.
4. Keep `antiderivative(G, gauge)` defined for `LinearGaugeFunction` gauges and raise `ArgumentError` for `NonlinearGaugeFunction` gauges, whose static integration constants depend nonlinearly on lower-order micromotion powers.

## Consequences

- Adding a new algebra-agnostic $(L, f)$ gauge requires only a struct subtype of `Gauge` and its trait methods; both `HoriDeprit` and `BlochFeshbach` support it automatically for both Hamiltonians and Liouvillians.
- `DesCloizeaux()` generalizes seamlessly from Hermitian Hamiltonians ($S = \langle \Omega^\dagger \Omega \rangle$) to non-Hermitian and Liouvillian generators via the exact biorthogonal metric $S_{\mathrm{bi}} = \langle \Omega^{-1} \rangle^{-1}$, preserving trace annihilation and Hermiticity preservation at every order.
- `GKSLNormalForm` and future algebra-aware static-slot gauges return `NonSeriesGauge()` and dispatch through their own native solver paths without interfering with the free-algebra layer.

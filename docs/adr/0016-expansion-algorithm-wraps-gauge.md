# Expansion algorithms wrap gauges

Supersedes [ADR 0010](0010-public-expansion-algorithm-selector.md) on the nesting of `Gauge` and `ExpansionAlgorithm`.

`ExpansionAlgorithm` implementations wrap a `Gauge` rather than each gauge carrying an `algorithm` field:

- `VanVleck()` is a pure singleton gauge (`struct VanVleck <: Gauge end`), and `GKSLNormalForm(; negative=(), assumptions=())` carries only gauge parameters.
- `HoriDeprit{G<:Gauge} <: ExpansionAlgorithm` and `BlochFeshbach{G<:Gauge} <: ExpansionAlgorithm` hold `gauge::G` and default to `VanVleck()`, so `HoriDeprit() == HoriDeprit(VanVleck())` and `BlochFeshbach() == BlochFeshbach(VanVleck())`.
- `floquet_expansion` accepts any `ExpansionAlgorithm` and also accepts a bare `Gauge` as shorthand for `HoriDeprit(gauge)`.
- `FloquetExpansion{A<:ExpansionAlgorithm, ...}` and `PeriodMapExpansion{A<:ExpansionAlgorithm}` store `algorithm::A`.

## Motivation

Under ADR 0010, every gauge struct had to carry an `algorithm` type parameter and keyword constructor, `VanVleck()` and `VanVleck(; algorithm=BlochFeshbach())` compared unequal despite representing the same mathematical gauge, and `antiderivative(X, gauge)` carried an unused algorithm parameter. Wrapping the gauge in the algorithm restores `Gauge` as a purely mathematical convention, matches solver-outer Julia idioms (such as `positive_completion(vv, Gram())`), and lets future expansion algorithms (e.g., Magnus, Dragt–Finn, flow equations) carry algorithm-specific options without coupling them into every gauge struct.

## Considered options

- **Strict `ExpansionAlgorithm`-only `floquet_expansion`**: reject bare `Gauge` arguments. Rejected to keep common calls like `floquet_expansion(L, ω, t, GKSLNormalForm(), 5)` and `floquet_expansion(H, VanVleck(), 3)` concise while still dispatching through `HoriDeprit(gauge)` to the same uniform `FloquetExpansion{HoriDeprit{G}}` result type.
- **Keep `VanVleck(; algorithm=...)` as a deprecation shim**: rejected per v0.0.1 experimental policy; update all callers, tests, benchmarks, and docs in one breaking change.

## Consequences

- `VanVleck()` is a singleton; `HoriDeprit(VanVleck())` and `BlochFeshbach(VanVleck())` remain distinct result types (`FloquetExpansion{HoriDeprit{VanVleck}}` vs `FloquetExpansion{BlochFeshbach{VanVleck}}`), recording which algorithm produced the expansion.
- `floquet_expansion(H, VanVleck(), n)` and `floquet_expansion(H, HoriDeprit(), n)` return identical values and identical types.
- `PeriodMap` accepts `HoriDeprit(VanVleck())`, `BlochFeshbach(VanVleck())`, or bare `VanVleck()`, and rejects `GKSLNormalForm` and unsupported algorithms with `ArgumentError`.

## Gate

`make test`, `make jet`, and `make docs` hold this decision:

- `test/expansion/expansion_algorithms.jl`: `HoriDeprit()`/`BlochFeshbach()` defaults, bare `VanVleck()` shorthand type equivalence, Hamiltonian and Liouvillian HD/BF equality, and `UnsupportedExpansionAlgorithm` rejection.
- `test/kraus/period_map.jl`: `HoriDeprit()` and `BlochFeshbach()` period-map equality and `HoriDeprit(GKSLNormalForm())` rejection.
- `test/native/gksl_normal_form.jl` and `test/native/gksl_coherent.jl`: `HoriDeprit(GKSLNormalForm())` and `BlochFeshbach(GKSLNormalForm())` across Liouvillians and Hamiltonians.
- `test/quality/JET.jl` and `test/quality/Documenter.jl`: optimizer stability and doctests for both algorithms.

# Unified exact solver stack, parameter cones, CertifiedFloat, and certificates for `GKSLNormalForm`

ADR 0015 introduced the exact-certified PSD-complete static solver and the single-mode bosonic terminal isospectral gauge. Following that decision, five structural gaps remained across the native GKSL normal-form stack:

1. Exact rational linear algebra in `src/native/exact_static_solve.jl` used pure-Julia dense `Rational` elimination, creating a scaling bottleneck for larger frames and multi-mode systems.
2. Each dual-oracle solver (terminal, extended terminal, finite Sylvester) duplicated subframe extraction, nullspace-to-Kossakowski unpacking, and GKSL reconstruction, while facial reduction operated only on coordinate axes rather than rotated common kernels.
3. Exact algebraic coverage missed three major physical families: arbitrary multi-mode quadratic bosonic generators (squeezing, squeezed/thermal baths, beam splitters), non-triangular or degenerate multi-level finite systems (`d >= 3`) with coherent couplings or multi-steady-state DFS, and Jaynes–Cummings / cyclic thermal cavity-qubit / thermal Kerr with dephasing ladders.
4. Symbolic sign decisions were limited to orthants (`negative`) and same-sign/Pólya heuristics, preventing models such as symbolic thermal Kerr (`κ_down > κ_up`, `Δ > χ`) from certifying signs across linear cones.
5. Larger numeric finite-level spin chains (such as 3-qubit systems, `d = 8, D = 64`) lacked a fast opt-in floating-point Schur backend with a-posteriori certification, and expansions did not expose a structured certificate of per-order solver provenance or truncated CP frequency bounds.

This decision settles the unified native solver architecture across `src/native/` and `src/expansion/gauges.jl`.

## FLINT exact linear algebra and closed-form tangent lift

`src/native/flint_linalg.jl` backs exact rational solves, RREF, nullspaces, and matrix products on `Nemo.QQMatrix` and `Nemo.ZZMatrix` with rowwise denominator clearing and interleaved complex realification. The bright-sector tangent lift uses a direct closed-form / Lyapunov formulation rather than generic dense linear solves, and `src/native/recurrence.jl` reuses cached commutators and frame data across orders.

## Unified dual-oracle pipeline and convex facial reduction

`src/native/dual_oracle.jl` centralizes support-subframe extraction, dual Kossakowski image unpacking, and GKSL reconstruction across all dual engines. `src/native/exact_static_solve.jl` extends facial reduction from coordinate blocks to rotated common kernels of the gauge image, adds multi-cutoff Borwein–Wolkowicz facial reduction with minimal-rank face snapping, and attaches exact `FarkasCertificate` witnesses to infeasibility errors. Opt-in `catalyst` continuation is generalized through `src/native/polynomial_birth.jl`.

## Universal exact engines

Three dedicated exact engines sit inside the static-slot dispatch order:

1. **Prosen third-quantization (`src/native/prosen_quadratic.jl`).** Solves arbitrary ``M``-mode quadratic bosonic ``\mathcal L_0`` (squeezing, squeezed/thermal baths, beam splitters, linear drives, resonances, Jordan blocks) via exact Lyapunov similarity and bi-degree block ``\operatorname{ad}_{\tilde{\mathcal L}_0}`` inversion, producing explicit polynomial static gauges and full micromotion at all orders.
2. **Frobenius RCF and Bézout Sylvester (`src/native/finite_sylvester.jl`).** Solves arbitrary pure finite-level (`NLevelSpace` / `PauliSpace`, ``d \ge 3``) models in ``O(d^6)`` using exact Frobenius rational canonical form (`exact_frobenius_rcf`), univariate Bézout `gcdx` companion Sylvester solves, exact dual commutant construction, and multi-steady-state HP/TP projection, returning explicit static gauges and full micromotion.
3. **Extended terminal oracles (`src/native/extended_terminal_gauge.jl`, `src/native/jaynes_cummings.jl`).** Extend exact algebraic terminal gauges at the last retained order to thermal Kerr with pure dephasing, factorized multi-mode bosonic ladders, acyclic and cyclic/thermal dispersive cavity-qubit ladders, and Jaynes–Cummings ladders over ``\mathbb Q(N, N')``.

## Linear parameter cones and tiered exact positivity

`src/native/parameter_field.jl` upgrades `definite_sign` to a tiered exact pipeline: same-sign fast path, positive-orthant sample refutation, exact univariate Sturm chains on ``(0, \infty)``, Pólya simplex multipliers, multivariate quadratic sum-of-squares via exact `LDL^\dagger`, and irreducible-factor sign analysis.

`GKSLNormalForm` accepts `assumptions = (...)` of homogeneous linear parameter inequalities. `build_simplicial_cone` constructs an exact rational simplicial cone reparameterization ``u = H p \in \mathbb R_{>0}^v``, ``p = M u``, runs the symbolic expansion in ``u``, and maps all lifted expressions, `positivity_conditions`, and `regularity_conditions` back to physical parameters.

## Opt-in `CertifiedFloat` backend and `GKSLCertificate`

`src/expansion/gauges.jl` introduces `NativeArithmetic` with `ExactArithmetic()` (default) and `CertifiedFloat(; rtol=1e-10)`. `src/native/certified_float.jl` executes finite-level numeric expansions in `ComplexF64` using LAPACK `schur`, triangular Bartels–Stewart Sylvester solves, barrier PSD search, and exact orthogonal HP/TP projection (`S - (v v^T S) / d`), throwing unless Sylvester commutator, GKSL reconstruction, and Kossakowski eigenvalue residuals all satisfy `<= rtol`.

`src/native/certificate.jl` and `src/native/realization.jl` attach a `GKSLCertificate` to every `NativeRealization`, exposed via `certificate(expansion)`, and provide `certified_cp_threshold(expansion; truncated=false)` returning `0 // 1` for the finite GKSL normal form or an exact Sturm-certified rational lower bound ``\omega_{\mathrm{CP}}`` on the truncated Kossakowski series.

## Consequences

- `ExactArithmetic`, `CertifiedFloat`, `certificate`, and `certified_cp_threshold` are exported from `FloquetExpansions`; `NativeArithmetic` and `GKSLCertificate` are marked `@public`.
- Existing 2-argument and 3-argument `GKSLNormalForm` constructors remain valid and default to `assumptions=()` and `arithmetic=ExactArithmetic()`.
- No external optimization or linear-algebra dependencies are added beyond existing `LinearAlgebra` and `Nemo`.

## Gate

`make test`, `make jet`, and `make docs` hold this decision, with dedicated test suites:

- `test/native/exact_static_solve.jl`: FLINT linear algebra, rotated common-kernel facial reduction, Farkas certificates, and minimal-rank face snapping.
- `test/native/gksl_universal_engines.jl`: Prosen quadratic bosonic engine, Frobenius RCF finite Sylvester (Jordan blocks, coherent 2-qubit, DFS), thermal Kerr with dephasing, cyclic dispersive cavity-qubit, resonant Kerr, and Jaynes–Cummings terminal oracle.
- `test/native/gksl_cones_and_certified.jl`: tiered exact Sturm/SOS positivity, symbolic thermal Kerr over linear parameter cones (`assumptions`), `CertifiedFloat` 2-qubit and 3-qubit (`d = 8`) spin chains, `GKSLCertificate`, and `certified_cp_threshold`.

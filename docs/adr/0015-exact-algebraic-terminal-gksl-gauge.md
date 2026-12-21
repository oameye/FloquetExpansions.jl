# Exact algebraic terminal gauge and PSD-complete static solver for the GKSL normal form

ADR 0011 left a terminal gauge for orders without a polynomial static gauge to follow-up work, and left `native_exact_static_solve` with facial reduction, a least-squares section, and frame-order row cancellation only. Two limitations remained:

1. Frame-order row cancellation is incomplete as a positive-semidefinite (PSD) feasibility procedure. Simple affine families with exact rational or symbolic PSD lifts, such as a traceless indefinite gauge direction or an off-diagonal residual with an identity direction, are falsely rejected with `NativePositivityError`.
2. For driven nonlinear oscillators such as the driven Kerr oscillator with loss, no polynomial static gauge of degree at most three exists at retained order six (`order = 7`). An empirical finite-window check over a truncated Fock box cannot rule out higher-level resonances outside the box and cannot support symbolic parameters or multi-photon loss.

This decision settles both points inside `src/native/`.

## Exact-certified PSD-complete static solver

`native_exact_static_solve` in `src/native/exact_static_solve.jl` preserves the canonical facial-reduction, least-squares, and row-cancellation path so every previously solved model returns the same canonical representative and remains covariant under non-orthonormal frame changes and gauge reparameterizations:

- Facial reduction and row cancellation solve their linear constraints in reduced row-echelon form (`exact_rref_solve`) over the nonzero rows of the reduced subspace, avoiding normal-equation squaring (`A A'`) over Nemo rational functions.
- When both the canonical least-squares section and row cancellation fail to yield a PSD dark residual while free gauge directions remain after facial reduction, `exact_psd_search` runs two exact-certified stages over the facially reduced affine subspace:
  1. **Algebraic Gershgorin lift** (both numeric `Rational` and symbolic `ParameterScalar`): solves in least squares for a strictly positive-definite combination `D` matching the exact Gershgorin diagonal majorant of the base residual (and `I` as fallback), then finds an exact positive step `t` certifying `P_base + t * D >= 0`.
  2. **Exact-certified numeric interior-point search** (`Rational` only): runs a self-contained damped-Newton log-determinant barrier minimization of `s - μ logdet(P(u) + s I)` with a convex-duality infeasibility exit (`s - μ m > 0`), rounds any strictly feasible iterate to exact rationals, and accepts it only if exact `LDL†` certifies PSD.

No external numerical solver dependency is introduced, and no uncertified matrix can be returned.

## Exact algebraic terminal isospectral gauge

`src/native/terminal_gauge.jl` provides an exact algebraic terminal step when no polynomial static gauge of degree at most three exists at the last retained order `N = order - 1`. It applies to a single bosonic mode whose period-averaged generator has the ladder form

```math
\mathcal L_0[\rho] = \mathcal L_0^{\mathrm{diag}}[\rho] + \sum_{p \ge 1} \kappa_p\, a^p \rho (a^\dagger)^p,
```

with a number-diagonal part ``\mathcal L_0^{\mathrm{diag}}(|m\rangle\langle m'|) = \lambda(m, m') |m\rangle\langle m'|`` and strictly positive one-photon loss ``\kappa_1 > 0`` plus optional nonnegative multi-photon losses ``\kappa_p > 0``.

### Exact bivariate polynomial invariant

In the orthonormal Fock matrix-unit basis, the biorthogonal right and left eigenvectors ``R_{m,m'}`` and ``L_{m,m'}`` of ``\mathcal L_0`` factor out the exact falling and rising factorials ``(m)_j (m')_j`` and ``(m+1)_i^\uparrow (m'+1)_i^\uparrow`` by induction over all multi-photon loss orders ``p \ge 1``. Because ``(m)_{j + l} = 0`` automatically whenever ``m < j``, the finite lower truncation ``\min(s, m, m')`` equals the fixed integer ``s`` for every ``(m, m') \in \mathbb Z_{\ge 0}^2``. Clearing denominators expresses the first-order spectral shift ``\ell_{m,m'}(Y) = \langle L_{m,m'}, Y(R_{m,m'}) \rangle`` as a single exact bivariate rational function ``P_Y(m, m') / Q(m, m')``.

A defect ``Y`` leaves every eigenvalue of ``\mathcal L_0`` invariant to first order across the entire infinite Fock lattice if and only if every monomial coefficient of the bivariate polynomial ``P_Y(m, m') \in \mathbb K[m, m']`` vanishes identically. This replaces finite Fock-box fitting and verification with an exact algebraic identity over both exact rationals (`Int128` / `BigInt`) and symbolic rational functions (`ParameterScalar`). When all ladder gaps ``\lambda(m, m') - \lambda(m \mp t, m' \mp t)`` are scalar multiples of the one-step gap ``g(m, m')``, a reduced proportional-gap denominator keeps the polynomial degree minimal; otherwise the general multi-photon denominator is used.

### Exact global non-resonance certification

First-order spectral invariance implies that a defect ``\Delta_N`` lies in the formal range ``\operatorname{Ran}(\operatorname{ad}_{\mathcal L_0})`` only when ``\mathcal L_0`` has no resonance on the Fock lattice connecting the charge sectors coupled by ``\Delta_N``. Rather than scanning a bounded Fock window, `terminal_gauge.jl` certifies non-resonance globally over all ``(m, m') \in \mathbb Z_{\ge 0}^2``:

- **Intra-sector non-resonance:** verified globally from the shifted one-step decay polynomial ``\operatorname{Re}(\lambda(u, v) - \lambda(u + 1, v + 1))`` having nonnegative coefficients and strictly positive constant term (which rejects pure two-photon loss ``\kappa_1 = 0``, where ``\lambda(0, 0) = \lambda(1, 1) = 0``).
- **Inter-sector non-resonance** (required whenever ``\Delta_N`` couples distinct charge sectors):
  - Linear decay with quadratic Kerr Hamiltonian ``h(m) = c_1 m + c_2 m^2``: exact check ``-c_1 / c_2 \notin \mathbb Z_{\ge 1}`` for numeric inputs (catching arbitrarily large resonances such as ``S = 60`` in constant time), and definite same-sign check ``c_1 / c_2 > 0`` across the declared sign region for symbolic inputs.
  - Linear decay with higher-degree number-diagonal Hamiltonian: strict monotonicity of ``h'(x)`` from one-signed coefficients.
  - Quadratic Kerr with one- and two-photon loss (numeric): exact finite Diophantine decision over ``\Delta S = S - S'`` bounded by Cauchy's root bound.
  - Quadratic Kerr with one-photon loss and linear dephasing (numeric): exact congruence decision modulo the rational denominator period.

Any generator outside these globally certified families is refused with an `ArgumentError`.

### Honest micromotion contract

Because the terminal static gauge ``S_N`` solving ``[\mathcal L_0, S_N] = \Delta_N`` is a formal non-polynomial superoperator on the infinite Fock space, it cannot be represented as a finite polynomial `SuperOperator`. When the last retained order uses this formal terminal gauge:

- `effective_generator`, `effective_component`, `Lindbladian`, `channels`, `hamiltonian`, `kossakowski`, `kossakowski_component`, `jump_basis`, `positivity_conditions`, and `regularity_conditions` are exact and GKSL, with the exact Floquet quasienergy spectrum through order ``N``.
- `BlochFeshbach()` and `HoriDeprit()` agree identically on all retained effective coefficients, Hamiltonian, and channels; Hori-Deprit verifies `average + terminal_defect == E` at the terminal slot.
- `micromotion(expansion, n)` returns the exact polynomial micromotion for `1 <= n <= N - 1`, while `micromotion(expansion, N)` and `micromotion(expansion)` throw an `ArgumentError` rather than silently omitting the static component ``S_N``.

## Considered options

- **Empirical finite-window fitting (`2N` / `5N` Fock box) and silent omission of `k = 0` from `micromotion(x, N)`** (draft PR #394). Rejected: misses charged resonances outside the `5N` box (such as ``-c_1 / c_2 = 60`` at ``N = 6``), cannot handle symbolic parameters or multi-photon loss, and silently returns an incomplete order-``N`` micromotion whose static component is missing.
- **Localized rational-in-number operator algebra ``\mathbb K(N_L, N_R)[a, a^\dagger]``.** Rejected: for driven Kerr with single-photon loss, the recycling term ``\kappa\, a \rho a^\dagger`` generates an infinite downward ladder and non-separable denominators ``(N_L + N_R + c)^{-1}`` have infinite Kraus rank, so the static gauge does not close in a finite rational-in-number algebra.
- **External SDP solver dependency (COSMO / Clarabel / SCS).** Rejected: adds a heavy dependency and floating-point tolerances without exact certification. The self-contained damped-Newton barrier search is ~80 lines of pure Julia and certifies every returned solution in exact arithmetic via `exact_ldl!`.

## Consequences

- `GKSLNormalForm` expands the driven Kerr oscillator with loss through `order = 7` (retained order six) both numerically and symbolically in all four parameters `(Δ, χ, F, κ)`, yielding the exact closed-form order-six channels ``\mathcal D[a^\dagger]`` with rate ``F^4 \kappa \chi^2 / (8 \omega^6)`` and ``\mathcal D[a^{\dagger 2} a^2]`` with rate ``72 F^2 \kappa \chi^4 / \omega^6``, as well as driven Kerr with combined one- and two-photon loss.
- No new exported symbol is added to the package root.
- `NativeRealization` stores `formal_terminal::Bool` so `micromotion` enforces its polynomial-representation contract without silent omission.

## Gate

`make test` runs the testsets holding this decision:

- `test/native/exact_static_solve.jl`: PSD-completeness tests covering algebraic Gershgorin lifts (numeric and symbolic) and exact-certified numeric interior-point search.
- `test/native/gksl_terminal_gauge.jl`: numeric and symbolic order-7 driven Kerr with loss, `BlochFeshbach` vs `HoriDeprit` agreement, combined one- and two-photon loss, finite-Fock Floquet exponent convergence (order-6 slope ``\ge 6.9``), exact bivariate invariant verification, honest `micromotion` refusal at the formal terminal order, and global non-resonance rejections including ``S = 60`` and opposite-sign symbolic parameters.

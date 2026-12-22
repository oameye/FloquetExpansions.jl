# Universal exact static-gauge solver for the GKSL normal form

ADR 0011 introduced `GKSLNormalForm` with a fixed-degree polynomial static gauge search and row-cancellation fallback, and ADR 0012 added exact symbolic parameters restricted to signed orthants where every polynomial coefficient has a single sign. That architecture left four structural limits: dense ``O(n^3)`` frame inversions and full-recurrence restarts whenever a frame grew, single-order greedy minimal-rank choices that collapsed active ranges needed at higher orders, fixed low-degree primal bases that missed exact solutions in finite-level or quadratic bosonic/phase-space systems, and orthant-only sign checks that could not decide linear parameter inequalities such as ``\kappa > \gamma``.

This decision replaces those heuristics with a general, model-independent exact solver across all supported algebras while adding zero new root exports and zero model-specific oracles.

## Dynamic adjoint-involution frame and exact linear algebra

Across all four site kinds (`BOSON_SITE`, `PHASE_SITE`, `LEVEL_SITE`, `SPIN_SITE`), the monomial adjoint representation satisfies ``A \bar{A} = I``, so ``A^{-1} = \bar{A}``. `AlgebraicLiouvilleRepresentation` therefore maintains an append-only monomial frame closed under adjoints (`ensure_monomial!`, `ensure_superoperator!`), eliminating the dense `right_basis`, `metric`, ``O(n^3)`` matrix inversion, and full-recurrence `NativeFrameError` restarts.

Exact rational linear algebra in `src/native/flint_linalg.jl` uses only public Nemo/FLINT APIs (`Nemo.can_solve_with_solution`, `Nemo.nullspace`, `Nemo.lll`, `Nemo.lll_with_transform`) with primitive `gcd`-normalized LLL-reduced nullspace bases and single-pass `ZZMatrix` conversions.

## Exact PSD solver and Farkas-guided convex backtracking

Each static slot (`src/native/exact_static_solve.jl`) combines exact facial reduction (coordinate and rotated common kernels, plus Borwein-Wolkowicz projection onto exposing faces), certified exact Farkas witnesses, a unified BLAS Gram-Hessian log-barrier search supporting `:minimal` and `:cover` objectives, and denominator-budget continued-fraction + coordinate polish + Dikin-weighted LLL rational rounding. The bright tangent lift solves ``(G W) X + X (W G) = G U G`` on connected components of ``G``, preserving exact minimum-norm Hermiticity for arbitrary channel norms and weights.

When an order ``n`` encounters a certified `NativePositivityError`, `native_recurrence` checkpoints the recurrence (`RecurrenceCheckpoint`) for both `HoriDeprit` and `BlochFeshbach`, pulls back the Farkas witness into the dark quotient, and revisits earlier orders ``k < n`` (preferring the penalty-free window ``N/2 < k < 2n - N``). Using `mode=:cover` with the full polynomial family and optional universal commutator directions ``S_{\mathrm{comm}}(B)`` plus Farkas-targeted directions opens the maximal-rank dark face without user tuning knobs, keeping every static similarity and micromotion component exact.

## Exact algebraic dual engines

- **Lazy polynomial families:** `LazyPolynomialGaugeFamilies` builds degree 2 and 3 gauge bases only on demand, avoiding eager combinatorial blowup on multi-mode and hybrid algebras.
- **Finite Sylvester engine (`src/native/finite_sylvester.jl`):** For arbitrary pure `LEVEL_SITE` algebras with Hilbert dimension ``d \ge 3``, computes an exact Frobenius rational canonical form of ``\mathcal L_0`` and solves ``\operatorname{ad}_{\mathcal L_0}(S) = \Delta`` via Bezout polynomial identities, handling defective Jordan blocks and multi-steady-state subspaces exactly.
- **Prosen third-quantization engine (`src/native/prosen_quadratic.jl`):** For quadratic `BOSON_SITE` and `PHASE_SITE` Liouvillians, solves ``\operatorname{ad}_{\mathcal L_0}(S) = \Delta`` exactly over ``\mathbb{Q}(i)`` (with ``c_1' = -i(p_L - p_R), c_2' = x_L - x_R, c_1 = x_L, c_2 = i p_R`` for phase space, avoiding ``\sqrt{2}`` extensions), cached once per recurrence in `GKSLSlot`.

## Simplicial symbolic cones and tiered exact positivity

`GKSLNormalForm` accepts an optional keyword `assumptions=()` of linear homogeneous strict positivity forms (for example `assumptions=(κ - γ,)`), keeping the root export surface unchanged. `build_simplicial_cone` validates linear independence and reparameterizes the simplicial subcone onto the positive orthant with exact rational matrices, reporting the defining positive linear forms in `positivity_conditions`.

`definite_sign` certifies polynomial signs over the positive orthant through a tiered exact cascade: sign-consistent coefficients, deterministic positive sample refutation, exact univariate Sturm theorem on ``(0, \infty)``, exact quadratic positive-definiteness and Polya multipliers, and irreducible factorization via `Nemo.factor`.

## Considered options

- **Model-specific terminal oracles (e.g., closed-form single-mode Kerr or number-diagonal solvers) that omit micromotion.** Rejected: brittle, non-general across multi-mode and hybrid algebras, and breaks the exact micromotion invariant of `GKSLNormalForm`.
- **Parallel floating-point `ComplexF64` recurrence with an explicit arithmetic selector exported at the package root.** Rejected: duplicates the recurrence stack and widens the public API instead of making the exact solver fast.
- **User-facing heuristic knobs such as a `catalyst` weight for backtracking.** Rejected: `mode=:cover` on the relative interior of the spectrahedral face removes the need for tuning parameters.

## Gate

`make test`, `make jet`, and `make docs` hold this decision:

- `test/native/exact_static_solve.jl`: FLINT complex nullspace, exact particular solves, rotated common kernels, certified Farkas witnesses, `:cover` mode, dynamic adjoint-involution frame, and non-unit-norm exact tangent lift.
- `test/native/gksl_universal_engines.jl`: driven Kerr order 7 (HD and BF with full micromotion), two-mode cross-Kerr, full quantum Rabi, Bose-Hubbard dimer, Prosen third quantization on `BOSON_SITE` and `PHASE_SITE`, and Frobenius RCF finite Sylvester on Jordan blocks, two qubits, and three-level DFS systems.
- `test/native/gksl_symbolic_cones.jl`: tiered Sturm/quadratic-PD/Polya positivity, linear simplicial cones on symbolic models, and assumption validation.

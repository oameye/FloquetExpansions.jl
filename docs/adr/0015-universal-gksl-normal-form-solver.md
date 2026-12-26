# Universal exact static-gauge solver for the GKSL normal form

ADR 0011 introduced `GKSLNormalForm` with a fixed-degree polynomial static gauge search and row-cancellation fallback, and ADR 0012 added exact symbolic parameters restricted to signed orthants where every polynomial coefficient has a single sign. That architecture left four structural limits: dense ``O(n^3)`` frame inversions and full-recurrence restarts whenever a frame grew, single-order greedy minimal-rank choices that collapsed active ranges needed at higher orders, fixed low-degree primal bases that missed exact solutions in finite-level or quadratic bosonic/phase-space systems, and orthant-only sign checks that could not decide linear parameter inequalities such as ``\kappa > \gamma``.

This decision replaces those heuristics with a general, model-independent exact solver across all supported algebras while adding zero new root exports and zero model-specific oracles.

## Dynamic adjoint-involution frame and exact linear algebra

Across all four site kinds (`BOSON_SITE`, `PHASE_SITE`, `LEVEL_SITE`, `SPIN_SITE`), the monomial adjoint representation satisfies ``A \bar{A} = I``, so ``A^{-1} = \bar{A}``. `AlgebraicLiouvilleRepresentation` therefore maintains an append-only monomial frame closed under adjoints (`ensure_monomial!`, `ensure_superoperator!`), eliminating the dense `right_basis`, `metric`, ``O(n^3)`` matrix inversion, and full-recurrence `NativeFrameError` restarts.

Exact rational linear algebra in `lib/ExactSpectrahedra/src/flint_linalg.jl` uses only public Nemo/FLINT APIs (`Nemo.can_solve_with_solution`, `Nemo.can_solve_with_solution_and_kernel`, `Nemo.nullspace_right_rational`, `Nemo.rref`, `Nemo.lll`) with primitive `gcd`-normalized LLL-reduced nullspace bases and shared complex-to-real realification.

## Exact PSD solver and Farkas-guided convex backtracking

The physics-independent exact spectrahedron solver lives in the standalone monorepo subpackage `lib/ExactSpectrahedra/` (`LinearAlgebra` and `Nemo` only), combining exact facial reduction (coordinate and rotated common kernels, plus Borwein–Wolkowicz projection onto exposing faces), certified exact Farkas witnesses, a unified BLAS Gram-Hessian log-barrier search supporting `MinNorm()` and `MaxRank()` strategies, and progressive tolerance rational rounding with coordinate polishing. The GKSL static-slot adapter (`src/native/exact_static_solve.jl`) forms the active/dark quotient map, calls `ExactSpectrahedra.solve`, and computes the bright tangent lift via `ExactSpectrahedra.lyapunov` on ``(G W) X + X (W G) = G U G``, preserving exact minimum-norm Hermiticity for arbitrary channel norms and weights.

When an order ``n`` encounters a certified `NativePositivityError`, `native_recurrence` checkpoints the recurrence (`RecurrenceCheckpoint`) for both `HoriDeprit` and `BlochFeshbach`, pulls back the Farkas witness into the dark quotient, and revisits earlier orders ``k < n`` (preferring the penalty-free window ``N/2 < k < 2n - N``). Using `mode=:cover` with the full polynomial family and optional universal commutator directions ``S_{\mathrm{comm}}(B)`` plus Farkas-targeted directions opens the maximal-rank dark face without user tuning knobs, keeping every static similarity and micromotion component exact.

## Exact algebraic dual engines

- **Symmetry-pruned lazy polynomial families:** `LazyPolynomialGaugeFamilies` infers the exact slot-invariant abelian symmetry group ``U(1)^c \times \mathbb{Z}_2^k`` (filtering directions without loss of feasibility by PSD cone convexity) and builds degree 2 and 3 gauge bases incrementally on demand.
- **Finite Sylvester engine (`src/native/finite_sylvester.jl`):** For arbitrary pure `LEVEL_SITE` algebras with Hilbert dimension ``d \ge 3``, block-decomposes ``\mathcal L_0``, computes its exact Frobenius rational canonical form, and solves ``\operatorname{ad}_{\mathcal L_0}(S) = \Delta`` via Bezout polynomial identities with exact ``h``-metric adjoints, handling defective Jordan blocks and multi-steady-state subspaces.
- **Prosen third-quantization engine (`src/native/prosen_quadratic.jl`):** For quadratic `BOSON_SITE` and `PHASE_SITE` Liouvillians, solves ``\operatorname{ad}_{\mathcal L_0}(S) = \Delta`` exactly over ``\mathbb{Q}(i)`` via bidegree blocks when the Lyapunov shift exists and via a shift-free total-degree graded block otherwise (covering balanced thermal baths and Hermitian jumps), cached once per recurrence in `GKSLSlot`.

## Simplicial symbolic cones and tiered exact positivity

`GKSLNormalForm` accepts an optional keyword `assumptions=()` of linear homogeneous strict positivity forms (for example `assumptions=(κ - γ,)`), keeping the root export surface unchanged. `build_simplicial_cone` validates linear independence and reparameterizes the simplicial subcone onto the positive orthant with exact rational matrices, reporting the defining positive linear forms in `positivity_conditions`.

`definite_sign` certifies polynomial signs over the positive orthant through a tiered exact cascade: sign-consistent coefficients, exact rational positive-orthant sample refutation, exact univariate real-root isolation via `Nemo.roots(Nemo.QQBarField(), g)` on ``(0, \infty)``, exact quadratic positive-definiteness (homogeneous and inhomogeneous), Polya multipliers, homogeneous-slice positivity, and irreducible factorization via `Nemo.factor`. Symbolic linear algebra dispatches constant matrices directly to FLINT and parameterized matrices to Nemo's fraction-free rational-function solvers (`Nemo.can_solve_with_solution`, `Nemo.can_solve_with_solution_and_kernel`, `Nemo.nullspace`, `Nemo.rref`) using the shared complex-to-real realification seam.

## Considered options

- **Model-specific terminal oracles (e.g., closed-form single-mode Kerr or number-diagonal solvers) that omit micromotion.** Rejected: brittle, non-general across multi-mode and hybrid algebras, and breaks the exact micromotion invariant of `GKSLNormalForm`.
- **Parallel floating-point `ComplexF64` recurrence with an explicit arithmetic selector exported at the package root.** Rejected: duplicates the recurrence stack and widens the public API instead of making the exact solver fast.
- **User-facing heuristic knobs such as a `catalyst` weight for backtracking.** Rejected: `mode=:cover` on the relative interior of the spectrahedral face removes the need for tuning parameters.

## Gate

`make test`, `make jet`, and `make docs` hold this decision:

- `lib/ExactSpectrahedra/test/runtests.jl`: FLINT complex nullspace, exact linear solves, real and complex Hermitian LDL and Lyapunov equations, facial reduction, Borwein–Wolkowicz boundary projection, certified Farkas witnesses, and `MaxRank` mode.
- `test/native/exact_static_solve.jl`: GKSL static-slot covariance, rotated common kernels, certified Farkas witnesses, `:cover` mode, dynamic adjoint-involution frame, and non-unit-norm exact tangent lift.
- `test/native/gksl_universal_engines.jl`: driven Kerr order 7 (HD and BF with full micromotion), two-mode cross-Kerr, full quantum Rabi, Bose-Hubbard dimer, Prosen third quantization on `BOSON_SITE` and `PHASE_SITE`, and Frobenius RCF finite Sylvester on Jordan blocks, two qubits, and three-level DFS systems.
- `test/native/gksl_symbolic_cones.jl`: tiered `QQBar`/quadratic-PD/Polya positivity, linear simplicial cones on symbolic models, and assumption validation.

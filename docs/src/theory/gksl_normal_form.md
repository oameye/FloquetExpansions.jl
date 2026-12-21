```@meta
CurrentModule = FloquetExpansions
CollapsedDocStrings = true
```

# [GKSL normal form](@id gksl-normal-form-theory)

A truncated van Vleck expansion of a periodic Lindblad generator need not be of
Gorini--Kossakowski--Sudarshan--Lindblad (GKSL) form [Schnell2021, Ikeda2021](@cite). Positive
completion repairs a fixed truncation afterwards and changes only data beyond the retained order
[Haddadfarshi2015](@cite); see [CP-preserving completion](@ref cp-preserving-completion-theory).
The GKSL normal form instead uses a gauge freedom of the expansion itself. It chooses the static
part of the micromotion order by order so that every truncation of the effective generator is of
GKSL form by construction.

Throughout, ``\epsilon=\omega_d^{-1}``, ``[\mathcal A,\mathcal B]=\mathcal A\mathcal B-\mathcal
B\mathcal A`` is the commutator of linear maps, and the Fourier and order conventions are those of
[High-frequency expansion](@ref high-frequency-expansion-theory).

## Static gauge freedom

The homological equation fixes only the oscillatory part of each micromotion coefficient. The van
Vleck gauge sets the remaining static part to zero, ``\langle\mathcal K\rangle=0``. Keeping the
oscillatory part and adding a static similarity

```math
\mathcal W=e^{\mathcal S},
\qquad
\mathcal S=\sum_{n\ge1}\epsilon^n\mathcal S_n,
```

maps the effective generator to

```math
\mathcal L_{\rm eff}=\mathcal W^{-1}\mathcal L_{\rm VV}\mathcal W .
```

This is a formal similarity, so the spectrum agrees with the van Vleck spectrum order by order.
The coefficients do not. At order ``n`` the effective coefficient takes the form

```math
\mathcal E_n=\widehat{\mathcal V}_n+[\mathcal L_0,\mathcal S_n],
```

where ``\mathcal L_0`` is the period-averaged generator and ``\widehat{\mathcal V}_n`` collects
everything fixed by lower orders. Each ``\mathcal S_n`` is a free choice at its own order. It
enters the recurrence at all higher orders, so it is chosen inside the Bloch/Feshbach or
Hori--Deprit recurrence rather than applied to a finished expansion.

## Graded jump amplitudes

The effective generator is represented through channels born at definite orders. A channel ``a``
born at order ``m_a`` has rate ``\epsilon^{m_a}\gamma_a`` with ``\gamma_a>0`` and amplitude

```math
J_a(\epsilon)=l_a+\sum_{k\ge1}\epsilon^k\delta_a^{(k)} .
```

The input channels have ``m_a=0``. The finite generator at retained order ``N`` is

```math
\mathcal L^{[N]}
=-i\left[H^{[N]},\,\cdot\,\right]
+\sum_a\epsilon^{m_a}\gamma_a\,\mathcal D\!\left[J_a^{[N]}\right],
```

which is of GKSL form for every ``\epsilon`` since every rate is positive. In a jump basis
the Kossakowski coefficient of order ``n`` splits into three parts,

```math
c(\mathcal E_n)=K_n^<+K_n^{\rm lin}+P_n ,
```

with

```math
\begin{aligned}
K_n^<&=\sum_{a:\,m_a<n}\gamma_a\!\!\sum_{\substack{i+j=n-m_a\\ i,j\ge1}}\!\!
\delta_a^{(i)}\delta_a^{(j)\dagger},
\\
K_n^{\rm lin}&=\sum_{a:\,m_a<n}\gamma_a
\left(l_a\delta_a^{(n-m_a)\dagger}+\delta_a^{(n-m_a)}l_a^\dagger\right),
\\
P_n&=\sum_{a:\,m_a=n}\gamma_a\,l_a l_a^\dagger .
\end{aligned}
```

The first part is known from lower orders. The second is linear in the new corrections of the
active channels. The third holds the channels born at order ``n`` and is positive semidefinite.
Matching ``c(\mathcal E_n)`` at every retained order makes ``\mathcal L^{[N]}`` agree with the
expansion through ``\epsilon^N``; the untruncated products of the amplitudes supply a remainder
beyond that order.

## The static slot

The linear part reaches every Hermitian matrix whose block on the dark quotient vanishes, the
quotient of the frame by the span of the active amplitudes ``l_a``. Let ``Q`` project onto it
along that span. Only the dark block constrains the slot, and it gives the dark equation

```math
\Delta_n+\Phi_n(\mathcal S_n)=P_n\succeq0,
\qquad
\Delta_n=Q\left(c(\widehat{\mathcal V}_n)-K_n^<\right)Q^\dagger,
\qquad
\Phi_n(\mathcal S)=Q\,c\!\left([\mathcal L_0,\mathcal S]\right)Q^\dagger .
```

A solution ``\mathcal S_n`` fixes ``P_n``, whose factorization gives the newborn channels. The
remaining bright part of ``c(\mathcal E_n)-K_n^<-P_n`` then determines the corrections
``\delta_a^{(n-m_a)}``. Without dissipation there are no channels, ``\Delta_n`` vanishes, and
``\mathcal S_n=0`` returns the van Vleck coefficients.

The static gauge is searched among maps of GKSL shape,

```math
\mathcal S[\rho]=-i[h,\rho]
+\sum_{\mu\nu}s_{\mu\nu}\left(F_\mu\rho F_\nu^\dagger
-\tfrac12\{F_\nu^\dagger F_\mu,\rho\}\right),
```

with Hermitian ``h`` and ``s`` of either sign, built from frame operators ``F_\mu`` of bounded
polynomial degree. Families of increasing degree are tried in turn.

## Solving the dark equation

The dark equation is an affine positive-semidefinite feasibility problem. It is solved in exact
arithmetic in three steps:

1. **Facial reduction.** A principal block of ``\Delta_n`` that no gauge direction touches must
   already be positive semidefinite, and positivity then forces the rows over its kernel to
   vanish. These linear constraints are imposed until none remain. An indefinite untouched block
   proves that the family admits no solution.
2. **Canonical section and PSD lift.** Within the constrained affine family the least-squares
   point in the frame metric, of minimum gauge norm, is taken. If it is not positive semidefinite,
   rows of ``P_n`` are cancelled in frame order wherever the constraints stay consistent. If free
   directions still remain and the cancelled section is not positive semidefinite, an exact
   Gershgorin positive-definite direction lift is attempted (for both rational and symbolic
   coefficients), followed for rational coefficients by an interior-point search whose rounded
   rational coordinates are accepted only when certified by step 3.
3. **Certificate.** An exact rate-weighted ``LDL^\dagger`` factorization certifies
   ``P_n=\sum_j\gamma_j l_j l_j^\dagger`` with rational or rational-function rates and no square
   roots. Its columns are the newborn amplitudes.

The solution of the dark equation is not unique. The canonical section fixes one representative
given the frame order, and the spectrum through the retained order does not depend on the choice.

## Retained data and obstructions

The GKSL normal form and positive completion answer different questions. Completion keeps every
retained van Vleck coefficient and chooses only the omitted orders. The normal form keeps the
retained spectrum and changes the retained coefficients wherever some ``\mathcal S_n\neq0``,
compensating in the micromotion. For a driven Kerr oscillator with loss the normal form equals
the van Vleck coefficients through ``\epsilon^3``. At ``\epsilon^4`` a static gauge is needed and
a channel ``a^2-2a^\dagger a`` is born.

A static gauge of low polynomial degree need not exist at every order. For the same Kerr
oscillator the dark equation at ``\epsilon^6`` has no solution in any polynomial family of degree
at most three.

## Terminal isospectral gauge

When no polynomial static gauge exists at the last retained order ``N``, a formal (non-polynomial)
static gauge ``\mathcal S_N`` solving ``[\mathcal L_0, \mathcal S_N] = \Delta_N`` still leaves the
effective generator GKSL and preserves the van Vleck spectrum through ``\epsilon^N``, provided the
defect ``\Delta_N = \mathcal E_N - \widehat{\mathcal V}_N`` lies in
``\operatorname{Ran}(\operatorname{ad}_{\mathcal L_0})``.

For a single bosonic mode whose period-averaged generator is a number-diagonal ladder plus
multi-photon loss,

```math
\mathcal L_0[\rho]
= \mathcal L_0^{\mathrm{diag}}[\rho] + \sum_{p \ge 1} \kappa_p\, a^p \rho (a^\dagger)^p,
\qquad
\mathcal L_0^{\mathrm{diag}}(|m\rangle\langle m'|) = \lambda(m, m') |m\rangle\langle m'|,
```

with ``\kappa_1 > 0`` and ``\kappa_p > 0``, the biorthogonal eigenvectors ``R_{m,m'}`` and
``L_{m,m'}`` of ``\mathcal L_0`` factor out exact falling and rising factorials of ``(m, m')``.
The first-order eigenvalue shift

```math
\ell_{m,m'}(\Delta_N) = \langle L_{m,m'}, \Delta_N(R_{m,m'}) \rangle
= \frac{P_{\Delta_N}(m, m')}{Q(m, m')}
```

is therefore an exact bivariate rational function of ``(m, m')`` across the entire Fock lattice
``\mathbb Z_{\ge 0}^2``. Setting every monomial coefficient of the numerator polynomial
``P_{\Delta_N}(m, m')`` to zero enforces ``\ell_{m,m'}(\Delta_N) = 0`` identically for all
``(m, m') \in \mathbb Z_{\ge 0}^2``, over both rational and symbolic parameters.

Together with a global non-resonance certificate ensuring ``\lambda(m, m') \neq \lambda(n, n')``
between all Fock levels coupled by ``\Delta_N`` (for a quadratic Kerr oscillator with single-photon
loss, ``c_1 + c_2 S \neq 0`` for every integer ``S \ge 1``), vanishing of ``P_{\Delta_N}`` proves
``\Delta_N \in \operatorname{Ran}(\operatorname{ad}_{\mathcal L_0})`` formally. For the driven Kerr
oscillator with loss at ``\epsilon^6``, this yields two exact newborn channels, heating
``\mathcal D[a^\dagger]`` at rate ``F^4 \kappa \chi^2 / (8 \omega^6)`` and two-photon dephasing
``\mathcal D[a^{\dagger 2} a^2]`` at rate ``72 F^2 \kappa \chi^4 / \omega^6``, while matching the
Floquet quasienergies through ``\epsilon^6``. Because the corresponding static generator
``\mathcal S_N`` is non-polynomial, no finite polynomial micromotion is defined at the terminal
order ``N``.

Any obstruction where neither a polynomial static gauge nor a certified terminal isospectral gauge
exists is reported rather than approximated.

## Exact solver stack and extended engines

At each order ``n``, the static slot dispatches through a tiered exact hierarchy before falling
back to a formal terminal oracle at the last retained order ``N``:

1. **Primal polynomial static gauge.** Searches HP/TP GKSL static generators of bounded polynomial
   degree (with optional active-anchored higher-degree directions and active-catalyzed birth when
   `catalyst` is enabled). All exact rational solves, RREF, nullspaces, and matrix products use
   FLINT (`Nemo.QQMatrix` / `ZZMatrix`) with rowwise denominator clearing and interleaved complex
   realification. The convex dark-quotient feasibility solver performs coordinate and rotated
   common-kernel facial reduction, minimal-rank face snapping, and exact-certified interior-point
   search with `FarkasCertificate` infeasibility certificates.
2. **Prosen third-quantization quadratic engine.** When ``\mathcal L_0`` is an arbitrary ``M``-mode
   quadratic bosonic generator (including squeezing, thermal or squeezed baths, beam splitters,
   linear drives, resonances, and Jordan blocks), an exact Lyapunov similarity transforms
   ``\mathcal L_0`` to normal form and solves ``[\mathcal L_0, \mathcal S_n] = \Delta_n``
   explicitly on finite bi-degree blocks, preserving full polynomial micromotion at every order.
3. **Exact finite-level Frobenius Sylvester engine.** For arbitrary pure finite-level systems
   (`NLevelSpace` / `PauliSpace`, ``d \ge 3``) with arbitrary coherent couplings, resonances, or
   multi-steady-state decoherence-free subspaces, an ``O(d^6)`` Frobenius rational canonical form
   and univariate Bézout `gcdx` companion Sylvester solver construct the exact dual commutant,
   solve ``[\mathcal L_0, \mathcal S_n] = \Delta_n`` explicitly, and project onto Hermitian- and
   trace-preserving static gauges.
4. **Extended algebraic terminal oracles.** At the last retained order ``N``, certified infinite-
   dimensional ladders beyond single-mode loss are solved through exact spectral invariants:
   thermal Kerr with optional pure dephasing (via univariate-in-``q`` quadratic-extension
   ``\mathfrak{su}(1,1)`` invariants), factorized multi-mode bosonic ladders, acyclic or
   cyclic/thermal dispersive cavity-qubit ladders, and the Jaynes–Cummings ladder over
   ``\mathbb Q(N, N')``.

## Linear parameter cones and tiered positivity

With symbolic parameters, `GKSLNormalForm` certifies signs of rational functions in `ParameterScalar`
over the declared sign region through a tiered exact pipeline: constant-sign monomial check,
positive-orthant sample refutation, exact univariate Sturm chains on ``(0, \infty)``, Pólya
simplex multipliers, multivariate quadratic sum-of-squares via exact `LDL^\dagger`, and
irreducible-factor sign analysis.

Passing linear inequalities via `assumptions = (κ_down - κ_up, Δ - χ)` restricts the parameter
space to a rational simplicial cone ``H p \in \mathbb R_{>0}^v`` with exact rational inverse
``p = M u``. Every internal symbolic computation runs in the positive cone coordinates ``u``,
and all lifted coefficients, `positivity_conditions`, and `regularity_conditions` are mapped back
to the original physical parameters.

## Certified float backend and provenance certificates

For larger finite-level numeric models where exact rational arithmetic grows costly, passing
`arithmetic = CertifiedFloat(; rtol=1e-10)` switches the static slot to a `ComplexF64` LAPACK
Schur and triangular Bartels–Stewart solver with exact orthogonal HP/TP projection and barrier
PSD search. Every retained order is certified a posteriori against the Sylvester commutator error,
GKSL reconstruction error, and Kossakowski eigenvalue bound relative to `rtol`; any failure throws
rather than returning an uncertified generator.

Every `GKSLNormalForm` expansion carries a [`GKSLCertificate`](@ref) accessible via
[`certificate`](@ref), recording the arithmetic backend, the per-order solver engine, micromotion
coverage, formal-terminal flag, certified residual bound, catalyst weight, and cone assumptions.
[`certified_cp_threshold`](@ref) returns `0 // 1` for the finite GKSL normal form and, with
`truncated=true` on a numeric rational expansion, computes an exact Sturm-certified lower bound
``\omega_{\mathrm{CP}}`` above which the raw order-``N`` truncated Kossakowski series is positive
semidefinite.

See [Floquet expansion](@ref) for the user workflow.

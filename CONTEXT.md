# FloquetExpansions.jl

Shared vocabulary for symbolic high-frequency expansions of periodically driven quantum systems.

## Dynamics

**Periodically driven Lindblad system**:
An open quantum system whose Lindblad generator varies periodically with time.

**Lindblad generator**:
A density-operator generator written as a Hamiltonian action plus dissipative channels with physically valid rates. Represented by SecondQuantizedAlgebra's `Lindbladian`, which is a form and does not itself check the rates.
_Avoid_: using this term for a finite-order effective result unless its Lindblad form is known.

**Liouvillian**:
A linear map that generates or approximates density-operator evolution; it need not have Lindblad form. Represented by SecondQuantizedAlgebra's `SuperOperator`, a collected sum of sandwiches ``ρ ↦ cAρB``.
_Avoid_: treating every Liouvillian as completely positive.

**Hamiltonian action**:
The coherent contribution ``-i[H, ρ]`` to a density-operator generator.

**Dissipator**:
The map ``D[J](ρ) = JρJ† - (J†Jρ + ρJ†J)/2`` associated with a jump operator.

**Dissipative channel**:
A jump operator ``J`` and a real, nonnegative scalar rate contributing ``γD[J]``. SecondQuantizedAlgebra normalizes a channel by moving the numeric content of ``J`` into ``γ``, so a complete collapse amplitude and a bare jump with a rate are one channel. A symbolic rate expression is asserted nonnegative as a whole.
_Avoid_: distinguishing collapse operators from rate-weighted jumps.

**Time-dependent dissipative channel**:
A dissipative channel whose operator or scalar rate varies periodically with the drive.

## Floquet expansion

**Periodic generator**:
A time-periodic generator expressed through Fourier harmonics in a drive-frequency basis.
_Avoid_: `PeriodicOperator`, the superseded Hamiltonian-only name.

**Van Vleck expansion**:
The high-frequency expansion in the van Vleck gauge, separating a periodic generator into a time-independent effective generator and periodic micromotion.
_Avoid_: treating van Vleck as a method applied in some other gauge; it is the gauge, and the method is the expansion algorithm.

**Van Vleck pair**:
The effective generator and the micromotion generator of the van Vleck gauge, taken together. The zero-average condition fixes the pair uniquely, which is why every expansion algorithm for that gauge must return it.

**Gauge**:
The convention fixing the free integration constant of the micromotion generator, and with it which effective generator and micromotion a Floquet expansion represents. The van Vleck gauge requires the micromotion generator to have zero period average; the Floquet–Magnus gauge anchored at ``t_0`` requires the micromotion generator to vanish at ``t_0``.

**Floquet–Magnus gauge**:
The stroboscopic gauge anchored at an initial time ``t_0`` by ``\mathcal{K}(t_0) = 0``. Its effective generator is the logarithm of the one-period evolution starting at ``t_0``, related to the van Vleck effective generator by the static similarity ``e^{\mathcal{K}_{\mathrm{VV}}(t_0)} \mathcal{G}_{\mathrm{VV}} e^{-\mathcal{K}_{\mathrm{VV}}(t_0)}``, and depends on ``t_0`` (the drive's initial phase). Selected by `FloquetMagnus(t0)` (defaulting to `t_0 = 0`).
_Avoid_: calling Floquet–Magnus an expansion algorithm; it is a gauge that both `HoriDeprit` and `BlochFeshbach` compute.

**Brillouin–Wigner gauge**:
The Bloch wave-operator gauge defined by intermediate normalization ``\langle \Omega \rangle = 1``, equivalently ``\langle e^{\mathcal{K}} \rangle = 1``. Its effective generator is the Bloch effective generator ``\mathcal{B}`` and its micromotion generator is ``\mathcal{K}_{\mathrm{BW}} = \log \Omega``. It is phase independent and isospectral to the van Vleck gauge, but is not a Lie series, is generally non-Hermitian for Hamiltonians from order ``\omega_d^{-2}``, and breaks GKSL form for Liouvillians even under purely unitary driving. Selected by `BrillouinWigner()`.

**Des Cloizeaux gauge**:
The gauge defined by ``\langle \sinh \mathcal{K} \rangle = 0`` (equivalently ``\langle e^{\mathcal{K}} \rangle = \langle e^{-\mathcal{K}} \rangle``), giving static factor ``N = \langle \Omega^{-1} \rangle^{1/2}`` and effective generator ``S_{\mathrm{bi}}^{1/2} \mathcal{B} S_{\mathrm{bi}}^{-1/2}`` with ``S_{\mathrm{bi}} = \langle \Omega^{-1} \rangle^{-1}``. For Hamiltonians it equals des Cloizeaux's Hermitianization ``S^{1/2} H_{\mathrm{BW}} S^{-1/2}`` (``S = \langle \Omega^\dagger \Omega \rangle``); for Liouvillians it is the trace-annihilating, Hermiticity-preserving biorthogonal generalization. It agrees with the van Vleck gauge through order ``\omega_d^{-2}`` and first differs at order ``\omega_d^{-3}``. Selected by `DesCloizeaux()`.

**Cayley gauge**:
The gauge defined by ``\langle 2 \tanh(\mathcal{K}/2) \rangle = 0``, setting the period average of the Cayley transform ``\mathcal{C} = 2(\mathcal{M} - 1)(\mathcal{M} + 1)^{-1}`` to zero. It preserves Hermiticity for Hamiltonians and trace annihilation plus Hermiticity preservation for Liouvillians, agrees with the van Vleck gauge through order ``\omega_d^{-2}``, and first differs at order ``\omega_d^{-3}``. Selected by `Cayley()`.

**Observable-aligned gauge**:
The generalized Rahav gauge for a Hermitian observable ``O``, obtained from the van Vleck expansion by a static similarity ``\mathcal{W} = e^{\mathcal{S}}`` chosen order by order to eliminate the ``\operatorname{im}(\operatorname{ad}_O)`` component of ``\langle \mathcal{D}(O) \rangle - O`` in closed systems (enforcing ``[O, \langle \mathcal{D}(O) \rangle] = 0`` for bounded/discrete observables and exact ``\langle \mathcal{D}(O) \rangle = O`` for canonical `PhaseSpace` quadratures), and additionally cancelling the remaining ``\ker(\operatorname{ad}_O)`` defect in open systems via a trace-preserving, Hermiticity-preserving static superoperator so ``\langle \mathcal{D}^\dagger(O) \rangle = O``. Selected by `ObservableGauge(O)`.

**Birkhoff normal form**:
The static-similarity gauge that eliminates all non-resonant terms in ``\operatorname{im}(\operatorname{ad}_Q)`` of the effective generator with respect to a semisimple grading operator ``Q`` (defaulting to ``H_0``), so that ``[Q, \mathcal{G}_{\mathrm{eff}}] = 0`` through every retained order. Selected by `BirkhoffNormalForm()` or `BirkhoffNormalForm(Q)`.

**Block-diagonal gauge**:
The static-similarity gauge for a Hermitian projector ``P`` (``P^2 = P``) that eliminates couplings between ``P`` and ``Q = I - P`` in the effective Hamiltonian (Floquet Schrieffer–Wolff block diagonalization) or between the slow subspace ``P \rho P`` and its fast complement in a finite-level effective Liouvillian (Floquet adiabatic elimination). Selected by `BlockDiagonal(P)`.

**Composite gauge**:
The sequential composition of an inner gauge followed by an outer static-similarity gauge (``W = W_{\mathrm{outer}} W_{\mathrm{inner}}``). Selected by `CompositeGauge(outer, inner)`.

**GKSL normal form**:
The gauge whose micromotion is the van Vleck micromotion followed by a static similarity ``W = e^{S}``, with the order-``n`` static gauge ``S_n`` fixed by a normal-form condition on the dark Kossakowski quotient so that every truncation of the effective generator is of GKSL form. It has the van Vleck spectrum through the retained order and equals the van Vleck gauge wherever every ``S_n`` vanishes. Selected by `GKSLNormalForm`.
_Avoid_: calling it a van Vleck expansion or a positive completion; it changes the retained coefficients, and completion never does.

**Sign region**:
The simplicial cone of symbolic parameters in which a GKSL normal form with symbolic coefficients holds: the drive frequency positive, every parameter positive except those declared negative, and any linear homogeneous positivity assumptions satisfied. Every sign decision of the construction must be fixed throughout it.

**Expansion algorithm**:
The procedure that computes the coefficients a gauge fixes. Algorithms for the same gauge produce identical retained effective components and micromotion; they differ only in intermediate quantities and cost.
_Avoid_: calling an algorithm a gauge, or confusing it with a positive-completion algorithm, which changes the finite effective generator.

**Hori–Deprit algorithm**:
The Lie-transform expansion algorithm, which solves for the micromotion generator order by order through nested commutators of drive harmonics.

**Bloch/Feshbach algorithm**:
The wave-operator expansion algorithm, which solves the Bloch equation for a periodic wave operator and a Bloch effective generator, then normalizes both to the gauge's micromotion and effective generator.

**Model space**:
The zero Fourier sector, onto which ``P`` projects, retained when the driven problem is reduced to a time-independent one. Its complement, projected onto by ``\bar P = 1 - P``, holds the nonzero harmonics.
_Avoid_: writing ``Q`` for the complement, which is the quasienergy operator or the no-jump generator; confusing ``P`` with the state-space projector of the block-diagonal gauge.

**Floquet homological operator**:
The derivative ``\partial_\tau`` with ``τ = ωt``, inverted on zero-average quantities by ``(\partial_\tau^{-1}X)_m = (i/m) X_m``. Its inverse eliminates the nonzero harmonics, and every expansion algorithm applies it.
_Avoid_: calling it the homological operator without qualification where the static one is also in play.

**Static homological operator**:
The map ``S \mapsto [\mathcal L_0, S]`` acting on the static gauge inside the model space, read on the dark Kossakowski quotient as ``Φ_n``. The GKSL normal form solves the dark equation ``Δ_n + Φ_n(S_n) = P_n`` with it, after the Floquet homological operator has removed the harmonics of that order.
_Avoid_: calling its solution a Bloch/Feshbach projection, or reading its small denominators as drive resonances.

**Wave operator**:
A periodic map with unit period average that carries solutions of a constant generator into solutions of the driven dynamics.

**Bloch effective generator**:
The constant generator paired with a wave operator. It is similar to the van Vleck effective generator and shares its quasienergies, but it is a different representative and is not Hermitian in general for a Hamiltonian.
_Avoid_: calling it the effective generator, which is always the gauge's representative.

**Static factor**:
The constant ``N`` that renormalizes a wave operator to the van Vleck gauge through ``ΩN = e^{Λ}`` with ``⟨Λ⟩ = 0``. The van Vleck effective generator is its similarity transform ``N⁻¹BN`` of the Bloch effective generator.

**Connected logarithm**:
The periodic logarithm ``Λ`` of the renormalized wave operator ``ΩN``. It has zero period average and contains only nested commutators of drive harmonics, so it is the van Vleck micromotion generator.
_Avoid_: calling it the logarithm of the wave operator, which differs from it by the static factor.

**Floquet expansion**:
The finite-order result of applying a high-frequency expansion to a periodic generator, including its retained effective-generator coefficients, micromotion, and completion state.

**Effective generator**:
The time-independent generator that approximates the slow dynamics after the expansion. For an uncompleted Floquet expansion this is the raw algebraic truncation; for a positively completed expansion it is the selected finite positive continuation; for a GKSL normal form it is the finite generator assembled from the graded channels.

**Effective component**:
A retained order-by-order coefficient of the Floquet effective generator. Positive completion does not rewrite retained effective components.

**Finite-order effective generator**:
A truncated algebraic result that may not retain Lindblad form or complete positivity.

**Micromotion**:
The periodic transformation that relates the original time-dependent dynamics to the effective dynamics; its generator need not be unitary for dissipative systems. Positive completion of the effective generator does not modify retained micromotion through the controlled perturbative order.
_Avoid_: calling dissipative micromotion a unitary kick operator.

**Dissipative quasienergy**:
A generally complex eigenvalue of the energy-like Floquet-Liouville operator for a periodically driven open system; its real part describes oscillation while its imaginary part describes decay or growth, and it is defined modulo the drive frequency.
_Avoid_: assuming dissipative quasienergies are real or that every Liouvillian is completely positive.

## Period map

**Period map**:
The evolution map of a periodically driven system over one drive period, from ``t = 0`` to ``t = T = 2π/ω``. For a Lindblad system it is completely positive and trace preserving whether or not it has a time-independent GKSL logarithm. Built by `period_map` as a `PeriodMap`, which holds the Hamiltonian and jump channels and is not expanded.
_Avoid_: calling it an effective generator, or assuming it has a GKSL logarithm.

**GKSL logarithm**:
A time-independent GKSL generator ``\mathcal L`` with ``Φ_T = e^{T\mathcal L}``. A period map that has one is GKSL embeddable, and only on such a branch does an effective generator describe the stroboscopic dynamics. It is the stroboscopic generator at ``t = 0`` and equals the effective generator of a gauge only after that gauge's micromotion at ``t = 0`` is undone.
_Avoid_: assuming every period map has one, or identifying it with a van Vleck or GKSL normal-form effective generator.

**Period-map expansion**:
The Floquet expansion of a period map in powers of ``1/ω``, returned by `floquet_expansion` on a `PeriodMap` as a `PeriodMapExpansion`. It is a superoperator built from squared jump amplitudes, completely positive at every drive frequency and trace preserving through the retained order. Its gauge fixes the Floquet frame of the no-jump evolution and does not change the result; every ``(L, f)`` gauge with ``t_0 = 0`` is accepted.
_Avoid_: calling the expansion the exact period map, or assuming it is exactly trace preserving.

**Jump amplitude**:
The operator-valued amplitude of one quantum-jump record of the period, ``U₀(T, t_q) L_{a_q}(t_q) ⋯ L_{a_1}(t_1) U₀(t_1, 0)``, with ``U₀`` the no-jump propagator. A record with ``q`` jumps enters the period map at order ``ω^{-q}`` or beyond. The retained amplitudes, as functions of the fractional jump times, are the continuous Kraus operators returned by `jump_amplitudes`.
_Avoid_: using it for a graded native channel, which parameterizes a generator rather than a map.

**No-jump generator**:
The non-Hermitian generator ``Q = -iH - ½ Σ_a γ_a L_a† L_a`` of the evolution between jumps. Its expansion is the Floquet frame of the period-map expansion.

**Trace defect**:
``Φ†(1) - 1`` of a period-map expansion ``Φ``. It vanishes through the retained order, and ``ρ ↦ Φ(SρS)`` with ``S = (1 + D)^{-1/2}`` is exactly trace preserving wherever ``1 + D`` is positive definite.

## GKSL coordinates and positive completion

**Jump basis**:
An ordered finite set of jump operators ``(F₁, …, F_q)`` used to represent the dissipative Hermitian form. The basis need not be complete, traceless, or Hilbert-Schmidt orthonormal. Ordering and scaling are part of the representation and affect coordinate matrices, deterministic pivot choices, and channel gauge. The basis also selects the positive continuation beyond the retained order. `Gram()` is the perturbative Cholesky gauge (graded LDL†, lower triangular factor coefficients in the active block). Its completion is invariant under lower-triangular basis changes, rescaling included, but depends on basis ordering whenever the active block has rank at least two with off-diagonal data. `Spectral()` depends on the coordinate inner product of the basis, so rescaling one basis operator changes it. Retained coefficients and positivity do not depend on the basis. The type is SecondQuantizedAlgebra's `JumpBasis`, which takes operators modulo the identity and with finite-level completeness applied.
_Avoid_: "dissipative frame", the former name; treating two differently ordered bases as identical merely because they span the same subspace.

**Kossakowski matrix**:
The Hermitian coordinate matrix ``d`` of the dissipative form in a specified jump basis. It is representation dependent, while positive semidefiniteness and inertia are preserved by nonsingular congruence.

**Positive completion**:
An explicit post-processing step that selects a finite positive Kossakowski continuation while preserving every retained Floquet coefficient. It is not implicit in `floquet_expansion` and is generally nonunique beyond the retained order.

**Completion state**:
The type-level state carried by a `FloquetExpansion`, distinguishing an uncompleted expansion from a selected positive continuation. Completing an already completed expansion is an error, as is completing a GKSL normal form, which carries its own finite generator.

**Gram completion**:
An algebraic positive-completion algorithm that constructs a graded Gram factor ``B`` with retained coefficient matching ``Π_N(BB†) = d^[N]`` and uses the untruncated finite product ``BB†`` as the positive continuation. The construction uses Hermitian congruence, graded ``LDL†`` factorization, and recursive Feshbach/Schur reduction rather than symbolic eigendecomposition.

**Spectral completion**:
A perturbative spectral/HCM positive completion that follows decay-rate branches in a restricted spectral basis and square-completes retained rates. It is an independent realization and validation oracle rather than a prerequisite for Gram completion.

**Gram factor**:
A matrix ``B`` satisfying ``d = BB†`` for a positive Kossakowski form. Right-unitary/isometric rotations of its columns are jump-channel gauge transformations and leave ``d`` unchanged.

**Channel freedom**:
The unitary mixing of the jump operators of a Lindblad generator, or of the Kraus operators of a map, that leaves the generator or map unchanged. It is separate from the gauge, which changes the effective generator together with the micromotion, and from the static gauge ``S_n`` of the GKSL normal form.
_Avoid_: calling it a gauge without saying which channels it mixes.

**Active dissipative sector**:
The nondegenerate quotient of the leading dissipative Hermitian form after removing its radical. It contains channels already open at the current perturbative grade.

**Dark sector**:
The radical of the current leading dissipative Hermitian form. Its directions have no rate at that grade and are resolved at higher grades through the reduced residual form.

**Feshbach residual**:
For a reduced block form ``d = [A X; X† C]`` with active ``A``, the induced dark-sector Hermitian form ``Σ = C - X†A⁻¹X``. It determines whether dark directions open, remain unresolved beyond truncation, or obstruct a positive continuation.

**Graded native channel**:
A graded jump amplitude of the GKSL normal form, ``R_α(ε) = ε^{ν_α} Σ_k ε^k R_{α,k}`` with onset grade ``ν_α = n/2`` for a channel whose rate first appears at generator order ``n``. Its coefficients are state of the BF/HD recurrence, not the output of positive completion. A channel is active, and spans the bright space, from the order after its birth.

**Dissipative onset filtration**:
The nested sequence of dark sectors exposed by recursively resolving Feshbach residuals. Its successive quotients collect channels that open at successive perturbative orders and replace perturbative eigenvalue branches as the general algebraic organizing structure.

**Positivity condition**:
A symbolic inequality required for a completion to be nonnegative when it cannot be established from structural algebra or inherited physical rate assertions.

**Regularity condition**:
A nonzero condition defining the fixed-rank parameter stratum on which a symbolic factorization is valid, for example an active pivot used in division or a scalar series square root.

**Microscopic dissipative provenance**:
Internal information retained only when `floquet_expansion` receives a `Lindbladian`, read from its diagonal channels and used to seed automatic jump-basis discovery and physical rate assumptions. A `SuperOperator` input and `PeriodicGenerator` algebra remain provenance-free.

**Completion factorization**:
Algorithm-specific diagnostic data retained by a completed Floquet expansion and exposed through `factorization`. Gram data include the graded factor, onset information, and compact active/dark history; spectral data include completed branch rates, perturbative vectors/amplitudes, and onset information.

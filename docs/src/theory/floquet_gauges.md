```@meta
CurrentModule = FloquetExpansions
CollapsedDocStrings = true
```

# [Floquet gauges](@id floquet-gauges-theory)

A Floquet decomposition writes the driven evolution as

```math
\mathcal{V}(t, 0) = \mathcal{M}(t)\, e^{t\mathcal{G}_{\mathrm{eff}}}\, \mathcal{M}(0)^{-1},
\qquad
\mathcal{M}(t) = e^{\mathcal{K}(t)},
```

with a time-independent effective generator ``\mathcal{G}_{\mathrm{eff}}`` and a periodic
micromotion map ``\mathcal{M}(t)``. This split is not unique: for any invertible
time-independent formal series ``W = e^{\mathcal{S}}`` in ``1/\omega_d``, the transformed pair

```math
\mathcal{M}'(t) = \mathcal{M}(t) W,
\qquad
\mathcal{G}'_{\mathrm{eff}} = W^{-1} \mathcal{G}_{\mathrm{eff}} W
```

generates the same evolution ``\mathcal{V}(t, 0)`` and has the same quasienergy spectrum. Fixing
the free static factor ``W`` defines a Floquet gauge. For usage and selection guidance, see
[Gauges](@ref gauges-manual).

Throughout, the Fourier convention is ``\mathcal{G}(t) = \sum_m \mathcal{G}_m e^{-im\omega_d t}``
and the order indexing follows
[High-frequency expansion](@ref high-frequency-expansion-theory).

## Free-algebra ``(L, f)`` gauges

Every algebra-agnostic gauge is specified by a normalized linear time functional ``L`` (with
``L[1] = 1``) and a formal power series ``f(x) = x + \sum_{p \ge 2} f_p x^p`` through the
normalization condition

```math
L\bigl[f(\mathcal{K})\bigr] = 0,
\qquad
L[X] = X_0 + \sum_{m \neq 0} w_m e^{-im\omega_d t_0} X_m.
```

Writing ``\mathcal{M} = e^{\mathcal{K}} = 1 + A`` and ``g(1 + u) = f(\log(1 + u)) = u + \sum_{p \ge 2} g_p u^p``,
the same condition reads ``L[g(\mathcal{M})] = 0``. Both the Lie-transform recursion and the
wave-operator recursion fix the order-``n`` static integration constant directly from these
coefficients.

| Gauge | ``L`` | ``f(x)`` | Series type | Closed H | Open L |
| --- | --- | --- | --- | --- | --- |
| Van Vleck | ``\langle \cdot \rangle`` | ``x`` | Lie series | Hermitian | TP and HP |
| Floquet–Magnus | ``\delta_{t_0}`` | ``x`` | Lie series | Hermitian | TP and HP |
| Brillouin–Wigner | ``\langle \cdot \rangle`` | ``e^x - 1`` | Associative | Non-Hermitian from ``\omega_d^{-2}`` | TP and HP |
| Des Cloizeaux | ``\langle \cdot \rangle`` | ``\sinh x`` | Associative | Hermitian | TP and HP |
| Cayley | ``\langle \cdot \rangle`` | ``2 \tanh(x/2)`` | Associative | Hermitian | TP and HP |

Three structural properties organize this family:

1. **Lie-series uniqueness.** For the period average ``L = \langle \cdot \rangle``, the van Vleck
   gauge ``f(x) = x`` is the unique choice whose effective generator and micromotion generator
   are Lie series (pure nested commutators of the drive harmonics), preserving linked-cluster
   additivity [Eckardt2015, Bukov2015](@cite). For ``f(x) = x``, any normalized real functional
   ``L`` (such as evaluation at ``t_0`` for Floquet–Magnus [Casas2001, Blanes2009](@cite))
   produces a Lie series.
2. **Hermiticity and open-system structure.** A gauge simultaneously preserves Hermiticity for
   Hamiltonians and trace annihilation plus Hermiticity preservation (TP/HP) for Liouvillians if
   and only if ``L`` is real (``w_{-m} = \overline{w_m}``) and ``f`` is a real odd function
   (``f(-x) = -f(x)``). Every odd ``f`` agrees with the van Vleck gauge through order
   ``\omega_d^{-2}`` and first differs at order ``\omega_d^{-3}`` by
   ``f_3 [\langle (\mathcal{K}_{\mathrm{VV}}^{(1)})^3 \rangle, \mathcal{G}_0]``.
3. **Biorthogonal des Cloizeaux normalization.** Imposing ``\langle \sinh \mathcal{K} \rangle = 0``
   on the Bloch wave operator ``\Omega`` yields the closed-form static factor
   ``N = \langle \Omega^{-1} \rangle^{1/2}``, with biorthogonal metric
   ``S_{\mathrm{bi}} = \langle \Omega^{-1} \rangle^{-1}`` and effective generator
   ``S_{\mathrm{bi}}^{1/2} \mathcal{B} S_{\mathrm{bi}}^{-1/2}``. For Hermitian Hamiltonians,
   ``\Omega^{-1} = \Omega^\dagger`` reduces this to des Cloizeaux's polar Hermitianization
   ``S = \langle \Omega^\dagger \Omega \rangle`` [DesCloizeaux1960, Kvaal2008,
   Mikami2016Brillouin](@cite). For non-Hermitian Hamiltonians and Liouvillians, the biorthogonal
   form requires no adjoint, preserves ``\mathcal{PT}`` and ``\eta``-pseudo-Hermitian symmetries,
   and preserves trace annihilation on non-unital open systems.

Because every step of the ``(L, f)`` family uses only the associative product and commutator,
all ``(L, f)`` gauges apply identically to non-Hermitian bare Hamiltonians (such as
``\mathcal{PT}``-symmetric, ``\eta``-pseudo-Hermitian, exceptional-point, and no-jump
generators). In the Floquet–Kraus one-period map expansion, static gauge factors ``W`` and
``W^{-1}`` cancel telescopically inside each truncated jump amplitude, so every ``t_0 = 0``
``(L, f)`` gauge produces the exact same period map; see
[Floquet–Kraus period map](@ref floquet-kraus-theory).

## Observable-aligned (generalized Rahav) gauge

In the van Vleck frame, a Hermitian observable ``O`` is dressed by the micromotion as
``\mathcal{D}_{\mathrm{VV}}(O, t) = e^{i\operatorname{ad}_{K_{\mathrm{VV}}(t)}}(O)`` in closed
systems and ``\mathcal{D}_{\mathrm{VV}}^\dagger(O, t) = e^{\mathcal{K}_{\mathrm{VV}}(t)^\dagger}(O)``
in the Heisenberg picture of open systems. Its period average generally deviates from ``O``
starting at order ``\omega_d^{-2}``.

Applying a static similarity ``W = e^{-iS}`` (closed) or ``\mathcal{W} = e^{\mathcal{S}}`` (open)
transforms the period-averaged dressed observable as

```math
\langle \mathcal{D}(O) \rangle = e^{i\operatorname{ad}_S} \langle \mathcal{D}_{\mathrm{VV}}(O) \rangle,
\qquad
\langle \mathcal{D}^\dagger(O) \rangle = e^{\mathcal{S}^\dagger} \langle \mathcal{D}_{\mathrm{VV}}^\dagger(O) \rangle.
```

A single principle unifies bounded, unbounded, and open-system observables: eliminate the
``\operatorname{im}(\operatorname{ad}_O)`` component of ``\langle \mathcal{D}(O) \rangle - O``
order by order using ``S_n = -i \operatorname{ad}_O^+(R_n)``, and in open systems cancel the
remaining ``\ker(\operatorname{ad}_O)`` defect with a minimal TP/HP static superoperator.

- **Bounded and discrete closed-system observables.** For finite-dimensional or bounded
  observables, unitary conjugation cannot satisfy ``\langle \mathcal{D}(O) \rangle = O`` because
  averaging contracts the eigenvalues of ``O``. Minimizing the time-averaged distortion
  ``\langle \|W^\dagger \mathcal{D}_{\mathrm{VV}}(O, t) W - O\|_2^2 \rangle`` yields the exact
  stationarity condition ``[O, \langle \mathcal{D}(O) \rangle] = 0``. Choosing
  ``S_n = -i \operatorname{ad}_O^+(R_n)`` enforces this commutation cutoff-free for involutory
  observables (``O^2 = \alpha I``) and semisimple gradings (bosonic number, spin/Pauli axis,
  and diagonal finite-level operators) while keeping ``H_{\mathrm{eff}}`` Hermitian.
- **Canonical phase-space coordinates.** For ``O = \hat{x}`` or ``O = \hat{p}`` with
  ``[\hat{x}, \hat{p}] = i``, the derivation ``\operatorname{ad}_{\hat{x}} = i \partial_p`` is
  surjective on polynomials. The same rule therefore eliminates the full defect and enforces the
  exact Rahav condition ``\langle \mathcal{D}(\hat{x}) \rangle = \hat{x}`` to arbitrary order
  [Rahav2003](@cite).
- **Open systems.** Non-unitary TP/HP static similarities lift finite-dimensional spectral
  shrinkage: combining the unitary alignment ``\mathcal{S}_n^{\mathrm{unit}} = \operatorname{ad}_{-i H_n}``
  with a minimal TP/HP dissipator combination solving ``\mathcal{S}_n^{\mathrm{diss},\dagger}(O) = -\Delta_n``
  enforces exact ``\langle \mathcal{D}^\dagger(O) \rangle = O`` to every retained order.

## Structural normal-form and composite gauges

Algebra-aware static similarities can also impose structural normal forms directly on
``\mathcal{G}_{\mathrm{eff}}``:

- **Birkhoff–Gustavson normal form.** Given a semisimple grading ``Q`` commuting with the
  averaged Hamiltonian ``H_0``, eliminating the ``\operatorname{im}(\operatorname{ad}_Q)``
  component of the order-``n`` effective residual through ``i[S_n, H_0] = -\Pi_{\operatorname{im}(\operatorname{ad}_Q)}(R_n)``
  yields ``[Q, H_{\mathrm{eff}}] = 0`` cutoff-free whenever every ``Q``-changing term has a
  nonzero ``\operatorname{ad}_{H_0}`` eigenvalue [Murdock2003](@cite). A vanishing denominator
  witnesses an exact resonance. For open systems with purely coherent ``\mathcal{L}_0``, the same
  divisor removes non-secular superoperator terms so that ``[\operatorname{ad}_{-iQ}, \mathcal{L}_{\mathrm{eff}}] = 0``.
- **Block diagonalization (closed and open).** Given a Hermitian projector ``P`` (``P^2 = P``)
  and complement ``Q = I - P``:
  - For a closed Hamiltonian with block-diagonal ``H_0`` and separated block spectra, solving
    ``H_0^{PP} S_n^{PQ} - S_n^{PQ} H_0^{QQ} = -i R_n^{PQ}`` eliminates all ``P``–``Q`` couplings
    in ``H_{\mathrm{eff}}`` order by order (Floquet Schrieffer–Wolff block diagonalization
    [SchriefferWolff1966, Bravyi2011, Wang2024Floquet, ArayaDay2025](@cite)).
  - For a finite-level Liouvillian where the slow subspace ``P \rho P`` is invariant under
    ``\mathcal{L}_0`` and spectrally separated from its fast complement (for example, rapid
    dissipative decay from ``Q`` into ``P``), solving the exact slow–fast Sylvester equations
    decouples the slow and fast invariant subspaces while preserving trace annihilation and
    Hermiticity (Floquet adiabatic elimination [Kessler2012, Macieszczak2016](@cite)).
- **Gauge composition.** Because static gauge transformations form a group under multiplication,
  applying an outer static gauge ``W_{\mathrm{outer}}`` on top of any inner gauge
  ``W_{\mathrm{inner}}`` produces a valid Floquet expansion with total static factor
  ``W = W_{\mathrm{outer}} W_{\mathrm{inner}}`` and unchanged quasienergy spectrum.

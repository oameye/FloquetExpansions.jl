```@meta
CurrentModule = FloquetExpansions
CollapsedDocStrings = true
```

# [Floquet gauges](@id floquet-gauges-theory)

A Floquet decomposition factorizes the evolution of a ``T``-periodic generator
``\mathcal{G}(t) = \mathcal{G}(t + T)`` as

```math
\mathcal{V}(t, 0) = \mathcal{M}(t)\, e^{t\mathcal{G}_{\mathrm{eff}}}\, \mathcal{M}(0)^{-1},
\qquad
\mathcal{M}(t) = e^{\mathcal{K}(t)},
```

with static effective generator ``\mathcal{G}_{\mathrm{eff}}`` and periodic micromotion
``\mathcal{M}(t)``. For any invertible time-independent formal series ``W = e^{\mathcal{S}}``
in ``\omega_d^{-1}``, the gauge transformation

```math
\mathcal{M}'(t) = \mathcal{M}(t) W,
\qquad
\mathcal{G}'_{\mathrm{eff}} = W^{-1} \mathcal{G}_{\mathrm{eff}} W
```

preserves ``\mathcal{V}(t, 0)`` and the quasienergy spectrum while changing the static frame.
Fixing ``W`` defines a Floquet gauge.

Throughout, ``\mathcal{G}(t) = \sum_m \mathcal{G}_m e^{-im\omega_d t}`` and order indexing
follows [High-frequency expansion](@ref high-frequency-expansion-theory) and
[Bloch/Feshbach projection](@ref bloch-feshbach-theory). See [Gauges](@ref gauges-manual) for
usage.

## Free-algebra ``(L, f)`` gauges

Every algebra-agnostic gauge is specified by a normalized linear time functional ``L``
(``L[1] = 1``) and an analytic series ``f(x) = x + \sum_{p \ge 2} f_p x^p`` via

```math
L\bigl[f(\mathcal{K})\bigr] = 0,
\qquad
L[X] = X_0 + \sum_{m \neq 0} w_m e^{-im\omega_d t_0} X_m.
```

Equivalently, with ``\mathcal{M} = e^{\mathcal{K}} = 1 + A`` and
``g(1 + u) = f(\log(1 + u)) = u + \sum_{p \ge 2} g_p u^p``, the condition reads
``L[g(\mathcal{M})] = 0``, fixing the static integration constant order by order in both the
Lie-transform and Bloch wave-operator recurrences.

| Gauge | ``L`` | ``f(x)`` | Static factor ``N`` from ``\Omega`` | Lie series | Closed ``H`` | Open ``\mathcal{L}`` |
| --- | --- | --- | --- | --- | --- | --- |
| Van Vleck | ``\langle \cdot \rangle`` | ``x`` | ``\langle \log(\Omega N) \rangle = 0`` | Yes | Hermitian | TP and HP |
| Floquet–Magnus | ``\delta_{t_0}`` | ``x`` | ``\Omega(t_0)^{-1}`` | Yes | Hermitian | TP and HP |
| Brillouin–Wigner | ``\langle \cdot \rangle`` | ``e^x - 1`` | ``1`` | No (``\mathcal{K}^2``) | Non-Hermitian from ``\omega_d^{-2}`` | TP and HP |
| Des Cloizeaux | ``\langle \cdot \rangle`` | ``\sinh x`` | ``\langle \Omega^{-1} \rangle^{1/2}`` | No (``\mathcal{K}^3``) | Hermitian | TP and HP |
| Cayley | ``\langle \cdot \rangle`` | ``2 \tanh(x/2)`` | ``\langle (\Omega N - 1)(\Omega N + 1)^{-1} \rangle = 0`` | No (``\mathcal{K}^3``) | Hermitian | TP and HP |

In static two-block quasidegenerate perturbation theory (``P + Q = 1``), odd powers of a
block-off-diagonal ``\mathcal{K}`` remain off-diagonal, so ``P\mathcal{K}P = 0``,
``P\sinh(\mathcal{K})P = 0``, and ``P\tanh(\mathcal{K}/2)P = 0`` collapse to a single direct
rotation [ShavittRedmon1980, Kvaal2008, Bravyi2011](@cite). In multi-block Floquet space
(``m \in \mathbb{Z}``), triples of nonzero harmonics can sum to zero (``1 + 1 - 2 = 0``), so
these conditions genuinely separate [Eckardt2015](@cite).

Only the linear choice ``f(x) = x`` produces pure Lie series (nested commutators of the
``\mathcal{G}_m``), guaranteeing additive separability on commuting subsystems
``H_{AB} = H_A + H_B`` (linked-cluster extensivity) and invariance under scalar shifts
``\mu(t) I`` [Goldman2014, Eckardt2015, Bukov2015, Mikami2016Brillouin](@cite). Choosing
``L = \langle \cdot \rangle`` uniquely gives the phase-independent van Vleck gauge
[VanVleck1929, Eckardt2015](@cite); choosing ``L = \delta_{t_0}`` gives the stroboscopic
Floquet–Magnus gauge anchored at ``t_0`` [Haeberlen1968, Casas2001, Blanes2009,
Kuwahara2016](@cite).

An ``(L, f)`` gauge simultaneously preserves Hermiticity (closed) and trace annihilation plus
Hermiticity preservation (open) if and only if ``L`` is real (``w_{-m} = \overline{w_m}``) and
``f`` is real and odd (``f(-x) = -f(x)``). Every real odd phase-independent gauge has
``f_2 = 0``, agrees with van Vleck through ``\omega_d^{-2}``, and first splits at
``\omega_d^{-3}`` (``\omega_d^{-5}`` for monochromatic drives):

```math
\mathcal{G}_f^{(3)} - \mathcal{G}_{\mathrm{VV}}^{(3)}
= f_3 \left[\left\langle \bigl(\mathcal{K}_{\mathrm{VV}}^{(1)}\bigr)^3 \right\rangle, \mathcal{G}_0\right],
```

with ``f_3 = 0`` for van Vleck, ``f_3 = +1/6`` for des Cloizeaux, and ``f_3 = -1/12`` for
Cayley [^cayley-note]. Because ``f_3 \neq 0`` introduces associative products, nonlinear odd
gauges lose linked-cluster additivity at ``\mathcal{O}(\mathcal{K}^3)``.

Setting ``f(x) = e^x - 1`` gives Bloch's intermediate normalization ``\langle\Omega\rangle = 1``
and the Brillouin–Wigner generator ``\mathcal{B}`` [Bloch1958, Mikami2016Brillouin](@cite). Its
zero eigenmode in open systems equals the period-averaged steady state
``\langle\rho_{\mathrm{NESS}}(t)\rangle`` directly, while ``f_2 = 1/2`` breaks Hermiticity and
additivity from ``\omega_d^{-2}`` [^bw-note]. Imposing ``\langle\sinh\mathcal{K}\rangle = 0``
yields the closed-form static factor ``N = \langle\Omega^{-1}\rangle^{1/2}``, biorthogonal
metric ``S_{\mathrm{bi}} = \langle\Omega^{-1}\rangle^{-1}``, and effective generator
``\mathcal{G}_{\mathrm{dC}} = S_{\mathrm{bi}}^{1/2} \mathcal{B} S_{\mathrm{bi}}^{-1/2}``. For
Hermitian Hamiltonians, ``\Omega^{-1} = \Omega^\dagger`` recovers des Cloizeaux's polar
Hermitianization ``S = \langle\Omega^\dagger\Omega\rangle`` [DesCloizeaux1960, Kvaal2008,
Bravyi2011](@cite), minimizing the chordal distance
``\tfrac{1}{2}\langle\|\mathcal{M}(t) - I\|_{\mathrm{HS}}^2\rangle``; for non-Hermitian and
open generators, ``S_{\mathrm{bi}}`` preserves ``\mathcal{PT}``, ``\eta``-pseudo-Hermitian, and
TP/HP structure without an adjoint [^dc-ep].

Because every ``(L, f)`` step uses only associative products and commutators, all five gauges
apply directly to non-Hermitian bare Hamiltonians. In the one-period Floquet–Kraus expansion,
static factors ``W`` and ``W^{-1}`` cancel telescopically at every order, so all ``t_0 = 0``
``(L, f)`` gauges produce the identical period map; see
[Floquet–Kraus period map](@ref floquet-kraus-theory).

[^cayley-note]: Writing ``\mathcal{C} = 2\tanh(\mathcal{K}/2)`` gives the rational Cayley map ``\mathcal{M} = (1 + \mathcal{C}/2)(1 - \mathcal{C}/2)^{-1}`` with ``\langle\mathcal{C}\rangle = 0``. In Lie-group integration, the Cayley map preserves quadratic Lie groups such as ``U(n)``, has poles as ``\|\mathcal{K}\| \to \pi``, and does not preserve general non-quadratic Lie groups [Iserles2000, Iserles2001](@cite).

[^bw-note]: On noninteracting subsystems ``H_A \otimes I + I \otimes H_B``, ``\mathcal{B}^{(2)}`` generates spurious two-body cross-terms and responds to pure scalar shifts ``\mu\cos(\omega_d t)I`` [Mikami2016Brillouin](@cite).

[^dc-ep]: In non-Hermitian systems, ``S_{\mathrm{bi}}`` becomes singular where left and right eigenstates coalesce at an exceptional point [Sternheim1972](@cite).

## Observable-aligned (generalized Rahav) gauge

In the van Vleck frame, the cycle-averaged dressed observable
``\langle\mathcal{D}_{\mathrm{VV}}(O)\rangle = \langle e^{i\operatorname{ad}_{K_{\mathrm{VV}}(t)}}(O)\rangle``
(closed) or ``\langle\mathcal{D}_{\mathrm{VV}}^\dagger(O)\rangle = \langle e^{\mathcal{K}_{\mathrm{VV}}(t)^\dagger}(O)\rangle``
(open) differs from ``O`` starting at ``\omega_d^{-2}`` whenever ``[K^{(1)}, O] \neq 0``
[Goldman2014, Bukov2015, Ikeda2021](@cite). Under a static similarity ``W = e^{-iS}`` (closed)
or ``\mathcal{W} = e^{\mathcal{S}}`` (open),

```math
\langle \mathcal{D}(O) \rangle = e^{i\operatorname{ad}_S} \langle \mathcal{D}_{\mathrm{VV}}(O) \rangle,
\qquad
\langle \mathcal{D}^\dagger(O) \rangle = e^{\mathcal{S}^\dagger} \langle \mathcal{D}_{\mathrm{VV}}^\dagger(O) \rangle.
```

Eliminating the ``\operatorname{im}(\operatorname{ad}_O)`` component of the order-``n``
defect ``R_n`` via ``S_n = -i\operatorname{ad}_O^+(R_n)`` unifies three regimes:

- **Canonical coordinates.** For ``O = \hat{x}`` or ``\hat{p}`` (``[\hat{x}, \hat{p}] = i``),
  ``\operatorname{ad}_{\hat{x}} = i\partial_p`` is surjective on polynomials and unitary point
  transformations act freely on ``\mathbb{R}``, giving exact
  ``\langle\mathcal{D}(O)\rangle = O`` to arbitrary order [Rahav2003, Rahav2003PRL](@cite)
  [^rahav-note].
- **Bounded closed observables.** Cycle-averaged unitary dressing is a unital mixed-unitary
  channel that strictly contracts the spectrum of ``O``, whereas static unitary conjugation is
  isospectral. Minimizing ``\langle\|W^\dagger \mathcal{D}_{\mathrm{VV}}(O, t) W - O\|_2^2\rangle``
  yields the sharpest unitary alignment ``[O, \langle\mathcal{D}(O)\rangle] = 0``, enforced
  cutoff-free by ``S_n = -i\operatorname{ad}_O^+(R_n)`` for involutory operators and semisimple
  gradings while keeping ``H_{\mathrm{eff}}`` Hermitian.
- **Open systems.** Non-unitary TP/HP static similarities are not isospectral on ``O`` and lift
  finite-dimensional contraction. Pairing ``H_n = -i\operatorname{ad}_O^+(R_n)`` with a minimal
  TP/HP dissipator solving ``\mathcal{S}_n^{\mathrm{diss},\dagger}(O) = -\Delta_n`` on
  ``\ker(\operatorname{ad}_O)`` gives exact ``\langle\mathcal{D}^\dagger(O)\rangle = O``,
  making bare ``\operatorname{Tr}(O\rho_{\mathrm{eff}})`` equal
  ``\langle\operatorname{Tr}(O\rho_{\mathrm{NESS}}(t))\rangle`` (at the possible cost of
  leaving the GKSL cone [Schnell2021](@cite)).

[^rahav-note]: Aligning both ``\hat{x}`` and ``\hat{p}`` simultaneously is overdetermined at ``\omega_d^{-4}`` whenever ``\partial^2 V \neq 0`` [Grozdanov1988](@cite). Aligning ``\hat{x}`` eliminates the ``\omega_d^{-3}`` momentum-linear term while retaining an irreducible ``\omega_d^{-4}`` position-dependent kinetic term ``\hat{p}^2 g(\hat{x})`` [Rahav2003, Rahav2003PRL](@cite).

## Structural normal-form gauges and composition

Static gauge freedom can also enforce structural normal forms directly inside the recurrence:

- **Birkhoff–Gustavson normal form.** Given a semisimple grading ``Q`` commuting with ``H_0``,
  solving ``i[S_n, H_0] = -\Pi_{\operatorname{im}(\operatorname{ad}_Q)}(R_n)`` removes all
  non-resonant ``Q``-changing terms cutoff-free so ``[Q, H_{\mathrm{eff}}] = 0``
  [Gustavson1966, Murdock2003, Venkatraman2022, Xiao2025](@cite), with vanishing denominators
  certifying exact resonances [Shillito2022](@cite). For open systems with purely coherent
  ``\mathcal{L}_0``, the same divisor enforces
  ``[\operatorname{ad}_{-iQ}, \mathcal{L}_{\mathrm{eff}}] = 0``.
- **Block diagonalization.** Given a Hermitian projector ``P`` (``Q = I - P``), solving the
  Sylvester equation ``H_0^{PP} S_n^{PQ} - S_n^{PQ} H_0^{QQ} = -i R_n^{PQ}`` for closed
  block-diagonal ``H_0`` with disjoint block spectra removes all ``P``–``Q`` couplings
  (Floquet Schrieffer–Wolff [SchriefferWolff1966, Bravyi2011, Bukov2016, Brion2007,
  Wang2024Floquet, ArayaDay2025](@cite)). For finite-level Liouvillians where
  ``\Pi_P(\rho) = P\rho P`` is invariant under ``\mathcal{L}_0`` and spectrally separated from
  ``\Pi_Q = \mathcal{I} - \Pi_P``, the slow–fast Sylvester equations decouple the slow manifold
  while preserving TP/HP (Floquet adiabatic elimination [Kessler2012, Reiter2012,
  Macieszczak2016, Azouit2017](@cite)) [^ae-cp].
- **Gauge composition.** Static similarities form a non-commutative group: applying
  ``W_{\mathrm{outer}}`` after ``W_{\mathrm{inner}}`` produces total static factor
  ``W = W_{\mathrm{outer}} W_{\mathrm{inner}}`` with unchanged spectrum. The outer condition
  holds strictly, while the inner condition survives when the defining operators commute.

[^ae-cp]: Higher-order open adiabatic elimination intrinsically violates complete positivity regardless of slow-manifold gauge [Tokieda2024](@cite); block diagonalization is therefore a spectral and subspace reduction rather than a CP-enforcing gauge.

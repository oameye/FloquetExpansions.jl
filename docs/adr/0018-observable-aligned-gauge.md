# ADR 0018: Observable-Aligned Floquet Gauge (`ObservableGauge`)

## Status

Accepted

## Context

In driven quantum systems, the [`VanVleck`](@ref) micromotion dresses physical observables as
``\mathcal{D}_{\mathrm{VV}}(O, t) = \mathcal{M}_{\mathrm{VV}}(t)^\dagger O \mathcal{M}_{\mathrm{VV}}(t)``,
whose time average ``\langle \mathcal{D}_{\mathrm{VV}}(O) \rangle`` generally differs from ``O``
starting at order ``\omega_d^{-2}``. Rahav, Gilary, and Fishman (2003) introduced a static
canonical transformation for 1D `PhaseSpace` particles enforcing ``\langle \mathcal{D}(\hat{x}) \rangle = \hat{x}``.

On bounded or finite-dimensional observables (such as Pauli, spin, finite-level, or bosonic
number operators), unitary similarity cannot satisfy ``\langle \mathcal{D}(O) \rangle = O``
because the time average shrinks the spectrum (Uhlmann majorization). However, minimizing the
time-averaged micromotion distortion ``\langle \|W^\dagger \mathcal{D}_{\mathrm{VV}}(O, t) W - O\|_2^2 \rangle``
over unitary ``W = e^{-iS}`` yields the exact stationarity condition ``[O, \langle \mathcal{D}(O) \rangle] = 0``,
and in open systems non-unitary trace-preserving, Hermiticity-preserving static similarities
``\mathcal{W} = e^{\mathcal{S}}`` lift finite-dimensional shrinkage and enforce
``\langle \mathcal{D}^\dagger(O) \rangle = O`` directly.

## Decision

Provide a single public gauge `ObservableGauge(O)` unifying all three regimes under one rule:
starting from the `VanVleck` expansion computed by `HoriDeprit` or `BlochFeshbach`, choose a
static similarity order by order to eliminate the ``\operatorname{im}(\operatorname{ad}_O)``
component of ``\langle \mathcal{D}(O) \rangle - O`` in closed systems (with ``S_n = -i \operatorname{ad}_O^+(R_n)``),
and additionally cancel the remaining ``\ker(\operatorname{ad}_O)`` residual in open systems via a
minimal trace-preserving, Hermiticity-preserving static superoperator.

- For `PhaseSpace` quadratures (`x`, `p`), ``\operatorname{ad}_O`` is surjective on polynomials,
  so the rule enforces exact ``\langle \mathcal{D}(O) \rangle = O`` (generalizing Rahav 2003 to
  arbitrary order).
- For involutory observables (`O^2 = \alpha I`) and semisimple grading observables (bosonic
  number operators, `SpinSpace`/`PauliSpace` axis operators, diagonal `NLevelSpace` operators,
  and tensor-product combinations), ``\operatorname{ad}_O^+`` is evaluated cutoff-free directly on
  SecondQuantizedAlgebra expressions.
- For open systems on single-site `PauliSpace`, `NLevelSpace`, `FockSpace` number, and
  `PhaseSpace` quadrature observables, the remaining ``\ker(\operatorname{ad}_O)`` defect is
  cancelled by an exact trace-preserving, Hermiticity-preserving dissipator combination.

## Consequences

- `ObservableGauge` sits in `src/expansion/observable_gauge.jl` as a static post-transformation
  of the `VanVleck` expansion, working with both `HoriDeprit` and `BlochFeshbach` without
  duplicating algorithm logic or imposing native-layer parameter limits.
- `ObservableGauge` reports `NonSeriesGauge()` for `gauge_series_kind` because its static
  generator depends on the observable and operator algebra rather than free harmonic words alone.

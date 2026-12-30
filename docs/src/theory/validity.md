```@meta
CurrentModule = FloquetExpansions
CollapsedDocStrings = true
```

# [Validity and truncation](@id validity-theory)

The [high-frequency expansion](@ref high-frequency-expansion-theory) is generally asymptotic. Raising
the order improves the result only up to a point that depends on the model and on ``\omega_d``, and
beyond it the result gets worse. No universal convergence radius or optimal order exists. This page
collects what is known, when the expansion fails, and how to check a given result. The
[order scan](@ref order-scan-example) shows how to do so for a driven qubit.

## Convergent, asymptotic, and formal

A series can be useful in three different senses.

- **Convergent.** For a bounded generator, the series in the Floquet--Magnus gauge converges if
  ``\int_0^T\lVert\mathcal G(t)\rVert\,dt<\pi`` in the operator norm [Blanes2009](@cite). The condition
  is sufficient, not necessary. It compares ``\omega_d`` with the full norm of the generator, not only
  with the energy scales that matter physically.
- **Asymptotic.** The error at fixed order vanishes as ``\omega_d\to\infty``, while at fixed
  ``\omega_d`` it first decreases with the order and then grows. The best order is where the retained
  terms stop shrinking.
- **Formal.** The coefficients are exact and satisfy the defining equations order by order, but no
  error bound is known. An exact symbolic coefficient does not imply that the series converges.

## When the expansion fails

**Resonances.** The homological equation divides the harmonic ``m`` by ``m\omega_d``, which never
vanishes for a single frequency. This treats every other energy scale as small. When a transition
energy of ``\mathcal G_0`` approaches a multiple of ``\omega_d``, the terms of the series no longer
decrease, even if the drive is weak. The remedy is a rotating frame that moves the resonant pair into
the slow sector, or a resonance-adapted expansion [RodriguezVega2018, Wang2024Floquet](@cite). The
same happens at low frequency, where ``\omega_d`` falls below the internal scales altogether.

**Strong drives.** Counting powers of ``1/\omega_d`` assumes that the harmonics ``\mathcal G_m`` stay
fixed as ``\omega_d`` grows. If the drive amplitude is itself proportional to ``\omega_d``, terms of
every order can contribute equally. A transformation to the frame of the drive resums them
[Bukov2015](@cite).

**Many harmonics.** A drive with many harmonics brings many combinations into each order, so a
retained term can be large although each harmonic is small. With few harmonics or a symmetric drive,
whole orders can vanish. A vanishing term is therefore no sign of convergence; compare with the next
nonzero one.

**Many-body systems.** The norm of an extensive generator grows with the system size, so the condition
above fails in the thermodynamic limit. For bounded local interactions, truncating at an order
proportional to ``\omega_d`` still describes the dynamics for a time exponentially long in
``\omega_d`` [Kuwahara2016, Abanin2017Rigorous](@cite). The system then stays in a prethermal regime,
and its heating rate is exponentially small [Mori2016, Abanin2017Effective](@cite). The effective
generator describes this regime, not the final heated state.

**Unbounded spectra.** For bosonic modes the generator has no finite norm, and matrix elements grow
with the occupation. An expansion that is accurate at low occupation can fail at high occupation,
where the level spacings of a nonlinear oscillator meet multiples of ``\omega_d``. Accuracy is then a
statement about the states that the dynamics visits.

## Structure is not accuracy

For open systems, three constructions guarantee a physical form. None of them bounds the error.

| Construction | Guaranteed | Not guaranteed |
| --- | --- | --- |
| [CP-preserving completion](@ref cp-preserving-completion-theory) | a GKSL generator that agrees with every retained coefficient | a larger range of valid ``\omega_d`` |
| [GKSL normal form](@ref gksl-normal-form-theory) | a GKSL generator at every truncation | an error that decreases with the order |
| [Floquet--Kraus period map](@ref floquet-kraus-theory) | a completely positive map, trace preserving through the retained order | a GKSL logarithm, or a small error |

Conversely, a truncated generator that violates the GKSL form can still be accurate: the violation is of
the size of the neglected terms.

The GKSL normal form also contains a second kind of denominator. Its static gauge ``\mathcal S_n`` solves
an equation with ``[\mathcal L_0,\,\cdot\,]`` inside the retained sector, so its coefficients contain
differences of the eigenvalues of ``\mathcal L_0`` rather than multiples of ``\omega_d``. A small one
signals that this gauge is poorly conditioned. It is not a resonance with the drive.

## Checking a result

1. Compare ``\omega_d`` and its multiples with the transition energies and with the drive amplitude.
2. Compute several orders and compare the size of successive nonzero terms. Stop where they stop
   shrinking. One step up or down in the result is not conclusive.
3. Compare with an independent calculation in a small or truncated system, such as the propagator over
   one period or the spectrum of the truncated Sambe matrix.
4. Compare quantities that do not depend on the gauge, such as quasienergies, or undo the micromotion
   first. Two gauges give different effective generators for the same dynamics.
5. Check the observables of interest over the time of interest, since an error in the generator
   accumulates with time.
6. For open systems, check positivity and accuracy separately.

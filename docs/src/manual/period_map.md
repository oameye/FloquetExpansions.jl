```@meta
CurrentModule = FloquetExpansions
```

# [Period map](@id period-map-manual)

A generator expansion describes the driven dynamics by an effective generator, which exists only
where the one-period map has a time-independent logarithm. The one-period map can instead be
expanded directly: [`period_map`](@ref) builds the exact map of one period, and
[`floquet_expansion`](@ref) expands it in powers of ``1/\omega_d``, with any ``t_0 = 0``
`(L, f)` gauge and algorithm (`HoriDeprit` or `BlochFeshbach`) and the same `order` as a
generator, into a superoperator that is completely positive at every drive frequency. All
supported no-jump gauges yield the exact same period map. Use it when complete positivity of the
stroboscopic evolution matters more than a generator, or when no GKSL effective generator exists.

```@docs
period_map
PeriodMap
floquet_expansion(::PeriodMap, ::ExpansionAlgorithm, ::Int)
PeriodMapExpansion
```

## Reading the result

The superoperator is the map. The trace defect measures how far it is from trace
preserving; it starts beyond the retained order.

```@docs
superoperator
trace_defect
order(::PeriodMapExpansion)
```

## Kraus form

The same map is a sum over jump records of squared amplitudes, integrated over the jump times.
Each amplitude is an operator whose coefficients depend on the fractional jump times, so the map
is in continuous Kraus form and complete positivity is manifest.

```@docs
jump_amplitudes
JumpAmplitude
weight
amplitude
jump_times
```

## Representation changes

Mixing jump channels of equal rate by a unitary leaves the map unchanged. An affine shift
``L \to L + c`` with the compensating Hamiltonian describes the same dynamics but changes which
histories count as jumps, so the two period maps would agree only through the retained order.
A `Lindbladian` does not keep this freedom: SecondQuantizedAlgebra moves the constant part of
every jump into the Hamiltonian, so [`period_map`](@ref) always uses jumps without a constant
part.

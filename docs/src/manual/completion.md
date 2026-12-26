```@meta
CurrentModule = FloquetExpansions
```

# [Positive completion](@id positive-completion-manual)

A finite-order high-frequency expansion of a periodic Lindblad generator need not itself be a
GKSL generator, even when the microscopic dynamics is Markovian and completely positive
[Schnell2021, Ikeda2021, Haddadfarshi2015](@cite). Positive completion supplies a finite completely positive continuation
without changing the retained Floquet coefficients or micromotion. It only fixes dissipative information beyond
the retained order. (To instead stay inside the GKSL cone at every truncation by applying a
static similarity, see [GKSL normal form](@ref gksl-normal-form-manual).) Different completion methods can therefore agree with the same retained
expansion while differing at higher order.

```@docs
positive_completion
```

## Choosing a completion algorithm

The package provides two CP completion algorithms: [`Gram`](@ref) and  [`Spectral`](@ref). Both methods preserve the retained Kossakowski coefficients, but their finite positive
continuations need not agree beyond the retained order.

```@docs
Gram
Spectral
```

## Reading a completed expansion

A completed result (from either [`positive_completion`](@ref) or [`GKSLNormalForm`](@ref)) remains a [`FloquetExpansion`](@ref) struct. The [`effective_component`](@ref),
[`hamiltonian_component`](@ref), and [`micromotion`](@ref) expose retained Floquet data. Whereas, [`effective_generator`](@ref),
[`hamiltonian`](@ref), [`kossakowski`](@ref), [`channels`](@ref), and
`Lindbladian(expansion)` expose the finite completed model. The latter is a SecondQuantizedAlgebra
`Lindbladian` whose `SuperOperator` lowering is [`effective_generator`](@ref).

```@docs
SecondQuantizedAlgebra.Lindbladian(::FloquetExpansion)
channels
jump_basis
```

For a raw expansion, Kossakowski coordinates require an explicit `JumpBasis`. A
completed expansion stores the finalized basis, so the no-basis forms of [`kossakowski`](@ref) and
[`kossakowski_component`](@ref) are available directly.

## Symbolic parameter conditions

Symbolic completion can depend on parameters whose sign or nonzero status is not decidable
structurally. The two kinds of assumptions are kept separate:

- [`positivity_conditions`](@ref) records physical nonnegativity assumptions;
- [`regularity_conditions`](@ref) records nonzero assumptions defining the current fixed-rank
  symbolic stratum.

A regularity assumption is not a positivity assumption. When a required pivot vanishes, the
factorization belongs to a different rank stratum and must be reconsidered there.

```@docs
positivity_conditions
regularity_conditions
```

## When completion fails

A [`FractionalJumpOnset`](@ref) concerns only the integer-power amplitudes of `Gram()`, so
`Spectral()` in a suitable basis is the alternative. A [`CompletionObstruction`](@ref) concerns
the retained data themselves on the current symbolic stratum.

```@docs
CompletionObstruction
FractionalJumpOnset
```

## Factorization diagnostics

The common physical API is algorithm independent. Method-specific diagnostics are
available through [`factorization`](@ref): Gram completion records graded amplitudes and onset
history, while spectral completion records completed rates, perturbative branch vectors, and
Puiseux onset metadata.

```@docs
factorization
GramFactorization
SpectralFactorization
```
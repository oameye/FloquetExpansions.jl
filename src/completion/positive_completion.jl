function retained_gksl_data(expansion::FloquetExpansion, basis::SQA.JumpBasis{A}) where {A}
  components = getfield(expansion, :effective_components)
  drive_frequency = getfield(expansion, :generator).wd
  coherent = zero(SQA.QAdd{A})
  matrices = KossakowskiMatrix[]
  sizehint!(matrices, length(components))
  for index in eachindex(components)
    hamiltonian = SQA.hamiltonian(SQA.Lindbladian(components[index], basis))
    matrix = SQA.kossakowski(components[index], basis)
    coherent = coherent + reattach(hamiltonian, drive_frequency, index - 1)
    push!(matrices, matrix)
  end
  return RetainedGKSLData(SQA.simplify(coherent), matrices)
end

function physical_kossakowski_series(matrices::Vector{KossakowskiMatrix}, wd::Symbolics.Num)
  result = KossakowskiMatrix[]
  sizehint!(result, length(matrices))
  for index in eachindex(matrices)
    matrix = matrices[index]
    grade = index - 1
    scale = if iszero(grade)
      one(CompletionScalar)
    else
      completion_scalar(inverse_drive_power(wd, grade))
    end
    physical = completion_matrix_zeros(size(matrix, 1), size(matrix, 2))
    for entry in eachindex(matrix)
      physical[entry] = simplify_scalar(scale * matrix[entry])
    end
    push!(result, physical)
  end
  return result
end

function seed_completion_conditions!(conditions::CompletionConditions, ::NoProvenance)
  return conditions
end

function seed_completion_conditions!(
  conditions::CompletionConditions, provenance::MicroscopicProvenance
)
  for assumption in provenance.rate_assumptions
    require_positivity!(conditions, assumption.rate)
  end
  return conditions
end

function with_completion(expansion::FloquetExpansion, completion::PositiveCompletion)
  return FloquetExpansion(
    getfield(expansion, :generator),
    getfield(expansion, :micromotion_components),
    getfield(expansion, :effective_components),
    getfield(expansion, :algorithm),
    getfield(expansion, :order),
    completion,
    getfield(expansion, :provenance),
  )
end

function finalize_positive_completion(
  expansion::FloquetExpansion,
  algorithm::CompletionAlgorithm,
  basis::JumpBasis,
  retained::RetainedGKSLData{Q},
  completed_matrix::KossakowskiMatrix,
  completed_channels::Vector{Pair{Q,CompletionScalar}},
  conditions::CompletionConditions,
  factorization::CompletionFactorization,
) where {Q<:SQA.QAdd}
  LinearAlgebra.ishermitian(completed_matrix) || throw(
    ArgumentError(
      "completed $(nameof(typeof(algorithm))) Kossakowski matrix is not Hermitian"
    ),
  )

  drive_frequency = getfield(expansion, :generator).wd
  retained_kossakowski = physical_kossakowski_series(retained.kossakowski, drive_frequency)
  coherent = retained.coherent
  jump_operators = Q[first(channel) for channel in completed_channels]
  jump_rates = CompletionScalar[last(channel) for channel in completed_channels]
  lindbladian = SQA.liouvillian(coherent, jump_operators; rates=jump_rates)
  generator = SQA.expand_completeness(SQA.SuperOperator(lindbladian))

  completion = PositiveCompletion(
    algorithm,
    basis,
    retained_kossakowski,
    completed_matrix,
    lindbladian,
    simplify_scalar.(conditions.positivity),
    simplify_scalar.(conditions.regularity),
    factorization,
    coherent,
    generator,
  )
  return with_completion(expansion, completion)
end

function positive_completion_impl(
  ::FloquetExpansion{A,P,E,Uncompleted,R}, algorithm::CompletionAlgorithm
) where {A<:ExpansionAlgorithm,P<:PeriodicGenerator,E,R<:FloquetProvenance}
  return throw(
    ArgumentError("$(nameof(typeof(algorithm))) positive completion is not implemented yet")
  )
end

function positive_completion_impl(
  ::FloquetExpansion{A,P,E,Uncompleted,R}, algorithm::CompletionAlgorithm, ::JumpBasis
) where {A<:ExpansionAlgorithm,P<:PeriodicGenerator,E,R<:FloquetProvenance}
  return throw(
    ArgumentError("$(nameof(typeof(algorithm))) positive completion is not implemented yet")
  )
end

function positive_completion_impl(
  expansion::FloquetExpansion{A,P,E,Uncompleted,R}, algorithm::Gram
) where {A<:ExpansionAlgorithm,P<:PeriodicGenerator,E,R<:FloquetProvenance}
  return gram_positive_completion(expansion, automatic_jump_basis(expansion), algorithm)
end

function positive_completion_impl(
  expansion::FloquetExpansion{A,P,E,Uncompleted,R}, algorithm::Gram, basis::JumpBasis
) where {A<:ExpansionAlgorithm,P<:PeriodicGenerator,E,R<:FloquetProvenance}
  return gram_positive_completion(expansion, basis, algorithm)
end

"""
    positive_completion(expansion::FloquetExpansion, algorithm::CompletionAlgorithm)
    positive_completion(expansion::FloquetExpansion, algorithm::CompletionAlgorithm,
                        basis::JumpBasis)

Return a positively completed Liouvillian Floquet expansion.

The returned [`FloquetExpansion`](@ref) preserves the retained effective components and
micromotion. [`effective_generator`](@ref) returns the completed finite generator, while
[`effective_component`](@ref) and [`micromotion`](@ref) continue to return the retained
high-frequency data.

The two-argument form derives a jump basis from the available Floquet data and, when
present, microscopic channel information. Pass a `JumpBasis` explicitly to fix the
operator representation, for example when comparing completion methods in the same physical basis.
Algorithm-specific basis requirements still apply; see [`Gram`](@ref) and [`Spectral`](@ref).
An expansion without dissipative terms completes in an empty derived basis with no channels; the
completed generator is then the Hamiltonian action of the retained coherent Hamiltonian.

Positive completion is defined only for Liouvillian expansions. Calling it on an already
completed expansion is an error. Use [`Gram`](@ref) or [`Spectral`](@ref) to select the algorithm.

# Examples

The following driven qubit first lets `Gram()` derive its jump basis, then uses an explicit
Cartesian basis for `Gram()` and a jump-adapted diagonal basis for `Spectral()`:

```jldoctest
julia> qubit = PauliSpace(:completion_doc);

julia> σx = Pauli(qubit, :σ, 1); σy = Pauli(qubit, :σ, 2); σz = Pauli(qubit, :σ, 3);

julia> σminus = (1 // 2) * (σx - im * σy);

julia> @variables ω::Real t::Real E::Real γ::Real;

julia> H = (1 // 2) * σz + E * cos(ω * t) * σx;

julia> raw = floquet_expansion(hamiltonian_action(H) + γ * dissipator(σminus), ω, t, VanVleck(), 3);

julia> cartesian = JumpBasis(σx, σy, σz);

julia> cp = positive_completion(raw, Gram(), cartesian)
FloquetExpansion{HoriDeprit{VanVleck}} of order 3

julia> kossakowski(cp)
3×3 Matrix{ExactScalars.ExactScalar}:
 (1//4)*γ                                 …  0
 (((1//4)*(E^2)*γ) / (ω^2) - (1//4)*γ)im     0
 0                                           ((1//2)*(E^2)*γ) / (ω^2)
```
"""
function positive_completion(
  expansion::FloquetExpansion{G,P,E,Uncompleted,R}, algorithm::CompletionAlgorithm
) where {G,P<:PeriodicGenerator{<:SQA.SuperOperator},E<:SQA.SuperOperator,R}
  return positive_completion_impl(expansion, algorithm)
end

function positive_completion(
  expansion::FloquetExpansion{G,P,E,Uncompleted,R},
  algorithm::CompletionAlgorithm,
  basis::JumpBasis,
) where {G,P<:PeriodicGenerator{<:SQA.SuperOperator},E<:SQA.SuperOperator,R}
  return positive_completion_impl(expansion, algorithm, basis)
end

function positive_completion(
  ::FloquetExpansion{G,P,E,Uncompleted,R}, ::CompletionAlgorithm
) where {G,P<:PeriodicGenerator{<:SQA.QAdd},E<:SQA.QAdd,R}
  return throw(
    ArgumentError("positive completion requires a Liouvillian Floquet expansion")
  )
end

function positive_completion(
  ::FloquetExpansion{G,P,E,Uncompleted,R}, ::CompletionAlgorithm, ::JumpBasis
) where {G,P<:PeriodicGenerator{<:SQA.QAdd},E<:SQA.QAdd,R}
  return throw(
    ArgumentError("positive completion requires a Liouvillian Floquet expansion")
  )
end

function positive_completion(
  ::FloquetExpansion{G,P,E,C,R}, ::CompletionAlgorithm
) where {G,P,E,C<:PositiveCompletion,R}
  return throw(ArgumentError("the Floquet expansion is already positively completed"))
end

function positive_completion(
  ::FloquetExpansion{G,P,E,C,R}, ::CompletionAlgorithm, ::JumpBasis
) where {G,P,E,C<:PositiveCompletion,R}
  return throw(ArgumentError("the Floquet expansion is already positively completed"))
end

function positive_completion(
  ::FloquetExpansion{G,P,E,C,R}, ::CompletionAlgorithm
) where {G,P,E,C<:NativeRealization,R}
  return throw(
    ArgumentError(
      "a GKSLNormalForm expansion is already of GKSL form; positive completion does not apply",
    ),
  )
end

function positive_completion(
  ::FloquetExpansion{G,P,E,C,R}, ::CompletionAlgorithm, ::JumpBasis
) where {G,P,E,C<:NativeRealization,R}
  return throw(
    ArgumentError(
      "a GKSLNormalForm expansion is already of GKSL form; positive completion does not apply",
    ),
  )
end

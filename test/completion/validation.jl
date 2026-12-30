using Test
using FloquetExpansions
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: @variables

const SQA = SecondQuantizedAlgebra

function validation_matrix_zeros(rows::Int, columns::Int)
  return zeros(SQA.CNum, rows, columns)
end

function validation_matrix_equal(left, right)
  size(left) == size(right) || return false
  return all(iszero(SQA.simplify(left[index] - right[index])) for index in eachindex(left))
end

function validation_matrix_hermitian(matrix)
  size(matrix, 1) == size(matrix, 2) || return false
  return all(
    iszero(SQA.simplify(matrix[row, column] - conj(matrix[column, row]))) for
    row in axes(matrix, 1), column in axes(matrix, 2)
  )
end

function validation_matrix_mul(left, right)
  size(left, 2) == size(right, 1) || throw(DimensionMismatch())
  result = validation_matrix_zeros(size(left, 1), size(right, 2))
  for row in axes(result, 1), column in axes(result, 2), index in axes(left, 2)
    result[row, column] = SQA.simplify(
      result[row, column] + left[row, index] * right[index, column]
    )
  end
  return result
end

function validation_matrix_adjoint(matrix)
  result = validation_matrix_zeros(size(matrix, 2), size(matrix, 1))
  for row in axes(matrix, 1), column in axes(matrix, 2)
    result[column, row] = conj(matrix[row, column])
  end
  return result
end

function validation_matrix_add!(left, right)
  size(left) == size(right) || throw(DimensionMismatch())
  for index in eachindex(left)
    left[index] = SQA.simplify(left[index] + right[index])
  end
  return left
end

function validation_matrix_sub(left, right)
  size(left) == size(right) || throw(DimensionMismatch())
  result = validation_matrix_zeros(size(left)...)
  for index in eachindex(result)
    result[index] = SQA.simplify(left[index] - right[index])
  end
  return result
end

function validation_gram_matrix(factorization::GramFactorization)
  amplitudes = factorization.amplitudes
  rows, columns = size(first(amplitudes))
  factor = validation_matrix_zeros(rows, columns)
  for amplitude in amplitudes
    validation_matrix_add!(factor, amplitude)
  end
  return validation_matrix_mul(factor, validation_matrix_adjoint(factor))
end

function validation_spectral_matrix(factorization::SpectralFactorization)
  q = length(first(factorization.vectors))
  result = validation_matrix_zeros(q, q)
  for branch in eachindex(factorization.rates)
    rate = factorization.rates[branch]
    vector = factorization.vectors[branch]
    for row in 1:q, column in 1:q
      result[row, column] = SQA.simplify(
        result[row, column] + rate * vector[row] * conj(vector[column])
      )
    end
  end
  return result
end

function validation_has_condition(conditions, target; up_to_sign::Bool=false)
  target_coefficient = convert(SQA.CNum, target)
  return any(
    iszero(SQA.simplify(value - target_coefficient)) ||
      (up_to_sign && iszero(SQA.simplify(value + target_coefficient))) for
    value in conditions
  )
end

function validate_retained_contract(completion, expansion, frame, retained_order)
  @test jump_basis(completion) == frame
  for order in 0:retained_order
    raw_kossakowski = kossakowski_component(expansion, frame, order)
    @test validation_matrix_hermitian(raw_kossakowski)
    @test effective_component(completion, order) == effective_component(expansion, order)
    @test hamiltonian_component(completion, order) ==
      hamiltonian_component(expansion, order)
    @test validation_matrix_equal(kossakowski_component(completion, order), raw_kossakowski)
  end
  @test micromotion(completion) == micromotion(expansion)
  @test validation_matrix_hermitian(kossakowski(completion))
  @test SQA.expand_completeness(SQA.SuperOperator(Lindbladian(completion))) ==
    effective_generator(completion)
  return nothing
end

@testset "public completion API is inferred for fixed and automatic frames" begin
  fock = FockSpace(:cp_validation_inference)
  a = Destroy(fock, :a)
  frame = JumpBasis(a)
  @variables ω::Real t::Real

  expansion = floquet_expansion(dissipator(a), ω, t, VanVleck(), 1)
  lowered = floquet_expansion(SQA.SuperOperator(dissipator(a)), ω, t, VanVleck(), 1)

  gram_auto = @inferred positive_completion(expansion, Gram())
  spectral_auto = @inferred positive_completion(expansion, Spectral())
  gram_lowered_auto = @inferred positive_completion(lowered, Gram())
  spectral_lowered_auto = @inferred positive_completion(lowered, Spectral())
  gram = @inferred positive_completion(expansion, Gram(), frame)
  spectral = @inferred positive_completion(expansion, Spectral(), frame)

  @test jump_basis(gram_auto) == frame
  @test jump_basis(spectral_auto) == frame
  @test jump_basis(gram_lowered_auto) == frame
  @test jump_basis(spectral_lowered_auto) == frame
  @test isconcretetype(typeof(gram_auto))
  @test isconcretetype(typeof(spectral_auto))

  @test @inferred(jump_basis(gram)) == frame
  @test @inferred(channels(gram)) == channels(gram)
  @test @inferred(positivity_conditions(gram)) == positivity_conditions(gram)
  @test @inferred(regularity_conditions(gram)) == regularity_conditions(gram)
  @test @inferred(factorization(gram)) isa GramFactorization
  @test @inferred(kossakowski(gram)) == kossakowski(gram)
  @test @inferred(kossakowski_component(gram, 0)) == kossakowski_component(gram, 0)
  @test @inferred(hamiltonian(gram)) == hamiltonian(gram)
  @test @inferred(hamiltonian_component(gram, 0)) == hamiltonian_component(gram, 0)

  @test @inferred(jump_basis(spectral)) == frame
  @test @inferred(channels(spectral)) == channels(spectral)
  @test @inferred(positivity_conditions(spectral)) == positivity_conditions(spectral)
  @test @inferred(regularity_conditions(spectral)) == regularity_conditions(spectral)
  @test @inferred(factorization(spectral)) isa SpectralFactorization
  @test @inferred(kossakowski(spectral)) == kossakowski(spectral)
  @test @inferred(kossakowski_component(spectral, 0)) == kossakowski_component(spectral, 0)
  @test @inferred(hamiltonian(spectral)) == hamiltonian(spectral)
  @test @inferred(hamiltonian_component(spectral, 0)) == hamiltonian_component(spectral, 0)
end

@testset "driven qubit validates Cartesian Gram and adapted spectral frames" begin
  pauli = PauliSpace(:cp_validation_qubit)
  σx = Pauli(pauli, :sigma, 1)
  σy = Pauli(pauli, :sigma, 2)
  σz = Pauli(pauli, :sigma, 3)
  bright = σy + σz
  dark = σy - σz
  cartesian = JumpBasis(σx, σy, σz)
  adapted = JumpBasis(bright, dark)
  @variables ω::Real t::Real Ω::Real

  expansion = floquet_expansion(
    hamiltonian_action(Ω * cos(ω * t) * σx) + dissipator(bright), ω, t, VanVleck(), 3
  )
  leading_cartesian = kossakowski_component(expansion, cartesian, 0)
  @test !iszero(SQA.simplify(leading_cartesian[2, 3]))
  @test !iszero(SQA.simplify(leading_cartesian[3, 2]))

  gram_cartesian = @inferred positive_completion(expansion, Gram(), cartesian)
  gram_adapted = @inferred positive_completion(expansion, Gram(), adapted)
  spectral_adapted = @inferred positive_completion(expansion, Spectral(), adapted)

  validate_retained_contract(gram_cartesian, expansion, cartesian, 2)
  validate_retained_contract(gram_adapted, expansion, adapted, 2)
  validate_retained_contract(spectral_adapted, expansion, adapted, 2)

  @test validation_matrix_equal(
    validation_gram_matrix(factorization(gram_cartesian)), kossakowski(gram_cartesian)
  )
  @test validation_matrix_equal(
    validation_gram_matrix(factorization(gram_adapted)), kossakowski(gram_adapted)
  )
  @test validation_matrix_equal(
    validation_spectral_matrix(factorization(spectral_adapted)),
    kossakowski(spectral_adapted),
  )
end

@testset "full-rank non-diagonal leading block needs no eigendiagonalization" begin
  fock = FockSpace(:cp_validation_full_rank)
  a = Destroy(fock, :a)
  frame = JumpBasis(a, a^2)
  @variables ω::Real t::Real

  generator = dissipator(a + a^2) + dissipator(a + im * a^2)
  expansion = floquet_expansion(SQA.SuperOperator(generator), ω, t, VanVleck(), 1)
  leading = kossakowski_component(expansion, frame, 0)
  @test !iszero(SQA.simplify(leading[1, 2]))
  @test !iszero(SQA.simplify(leading[2, 1]))

  completion = @inferred positive_completion(expansion, Gram(), frame)
  validate_retained_contract(completion, expansion, frame, 0)
  @test validation_matrix_equal(
    validation_gram_matrix(factorization(completion)), kossakowski(completion)
  )
end

@testset "Gram and spectral completions may differ only beyond retained order" begin
  pauli = PauliSpace(:cp_validation_method_difference)
  σx = Pauli(pauli, :sigma, 1)
  σy = Pauli(pauli, :sigma, 2)
  σz = Pauli(pauli, :sigma, 3)
  frame = JumpBasis(σz, σy)
  @variables ω::Real

  coherent_rotation = hamiltonian_action(σx)
  diagonal_difference = dissipator(σy) - dissipator(σz)
  leading = dissipator(σz) + 4 * dissipator(σy)
  quadrature = im * (1 // 2) * diagonal_difference
  generator = PeriodicGenerator(
    Dict(
      0 => SQA.SuperOperator(leading),
      1 => SQA.SuperOperator(coherent_rotation + quadrature),
      -1 => SQA.SuperOperator(coherent_rotation - quadrature),
    ),
    ω,
  )
  expansion = floquet_expansion(generator, VanVleck(), 2)
  gram = positive_completion(expansion, Gram(), frame)
  spectral = positive_completion(expansion, Spectral(), frame)

  validate_retained_contract(gram, expansion, frame, 1)
  validate_retained_contract(spectral, expansion, frame, 1)
  @test !validation_matrix_equal(kossakowski(gram), kossakowski(spectral))
end

@testset "bosonic dark-sector closure starts beyond retained order" begin
  fock = FockSpace(:cp_validation_modulated_loss)
  a = Destroy(fock, :a)
  frame = JumpBasis(a, a^2, a' * a^2)
  @variables ω::Real

  D1 = dissipator(a)
  D2 = dissipator(a^2)
  quadrature = im * (1 // 2) * D2
  generator = PeriodicGenerator(
    Dict(
      0 => SQA.SuperOperator(D1 + D2),
      1 => SQA.SuperOperator((1 // 2) * D1 + quadrature),
      -1 => SQA.SuperOperator((1 // 2) * D1 - quadrature),
    ),
    ω,
  )
  expansion = floquet_expansion(generator, VanVleck(), 2)
  first_order = kossakowski_component(expansion, frame, 1)
  @test validation_matrix_hermitian(first_order)
  @test !iszero(SQA.simplify(first_order[1, 3]))
  @test !iszero(SQA.simplify(first_order[3, 1]))

  completion = @inferred positive_completion(expansion, Gram(), frame)
  validate_retained_contract(completion, expansion, frame, 1)
  gram = factorization(completion)
  @test length(gram.amplitudes) == 2
  @test validation_matrix_equal(validation_gram_matrix(gram), kossakowski(completion))

  closure = validation_matrix_sub(kossakowski(completion), kossakowski(expansion, frame))
  second_order_closure = validation_matrix_mul(
    gram.amplitudes[2], validation_matrix_adjoint(gram.amplitudes[2])
  )
  @test validation_matrix_equal(closure, second_order_closure)
  @test !iszero(SQA.simplify(second_order_closure[3, 3]))
end

@testset "Kerr resonator with number-selective loss keeps symbolic positivity" begin
  fock = FockSpace(:cp_validation_kerr)
  a = Destroy(fock, :a)
  number_selective = a' * a^2
  frame = JumpBasis(number_selective)
  @variables ω::Real t::Real K::Real γ::Real

  H = K * a'^2 * a^2
  expansion = floquet_expansion(
    hamiltonian_action(H) + γ * dissipator(number_selective), ω, t, VanVleck(), 1
  )

  gram = @inferred positive_completion(expansion, Gram(), frame)
  spectral = @inferred positive_completion(expansion, Spectral(), frame)
  for completion in (gram, spectral)
    validate_retained_contract(completion, expansion, frame, 0)
    @test validation_has_condition(positivity_conditions(completion), γ)
  end
end

@testset "odd positive onset distinguishes Gram amplitudes from spectral rates" begin
  pauli = PauliSpace(:cp_validation_odd_onset)
  σx = Pauli(pauli, :sigma, 1)
  σy = Pauli(pauli, :sigma, 2)
  σz = Pauli(pauli, :sigma, 3)
  frame = JumpBasis(σz, σy)
  @variables ω::Real

  coherent_rotation = hamiltonian_action(σx)
  cross_dissipator = dissipator(σy + σz) - dissipator(σy) - dissipator(σz)
  quadrature = im * (1 // 2) * cross_dissipator
  generator = PeriodicGenerator(
    Dict(
      0 => SQA.SuperOperator(dissipator(σz)),
      1 => SQA.SuperOperator(coherent_rotation + quadrature),
      -1 => SQA.SuperOperator(coherent_rotation - quadrature),
    ),
    ω,
  )
  expansion = floquet_expansion(generator, VanVleck(), 2)

  @test_throws FloquetExpansions.FractionalJumpOnset positive_completion(
    expansion, Gram(), frame
  )
  spectral = positive_completion(expansion, Spectral(), frame)
  spectral_data = factorization(spectral)
  odd_branch = findfirst(==(1), spectral_data.onsets)
  @test odd_branch !== nothing
  @test spectral_data.puiseux[odd_branch]
  validate_retained_contract(spectral, expansion, frame, 1)
end

@testset "retained negative directions raise the obstruction type" begin
  fock = FockSpace(:cp_validation_negative)
  a = Destroy(fock, :a)
  frame = JumpBasis(a)
  @variables ω::Real t::Real
  expansion = floquet_expansion(SQA.SuperOperator(-dissipator(a)), ω, t, VanVleck(), 1)

  for method in (Gram(), Spectral())
    error = try
      positive_completion(expansion, method, frame)
      nothing
    catch caught
      caught
    end
    @test error isa FloquetExpansions.CompletionObstruction
    @test error.rate_order == 0
  end
end

function rate_modulated_cascade(phase_sign, κ, r, ω, t)
  space = NLevelSpace(:cp_validation_cascade, 3)
  J10 = Transition(space, :s, 1, 2)
  J21 = Transition(space, :s, 2, 3)
  J20 = Transition(space, :s, 1, 3)
  frame = JumpBasis(J10, J21, J20)
  generator =
    κ * (1 + r * cos(ω * t)) * dissipator(J10) +
    κ * (1 + phase_sign * r * sin(ω * t)) * dissipator(J21)
  return floquet_expansion(SQA.SuperOperator(generator), ω, t, VanVleck(), 2), frame
end

function completion_error(expansion, method, frame)
  try
    positive_completion(expansion, method, frame)
    return nothing
  catch caught
    return caught
  end
end

@testset "structurally negative symbolic leading rate is an obstruction" begin
  @variables ω::Real t::Real κ::Real r::Real
  expansion, frame = rate_modulated_cascade(+1, κ, r, ω, t)
  for method in (Gram(), Spectral())
    error = completion_error(expansion, method, frame)
    @test error isa FloquetExpansions.CompletionObstruction
    @test error.rate_order == 1
  end

  numeric, numeric_frame = rate_modulated_cascade(+1, 1, 1 // 2, ω, t)
  for method in (Gram(), Spectral())
    error = completion_error(numeric, method, numeric_frame)
    @test error isa FloquetExpansions.CompletionObstruction
    @test error.rate_order == 1
    @test iszero(SQA.simplify(error.obstruction + 1 // 8))
  end
end

@testset "opposite symbolic orientation remains a Puiseux onset" begin
  @variables ω::Real t::Real κ::Real r::Real
  expansion, frame = rate_modulated_cascade(-1, κ, r, ω, t)
  @test completion_error(expansion, Gram(), frame) isa FloquetExpansions.FractionalJumpOnset
  spectral = positive_completion(expansion, Spectral(), frame)
  spectral_data = factorization(spectral)
  @test spectral_data.puiseux == [false, false, true]

  numeric, numeric_frame = rate_modulated_cascade(-1, 1, 1 // 2, ω, t)
  @test completion_error(numeric, Gram(), numeric_frame) isa
    FloquetExpansions.FractionalJumpOnset
  @test factorization(positive_completion(numeric, Spectral(), numeric_frame)).puiseux ==
    [false, false, true]
end

@testset "zero diagonal with Hermitian coupling is a PSD obstruction" begin
  fock = FockSpace(:cp_validation_zero_diagonal)
  a = Destroy(fock, :a)
  frame = JumpBasis(a, a^2)
  @variables ω::Real t::Real
  cross = dissipator(a + a^2) - dissipator(a) - dissipator(a^2)
  expansion = floquet_expansion(SQA.SuperOperator(cross), ω, t, VanVleck(), 1)

  error = try
    positive_completion(expansion, Gram(), frame)
    nothing
  catch caught
    caught
  end
  @test error isa FloquetExpansions.CompletionObstruction
  @test error.rate_order == 0
  @test error.reason == :zero_diagonal_coupling
end

@testset "coherent Liouvillian completes in an empty automatic frame" begin
  pauli = PauliSpace(:cp_validation_coherent)
  σx = Pauli(pauli, :sigma, 1)
  σz = Pauli(pauli, :sigma, 3)
  @variables ω::Real

  generator = PeriodicGenerator(
    Dict(
      0 => SQA.SuperOperator(hamiltonian_action(σz)),
      1 => SQA.SuperOperator(hamiltonian_action(σx)),
      -1 => SQA.SuperOperator(hamiltonian_action(σx)),
    ),
    ω,
  )
  raw = floquet_expansion(generator, VanVleck(), 3)

  for (method, factorization_type) in
      ((Gram(), GramFactorization), (Spectral(), SpectralFactorization))
    completion = positive_completion(raw, method)
    @test factorization(completion) isa factorization_type
    @test isempty(channels(completion))
    @test size(kossakowski(completion)) == (0, 0)
    @test iszero(SQA.simplify(hamiltonian(completion) - hamiltonian(raw)))
    @test SQA.expand_completeness(SQA.SuperOperator(Lindbladian(completion))) ==
      effective_generator(completion)
  end
end

@testset "spectral symbolic rank strata separate positivity and regularity" begin
  pauli = PauliSpace(:cp_validation_symbolic_stratum)
  σx = Pauli(pauli, :sigma, 1)
  σy = Pauli(pauli, :sigma, 2)
  σz = Pauli(pauli, :sigma, 3)
  frame = JumpBasis(σz, σy)
  @variables ω::Real γ::Real

  leading = γ * dissipator(σz) + dissipator(σy)
  coherent_rotation = hamiltonian_action(σx)
  diagonal_difference = dissipator(σy) - dissipator(σz)
  quadrature = im * (1 // 2) * diagonal_difference
  generator = PeriodicGenerator(
    Dict(
      0 => SQA.SuperOperator(leading),
      1 => SQA.SuperOperator(coherent_rotation + quadrature),
      -1 => SQA.SuperOperator(coherent_rotation - quadrature),
    ),
    ω,
  )
  expansion = floquet_expansion(generator, VanVleck(), 2)
  completion = positive_completion(expansion, Spectral(), frame)

  @test validation_has_condition(positivity_conditions(completion), γ)
  @test validation_has_condition(regularity_conditions(completion), γ - 1; up_to_sign=true)
  validate_retained_contract(completion, expansion, frame, 1)
end

@testset "Gram completion is covariant under a nonunitary rational frame congruence" begin
  fock = FockSpace(:cp_validation_congruence)
  a = Destroy(fock, :a)
  native = JumpBasis(a, a^2)
  g1 = a + (1 // 2) * a^2
  g2 = 2a - a^2
  transformed = JumpBasis(g1, g2)
  channel = 2g1 + 3g2
  @variables ω::Real t::Real

  expansion = floquet_expansion(dissipator(channel), ω, t, VanVleck(), 1)
  native_completion = positive_completion(expansion, Gram(), native)
  transformed_completion = positive_completion(expansion, Gram(), transformed)

  transform = [
    convert(SQA.CNum, 1) convert(SQA.CNum, 2)
    convert(SQA.CNum, 1 // 2) convert(SQA.CNum, -1)
  ]
  transformed_in_native = validation_matrix_mul(
    transform,
    validation_matrix_mul(
      kossakowski(transformed_completion), validation_matrix_adjoint(transform)
    ),
  )

  @test validation_matrix_equal(kossakowski(native_completion), transformed_in_native)
  @test iszero(
    SQA.simplify(hamiltonian(native_completion) - hamiltonian(transformed_completion))
  )
  validate_retained_contract(native_completion, expansion, native, 0)
  validate_retained_contract(transformed_completion, expansion, transformed, 0)
end

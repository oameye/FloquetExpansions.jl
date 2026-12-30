using Test
using FloquetExpansions
using JET: JET
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: @variables

const SQA = SecondQuantizedAlgebra

@testset "JET" begin
  JET.test_package(FloquetExpansions; target_modules=(FloquetExpansions,))
end

@testset "expansion algorithm optimizer stability" begin
  pauli = PauliSpace(:jet_expansion_algorithm)
  σx = Pauli(pauli, :sigma, 1)
  σz = Pauli(pauli, :sigma, 3)
  @variables ω_bf::Real t0_bf::Real
  generator = PeriodicGenerator(Dict(0 => 1 * σz, 1 => 1 * σx, -1 => 1 * σx), ω_bf)

  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, VanVleck(), 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, BlochFeshbach(), 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, FloquetMagnus(), 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, BlochFeshbach(FloquetMagnus()), 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, BlochFeshbach(FloquetMagnus(t0_bf)), 2
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, BrillouinWigner(), 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, BlochFeshbach(BrillouinWigner()), 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, DesCloizeaux(), 4
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, BlochFeshbach(DesCloizeaux()), 4
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, Cayley(), 4
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, BlochFeshbach(Cayley()), 4
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, ObservableGauge(σz), 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, BlochFeshbach(ObservableGauge(σz)), 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, BirkhoffNormalForm(σz), 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator, BlockDiagonal((1 // 2) * (one(σz) + σz)), 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    generator,
    CompositeGauge(ObservableGauge(σz), BlockDiagonal((1 // 2) * (one(σz) + σz))),
    3,
  )

  liouvillian_generator = PeriodicGenerator(
    Dict(
      0 => SQA.SuperOperator(hamiltonian_action(σz)),
      1 => SQA.SuperOperator(dissipator(σx)),
      -1 => SQA.SuperOperator(hamiltonian_action(σx)),
    ),
    ω_bf,
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    liouvillian_generator, VanVleck(), 2
  )
  JET.@test_opt target_modules = (FloquetExpansions,) floquet_expansion(
    liouvillian_generator, BlochFeshbach(), 2
  )
end

@testset "completion optimizer stability" begin
  fock = FockSpace(:jet_completion_fock)
  a = Destroy(fock, :a)
  @variables ω::Real t::Real
  gram_frame = JumpBasis(a, a^2)
  gram_generator = SQA.SuperOperator(dissipator(a + a^2) + dissipator(a + im * a^2))
  gram_expansion = floquet_expansion(gram_generator, ω, t, VanVleck(), 1)

  JET.@test_opt target_modules = (FloquetExpansions,) positive_completion(
    gram_expansion, Gram(), gram_frame
  )
  JET.@test_opt target_modules = (FloquetExpansions,) positive_completion(
    gram_expansion, Gram()
  )

  pauli = PauliSpace(:jet_completion_pauli)
  σx = Pauli(pauli, :sigma, 1)
  σy = Pauli(pauli, :sigma, 2)
  σz = Pauli(pauli, :sigma, 3)
  recursive_frame = JumpBasis(σx, σy, σz)
  recursive_expansion = floquet_expansion(
    hamiltonian_action(cos(ω * t) * σx) + dissipator(σz), ω, t, VanVleck(), 3
  )

  JET.@test_opt target_modules = (FloquetExpansions,) positive_completion(
    recursive_expansion, Gram(), recursive_frame
  )
  JET.@test_opt target_modules = (FloquetExpansions,) positive_completion(
    recursive_expansion, Gram()
  )

  spectral_frame = JumpBasis(σz, σy)
  JET.@test_opt target_modules = (FloquetExpansions,) positive_completion(
    recursive_expansion, Spectral(), spectral_frame
  )
  JET.@test_opt target_modules = (FloquetExpansions,) positive_completion(
    recursive_expansion, Spectral()
  )

  completion = positive_completion(gram_expansion, Gram(), gram_frame)
  JET.@test_opt target_modules = (FloquetExpansions,) hamiltonian(completion)
  JET.@test_opt target_modules = (FloquetExpansions,) kossakowski_component(completion, 0)
end

@testset "native graded channel optimizer stability" begin
  T = ComplexF64
  channels = [
    FloquetExpansions.GradedChannel{T}(0, [T[1, 0, 0], T[0, 1, 0], T[0, 0, 1]]),
    FloquetExpansions.GradedChannel{T}(1, [T[0, 1, 1]]),
  ]
  JET.@test_opt target_modules = (FloquetExpansions,) FloquetExpansions.active_channels(
    channels, 2, 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) FloquetExpansions.known_gram(
    channels, 2, 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) FloquetExpansions.gram_coefficient(
    channels, 2, 3
  )
  JET.@test_opt target_modules = (FloquetExpansions,) FloquetExpansions.store_births!(
    copy(channels), zeros(T, 3, 1), T[1], 2
  )
end

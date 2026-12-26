using Test
using LinearAlgebra: I, eigvals, norm
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: Symbolics, @variables
using FloquetExpansions

const SQA = SecondQuantizedAlgebra

include(joinpath(@__DIR__, "..", "helpers", "shared.jl"))

@variables ω_nf::Real t_nf::Real

@testset "StaticSlotContext and CompositeSlot compose cleanly inside native recurrences" begin
  q = NLevelSpace(:slot_ctx_q, 2)
  σ(i, j) = Transition(q, :σ, i, j)
  H = (1 // 2) * (σ(1, 1) - σ(2, 2)) + cos(ω_nf * t_nf) * (σ(1, 2) + σ(2, 1))
  L = harmonics(hamiltonian_action(H) + (1 // 5) * dissipator(σ(1, 2)), ω_nf, t_nf)
  lowering = FloquetExpansions.SQALowering{Complex{Rational{BigInt}}}(L)
  Lh = FloquetExpansions.lower_generator(lowering, L)

  slot = FloquetExpansions.CompositeSlot(
    FloquetExpansions.VanVleckSlot(), FloquetExpansions.VanVleckSlot()
  )
  E_hd, S_hd, _ = FloquetExpansions.floquet_recurrence(HoriDeprit(), Lh, 3, slot)
  E_bf, S_bf, _ = FloquetExpansions.floquet_recurrence(BlochFeshbach(), Lh, 3, slot)
  E_ref, _, _ = FloquetExpansions.floquet_recurrence(
    BlochFeshbach(), Lh, 3, FloquetExpansions.VanVleckSlot()
  )
  @test all(iszero(a - b) for (a, b) in zip(E_hd, E_bf))
  @test all(iszero(a - b) for (a, b) in zip(E_bf, E_ref))
  @test all(iszero, S_hd)
  @test all(iszero, S_bf)
end

@testset "BirkhoffNormalForm eliminates non-resonant terms cutoff-free in closed and open systems" begin
  fock = FockSpace(:bnf_boson)
  a = Destroy(fock, :a)
  n_op = a' * a
  H =
    (1 // 2) * n_op +
    cos(ω_nf * t_nf) * (a + a' + a * a + a' * a') +
    cos(2 * ω_nf * t_nf) * (a * a + a' * a')

  vv = floquet_expansion(H, ω_nf, t_nf, VanVleck(), 4)
  bnf_hd = floquet_expansion(H, ω_nf, t_nf, HoriDeprit(BirkhoffNormalForm()), 4)
  bnf_bf = floquet_expansion(H, ω_nf, t_nf, BlochFeshbach(BirkhoffNormalForm(n_op)), 4)

  @test iszero(SQA.simplify(effective_generator(bnf_hd) - effective_generator(bnf_bf)))
  @test iszero(
    SQA.simplify(effective_generator(bnf_hd) - adjoint(effective_generator(bnf_hd)))
  )
  @test !iszero(SQA.simplify(SQA.commutator(n_op, effective_generator(vv))))
  @test iszero(SQA.simplify(SQA.commutator(n_op, effective_generator(bnf_hd))))

  f1 = FockSpace(:bnf_m1)
  f2 = FockSpace(:bnf_m2)
  h12 = f1 ⊗ f2
  a1 = Destroy(h12, :a, 1)
  a2 = Destroy(h12, :b, 2)
  n1 = a1' * a1
  n2 = a2' * a2
  Q_tot = n1 + n2
  H_two =
    (1 // 2) * n1 +
    (1 // 2) * n2 +
    cos(ω_nf * t_nf) * (a1 + a1' + a2 + a2') +
    cos(2 * ω_nf * t_nf) * (a1 * a2 + a1' * a2' + a1' * a2 + a2' * a1)
  bnf_two = floquet_expansion(H_two, ω_nf, t_nf, BirkhoffNormalForm(Q_tot), 4)
  @test iszero(SQA.simplify(SQA.commutator(Q_tot, effective_generator(bnf_two))))

  sp = SpinSpace(:bnf_spin)
  Jx = Spin(sp, :J, 1)
  Jz = Spin(sp, :J, 3)
  H_sp = (1 // 2) * Jz + cos(ω_nf * t_nf) * (Jx + Jz) + cos(2 * ω_nf * t_nf) * Jx
  bnf_sp = floquet_expansion(H_sp, ω_nf, t_nf, BirkhoffNormalForm(Jz), 4)
  @test iszero(SQA.simplify(SQA.commutator(Jz, effective_generator(bnf_sp))))

  q = NLevelSpace(:bnf_open_q, 2)
  σ(i, j) = Transition(q, :σ, i, j)
  σz = σ(1, 1) - σ(2, 2)
  σx = σ(1, 2) + σ(2, 1)
  L_coh =
    SQA.SuperOperator(hamiltonian_action((1 // 2) * σz + cos(ω_nf * t_nf) * (σx + σz))) +
    cos(ω_nf * t_nf) * SQA.SuperOperator(dissipator(σx))
  bnf_open = floquet_expansion(L_coh, ω_nf, t_nf, BirkhoffNormalForm(σz), 3)
  @test iszero(
    SQA.expand_completeness(
      SQA.commutator(
        SQA.SuperOperator(hamiltonian_action(σz)), effective_generator(bnf_open)
      ),
    ),
  )

  H_res =
    n1 - n2 + expim(-ω_nf * t_nf) * (n1 + a1 * a2) + expim(ω_nf * t_nf) * (n1 + a1' * a2')
  @test_throws ArgumentError floquet_expansion(
    H_res, ω_nf, t_nf, BirkhoffNormalForm(Q_tot), 2
  )
  @test_throws ArgumentError BirkhoffNormalForm(a)
  @test_throws ArgumentError BirkhoffNormalForm(one(n_op))
end

@testset "BlockDiagonal block-diagonalizes closed systems with diagonal and non-diagonal H_0" begin
  q3 = NLevelSpace(:blk_qutrit, 3)
  E(i, j) = Transition(q3, :E, i, j)
  P = E(1, 1) + E(2, 2)
  Q = one(P) - P

  H_diag =
    E(1, 1) +
    2 * E(2, 2) +
    5 * E(3, 3) +
    cos(ω_nf * t_nf) * (E(1, 3) + E(3, 1) + E(2, 3) + E(3, 2)) +
    cos(2 * ω_nf * t_nf) * (E(1, 3) + E(3, 1) + E(1, 2) + E(2, 1))
  vv_d = floquet_expansion(H_diag, ω_nf, t_nf, VanVleck(), 4)
  bd_hd = floquet_expansion(H_diag, ω_nf, t_nf, HoriDeprit(BlockDiagonal(P)), 4)
  bd_bf = floquet_expansion(H_diag, ω_nf, t_nf, BlochFeshbach(BlockDiagonal(P)), 4)

  @test iszero(SQA.simplify(effective_generator(bd_hd) - effective_generator(bd_bf)))
  @test iszero(
    SQA.simplify(effective_generator(bd_hd) - adjoint(effective_generator(bd_hd)))
  )
  @test !iszero(SQA.simplify(P * effective_generator(vv_d) * Q))
  @test iszero(SQA.simplify(P * effective_generator(bd_hd) * Q))
  @test iszero(SQA.simplify(Q * effective_generator(bd_hd) * P))

  subs = Dict(ω_nf => 9.0)
  ev_vv = sort(real.(eigvals(tomatrix(effective_generator(vv_d), 3, subs))))
  ev_bd = sort(real.(eigvals(tomatrix(effective_generator(bd_hd), 3, subs))))
  @test norm(ev_vv - ev_bd) < 1e-3

  H_nondiag =
    E(1, 1) +
    2 * E(2, 2) +
    (1 // 2) * (E(1, 2) + E(2, 1)) +
    5 * E(3, 3) +
    cos(ω_nf * t_nf) * (E(1, 3) + E(3, 1) + E(2, 3) + E(3, 2)) +
    cos(2 * ω_nf * t_nf) * (E(1, 3) + E(3, 1))
  vv_nondiag = floquet_expansion(H_nondiag, ω_nf, t_nf, VanVleck(), 4)
  bd_nondiag_hd = floquet_expansion(H_nondiag, ω_nf, t_nf, HoriDeprit(BlockDiagonal(P)), 4)
  bd_nondiag_bf = floquet_expansion(
    H_nondiag, ω_nf, t_nf, BlochFeshbach(BlockDiagonal(P)), 4
  )

  @test iszero(
    SQA.simplify(effective_generator(bd_nondiag_hd) - effective_generator(bd_nondiag_bf))
  )
  @test iszero(
    SQA.simplify(
      effective_generator(bd_nondiag_hd) - adjoint(effective_generator(bd_nondiag_hd))
    ),
  )
  @test iszero(SQA.simplify(P * effective_generator(bd_nondiag_hd) * Q))
  @test iszero(SQA.simplify(Q * effective_generator(bd_nondiag_hd) * P))
  ev_vv_nondiag = sort(real.(eigvals(tomatrix(effective_generator(vv_nondiag), 3, subs))))
  ev_bd_nondiag = sort(
    real.(eigvals(tomatrix(effective_generator(bd_nondiag_hd), 3, subs)))
  )
  @test norm(ev_vv_nondiag - ev_bd_nondiag) < 1e-3

  fock = FockSpace(:blk_hyb_b)
  pauli = PauliSpace(:blk_hyb_q)
  h_all = fock ⊗ pauli
  a = Destroy(h_all, :a, 1)
  sz = Pauli(h_all, :σ, 3, 2)
  sx = Pauli(h_all, :σ, 1, 2)
  P_up = (1 // 2) * (one(sz) + sz)
  Q_dn = one(sz) - P_up
  H_jc =
    (1 // 3) * (a' * a) +
    2 * sz +
    cos(ω_nf * t_nf) * (a * sx + a' * sx) +
    cos(2 * ω_nf * t_nf) * sx
  bd_jc = floquet_expansion(H_jc, ω_nf, t_nf, BlockDiagonal(P_up), 3)
  @test iszero(SQA.simplify(P_up * effective_generator(bd_jc) * Q_dn))

  @test_throws ArgumentError BlockDiagonal(zero(P))
  @test_throws ArgumentError BlockDiagonal(one(P))
  @test_throws ArgumentError BlockDiagonal(E(1, 2))
  @test_throws ArgumentError BlockDiagonal(2 * E(1, 1))
end

@testset "open-system BlockDiagonal performs Floquet adiabatic elimination preserving TP and spectrum" begin
  q3 = NLevelSpace(:blk_open_q3, 3)
  E(i, j) = Transition(q3, :E, i, j)
  P = E(1, 1) + E(2, 2)
  H0 = (1 // 3) * (E(1, 1) - E(2, 2)) + 3 * E(3, 3)
  H_drive =
    H0 +
    cos(ω_nf * t_nf) * (E(1, 3) + E(3, 1) + E(2, 3) + E(3, 2)) +
    cos(2 * ω_nf * t_nf) * (E(1, 3) + E(3, 1))
  L_open =
    hamiltonian_action(H_drive) + 2 * dissipator(E(1, 3)) + (3 // 2) * dissipator(E(2, 3))

  vv_open = floquet_expansion(L_open, ω_nf, t_nf, VanVleck(), 3)
  bd_hd = floquet_expansion(L_open, ω_nf, t_nf, HoriDeprit(BlockDiagonal(P)), 3)
  bd_bf = floquet_expansion(L_open, ω_nf, t_nf, BlochFeshbach(BlockDiagonal(P)), 3)

  @test iszero(SQA.simplify(effective_generator(bd_hd) - effective_generator(bd_bf)))
  @test iszero(
    SQA.expand_completeness(
      SQA.spre(FloquetExpansions.dual_apply(effective_generator(bd_hd), one(SQA.QAdd)))
    ),
  )

  function superop_matrix_3(L::SQA.SuperOperator, subs)
    M = zeros(ComplexF64, 9, 9)
    for (term, c) in L
      l = tomatrix(SQA.left_operator(term), 3, subs)
      r = tomatrix(SQA.right_operator(term), 3, subs)
      M .+= numeric(c, subs) .* kron(transpose(r), l)
    end
    return M
  end
  subs = Dict(ω_nf => 12.0)
  M_vv = superop_matrix_3(effective_generator(vv_open), subs)
  M_bd = superop_matrix_3(effective_generator(bd_hd), subs)
  P_mat = tomatrix(P, 3, subs)
  Pi_P = kron(transpose(P_mat), P_mat)
  Pi_Q = Matrix{ComplexF64}(I, 9, 9) - Pi_P
  @test norm(Pi_Q * M_vv * Pi_P) > 1e-4
  @test norm(Pi_Q * M_bd * Pi_P) < 1e-12

  ev_vv = sort(eigvals(M_vv); by=z -> (round(real(z); digits=5), round(imag(z); digits=5)))
  ev_bd = sort(eigvals(M_bd); by=z -> (round(real(z); digits=5), round(imag(z); digits=5)))
  @test norm(ev_vv - ev_bd) < 1e-2
end

@testset "CompositeGauge chains static gauges cleanly" begin
  q3 = NLevelSpace(:comp_q3, 3)
  E(i, j) = Transition(q3, :E, i, j)
  P = E(1, 1) + E(2, 2)
  Q = one(P) - P
  O = E(1, 1) - E(2, 2)

  H =
    E(1, 1) +
    2 * E(2, 2) +
    5 * E(3, 3) +
    cos(ω_nf * t_nf) * (E(1, 3) + E(3, 1) + E(1, 2) + E(2, 1)) +
    cos(2 * ω_nf * t_nf) * (E(1, 3) + E(3, 1) + E(2, 3) + E(3, 2))

  cg1 = CompositeGauge(ObservableGauge(O), BlockDiagonal(P))
  ex1_hd = floquet_expansion(H, ω_nf, t_nf, HoriDeprit(cg1), 3)
  ex1_bf = floquet_expansion(H, ω_nf, t_nf, BlochFeshbach(cg1), 3)
  @test iszero(SQA.simplify(effective_generator(ex1_hd) - effective_generator(ex1_bf)))
  Obar1 = FloquetExpansions.dressed_observable_average(
    getfield(ex1_hd, :micromotion_components), FloquetExpansions.qadd(O), ω_nf, 3
  )
  for n in 1:3
    @test iszero(SQA.simplify(SQA.commutator(FloquetExpansions.qadd(O), Obar1[n])))
  end

  cg2 = CompositeGauge(BirkhoffNormalForm(O), BlockDiagonal(P))
  ex2 = floquet_expansion(H, ω_nf, t_nf, cg2, 3)
  @test iszero(SQA.simplify(P * effective_generator(ex2) * Q))
  @test iszero(SQA.simplify(SQA.commutator(O, effective_generator(ex2))))

  cg3 = CompositeGauge(BlockDiagonal(P), FloquetMagnus())
  ex3 = floquet_expansion(H, ω_nf, t_nf, cg3, 3)
  @test iszero(SQA.simplify(P * effective_generator(ex3) * Q))

  q2 = NLevelSpace(:comp_open_q2, 2)
  σ(i, j) = Transition(q2, :σ, i, j)
  σz = σ(1, 1) - σ(2, 2)
  σx = σ(1, 2) + σ(2, 1)
  L_q =
    hamiltonian_action((1 // 2) * σz + cos(ω_nf * t_nf) * σx) +
    (1 // 5) * dissipator(σ(1, 2))
  cg4 = CompositeGauge(ObservableGauge(σz), GKSLNormalForm())
  ex4 = floquet_expansion(L_q, ω_nf, t_nf, cg4, 3)
  Obar4 = FloquetExpansions.dressed_observable_average(
    getfield(ex4, :micromotion_components), FloquetExpansions.qadd(σz), ω_nf, 3
  )
  @test iszero(SQA.simplify(Obar4[1] - σz))
  for n in 2:3
    @test iszero(Obar4[n])
  end
end

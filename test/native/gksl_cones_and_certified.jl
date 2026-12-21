using Test
using LinearAlgebra
using Symbolics
using SecondQuantizedAlgebra
using FloquetExpansions
using FloquetExpansions:
  GKSLCertificate,
  NativeArithmetic,
  ParameterScalar,
  ParameterSignError,
  parameter_sign,
  parameter_variable,
  polynomial_matrix_psd_threshold

const SQA = SecondQuantizedAlgebra

eval_rate(rate, subs) = real(ComplexF64(SQA.to_complex(SQA.substitute(rate, subs))))

@testset "Tiered exact positivity (Sturm and quadratic SOS)" begin
  p1 = parameter_variable(1)
  p2 = parameter_variable(2)

  # Univariate Sturm on (0, Inf): strictly positive despite mixed signs
  @test parameter_sign(100 * p1^2 - 199 * p1 + 100) == 1
  @test parameter_sign(p1^4 - 2 * p1^2 + 2) == 1
  @test parameter_sign(-(100 * p1^2 - 199 * p1 + 100)) == -1

  # Indefinite or vanishing on (0, Inf) must throw ParameterSignError
  @test_throws ParameterSignError parameter_sign(p1^2 - 2 * p1 + 1)
  @test_throws ParameterSignError parameter_sign(p1 - 1)

  # Multivariate quadratic SOS via exact LDL^T
  @test parameter_sign(p1^2 - p1 * p2 + p2^2) == 1
  @test parameter_sign(2 * p1^2 - 2 * p1 * p2 + p2^2) == 1
  @test parameter_sign(-(p1^2 - p1 * p2 + p2^2)) == -1
  @test_throws ParameterSignError parameter_sign(p1^2 - 2 * p1 * p2 + p2^2)
end

@testset "Symbolic linear parameter cones (assumptions)" begin
  h = FockSpace(:cavity)
  a = Destroy(h, :a)
  @variables ω::Real t::Real Δ::Real χ::Real F::Real κ::Real κ_down::Real κ_up::Real

  # Red-detuned Kerr oscillator (Δ < 0, χ > 0): without χ + Δ > 0, global non-resonance
  # cannot be certified at order 7; with assumptions=(χ + Δ,), the simplicial cone
  # {Δ < 0, χ + Δ > 0} certifies c1 / c2 = (Δ + χ) / χ > 0 and closes order 7 symbolically.
  H_red = Δ * a' * a + χ * a' * a * a' * a + F * (a + a') * cos(ω * t)
  L_red = hamiltonian_action(H_red) + κ * dissipator(a)

  @test_throws ArgumentError floquet_expansion(
    L_red, ω, t, GKSLNormalForm(; negative=(Δ,)), 7
  )

  gauge_red = GKSLNormalForm(; negative=(Δ,), assumptions=(χ + Δ,))
  x_red = floquet_expansion(L_red, ω, t, gauge_red, 7)

  cert = certificate(x_red)
  @test cert isa GKSLCertificate
  @test cert.arithmetic === :exact_symbolic
  @test cert.formal_terminal == true
  @test cert.micromotion_orders == 1:5
  @test cert.residual_bound == 0.0
  @test isnothing(cert.catalyst)
  @test length(cert.assumptions) == 1
  @test length(cert.order_methods) == 6
  @test cert.order_methods[end] === :terminal_gauge

  pos = positivity_conditions(x_red)
  @test any(c -> iszero(Symbolics.simplify(c - (χ + Δ))), pos)
  @test any(c -> iszero(Symbolics.simplify(c + Δ)), pos)
  @test certified_cp_threshold(x_red) == 0 // 1

  # Compare numeric specialization in the red-detuned cone against direct numeric order-7 Kerr
  subs_red = Dict(Δ => -1 // 2, χ => 2, F => 1 // 2, κ => 4 // 5, ω => 10)
  H_red_num = -(1 // 2) * a' * a + 2 * a' * a * a' * a + (1 // 2) * (a + a') * cos(ω * t)
  L_red_num = hamiltonian_action(H_red_num) + (4 // 5) * dissipator(a)
  x_red_num = floquet_expansion(L_red_num, ω, t, GKSLNormalForm(), 7)

  @test length(channels(x_red)) == length(channels(x_red_num))
  for (p_sym, p_num) in zip(channels(x_red), channels(x_red_num))
    rate_sym = eval_rate(last(p_sym), subs_red)
    rate_num = eval_rate(last(p_num), Dict(ω => 10))
    @test rate_sym > 0
    @test isapprox(rate_sym, rate_num; rtol=1e-12)
  end

  # Multi-facet simplicial cone on 5-parameter symbolic thermal Kerr at order 5
  H_th = Δ * a' * a + χ * a' * a * a' * a + F * (a + a') * cos(ω * t)
  L_th = hamiltonian_action(H_th) + κ_down * dissipator(a) + κ_up * dissipator(a')
  x_th = floquet_expansion(
    L_th, ω, t, GKSLNormalForm(; assumptions=(κ_down - κ_up, Δ - χ)), 5
  )
  pos_th = positivity_conditions(x_th)
  @test any(c -> iszero(Symbolics.simplify(c - (κ_down - κ_up))), pos_th)
  @test any(c -> iszero(Symbolics.simplify(c - (Δ - χ))), pos_th)
  @test length(certificate(x_th).assumptions) == 2

  # Input validation for invalid assumptions
  @test_throws ArgumentError floquet_expansion(
    L_th, ω, t, GKSLNormalForm(; assumptions=(κ_down^2,)), 3
  )
  @test_throws ArgumentError floquet_expansion(
    L_th, ω, t, GKSLNormalForm(; assumptions=(ω - κ_down,)), 3
  )
  @test_throws ArgumentError floquet_expansion(
    L_th, ω, t, GKSLNormalForm(; assumptions=(κ_down - κ_up, κ_up - κ_down)), 3
  )
end

@testset "Certified CP frequency threshold" begin
  R = Rational{BigInt}
  C = Complex{R}

  # 1x1 polynomial 1 - 10ε + 9ε^2 = (1 - ε)(1 - 9ε): smallest positive root is ε = 1/9 -> ω_CP = 9
  C1 = [fill(C(1, 0), 1, 1), fill(C(-10, 0), 1, 1), fill(C(9, 0), 1, 1)]
  w1 = polynomial_matrix_psd_threshold(C1)
  @test w1 isa Rational{BigInt}
  @test w1 >= 9 // 1
  @test w1 < 10 // 1

  # Always positive 1 + ε^2 -> threshold 0
  C_pos = [fill(C(1, 0), 1, 1), fill(C(0, 0), 1, 1), fill(C(1, 0), 1, 1)]
  @test polynomial_matrix_psd_threshold(C_pos) == 0 // 1

  # 2x2 Hermitian matrix [1 + ε^2  2ε; 2ε  1 - ε^2]: det = 1 - 4ε^2 - ε^4
  M0 = C[1 0; 0 1]
  M1 = C[0 2; 2 0]
  M2 = C[1 0; 0 -1]
  w2 = polynomial_matrix_psd_threshold([M0, M1, M2])
  @test w2 isa Rational{BigInt}
  @test w2 > 2 // 1
  @test w2 < 5 // 2
  # Verify PSD at ω = w2 (i.e. ε = 1/w2)
  eps_ok = Float64(1 / w2)
  M_ok =
    Float64.(real.(M0)) .+ eps_ok .* Float64.(real.(M1)) .+ eps_ok^2 .* Float64.(real.(M2))
  @test eigmin(Hermitian(M_ok)) >= -1e-12

  # End-to-end on numeric rational driven Kerr order 5 (rank-deficient C_0: finite GKSL
  # normal form is CP at all ω > 0, while the raw order-4 truncation is not CP at any ω)
  h = FockSpace(:cavity)
  a = Destroy(h, :a)
  @variables ω::Real t::Real
  H = (1 // 2) * a' * a + (3 // 10) * a' * a * a' * a + (2 // 5) * (a + a') * cos(ω * t)
  L = hamiltonian_action(H) + (4 // 5) * dissipator(a)
  x = floquet_expansion(L, ω, t, GKSLNormalForm(), 5)
  @test certified_cp_threshold(x) == 0 // 1
  @test isnothing(certified_cp_threshold(x; truncated=true))

  # Full-rank dissipative qubit (C_0 strictly positive definite): truncated=true yields
  # a finite exact Sturm-certified rational frequency threshold
  hq = PauliSpace(:cp_q)
  qx, qy, qz = Pauli(hq, :σ, 1), Pauli(hq, :σ, 2), Pauli(hq, :σ, 3)
  qm = (1 // 2) * (qx - im * qy)
  qp = (1 // 2) * (qx + im * qy)
  Hq = (1 // 2) * qz + (2 // 5) * qx * cos(ω * t)
  Lq =
    hamiltonian_action(Hq) +
    (3 // 5) * dissipator(qm) +
    (1 // 5) * dissipator(qp) +
    (1 // 4) * dissipator(qz)
  xq = floquet_expansion(Lq, ω, t, GKSLNormalForm(), 4)
  @test certified_cp_threshold(xq) == 0 // 1
  w_q = certified_cp_threshold(xq; truncated=true)
  @test w_q isa Rational{BigInt}
  @test w_q >= 0 // 1
end

@testset "CertifiedFloat Schur backend (2-qubit and 3-qubit spin chains)" begin
  @test ExactArithmetic() isa NativeArithmetic
  @test CertifiedFloat() isa NativeArithmetic
  @test CertifiedFloat(; rtol=1e-8).rtol == 1e-8
  @test_throws ArgumentError CertifiedFloat(; rtol=0.0)
  @test_throws ArgumentError CertifiedFloat(; rtol=-1e-5)

  @variables ω::Real t::Real

  # 2-qubit coherent + thermal system: compare CertifiedFloat against ExactArithmetic
  h1 = PauliSpace(:q1)
  h2 = PauliSpace(:q2)
  h12 = h1 ⊗ h2
  sx1, sy1, sz1 = Pauli(h12, :σ1, 1, 1), Pauli(h12, :σ1, 2, 1), Pauli(h12, :σ1, 3, 1)
  sx2, sy2, sz2 = Pauli(h12, :σ2, 1, 2), Pauli(h12, :σ2, 2, 2), Pauli(h12, :σ2, 3, 2)
  sm1 = (1 // 2) * (sx1 - im * sy1)
  sp1 = (1 // 2) * (sx1 + im * sy1)
  sm2 = (1 // 2) * (sx2 - im * sy2)

  H2 =
    (1 // 2) * sz1 +
    (3 // 4) * sz2 +
    (1 // 3) * sx1 * sx2 +
    (2 // 5) * (sx1 + sx2) * cos(ω * t)
  L2 =
    hamiltonian_action(H2) +
    (3 // 5) * dissipator(sm1) +
    (1 // 5) * dissipator(sp1) +
    (2 // 5) * dissipator(sm2)

  x2_exact = floquet_expansion(L2, ω, t, GKSLNormalForm(), 4)
  x2_hd = floquet_expansion(
    L2, ω, t, GKSLNormalForm(; arithmetic=CertifiedFloat(; rtol=1e-9)), 4
  )
  x2_bf = floquet_expansion(
    L2,
    ω,
    t,
    GKSLNormalForm(; algorithm=BlochFeshbach(), arithmetic=CertifiedFloat(; rtol=1e-9)),
    4,
  )

  cert2 = certificate(x2_hd)
  @test cert2.arithmetic === :certified_float
  @test cert2.residual_bound <= 1e-9
  @test cert2.formal_terminal == false
  @test cert2.micromotion_orders == 1:3
  @test cert2.order_methods == fill(:certified_float_schur, 3)
  @test certified_cp_threshold(x2_hd) == 0 // 1

  # Channel rates are strictly positive at finite ω
  for p in channels(x2_hd)
    @test eval_rate(last(p), Dict(ω => 10)) > 0
  end

  # Verify BF and HD produce consistent certified expansions and match exact Kossakowski positivity
  @test certificate(x2_bf).residual_bound <= 1e-9
  @test length(channels(x2_bf)) == length(channels(x2_hd))
  @test !iszero(micromotion(x2_hd))
  @test !iszero(micromotion(x2_bf))

  # 3-qubit (d = 8, D = 64) driven dissipative spin chain with coherent XX couplings
  h3 = PauliSpace(:q3)
  h123 = h1 ⊗ h2 ⊗ h3
  s1x, s1y, s1z = Pauli(h123, :σ1, 1, 1), Pauli(h123, :σ1, 2, 1), Pauli(h123, :σ1, 3, 1)
  s2x, s2y, s2z = Pauli(h123, :σ2, 1, 2), Pauli(h123, :σ2, 2, 2), Pauli(h123, :σ2, 3, 2)
  s3x, s3y, s3z = Pauli(h123, :σ3, 1, 3), Pauli(h123, :σ3, 2, 3), Pauli(h123, :σ3, 3, 3)
  m1 = (1 // 2) * (s1x - im * s1y)
  m2 = (1 // 2) * (s2x - im * s2y)
  m3 = (1 // 2) * (s3x - im * s3y)

  H3 =
    (1 // 2) * s1z +
    (3 // 5) * s2z +
    (7 // 10) * s3z +
    (1 // 4) * (s1x * s2x + s2x * s3x) +
    (1 // 3) * (s1x + s3x) * cos(ω * t)
  L3 =
    hamiltonian_action(H3) +
    (1 // 2) * dissipator(m1) +
    (2 // 5) * dissipator(m2) +
    (3 // 10) * dissipator(m3)

  x3_hd = floquet_expansion(
    L3, ω, t, GKSLNormalForm(; arithmetic=CertifiedFloat(; rtol=1e-8)), 3
  )
  x3_bf = floquet_expansion(
    L3,
    ω,
    t,
    GKSLNormalForm(; algorithm=BlochFeshbach(), arithmetic=CertifiedFloat(; rtol=1e-8)),
    3,
  )

  cert3 = certificate(x3_hd)
  @test cert3.arithmetic === :certified_float
  @test cert3.residual_bound <= 1e-8
  @test cert3.order_methods == [:certified_float_schur, :certified_float_schur]
  @test certificate(x3_bf).residual_bound <= 1e-8
  @test length(channels(x3_hd)) >= 3
  for p in channels(x3_hd)
    @test eval_rate(last(p), Dict(ω => 10)) > 0
  end

  # CertifiedFloat rejects symbolic parameters
  @variables g::Real
  H_sym = g * s1z + (1 // 2) * s1x * cos(ω * t)
  L_sym = hamiltonian_action(H_sym) + (1 // 2) * dissipator(m1)
  @test_throws ArgumentError floquet_expansion(
    L_sym, ω, t, GKSLNormalForm(; arithmetic=CertifiedFloat()), 2
  )
end

@testset "GKSLCertificate provenance across engines" begin
  h = FockSpace(:cavity)
  a = Destroy(h, :a)
  @variables ω::Real t::Real

  # VanVleck rejects certificate and certified_cp_threshold
  H_kerr =
    (1 // 2) * a' * a + (3 // 10) * a' * a * a' * a + (2 // 5) * (a + a') * cos(ω * t)
  L_kerr = hamiltonian_action(H_kerr) + (4 // 5) * dissipator(a)
  vv = floquet_expansion(L_kerr, ω, t, VanVleck(), 3)
  @test_throws ArgumentError certificate(vv)
  @test_throws ArgumentError certified_cp_threshold(vv)

  # Exact rational primal polynomial
  x5 = floquet_expansion(L_kerr, ω, t, GKSLNormalForm(), 5)
  c5 = certificate(x5)
  @test c5.arithmetic === :exact_rational
  @test c5.formal_terminal == false
  @test c5.micromotion_orders == 1:4
  @test c5.residual_bound == 0.0
  @test all(==(:primal_polynomial), c5.order_methods)

  # Exact rational terminal single-mode
  x7 = floquet_expansion(L_kerr, ω, t, GKSLNormalForm(), 7)
  c7 = certificate(x7)
  @test c7.arithmetic === :exact_rational
  @test c7.formal_terminal == true
  @test c7.micromotion_orders == 1:5
  @test c7.order_methods[end] === :terminal_gauge

  # Active catalyst provenance
  x7_cat = floquet_expansion(L_kerr, ω, t, GKSLNormalForm(; catalyst=1 // 100), 7)
  c7_cat = certificate(x7_cat)
  @test c7_cat.catalyst == 1 // 100
  @test c7_cat.formal_terminal == false
  @test c7_cat.micromotion_orders == 1:6

  # Prosen quadratic engine provenance
  H_sq = (1 // 2) * a' * a + (1 // 5) * (a * a + a' * a') + (1 // 3) * (a + a') * cos(ω * t)
  L_sq = hamiltonian_action(H_sq) + (3 // 5) * dissipator(a) + (1 // 5) * dissipator(a')
  x_sq = floquet_expansion(L_sq, ω, t, GKSLNormalForm(), 5)
  c_sq = certificate(x_sq)
  @test c_sq.arithmetic === :exact_rational
  @test c_sq.formal_terminal == false
  @test c_sq.micromotion_orders == 1:4
end

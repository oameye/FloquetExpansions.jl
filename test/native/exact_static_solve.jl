using Test
using LinearAlgebra: Diagonal, I
using FloquetExpansions: FloquetExpansions

const FE = FloquetExpansions
const Q = Complex{Rational{BigInt}}
const R = Rational{BigInt}

function exact_fixture(weight)
  B = Q[1 0; 1//2 1; 0 0; 0 0]
  weights = R[weight, 1]
  hermitian(X) = (X + X') / 2
  g1 = hermitian(Q[1 2 0 1; 0 0 1im 0; 0 0 0 1; 0 0 0 0])
  g2 = hermitian(Q[0 1//3 1 0; 0 1 0 0; 0 0 0 1im; 0 0 0 0])
  g3 = hermitian(Q[0 0 0 0; 0 0 0 2//5; 0 0 0 0; 0 0 0 1])
  images = [g1, g2, g3]
  known = hermitian(Q[1//4 0 0 0; 1im 1//2 0 0; 0 0 0 0; 0 0 0 0])
  Y0 = Q[1//3 0; 0 -1im; 1//5 2; 0 1//7]
  Bw = B * Diagonal(Q.(weights))
  newborn = Q[0 0 0 0; 0 0 0 0; 0 0 2 0; 0 0 0 0]
  residual = known + Bw * Y0' + Y0 * Bw' + newborn - (3 * g1 - g2 // 2 + 2 * g3)
  return (; B, weights, images, known, residual)
end

@testset "exact static slot solves the orthonormal fixture" begin
  for weight in (1, 4)
    f = exact_fixture(weight)
    G = Matrix{Q}(I, 4, 4)
    Γ = Matrix{R}(I, 3, 3)
    exact = FE.native_exact_static_solve(
      f.residual, f.known, f.B, f.weights, f.images, G, Γ
    )
    @test exact isa FE.ExactStaticSolution{Q,R}
    @test exact.coordinates == R[3, -1 // 2, 2]
    @test exact.newborn_weights == R[2]
    @test exact.dark_residual == Q[0 0 0 0; 0 0 0 0; 0 0 2 0; 0 0 0 0]
  end
end

@testset "exact static slot is covariant under a non-orthonormal frame" begin
  f = exact_fixture(1)
  G = Matrix{Q}(I, 4, 4)
  Γ = Matrix{R}(I, 3, 3)
  reference = FE.native_exact_static_solve(
    f.residual, f.known, f.B, f.weights, f.images, G, Γ
  )

  A = Q[1 1//2 0 0; 0 1 1//3 0; 0 0 1 1im; 1//4 0 0 1]
  Ainv = inv(A)
  change(X) = Ainv * X * Ainv'
  transformed = FE.native_exact_static_solve(
    change(f.residual),
    change(f.known),
    Ainv * f.B,
    f.weights,
    change.(f.images),
    A' * G * A,
    Γ,
  )
  @test transformed.coordinates == reference.coordinates
  @test transformed.coefficient == change(reference.coefficient)
  @test transformed.dark_residual == change(reference.dark_residual)
  @test transformed.correction == Ainv * reference.correction
end

@testset "exact static slot is covariant under a gauge reparameterization" begin
  f = exact_fixture(1)
  G = Matrix{Q}(I, 4, 4)
  Γ = Matrix{R}(I, 3, 3)
  reference = FE.native_exact_static_solve(
    f.residual, f.known, f.B, f.weights, f.images, G, Γ
  )

  Rm = R[1 1 0; 0 2 0; 1//2 0 1]
  images = [sum(Rm[i, j] * f.images[i] for i in 1:3) for j in 1:3]
  transformed = FE.native_exact_static_solve(
    f.residual, f.known, f.B, f.weights, images, G, Matrix(transpose(Rm)) * Γ * Rm
  )
  @test transformed.coordinates == Rm \ reference.coordinates
  @test transformed.coefficient == reference.coefficient
end

@testset "exact static slot rejects an indefinite canonical residual" begin
  f = exact_fixture(1)
  G = Matrix{Q}(I, 4, 4)
  Γ = Matrix{R}(I, 3, 3)
  shifted = f.residual - Q[0 0 0 0; 0 0 0 0; 0 0 3 0; 0 0 0 0]
  @test_throws FE.NativePositivityError FE.native_exact_static_solve(
    shifted, f.known, f.B, f.weights, f.images, G, Γ
  )
  @test_throws DimensionMismatch FE.native_exact_static_solve(
    f.residual, f.known, f.B, R[1], f.images, G, Γ
  )
end

@testset "GKSL static slot bridges ExactSpectrahedra certificates and cover mode" begin
  B0 = zeros(Q, 2, 0)
  sol = FE.native_exact_static_solve(
    Q[0 1; 1 0], zeros(Q, 2, 2), B0, R[], [Q[1 0; 0 1]], I, Matrix{R}(I, 1, 1)
  )
  @test FE.exact_is_psd(sol.dark_residual, R) && sol.coordinates[1] >= 1

  err = try
    FE.native_exact_static_solve(
      Q[-1 0; 0 -1], zeros(Q, 2, 2), B0, R[], [Q[1 0; 0 -1]], I, Matrix{R}(I, 1, 1)
    )
    nothing
  catch e
    e
  end
  @test err isa FE.NativePositivityError && err.certificate isa FE.FarkasCertificate

  sol_cov = FE.native_exact_static_solve(
    Q[1 0; 0 0],
    zeros(Q, 2, 2),
    B0,
    R[],
    [Q[0 0; 0 1]],
    I,
    Matrix{R}(I, 1, 1),
    :cover,
    Q[0 0; 0 1],
  )
  @test FE.exact_is_positive_definite(sol_cov.dark_residual, R)
end

@testset "Dynamic frame adjoint-involution closure and U(1) charge inference" begin
  alg = FE.OperatorAlgebra{Q}([FE.boson_site(R), FE.boson_site(R)])
  rep = FE.AlgebraicLiouvilleRepresentation(alg, 2)
  a1 = FE.algebra_operator(alg, [([0, 1, 0, 0], one(Q))])
  a2 = FE.algebra_operator(alg, [([0, 0, 0, 1], one(Q))])
  n1 = a1' * a1
  n2 = a2' * a2
  L0 =
    -im * (FE.left_action(n1 + n2) - FE.right_action(n1 + n2)) + FE.sandwich(a1, a1') -
    (1 // 2) * FE.left_action(n1) - (1 // 2) * FE.right_action(n1)
  C0 = FE.native_kossakowski(rep, L0)
  @test FE.exact_is_psd(C0, R)
  H0 = FE.native_hamiltonian(rep, L0)
  @test FE.native_gksl(rep, H0, C0) == L0
end

@testset "Exact tangent lift with non-unit-norm and non-orthogonal active channels" begin
  active = Q[1 1; -2 0; 0 1; 0 0]
  weights = R[3 // 5, 7 // 4]
  W = Diagonal(Q.(weights))
  Y_ref = Q[1//2 1//3; -1//4 im//2; 2//5 -1//7; 3//11 -2//9]
  target = FE.hermitian_part(active * W * Matrix(Y_ref') + Y_ref * W * Matrix(active'))
  dark = FE.exact_dark_map(active, I)
  Y = FE.exact_tangent_lift(active, weights, dark, target, I)
  @test active * W * Matrix(Y') + Y * W * Matrix(active') == target
  G = Matrix(active') * active
  A = dark.left_inverse * Y
  WGAW = W * G * A * W
  @test WGAW == Matrix(WGAW')
end

@testset "Rank-deficient active channels, singular gauge metric, and PHASE_SITE deg-3" begin
  active_rd = Q[1 2; 0 0; 1 2; 0 0]
  weights_rd = R[1 // 2, 3 // 4]
  W_rd = Diagonal(Q.(weights_rd))
  Y_ref = Q[1//3 1//5; 1//2 -1//7; -1//4 2//9; im//2 1//3]
  target_rd = FE.hermitian_part(
    active_rd * W_rd * Matrix(Y_ref') + Y_ref * W_rd * Matrix(active_rd')
  )
  dark_rd = FE.exact_dark_map(active_rd, I)
  @test length(dark_rd.pivot_cols) == 1
  Y_rd = FE.exact_tangent_lift(active_rd, weights_rd, dark_rd, target_rd, I)
  @test active_rd * W_rd * Matrix(Y_rd') + Y_rd * W_rd * Matrix(active_rd') == target_rd

  P_dup = Q[1 0; 0 0]
  F_dup = [Q[0 0; 0 1], Q[0 0; 0 1]]
  Γ_sing = R[1 1; 1 1]
  sol_dup = FE.native_exact_static_solve(
    P_dup, zeros(Q, 2, 2), zeros(Q, 2, 0), R[], F_dup, I, Γ_sing
  )
  @test FE.exact_is_psd(sol_dup.dark_residual, R)

  alg_ph = FE.OperatorAlgebra{Q}([FE.phase_site(R)])
  rep_ph = FE.AlgebraicLiouvilleRepresentation(alg_ph, 3)
  FE.seed_degree_frame!(rep_ph, 3)
  selected_ph = trues(length(rep_ph.frame))
  gens_ph = FE.hermitian_generators(rep_ph, selected_ph)
  @test length(gens_ph) == length(rep_ph.frame)
  @test length(unique(g.terms for g in gens_ph)) == length(gens_ph)
end

@testset "Int128-to-BigInt superoperator widening" begin
  R128 = Rational{Int128}
  Q128 = Complex{R128}
  alg128 = FE.OperatorAlgebra{Q128}([FE.boson_site(R128)])
  a128 = FE.algebra_operator(alg128, [([0, 1], one(Q128))])
  S128 = FE.sandwich(a128, a128')
  Sbig = FE.widen_superoperator_bigint(S128)
  @test Sbig isa FE.AlgebraSuperoperator{Q,R}
  @test length(Sbig.terms) == length(S128.terms)
end

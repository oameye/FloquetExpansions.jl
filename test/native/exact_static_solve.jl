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

@testset "explicit exact kernels agree with the LinearAlgebra operations they replace" begin
  A = Q[1 2im 0; 1//2 -1 3; 0 1im 1//3]
  B = Q[2 0 1im; 1 1//5 0; -1 2 1]
  x = Q[1, 1im, -1 // 2]
  @test FE.exact_mul(A, B) == A * B
  @test FE.exact_mul(A, x) == A * x
  @test FE.exact_mul(A, B, A) == A * B * A
  @test FE.exact_mul(A[:, 1:2], B[1:2, :]) == A[:, 1:2] * B[1:2, :]
  @test_throws DimensionMismatch FE.exact_mul(A, B[1:2, :])

  P = Q[0 1 1im; 2 0 1; 1 1 1//4]
  @test P * FE.exact_solve(P, B) == B
  @test P * FE.exact_solve(P, x) == x
  @test_throws ArgumentError FE.exact_solve(Q[1 2 3; 2 4 6; 0 1 1], B)
  input = copy(B)
  FE.exact_solve(P, input)
  @test input == B

  N = Q[1 2 3; 2 4 6; 1im 2im 3im + 1]
  kernel = FE.exact_nullspace(N)
  @test length(kernel) == 1
  @test all(iszero, N * kernel[1])
  @test FE.exact_nullspace(R[1 2 3; 2 4 6]) == [R[-2, 1, 0], R[-3, 0, 1]]
  @test FE.exact_row_basis(N) == [1, 3]
  @test FE.exact_row_basis(R[1 2; 2 4; 0 1; 1 3]) == [1, 3]
end

@testset "exact PSD factor does not modify its input" begin
  P = Q[2 1im; -1im 1]
  copied = copy(P)
  newborn, weights = FE.exact_psd_factor(P, R)
  @test P == copied
  @test newborn * Diagonal(Q.(weights)) * newborn' == P
end

@testset "exact static slot finds certified PSD lifts beyond canonical cancellation" begin
  G = Matrix{Q}(I, 2, 2)
  Γ = Matrix{R}(I, 1, 1)
  zero2 = zeros(Q, 2, 2)
  empty_active = zeros(Q, 2, 0)

  offdiag = FE.native_exact_static_solve(
    Q[0 1; 1 0], zero2, empty_active, R[], [Q[1 0; 0 1]], G, Γ
  )
  @test offdiag.coordinates == R[1]
  @test FE.exact_is_psd(offdiag.dark_residual, R)
  @test offdiag.dark_residual == Q[1 1; 1 1]

  PS = FE.ParameterScalar
  CS = Complex{PS}
  p1 = FE.parameter_variable(1)
  symbolic = FE.native_exact_static_solve(
    CS[0 p1; p1 0],
    FE.exact_zeros(CS, 2, 2),
    FE.exact_zeros(CS, 2, 0),
    PS[],
    [CS[p1 0; 0 p1]],
    Matrix{CS}(I, 2, 2),
    Matrix{PS}(I, 1, 1),
  )
  @test symbolic.coordinates == PS[1]
  @test FE.exact_is_psd(symbolic.dark_residual, PS)

  indefinite_direction = FE.native_exact_static_solve(
    Q[10 1; 1 -2], zero2, empty_active, R[], [Q[-1 0; 0 1]], G, Γ
  )
  @test FE.exact_is_psd(indefinite_direction.dark_residual, R)
  @test 2 < indefinite_direction.coordinates[1] < 10

  @test_throws FE.NativePositivityError FE.native_exact_static_solve(
    Q[-1 0; 0 -1], zero2, empty_active, R[], [Q[-1 0; 0 1]], G, Γ
  )

  G3 = Matrix{Q}(I, 3, 3)
  zero3 = zeros(Q, 3, 3)
  empty_active3 = zeros(Q, 3, 0)
  singleton_face = FE.native_exact_static_solve(
    Q[0 1 0; 1 1 0; 0 0 2], zero3, empty_active3, R[], [Q[0 1 0; 1 0 0; 0 0 1]], G3, Γ
  )
  @test singleton_face.coordinates == R[-1]
  @test FE.exact_is_psd(singleton_face.dark_residual, R)

  u_star = R(-137 // 1009)
  F_rot = Q[1 1 1; 1 1 -1; 1 -1 1]
  P_rot = Q[1 1 0; 1 1 0; 0 0 2] - u_star * F_rot
  boundary_only = FE.native_exact_static_solve(
    P_rot, zero3, empty_active3, R[], [F_rot], G3, Γ
  )
  @test boundary_only.coordinates == R[u_star]
  @test FE.exact_is_psd(boundary_only.dark_residual, R)

  Γ2 = Matrix{R}(I, 2, 2)
  scale_gap = FE.native_exact_static_solve(
    Q[0 0; 0 -1], zero2, empty_active, R[], [Q[10^11 0; 0 0], Q[0 0; 0 1]], G, Γ2
  )
  @test FE.exact_is_psd(scale_gap.dark_residual, R)

  tiny_dir = FE.native_exact_static_solve(
    Q[-1 0; 0 -1], zero2, empty_active, R[], [Q[1 // 10^11 0; 0 1 // 10^11]], G, Γ
  )
  @test FE.exact_is_psd(tiny_dir.dark_residual, R)

  canonical_start = FE.native_exact_static_solve(
    Q[5 1; 1 -1], zero2, empty_active, R[], [Q[1 0; 0 0], Q[0 0; 0 1]], G, Γ2
  )
  @test FE.exact_is_psd(canonical_start.dark_residual, R)
  @test canonical_start.dark_residual == Q[1 1; 1 1]
  @test length(canonical_start.newborn_weights) == 1

  p2 = FE.parameter_variable(2)
  @test FE.exact_definitely_positive(p1^2 - p1 * p2 + p2^2)
  @test FE.exact_definitely_positive(1 - p1 + p1^2)

  sym_indef = FE.native_exact_static_solve(
    CS[10 * p1 p1; p1 -2 * p1],
    FE.exact_zeros(CS, 2, 2),
    FE.exact_zeros(CS, 2, 0),
    PS[],
    [CS[-1 0; 0 1]],
    Matrix{CS}(I, 2, 2),
    Matrix{PS}(I, 1, 1),
  )
  @test FE.exact_is_psd(sym_indef.dark_residual, PS)

  sym_basis_pd = FE.native_exact_static_solve(
    CS[-1 0 0; 0 -1 0; 0 0 -1],
    FE.exact_zeros(CS, 3, 3),
    FE.exact_zeros(CS, 3, 0),
    PS[],
    [CS[1 0 0; 0 1 0; 0 0 100], CS[2 0 0; 0 -1 0; 0 0 0]],
    Matrix{CS}(I, 3, 3),
    Matrix{PS}(I, 2, 2),
  )
  @test FE.exact_is_psd(sym_basis_pd.dark_residual, PS)

  sym_scaled = FE.native_exact_static_solve(
    CS[-p1^2 0; 0 -p1^2],
    FE.exact_zeros(CS, 2, 2),
    FE.exact_zeros(CS, 2, 0),
    PS[],
    [CS[p2 0; 0 p2]],
    Matrix{CS}(I, 2, 2),
    Matrix{PS}(I, 1, 1),
  )
  @test FE.exact_is_psd(sym_scaled.dark_residual, PS)

  U_rot = Q[1 1 0; 1 -1 0; 0 0 1]
  P_rot_diag = Q[0 0 1; 0 2 0; 1 0 3]
  J_rot_diag = [Q[0 0 1; 0 0 0; 1 0 0], Q[0 0 0; 0 1 0; 0 0 1]]
  P_rot = U_rot * P_rot_diag * U_rot'
  J_rot = [U_rot * M * U_rot' for M in J_rot_diag]
  rot_sol = FE.native_exact_static_solve(
    P_rot,
    FE.exact_zeros(Q, 3, 3),
    FE.exact_zeros(Q, 3, 0),
    R[],
    J_rot,
    Matrix{Q}(I, 3, 3),
    Matrix{R}(I, 2, 2),
  )
  @test FE.exact_is_psd(rot_sol.dark_residual, R)
  @test rot_sol.coordinates[1] == -1 // 1

  P_inf = Q[-1 0 0; 0 2 0; 0 0 1]
  J_inf = [Q[0 1 0; 1 0 0; 0 0 1]]
  err_inf = try
    FE.native_exact_static_solve(
      P_inf,
      FE.exact_zeros(Q, 3, 3),
      FE.exact_zeros(Q, 3, 0),
      R[],
      J_inf,
      Matrix{Q}(I, 3, 3),
      Matrix{R}(I, 1, 1),
    )
    nothing
  catch err
    err
  end
  @test err_inf isa FE.NativePositivityError
  @test err_inf.certificate isa FE.FarkasCertificate
  @test size(err_inf.certificate.obstructed, 1) == 3
  @test FE.exact_trace_product(FE.exact_nonzeros(err_inf.certificate.witness), P_inf) < 0
  @test FE.exact_trace_product(FE.exact_nonzeros(err_inf.certificate.witness), J_inf[1]) ==
    0

  P_dual_inf = Q[-1 0; 0 -1]
  J_dual_inf = [Q[1 0; 0 -1]]
  err_dual_inf = try
    FE.native_exact_static_solve(
      P_dual_inf,
      FE.exact_zeros(Q, 2, 2),
      FE.exact_zeros(Q, 2, 0),
      R[],
      J_dual_inf,
      Matrix{Q}(I, 2, 2),
      Matrix{R}(I, 1, 1),
    )
    nothing
  catch err
    err
  end
  @test err_dual_inf isa FE.NativePositivityError
  @test err_dual_inf.certificate isa FE.FarkasCertificate
  @test err_dual_inf.certificate.stage == :dual_farkas
  @test FE.exact_trace_product(
    FE.exact_nonzeros(err_dual_inf.certificate.witness), P_dual_inf
  ) < 0
  @test FE.exact_trace_product(
    FE.exact_nonzeros(err_dual_inf.certificate.witness), J_dual_inf[1]
  ) == 0

  P_snap = Q[1 1; 1 2]
  F_snap = [Q[0 0; 0 1]]
  snapped = FE.exact_snap_minimal_face(P_snap, F_snap, R[-1 // 1 + 1 // 10_000_000], R)
  @test snapped == R[-1 // 1]
end

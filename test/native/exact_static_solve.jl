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

@testset "FLINT complex nullspace, particular solve, and Stern-Brocot rounding" begin
  # Complex matrix where realified nullspace columns are interleaved / imag-dominant
  M = Q[1im 2 0; -2 4im 0; 0 0 1]
  ker = FE.exact_nullspace(M)
  @test length(ker) == 1
  @test all(iszero, M * ker[1])

  ok, xp = FE.exact_particular_solve(R[1 2 3; 2 4 6], R[4, 8])
  @test ok
  @test R[1 2 3; 2 4 6] * xp == R[4, 8]
  ok_bad, _ = FE.exact_particular_solve(R[1 2; 2 4], R[1, 3])
  @test !ok_bad

  @test FE.simplest_rational(R(1, 3), R(2, 3)) == R(1, 2)
  @test FE.simplest_rational(R(10, 31), R(11, 31)) == R(1, 3)
  @test FE.simplest_rational(R(-1, 4), R(1, 4)) == R(0, 1)
end

@testset "PSD-complete solver: Gershgorin lift, rotated kernel, Farkas cert, and cover mode" begin
  # Off-diagonal residual lifted by identity direction (impossible for row cancellation)
  P0 = Q[0 1; 1 0]
  F_id = Q[1 0; 0 1]
  B0 = zeros(Q, 2, 0)
  sol = FE.native_exact_static_solve(
    P0, zeros(Q, 2, 2), B0, R[], [F_id], I, Matrix{R}(I, 1, 1)
  )
  @test FE.exact_is_psd(sol.dark_residual, R)
  @test sol.coordinates[1] >= 1

  # Rotated common-kernel facial reduction: F vanishes on v = [1, -1]
  v = Q[1, -1]
  F_rot = Q[1 1; 1 1]
  P_infeas = Q[-1 0; 0 -1]
  err = try
    FE.native_exact_static_solve(
      P_infeas, zeros(Q, 2, 2), B0, R[], [F_rot], I, Matrix{R}(I, 1, 1)
    )
    nothing
  catch e
    e
  end
  @test err isa FE.NativePositivityError
  @test err.certificate isa FE.FarkasCertificate
  @test FE.exact_is_psd(err.certificate.witness, R)
  @test real(FE.exact_trace_product(err.certificate.witness, P_infeas)) < 0
  @test iszero(FE.exact_trace_product(err.certificate.witness, F_rot))

  # Pure SDP infeasibility certified by exact Farkas witness (tr(W P0) < 0, tr(W Fk) == 0)
  P_sdp_bad = Q[-1 0; 0 -1]
  F_traceless = Q[1 0; 0 -1]
  err2 = try
    FE.native_exact_static_solve(
      P_sdp_bad, zeros(Q, 2, 2), B0, R[], [F_traceless], I, Matrix{R}(I, 1, 1)
    )
    nothing
  catch e
    e
  end
  @test err2 isa FE.NativePositivityError
  @test err2.certificate isa FE.FarkasCertificate
  @test FE.exact_is_psd(err2.certificate.witness, R)
  @test real(FE.exact_trace_product(err2.certificate.witness, P_sdp_bad)) < 0
  @test iszero(FE.exact_trace_product(err2.certificate.witness, F_traceless))

  # Cover mode finds a strictly positive-definite interior point of the spectrahedron
  sol_cov = FE.native_exact_static_solve(
    Q[1 0; 0 0],
    zeros(Q, 2, 2),
    B0,
    R[],
    [Q[0 0; 0 1]],
    I,
    Matrix{R}(I, 1, 1);
    mode=:cover,
    cover_target=Q[0 0; 0 1],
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
  charges = FE.infer_u1_charges(alg, L0)
  @test length(charges) == 2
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

@testset "Rank-deficient active channels, singular gauge metric, PHASE_SITE deg-3, and Z_2 parity" begin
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

  alg_2 = FE.OperatorAlgebra{Q}([FE.boson_site(R), FE.boson_site(R)])
  rep_2 = FE.AlgebraicLiouvilleRepresentation(alg_2, 2)
  a1 = FE.algebra_operator(alg_2, [([0, 1, 0, 0], one(Q))])
  a2 = FE.algebra_operator(alg_2, [([0, 0, 0, 1], one(Q))])
  L0_2 = -im * (FE.left_action(a1' * a1 + a2' * a2) - FE.right_action(a1' * a1 + a2' * a2))
  V_bs = -im * (FE.left_action(a1' * a2 + a2' * a1) - FE.right_action(a1' * a2 + a2' * a1))
  FE.ensure_superoperator!(rep_2, L0_2)
  FE.ensure_superoperator!(rep_2, V_bs)
  charges, parities = FE.slot_invariant_symmetries(
    rep_2, L0_2, V_bs, zeros(Q, 0, 0), zeros(Q, 0, 0)
  )
  @test length(charges) == 1
  @test charges[1][1] == charges[1][2]
  @test length(parities) == 1
  @test parities[1] == [1, 1]

  known_2 = zeros(Q, length(rep_2.frame), length(rep_2.frame))
  known_2[1, 1] = one(Q)
  active_2 = zeros(Q, length(rep_2.frame), 1)
  active_2[1, 1] = one(Q)
  active_2[2, 1] = one(Q)
  c2, p2 = FE.slot_invariant_symmetries(rep_2, L0_2, V_bs, known_2, active_2, known_2)
  @test !isempty(p2)
  @test !isempty(FE.infer_z2_parities(alg_2, L0_2))
  dirs_sym = FE.algebraic_gauge_directions(rep_2, 1, L0_2; charges=c2, parities=p2)
  @test !isempty(dirs_sym)
  @test FE.native_gauge_metric(rep_2, dirs_sym) ==
    transpose(FE.native_gauge_metric(rep_2, dirs_sym))
end

@testset "Borwein-Wolkowicz exposing face, Dikin-LLL rounding, face snapping, and pencil compression" begin
  # Feasible spectrahedron strictly on a boundary face (no strictly PD point, no common kernel)
  P_bw = Q[1 0 0; 0 -1 0; 0 0 -1]
  F_bw = [Q[1 0 0; 0 -1 0; 0 0 0], Q[0 1 0; 1 0 0; 0 0 0], Q[0 0 0; 0 0 0; 0 0 1]]
  u_bw, cert_bw = FE.exact_numeric_psd_search(P_bw, F_bw, R; mode=:minimal)
  @test isnothing(cert_bw)
  @test !isnothing(u_bw)
  @test u_bw[1] == -1 && u_bw[2] == 0 && u_bw[3] >= 1
  @test FE.exact_is_psd(FE.exact_eval_pencil(P_bw, F_bw, u_bw), R)

  # Boundary exposing face whose reduced subproblem is infeasible -> lifted Farkas certificate
  P_bwi = Q[1 0 0 0; 0 -1 0 0; 0 0 -1 0; 0 0 0 -1]
  F_bwi = [
    Q[1 0 0 0; 0 -1 0 0; 0 0 0 0; 0 0 0 0],
    Q[0 1 0 0; 1 0 0 0; 0 0 0 0; 0 0 0 0],
    Q[0 0 0 0; 0 0 0 0; 0 0 1 0; 0 0 0 -1],
  ]
  u_bwi, cert_bwi = FE.exact_numeric_psd_search(P_bwi, F_bwi, R; mode=:minimal)
  @test isnothing(u_bwi)
  @test cert_bwi isa FE.FarkasCertificate
  @test FE.exact_is_psd(cert_bwi.witness, R)
  @test real(FE.exact_trace_product(cert_bwi.witness, P_bwi)) < 0
  @test all(Fk -> iszero(FE.exact_trace_product(cert_bwi.witness, Fk)), F_bwi)

  # Dikin-LLL rounding and coordinate polishing on a 2D strictly PD interior point
  P_lll = Q[-1 0; 0 -1]
  F_lll = [Q[1 0; 0 0], Q[0 0; 0 1]]
  u_lll = FE.exact_dikin_lll_round(
    [1.37, 2.41],
    [2.0 0.5; 0.5 3.0],
    P_lll,
    F_lll,
    FE.float_matrix(P_lll),
    FE.float_matrix.(F_lll),
    R,
    true,
  )
  @test !isnothing(u_lll)
  @test FE.exact_is_positive_definite(FE.exact_eval_pencil(P_lll, F_lll, u_lll), R)
  u_pol = copy(R[137 // 100, 241 // 100])
  FE.exact_coordinate_polish!(u_pol, P_lll, F_lll, true)
  @test FE.exact_is_positive_definite(FE.exact_eval_pencil(P_lll, F_lll, u_pol), R)

  # Multi-dimensional near-kernel face snapping
  P_snap = Q[1//10^6 0 0; 0 1//10^6 0; 0 0 2]
  F_snap = [Q[1 0 0; 0 0 0; 0 0 0], Q[0 0 0; 0 1 0; 0 0 0]]
  u_snap = FE.exact_snap_minimal_face(P_snap, F_snap, R[0, 0], R)
  @test u_snap == R[-1 // 10 ^ 6, -1 // 10 ^ 6]

  # Pencil compression with >2 linearly dependent directions
  F_dep = [Q[1 0; 0 0], Q[0 0; 0 1], Q[1 0; 0 1]]
  Z_act = Matrix{R}(I, 3, 3)
  Z_zero = zeros(R, 3, 0)
  F_ind, Z_ind, Z_z = FE.exact_compress_pencil(Q[0 1; 1 0], F_dep, Z_act, Z_zero, R)
  @test length(F_ind) == 2
  @test size(Z_ind) == (3, 2)
  @test size(Z_z) == (3, 1)

  # Disconnected Hermitian Lyapunov + indefinite off-diagonal LDL + non-Hermitian rejection
  L_disc = Q[2 1 0; 1 3 0; 0 0 4]
  U_disc = Q[1 1//2 1im; 1//2 2 -1; -1im -1 3]
  X_disc = FE.exact_hermitian_lyapunov(L_disc, U_disc, R)
  @test L_disc * X_disc + X_disc * Matrix(L_disc') == U_disc
  st_nh, _, _, _ = FE.exact_ldl_or_witness(Q[1 1; 0 1], R)
  @test st_nh === :non_hermitian
  st_off, _, _, w_off = FE.exact_ldl_or_witness(Q[0 1im 0; -1im 0 0; 0 0 1], R)
  @test st_off === :indefinite &&
    real(FE.exact_quad_form(w_off, Q[0 1im 0; -1im 0 0; 0 0 1])) < 0
end

@testset "Dual oracle subframe helpers and Int128-to-BigInt superoperator widening" begin
  alg = FE.OperatorAlgebra{Q}([FE.boson_site(R)])
  rep = FE.AlgebraicLiouvilleRepresentation(alg, 2)
  a = FE.algebra_operator(alg, [([0, 1], one(Q))])
  L0 =
    -im * (FE.left_action(a' * a) - FE.right_action(a' * a)) + FE.sandwich(a, a') -
    (1 // 2) * FE.left_action(a' * a) - (1 // 2) * FE.right_action(a' * a)
  FE.seed_degree_frame!(rep, 1)
  n = length(rep.frame)
  CV = zeros(Q, n, n)
  CV[1, 1] = one(Q)
  known = zeros(Q, n, n)
  active = zeros(Q, n, 1)
  active[1, 1] = one(Q)
  sub = FE.dual_subframe_indices(CV, known, active)
  @test sub == [1]
  @test FE.embed_subvector(Q[3], sub, n)[1] == 3
  @test FE.embed_submatrix(reshape(Q[2], 1, 1), sub, n)[1, 1] == 2
  @test FE.embed_subcolumns(reshape(Q[5], 1, 1), sub, n)[1, 1] == 5

  active_ext = zeros(Q, n, 1)
  active_ext[1, 1] = one(Q)
  active_ext[2, 1] = one(Q)
  enlarged, act_e, CV_e, kn_e = FE.active_tangent_enlargement(
    rep, active_ext, R[1], [1], reshape(Q[1], 1, 1), reshape(Q[0], 1, 1)
  )
  @test enlarged == [1, 2]
  @test size(act_e) == (2, 1) && size(CV_e) == (2, 2) && size(kn_e) == (2, 2)

  imgs, kept = FE.unpack_dual_images(
    [R[1, 2, 3], R[0, 0, 0]], [(1, 1, false), (1, 2, false), (1, 2, true)], 2, Q
  )
  @test length(imgs) == 1 && length(kept) == 1
  @test imgs[1] == Q[1 2 + 3im; 2 - 3im 0]

  sol_sub = FE.ExactStaticSolution{Q,R}(
    R[], reshape(Q[1], 1, 1), reshape(Q[1], 1, 1), reshape(Q[1], 1, 1), R[1], zeros(Q, 1, 0)
  )
  E_res = FE.frame_dissipator_unit(rep, 1, 1)
  step = FE.finish_dual_step(
    rep, L0, E_res, [1], sol_sub, CV, zero(L0), "unit-test", :unit_dual
  )
  @test step.method === :unit_dual
  @test step.E == E_res

  R128 = Rational{Int128}
  Q128 = Complex{R128}
  alg128 = FE.OperatorAlgebra{Q128}([FE.boson_site(R128)])
  a128 = FE.algebra_operator(alg128, [([0, 1], one(Q128))])
  S128 = FE.sandwich(a128, a128')
  Sbig = FE.widen_superoperator_bigint(S128)
  @test Sbig isa FE.AlgebraSuperoperator{Q,R}
  @test length(Sbig.terms) == length(S128.terms)
end

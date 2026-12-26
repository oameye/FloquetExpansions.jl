using Test
using LinearAlgebra: Diagonal, I, rank
using Aqua: Aqua
using CheckConcreteStructs: all_concrete
using Documenter: DocMeta, doctest
using ExplicitImports:
  check_all_explicit_imports_via_owners,
  check_all_qualified_accesses_via_owners,
  check_no_implicit_imports,
  check_no_self_qualified_accesses,
  check_no_stale_explicit_imports
using ExactSpectrahedra

const ES = ExactSpectrahedra
const Q = Complex{Rational{BigInt}}
const R = Rational{BigInt}

@testset "Quality and doctests" begin
  Aqua.test_all(ExactSpectrahedra; project_extras=false)
  @test all_concrete(ExactSpectrahedra)
  @test check_no_implicit_imports(ExactSpectrahedra) === nothing
  @test check_no_stale_explicit_imports(ExactSpectrahedra) === nothing
  @test check_all_explicit_imports_via_owners(ExactSpectrahedra) === nothing
  @test check_all_qualified_accesses_via_owners(ExactSpectrahedra) === nothing
  @test check_no_self_qualified_accesses(ExactSpectrahedra) === nothing

  DocMeta.setdocmeta!(
    ExactSpectrahedra, :DocTestSetup, :(using ExactSpectrahedra); recursive=true
  )
  doctest(ExactSpectrahedra; manual=false)
end

@testset "FLINT exact linear algebra" begin
  A = Q[1 2im 0; 1//2 -1 3; 0 1im 1//3]
  B = Q[2 0 1im; 1 1//5 0; -1 2 1]
  x = Q[1, 1im, -1 // 2]
  @test ES.exact_mul(A, B) == A * B
  @test ES.exact_mul(A, x) == A * x
  @test ES.exact_mul(A, B, A) == A * B * A
  @test ES.exact_mul(A[:, 1:2], B[1:2, :]) == A[:, 1:2] * B[1:2, :]
  @test_throws DimensionMismatch ES.exact_mul(A, B[1:2, :])

  P = Q[0 1 1im; 2 0 1; 1 1 1//4]
  @test P * ES.exact_solve(P, B) == B
  @test P * ES.exact_solve(P, x) == x
  @test_throws ArgumentError ES.exact_solve(Q[1 2 3; 2 4 6; 0 1 1], B)
  @test_throws ArgumentError ES.exact_solve(R[1 2; 2 4], R[3, 6])
  @test_throws ArgumentError ES.exact_solve(Q[1 2; 2 4], Q[0, 0])
  input = copy(B)
  ES.exact_solve(P, input)
  @test input == B

  N = Q[1 2 3; 2 4 6; 1im 2im 3im + 1]
  kernel = ES.exact_nullspace(N)
  @test length(kernel) == 1 && all(iszero, N * kernel[1])
  @test ES.exact_nullspace(R[1 2 3; 2 4 6]) == [R[-2, 1, 0], R[-3, 0, 1]]
  @test ES.exact_row_basis(N) == [1, 3]
  @test ES.exact_row_basis(R[1 2; 2 4; 0 1; 1 3]) == [1, 3]

  M = Q[1im 2 0; -2 4im 0; 0 0 1]
  ker = ES.exact_nullspace(M)
  @test length(ker) == 1 && all(iszero, M * ker[1])

  ok, xp = ES.exact_particular_solve(R[1 2 3; 2 4 6], R[4, 8])
  @test ok && R[1 2 3; 2 4 6] * xp == R[4, 8]
  ok_bad, _ = ES.exact_particular_solve(R[1 2; 2 4], R[1, 3])
  @test !ok_bad

  ok_r, x_r, Z_r = ES.exact_rref_solve(R[1 2; 2 4], R[3, 6])
  @test ok_r && R[1 2; 2 4] * x_r == R[3, 6] && all(iszero, R[1 2; 2 4] * Z_r)

  @test ES.simplest_rational(R(1, 3), R(2, 3)) == R(1, 2)
  @test ES.simplest_rational(R(10, 31), R(11, 31)) == R(1, 3)
  @test ES.simplest_rational(R(-1, 4), R(1, 4)) == R(0, 1)

  @test ES.embed_subvector(Q[3], [2], 3) == Q[0, 3, 0]
  @test ES.embed_submatrix(reshape(Q[2], 1, 1), [2], 3)[2, 2] == 2
  @test ES.embed_subcolumns(reshape(Q[5], 1, 1), [2], 3)[2, 1] == 5
end

@testset "Exact LDL, PSD predicates, and connected-component Lyapunov" begin
  P = Q[2 1im; -1im 1]
  copied = copy(P)
  F = exact_ldl(P)
  @test P == copied
  @test F isa ExactLDL{Q,R}
  @test rank(F) == 2 && Matrix(F) == P
  @test ispsd(P) && ispd(P)

  L_disc = Q[2 1 0; 1 3 0; 0 0 4]
  U_disc = Q[1 1//2 1im; 1//2 2 -1; -1im -1 3]
  X_disc = lyapunov(L_disc, U_disc)
  @test L_disc * X_disc + X_disc * Matrix(L_disc') == U_disc

  st_nh, _, _, _ = ES.exact_ldl_or_witness(Q[1 1; 0 1], R)
  @test st_nh === :non_hermitian
  st_nh_block, _, _, _ = ES.exact_ldl_or_witness(Q[-1 0 0; 0 1 1; 0 0 1], R)
  @test st_nh_block === :non_hermitian
  st_off, _, _, w_off = ES.exact_ldl_or_witness(Q[0 1im 0; -1im 0 0; 0 0 1], R)
  @test st_off === :indefinite &&
    real(ES.exact_quad_form(w_off, Q[0 1im 0; -1im 0 0; 0 0 1])) < 0
  @test_throws ArgumentError exact_ldl(Q[-1 0; 0 1])
  @test_throws DimensionMismatch ispsd(Q[1 0 0; 0 1 0])
  @test_throws DimensionMismatch hermitian_part(Q[1 0 0; 0 1 0])
  @test_throws DimensionMismatch lyapunov(Q[1 0; 0 1], Q[1 0 0; 0 1 0])
  @test_throws ArgumentError lyapunov(Q[1 0; 0 1], Q[1 1; 0 1])
  @test_throws ArgumentError lyapunov(Q[1im 0; 0 1], Q[1 0; 0 1])

  L_real = R[2 1; 1 3]
  U_real = R[1 1//2; 1//2 2]
  X_real = lyapunov(L_real, U_real)
  @test X_real isa Matrix{R} && L_real * X_real + X_real * L_real' == U_real
  @test lyapunov(R[2 1; 1 3], Q[1 1im; -1im 2]) == lyapunov(Q[2 1; 1 3], Q[1 1im; -1im 2])
end

@testset "Spectrahedron feasibility, facial reduction, Borwein-Wolkowicz, and Farkas" begin
  S0 = Spectrahedron(Q[0 1; 1 0], [Q[1 0; 0 1]])
  @test ndims(S0) == 1 && size(S0) == (2, 2)
  res = solve(S0)
  @test isfeasible(res) && isnothing(certificate(res))
  @test ispsd(matrix(res)) && coordinates(res)[1] >= 1
  @test matrix(res) == S0(coordinates(res))
  @test Matrix(factorization(res)) == matrix(res)

  S_rot = Spectrahedron(Q[-1 0; 0 -1], [Q[1 1; 1 1]])
  bad_rot = solve(S_rot)
  @test !isfeasible(bad_rot)
  @test_throws ArgumentError coordinates(bad_rot)
  @test_throws ArgumentError matrix(bad_rot)
  @test_throws ArgumentError factorization(bad_rot)
  cert_rot = certificate(bad_rot)
  @test cert_rot isa FarkasCertificate && ispsd(cert_rot.witness)
  @test real(ES.exact_trace_product(cert_rot.witness, S_rot.P)) < 0
  @test iszero(ES.exact_trace_product(cert_rot.witness, S_rot.F[1]))

  S_tr = Spectrahedron(Q[-1 0; 0 -1], [Q[1 0; 0 -1]])
  bad_tr = solve(S_tr)
  @test !isfeasible(bad_tr) && certificate(bad_tr) isa FarkasCertificate
  @test ispsd(certificate(bad_tr).witness)
  @test real(ES.exact_trace_product(certificate(bad_tr).witness, S_tr.P)) < 0
  @test iszero(ES.exact_trace_product(certificate(bad_tr).witness, S_tr.F[1]))

  S_cov = Spectrahedron(Q[1 0; 0 0], [Q[0 0; 0 1]])
  res_cov = solve(S_cov, MaxRank(; target=Q[0 0; 0 1]))
  @test isfeasible(res_cov) && ispd(matrix(res_cov))

  P_bw = Q[1 0 0; 0 -1 0; 0 0 -1]
  F_bw = [Q[1 0 0; 0 -1 0; 0 0 0], Q[0 1 0; 1 0 0; 0 0 0], Q[0 0 0; 0 0 0; 0 0 1]]
  u_bw, cert_bw = ES.exact_numeric_psd_search(P_bw, F_bw, R, :minimal)
  @test isnothing(cert_bw) && !isnothing(u_bw)
  @test u_bw[1] == -1 && u_bw[2] == 0 && u_bw[3] >= 1
  @test ispsd(Spectrahedron(P_bw, F_bw)(u_bw))

  P_bwi = Q[1 0 0 0; 0 -1 0 0; 0 0 -1 0; 0 0 0 -1]
  F_bwi = [
    Q[1 0 0 0; 0 -1 0 0; 0 0 0 0; 0 0 0 0],
    Q[0 1 0 0; 1 0 0 0; 0 0 0 0; 0 0 0 0],
    Q[0 0 0 0; 0 0 0 0; 0 0 1 0; 0 0 0 -1],
  ]
  u_bwi, cert_bwi = ES.exact_numeric_psd_search(P_bwi, F_bwi, R, :minimal)
  @test isnothing(u_bwi) && cert_bwi isa FarkasCertificate
  @test ispsd(cert_bwi.witness)
  @test real(ES.exact_trace_product(cert_bwi.witness, P_bwi)) < 0
  @test all(Fk -> iszero(ES.exact_trace_product(cert_bwi.witness, Fk)), F_bwi)

  P_pol = Q[-1 0; 0 -1]
  F_pol = [Q[1 0; 0 0], Q[0 0; 0 1]]
  u_pol = copy(R[137 // 100, 241 // 100])
  ES.exact_coordinate_polish!(u_pol, P_pol, F_pol, true)
  @test ispd(Spectrahedron(P_pol, F_pol)(u_pol))

  P_snap = Q[1//10^6 0 0; 0 1//10^6 0; 0 0 2]
  F_snap = [Q[1 0 0; 0 0 0; 0 0 0], Q[0 0 0; 0 1 0; 0 0 0]]
  @test ES.exact_snap_minimal_face(P_snap, F_snap, R[0, 0], R) ==
    R[-1 // 10 ^ 6, -1 // 10 ^ 6]

  F_dep = [Q[1 0; 0 0], Q[0 0; 0 1], Q[1 0; 0 1]]
  F_ind, Z_ind, Z_z = ES.exact_compress_pencil(
    Q[0 1; 1 0], F_dep, Matrix{R}(I, 3, 3), zeros(R, 3, 0), R
  )
  @test length(F_ind) == 2 && size(Z_ind) == (3, 2) && size(Z_z) == (3, 1)

  S_real = Spectrahedron(R[0 1; 1 0], [R[1 0; 0 1]])
  res_real = @inferred solve(S_real)
  @test isfeasible(res_real) && ispsd(matrix(res_real))
  res_real_max = @inferred solve(
    Spectrahedron(R[1 0; 0 0], [R[0 0; 0 1]]), MaxRank(; target=R[0 0; 0 1])
  )
  @test isfeasible(res_real_max) && ispd(matrix(res_real_max))
  bad_real = @inferred solve(Spectrahedron(R[-1 0; 0 -1], [R[1 0; 0 -1]]))
  @test !isfeasible(bad_real) && certificate(bad_real) isa FarkasCertificate{R}
  @test real(ES.exact_trace_product(certificate(bad_real).witness, R[-1 0; 0 -1])) < 0

  bad_d0 = @inferred solve(Spectrahedron(Q[0 1; 1 1], []))
  @test !isfeasible(bad_d0) && certificate(bad_d0) isa FarkasCertificate{Q}
  @test real(ES.exact_trace_product(certificate(bad_d0).witness, Q[0 1; 1 1])) < 0

  bad_weak = solve(Spectrahedron(Q[0 1; 1 0], [Q[0 0; 0 1]]))
  @test !isfeasible(bad_weak) && certificate(bad_weak) isa FarkasCertificate{Q}
  @test ispsd(certificate(bad_weak).witness)
  @test iszero(ES.exact_trace_product(certificate(bad_weak).witness, Q[0 0; 0 1]))

  S_mix = Spectrahedron(R[0 1; 1 0], [Q[1 0; 0 1]])
  @test eltype(S_mix) === Q && size(S_mix, 1) == 2 && S_mix == S0
  @test_throws ArgumentError Spectrahedron(Q[1 1; 0 1], [])
  @test_throws ArgumentError solve(S0, MinNorm(; metric=-I))
  @test_throws DimensionMismatch solve(S0, MinNorm(; weight=R[1 0; 0 1]))
end

struct CertifiedFloatData
  d::Int
  D::Int
  residual_bound::Float64
  methods::Vector{Symbol}
end

struct FloatGradedChannel
  onset::Int
  weight::Float64
  coefficients::Vector{Vector{ComplexF64}}
end

function float_known_gram(channels::Vector{FloatGradedChannel}, order::Int, n::Int)
  K = zeros(ComplexF64, n, n)
  for ch in channels
    ch.onset < order || continue
    span = order - ch.onset
    for i in 1:(span - 1)
      j = span - i
      (i + 1 <= length(ch.coefficients) && j + 1 <= length(ch.coefficients)) || continue
      li = ch.coefficients[i + 1]
      lj = ch.coefficients[j + 1]
      K .+= ch.weight .* (li * lj')
    end
  end
  return (K + Matrix(K')) / 2
end

function float_active_channels(channels::Vector{FloatGradedChannel}, order::Int, n::Int)
  indices = Int[k for (k, ch) in pairs(channels) if ch.onset < order]
  B = zeros(ComplexF64, n, length(indices))
  weights = Float64[]
  for (col, idx) in pairs(indices)
    B[:, col] = channels[idx].coefficients[1]
    push!(weights, channels[idx].weight)
  end
  return indices, B, weights
end

function float_superoperator_kossakowski(
  M::Matrix{ComplexF64}, U::Matrix{ComplexF64}, d::Int
)
  D = d * d
  n = D - 1
  W = zeros(ComplexF64, D, D)
  for l in 1:d, k in 1:d, j in 1:d, i in 1:d
    W[i + (j - 1) * d, l + (k - 1) * d] = M[i + (l - 1) * d, j + (k - 1) * d]
  end
  CB = U * W * U'
  C = Matrix{ComplexF64}(CB[1:n, 1:n])
  return (C + Matrix(C')) / 2
end

function float_superoperator_hamiltonian(
  M::Matrix{ComplexF64},
  frame_mats::Vector{Matrix{ComplexF64}},
  C::Matrix{ComplexF64},
  d::Int,
)
  D = d * d
  n = length(frame_mats)
  M_diss = zeros(ComplexF64, D, D)
  for ν in 1:n, μ in 1:n
    c = C[μ, ν]
    abs(c) <= 1.0e-15 && continue
    M_diss .+= c .* float_dissipator_matrix(frame_mats[μ], frame_mats[ν])
  end
  M_H = M - M_diss
  H = zeros(ComplexF64, d, d)
  for j in 1:d, i in 1:d
    H[i, j] = im * M_H[i, j]
  end
  tr_H = LinearAlgebra.tr(H) / d
  for i in 1:d
    H[i, i] -= tr_H
  end
  return (H + Matrix(H')) / 2
end

function float_dissipator_matrix(F::Matrix{ComplexF64}, G::Matrix{ComplexF64})
  d = size(F, 1)
  Id = Matrix{ComplexF64}(LinearAlgebra.I, d, d)
  GdF = G' * F
  return kron(conj(G), F) - 0.5 * kron(Id, GdF) - 0.5 * kron(transpose(GdF), Id)
end

function float_hamiltonian_matrix(H::Matrix{ComplexF64})
  d = size(H, 1)
  Id = Matrix{ComplexF64}(LinearAlgebra.I, d, d)
  return -im * (kron(Id, H) - kron(transpose(H), Id))
end

function float_gksl_matrix(
  H::Matrix{ComplexF64}, frame_mats::Vector{Matrix{ComplexF64}}, C::Matrix{ComplexF64}
)
  M = float_hamiltonian_matrix(H)
  n = length(frame_mats)
  for ν in 1:n, μ in 1:n
    c = C[μ, ν]
    abs(c) <= 1.0e-15 && continue
    M .+= c .* float_dissipator_matrix(frame_mats[μ], frame_mats[ν])
  end
  return M
end

function float_schur_sylvester_solve(
  T::Matrix{ComplexF64}, B::Matrix{ComplexF64}, tol_gap::Float64
)
  D = size(T, 1)
  X = zeros(ComplexF64, D, D)
  res = ComplexF64[]
  for j in 1:D, i in D:-1:1
    rhs = B[i, j]
    for k in (i + 1):D
      rhs -= T[i, k] * X[k, j]
    end
    for k in 1:(j - 1)
      rhs += X[i, k] * T[k, j]
    end
    gap = T[i, i] - T[j, j]
    if abs(gap) <= tol_gap
      X[i, j] = 0.0 + 0.0im
      push!(res, rhs)
    else
      X[i, j] = rhs / gap
    end
  end
  return X, res
end

function float_schur_obstruction_vector(
  T::Matrix{ComplexF64}, B::Matrix{ComplexF64}, tol_gap::Float64
)
  _, res = float_schur_sylvester_solve(T, B, tol_gap)
  out = Vector{Float64}(undef, 2 * length(res))
  for (k, v) in pairs(res)
    out[2 * k - 1] = real(v)
    out[2 * k] = imag(v)
  end
  return out
end

function float_hp_tp_project(
  S::Matrix{ComplexF64},
  conj_perm::Vector{Int},
  conj_scale::Vector{Float64},
  trace_vec::Vector{ComplexF64},
)
  D = size(S, 1)
  S_hp = zeros(ComplexF64, D, D)
  for j in 1:D, i in 1:D
    S_hp[i, j] =
      0.5 *
      (S[i, j] + (conj_scale[i] / conj_scale[j]) * conj(S[conj_perm[i], conj_perm[j]]))
  end
  tr_row = transpose(S_hp) * trace_vec
  if LinearAlgebra.norm(tr_row) <= 1.0e-12
    return S_hp
  end
  inv_d = 1.0 / LinearAlgebra.dot(trace_vec, trace_vec)
  S_hp .-= inv_d .* (trace_vec * transpose(tr_row))
  return S_hp
end

function float_dark_projector(B::Matrix{ComplexF64}, metric::Matrix{ComplexF64})
  n = size(metric, 1)
  size(B, 2) == 0 && return Matrix{ComplexF64}(LinearAlgebra.I, n, n)
  GB = metric * B
  G = B' * GB
  F = LinearAlgebra.svd(G)
  tol = 1.0e-12 * max(1.0, isempty(F.S) ? 1.0 : F.S[1])
  inv_S = Float64[s > tol ? 1.0 / s : 0.0 for s in F.S]
  Ginv = F.Vt' * LinearAlgebra.Diagonal(inv_S) * F.U'
  return Matrix{ComplexF64}(LinearAlgebra.I, n, n) - B * Ginv * GB'
end

function float_tangent_lift(
  B::Matrix{ComplexF64},
  weights::Vector{Float64},
  metric::Matrix{ComplexF64},
  R_mat::Matrix{ComplexF64},
)
  n, k = size(B)
  k == 0 && return zeros(ComplexF64, n, 0)
  W = LinearAlgebra.Diagonal(weights)
  GB = metric * B
  G = B' * GB
  Ginv = LinearAlgebra.pinv(G; rtol=1.0e-12)
  H_proj = Ginv * GB'
  U_mat = H_proj * R_mat * H_proj'
  A_lyap = W * G
  S_lyap = zeros(ComplexF64, k * k, k * k)
  for j in 1:k, i in 1:k
    row = i + (j - 1) * k
    for l in 1:k
      S_lyap[row, l + (j - 1) * k] += A_lyap[i, l]
      S_lyap[row, i + (l - 1) * k] += conj(A_lyap[j, l])
    end
  end
  X_mat = reshape(S_lyap \ vec(U_mat), k, k)
  Q_dark = Matrix{ComplexF64}(LinearAlgebra.I, n, n) - B * H_proj
  Y_dark = Q_dark * R_mat * H_proj' * LinearAlgebra.Diagonal(inv.(weights))
  return B * X_mat + Y_dark
end

function float_solve_psd_coordinates(
  P0::Matrix{ComplexF64}, F_list::Vector{Matrix{ComplexF64}}, rtol::Float64
)
  m = size(P0, 1)
  d = length(F_list)
  eig_min0 = LinearAlgebra.eigmin(LinearAlgebra.Hermitian(P0))
  scale0 = max(1.0, LinearAlgebra.norm(P0))
  eig_min0 >= -rtol * scale0 && return zeros(Float64, d), P0
  d == 0 && return nothing, P0
  Pf = P0 ./ scale0
  basis, basis_norms, Q = float_normalized_basis(F_list)
  isempty(basis) && return nothing, P0
  Ff = Matrix{ComplexF64}[F_list[idx] ./ nrm for (idx, nrm) in zip(basis, basis_norms)]
  scales = Float64[scale0 / nrm for nrm in basis_norms]
  status, u_n, s, _, _ = barrier_phase1(Pf, Ff, Q)
  status === :infeasible && return nothing, P0
  u_full = zeros(Float64, d)
  for (j, idx) in pairs(basis)
    u_full[idx] = u_n[j] * scales[j]
  end
  P_sol = copy(P0)
  for (k, uk) in pairs(u_full)
    P_sol .+= uk .* F_list[k]
  end
  P_sol = (P_sol + Matrix(P_sol')) / 2
  if LinearAlgebra.eigmin(LinearAlgebra.Hermitian(P_sol)) >=
    -rtol * max(1.0, LinearAlgebra.norm(P_sol))
    return u_full, P_sol
  end
  return nothing, P_sol
end

function certified_float_static_step(
  M0::Matrix{ComplexF64},
  Z::Matrix{ComplexF64},
  T_schur::Matrix{ComplexF64},
  Vhat::Matrix{ComplexF64},
  known::Matrix{ComplexF64},
  active::Matrix{ComplexF64},
  weights::Vector{Float64},
  frame_mats::Vector{Matrix{ComplexF64}},
  U_frame::Matrix{ComplexF64},
  metric::Matrix{ComplexF64},
  conj_perm::Vector{Int},
  conj_scale::Vector{Float64},
  trace_vec::Vector{ComplexF64},
  d::Int,
  rtol::Float64,
)
  D = d * d
  n = length(frame_mats)
  CV = float_superoperator_kossakowski(Vhat, U_frame, d)
  Q_dark = float_dark_projector(active, metric)
  P0 = Q_dark * (CV - known) * Q_dark'
  P0 = (P0 + Matrix(P0')) / 2
  tol_gap = max(1.0e-8, 100.0 * rtol * max(1.0, LinearAlgebra.norm(T_schur)))

  if LinearAlgebra.eigmin(LinearAlgebra.Hermitian(P0)) >=
    -rtol * max(1.0, LinearAlgebra.norm(P0))
    S = zeros(ComplexF64, D, D)
    E = Vhat
    C_full = CV
    H_mat = float_superoperator_hamiltonian(E, frame_mats, C_full, d)
    P_final = P0
    res_comm = 0.0
  else
    sub = Int[
      μ for
      μ in 1:n if any(abs(CV[μ, ν]) > 1.0e-13 || abs(known[μ, ν]) > 1.0e-13 for ν in 1:n) ||
        any(abs(active[μ, j]) > 1.0e-13 for j in axes(active, 2))
    ]
    isempty(sub) && (sub = collect(1:n))
    solved_step = nothing
    for trial_sub in (sub, collect(1:n))
      m = length(trial_sub)
      cand_H = Matrix{ComplexF64}[]
      cand_C = Tuple{Int,Int,Bool}[]
      Y_mats = Matrix{ComplexF64}[]
      seen = Set{Int}()
      for μ in trial_sub
        μ in seen && continue
        F = frame_mats[μ]
        Fd = Matrix(F')
        push!(cand_H, (F + Fd) / 2)
        push!(cand_C, (0, 0, false))
        push!(Y_mats, float_hamiltonian_matrix((F + Fd) / 2))
        if LinearAlgebra.norm(F - Fd) > 1.0e-12
          push!(cand_H, im * (F - Fd) / 2)
          push!(cand_C, (0, 0, false))
          push!(Y_mats, float_hamiltonian_matrix(im * (F - Fd) / 2))
        end
        push!(seen, μ)
      end
      zero_H = zeros(ComplexF64, d, d)
      for i in 1:m, j in i:m
        μ, ν = trial_sub[i], trial_sub[j]
        D1 = float_dissipator_matrix(frame_mats[μ], frame_mats[ν])
        if i == j
          push!(cand_H, zero_H)
          push!(cand_C, (i, i, false))
          push!(Y_mats, D1)
        else
          D2 = float_dissipator_matrix(frame_mats[ν], frame_mats[μ])
          push!(cand_H, zero_H)
          push!(cand_C, (i, j, false))
          push!(Y_mats, D1 + D2)
          push!(cand_H, zero_H)
          push!(cand_C, (i, j, true))
          push!(Y_mats, im * D1 - im * D2)
        end
      end
      ny = length(Y_mats)
      obs_cols = Vector{Vector{Float64}}(undef, ny)
      for k in 1:ny
        B_schur = Z' * Y_mats[k] * Z
        obs_cols[k] = float_schur_obstruction_vector(T_schur, B_schur, tol_gap)
      end
      n_obs = isempty(obs_cols) ? 0 : length(obs_cols[1])
      A_obs = zeros(Float64, n_obs, ny)
      for k in 1:ny
        A_obs[:, k] = obs_cols[k]
      end
      F_svd = LinearAlgebra.svd(A_obs; full=true)
      tol_svd = max(1.0e-10, 10.0 * rtol * (isempty(F_svd.S) ? 1.0 : F_svd.S[1]))
      rank_obs = count(>(tol_svd), F_svd.S)
      null_mat = F_svd.Vt[(rank_obs + 1):end, :]'
      n_null = size(null_mat, 2)
      images = Matrix{ComplexF64}[]
      for col in 1:n_null
        Mat = zeros(ComplexF64, n, n)
        for k in 1:ny
          xk = null_mat[k, col]
          abs(xk) <= 1.0e-15 && continue
          i, j, is_im = cand_C[k]
          i == 0 && continue
          μ, ν = trial_sub[i], trial_sub[j]
          if μ == ν
            Mat[μ, μ] += xk
          elseif !is_im
            Mat[μ, ν] += xk
            Mat[ν, μ] += xk
          else
            Mat[μ, ν] += im * xk
            Mat[ν, μ] -= im * xk
          end
        end
        push!(images, (Mat + Matrix(Mat')) / 2)
      end
      J_dark = Matrix{ComplexF64}[
        (Q_dark * img * Q_dark' + (Q_dark * img * Q_dark')') / 2 for img in images
      ]
      u_sol, P_try = float_solve_psd_coordinates(P0, J_dark, rtol)
      if !isnothing(u_sol)
        C_defect = zeros(ComplexF64, n, n)
        for (c, img) in zip(u_sol, images)
          C_defect .+= c .* img
        end
        H_defect = zeros(ComplexF64, d, d)
        coords_full = null_mat * u_sol
        for k in 1:ny
          cand_C[k][1] == 0 || continue
          H_defect .+= coords_full[k] .* cand_H[k]
        end
        ΔM = float_gksl_matrix(H_defect, frame_mats, C_defect)
        X_schur, _ = float_schur_sylvester_solve(T_schur, Z' * ΔM * Z, tol_gap)
        S_raw = Z * X_schur * Z'
        S_cand = float_hp_tp_project(S_raw, conj_perm, conj_scale, trace_vec)
        comm_err =
          LinearAlgebra.norm(M0 * S_cand - S_cand * M0 - ΔM) / max(
            1.0,
            LinearAlgebra.norm(M0) * LinearAlgebra.norm(S_cand) + LinearAlgebra.norm(ΔM),
          )
        if comm_err <= rtol
          E_cand = Vhat + M0 * S_cand - S_cand * M0
          C_cand = float_superoperator_kossakowski(E_cand, U_frame, d)
          H_cand = float_superoperator_hamiltonian(E_cand, frame_mats, C_cand, d)
          solved_step = (E_cand, S_cand, H_cand, C_cand, P_try, comm_err)
          break
        end
      end
      length(trial_sub) == n && break
    end
    isnothing(solved_step) && throw(
      ArgumentError(
        "CertifiedFloat could not certify a PSD static gauge within rtol = $rtol"
      ),
    )
    E, S, H_mat, C_full, P_final, res_comm = solved_step
  end

  gksl_err =
    LinearAlgebra.norm(E - float_gksl_matrix(H_mat, frame_mats, C_full)) /
    max(1.0, LinearAlgebra.norm(E))
  ev = LinearAlgebra.eigen(LinearAlgebra.Hermitian(P_final))
  psd_err = max(0.0, -ev.values[1] / max(1.0, LinearAlgebra.norm(P_final)))
  tol_born = max(1.0e-12, rtol * max(1.0, LinearAlgebra.norm(P_final)))
  born_idx = Int[i for i in eachindex(ev.values) if ev.values[i] > tol_born]
  newborn = if isempty(born_idx)
    zeros(ComplexF64, n, 0)
  else
    Matrix{ComplexF64}(ev.vectors[:, born_idx])
  end
  newborn_weights = Float64[ev.values[i] for i in born_idx]
  P_born = zeros(ComplexF64, n, n)
  for (c, w) in pairs(newborn_weights)
    v = newborn[:, c]
    P_born .+= w .* (v * v')
  end
  correction = float_tangent_lift(active, weights, metric, C_full - known - P_born)
  Bw = active * LinearAlgebra.Diagonal(weights)
  C_rec = known + Bw * correction' + correction * Bw' + P_born
  rec_err = LinearAlgebra.norm(C_rec - C_full) / max(1.0, LinearAlgebra.norm(C_full))
  step_err = max(res_comm, gksl_err, psd_err, rec_err)
  step_err <= rtol || throw(
    ArgumentError("CertifiedFloat residual $step_err exceeded tolerance rtol = $rtol")
  )
  return E, S, H_mat, newborn, newborn_weights, correction, step_err
end

function float_matrix_to_sqa_operator(
  M::Matrix{ComplexF64},
  algebra::OperatorAlgebra,
  lift::CoefficientLift,
  frame::Vector{Monomial},
  U_frame::Matrix{ComplexF64},
  tol::Float64,
)
  coords = U_frame * vec(M)
  terms = SQA.QAdd[]
  for (μ, mon) in pairs(frame)
    c = coords[μ]
    abs(c) <= tol && continue
    c_num = abs(imag(c)) <= tol ? convert(SQA.CNum, real(c)) : convert(SQA.CNum, c)
    push!(terms, c_num * lift_monomial!(lift, mon))
  end
  return isempty(terms) ? zero(SQA.QAdd) : SQA.simplify(sum(terms))
end

function float_matrix_to_sqa_superoperator(
  S_M::Matrix{ComplexF64},
  algebra::OperatorAlgebra,
  lift::CoefficientLift,
  frame::Vector{Monomial},
  U_frame::Matrix{ComplexF64},
  d::Int,
  tol::Float64,
)
  D = d * d
  W = zeros(ComplexF64, D, D)
  for l in 1:d, k in 1:d, j in 1:d, i in 1:d
    W[i + (j - 1) * d, k + (l - 1) * d] = S_M[i + (l - 1) * d, j + (k - 1) * d]
  end
  CB = U_frame * W * transpose(U_frame)
  mons = Monomial[frame..., identity_monomial(algebra)]
  terms = SQA.SuperOperator[]
  for b in 1:D, a in 1:D
    v = CB[a, b]
    abs(v) <= tol && continue
    c_num = abs(imag(v)) <= tol ? convert(SQA.CNum, real(v)) : convert(SQA.CNum, v)
    push!(
      terms,
      c_num * SQA.sprepost(lift_monomial!(lift, mons[a]), lift_monomial!(lift, mons[b])),
    )
  end
  return isempty(terms) ? zero(SQA.SuperOperator) : SQA.expand_completeness(sum(terms))
end

function floquet_expansion_certified_float(
  generator::PeriodicGenerator{SQA.SuperOperator},
  gauge::GKSLNormalForm{A,N,S,C,CertifiedFloat},
  order::Int,
  provenance::R,
) where {A,N,S,C,R<:FloquetProvenance}
  order >= 1 || throw(ArgumentError("order must be >= 1"))
  coefficients = native_coefficients(generator, gauge.negative, gauge.assumptions)
  coefficients isa ExactCoefficients || throw(
    ArgumentError("CertifiedFloat arithmetic requires numeric (non-symbolic) coefficients"),
  )
  rtol = gauge.arithmetic.rtol
  N_ord = order - 1
  T_rat = Complex{Rational{BigInt}}
  R_rat = Rational{BigInt}
  lowering = SQALowering{T_rat}(generator)
  algebra = lowering.algebra
  is_pure_level_algebra(algebra) || throw(
    ArgumentError(
      "CertifiedFloat arithmetic currently supports finite-level (NLevelSpace / PauliSpace) systems",
    ),
  )
  d = level_hilbert_dimension(algebra)
  D = d * d
  rep = AlgebraicLiouvilleRepresentation(algebra, maximum(s -> s.levels, algebra.sites), 1)
  frame = rep.frame
  n = length(frame)
  frame_mats = Matrix{ComplexF64}[
    ComplexF64.(level_monomial_matrix(algebra, frame[μ])) for μ in 1:n
  ]
  F2U = zeros(ComplexF64, D, D)
  for μ in 1:n
    F2U[:, μ] = vec(frame_mats[μ])
  end
  F2U[:, D] = vec(Matrix{ComplexF64}(LinearAlgebra.I, d, d))
  U_frame = inv(F2U)
  metric = ComplexF64.(rep.metric)
  hw = Float64.(level_hilbert_weights(algebra))
  conj_perm = Vector{Int}(undef, D)
  conj_scale = Vector{Float64}(undef, D)
  for j in 1:d, i in 1:d
    conj_perm[i + (j - 1) * d] = j + (i - 1) * d
    conj_scale[i + (j - 1) * d] = hw[i] / hw[j]
  end
  trace_vec = zeros(ComplexF64, D)
  for i in 1:d
    trace_vec[i + (i - 1) * d] = 1.0 + 0.0im
  end

  L_harm = Dict{Int,Matrix{ComplexF64}}()
  for (k, Lk) in generator.components
    Sk = lower_liouvillian(lowering, Lk)
    L_harm[k] = ComplexF64.(level_superoperator_matrix(algebra, Sk, d))
  end
  haskey(L_harm, 0) ||
    throw(ArgumentError("the averaged generator harmonic L_0 is required"))
  M0 = L_harm[0]
  C0 = float_superoperator_kossakowski(M0, U_frame, d)
  H0 = float_superoperator_hamiltonian(M0, frame_mats, C0, d)
  ev0 = LinearAlgebra.eigen(LinearAlgebra.Hermitian(C0))
  ev0.values[1] >= -rtol * max(1.0, LinearAlgebra.norm(C0)) ||
    throw(ArgumentError("the averaged generator is not of GKSL form"))
  tol0 = max(1.0e-12, rtol * max(1.0, LinearAlgebra.norm(C0)))
  channels_f = FloatGradedChannel[
    FloatGradedChannel(0, ev0.values[i], [Vector{ComplexF64}(ev0.vectors[:, i])]) for
    i in eachindex(ev0.values) if ev0.values[i] > tol0
  ]
  schur_F = LinearAlgebra.schur(M0)
  Z = Matrix{ComplexF64}(schur_F.Z)
  T_schur = Matrix{ComplexF64}(schur_F.T)

  E_mats = Matrix{ComplexF64}[M0]
  S_mats = Matrix{ComplexF64}[]
  H_mats = Matrix{ComplexF64}[H0]
  methods = Symbol[]
  worst_err = 0.0
  Im_D = Matrix{ComplexF64}(LinearAlgebra.I, D, D)
  Zm_D = zeros(ComplexF64, D, D)

  if gauge.algorithm isa BlochFeshbach
    Y = [Harmonics{Matrix{ComplexF64}}(0 => Im_D)]
    N_ord > 0 && push!(Y, harmonic_integral(L_harm))
    for k_ord in 1:N_ord
      offset = intrinsic_offset(bf_truncated_kick(Y, k_ord), S_mats, k_ord, Im_D, Zm_D)
      base = -offset
      trial = harmonic_with_static(Y[k_ord + 1], base)
      res = bf_static_residual(L_harm, Y, E_mats, k_ord, trial)
      Vhat = harmonic_average(res, Zm_D)
      known = float_known_gram(channels_f, k_ord, n)
      indices, active, w_act = float_active_channels(channels_f, k_ord, n)
      En, Sn, Hn, nb, nb_w, corr, err = certified_float_static_step(
        M0,
        Z,
        T_schur,
        Vhat,
        known,
        active,
        w_act,
        frame_mats,
        U_frame,
        metric,
        conj_perm,
        conj_scale,
        trace_vec,
        d,
        rtol,
      )
      worst_err = max(worst_err, err)
      push!(E_mats, En)
      push!(S_mats, Sn)
      push!(H_mats, Hn)
      push!(methods, :certified_float_schur)
      for (col, idx) in pairs(indices)
        push!(channels_f[idx].coefficients, Vector{ComplexF64}(corr[:, col]))
      end
      for (col, w) in pairs(nb_w)
        push!(channels_f, FloatGradedChannel(k_ord, w, [Vector{ComplexF64}(nb[:, col])]))
      end
      Y[k_ord + 1] = harmonic_with_static(Y[k_ord + 1], base + Sn)
      if k_ord < N_ord
        for (hk, Lk) in L_harm
          hk == 0 && continue
          term = Lk * Sn
          res[hk] = haskey(res, hk) ? res[hk] + term : term
        end
        push!(Y, harmonic_integral(res))
      end
    end
    harmonics_list =
      N_ord == 0 ? Harmonics{Matrix{ComplexF64}}[] : kick_log(Y, Im_D, N_ord)[2:(N_ord + 1)]
  else
    G = [Harmonics{Matrix{ComplexF64}}(), harmonic_integral(L_harm)]
    for k_ord in 1:N_ord
      truncated = hd_truncated_generator(G, k_ord)
      kick = kick_exp(truncated, Im_D, k_ord)
      base = -intrinsic_offset(kick, S_mats, k_ord, Im_D, Zm_D)
      G[k_ord + 1] = harmonic_with_static(G[k_ord + 1], base)
      W = hd_generator_series(L_harm, G, k_ord)[k_ord + 1]
      Vhat = harmonic_average(W, Zm_D)
      known = float_known_gram(channels_f, k_ord, n)
      indices, active, w_act = float_active_channels(channels_f, k_ord, n)
      En, Sn, Hn, nb, nb_w, corr, err = certified_float_static_step(
        M0,
        Z,
        T_schur,
        Vhat,
        known,
        active,
        w_act,
        frame_mats,
        U_frame,
        metric,
        conj_perm,
        conj_scale,
        trace_vec,
        d,
        rtol,
      )
      worst_err = max(worst_err, err)
      push!(E_mats, En)
      push!(S_mats, Sn)
      push!(H_mats, Hn)
      push!(methods, :certified_float_schur)
      for (col, idx) in pairs(indices)
        push!(channels_f[idx].coefficients, Vector{ComplexF64}(corr[:, col]))
      end
      for (col, w) in pairs(nb_w)
        push!(channels_f, FloatGradedChannel(k_ord, w, [Vector{ComplexF64}(nb[:, col])]))
      end
      G[k_ord + 1] = harmonic_with_static(G[k_ord + 1], base + Sn)
      for (hk, Lk) in L_harm
        delta = Lk * Sn - Sn * Lk
        W[hk] = haskey(W, hk) ? W[hk] + delta : delta
      end
      if length(G) >= 2
        dG1 = harmonic_derivative(G[2])
        for (hk, dk) in dG1
          delta = 0.5 * (Sn * dk - dk * Sn)
          W[hk] = haskey(W, hk) ? W[hk] + delta : delta
        end
      end
      k_ord < N_ord && push!(G, harmonic_integral(W))
    end
    harmonics_list = N_ord == 0 ? Harmonics{Matrix{ComplexF64}}[] : G[2:(N_ord + 1)]
  end

  lift = CoefficientLift(lowering, coefficients)
  wd = generator.wd
  drop_tol = max(1.0e-13, rtol * 1.0e-3)
  effective = SQA.SuperOperator[
    float_matrix_to_sqa_superoperator(Em, algebra, lift, frame, U_frame, d, drop_tol) for
    Em in E_mats
  ]
  micromotion_list = PeriodicGenerator{SQA.SuperOperator}[
    PeriodicGenerator(
      Dict{Int,SQA.SuperOperator}(
        hk =>
          float_matrix_to_sqa_superoperator(X, algebra, lift, frame, U_frame, d, drop_tol)
        for (hk, X) in hdict if LinearAlgebra.norm(X) > drop_tol
      ),
      wd,
    ) for hdict in harmonics_list
  ]
  H_terms = SQA.QAdd[
    reattach(
      float_matrix_to_sqa_operator(Hn, algebra, lift, frame, U_frame, drop_tol), wd, k - 1
    ) for (k, Hn) in pairs(H_mats)
  ]
  H_total = SQA.simplify(sum(H_terms))
  jumps = Pair{SQA.QAdd,SQA.CNum}[]
  for ch in channels_f
    ch.onset <= N_ord || continue
    j_terms = SQA.QAdd[]
    for (k, vec_c) in pairs(ch.coefficients)
      ord_k = k - 1
      ord_k + ch.onset > N_ord && break
      scale = convert(SQA.CNum, inverse_drive_power(wd, ord_k))
      for (μ, c) in pairs(vec_c)
        abs(c) <= drop_tol && continue
        c_num = abs(imag(c)) <= drop_tol ? convert(SQA.CNum, real(c)) : convert(SQA.CNum, c)
        push!(j_terms, c_num * scale * lift_monomial!(lift, frame[μ]))
      end
    end
    isempty(j_terms) && continue
    rate =
      convert(SQA.CNum, ch.weight) * convert(SQA.CNum, inverse_drive_power(wd, ch.onset))
    push!(jumps, SQA.simplify(sum(j_terms)) => rate)
  end
  support = Int[]
  for ch in channels_f, vec_c in ch.coefficients
    for (μ, c) in pairs(vec_c)
      abs(c) > drop_tol && !(μ in support) && push!(support, μ)
    end
  end
  sort!(support)
  basis_ops = [
    lift_operator(lift, algebra_operator(algebra, [(frame[μ], one(T_rat))])) for
    μ in support
  ]
  basis = SQA.JumpBasis(basis_ops)
  m_sup = length(support)
  K_full = KossakowskiMatrix(undef, m_sup, m_sup)
  for j in 1:m_sup, i in 1:m_sup
    K_full[i, j] = zero(SQA.CNum)
  end
  for ch in channels_f
    ch.onset <= N_ord || continue
    for (k1, v1) in pairs(ch.coefficients), (k2, v2) in pairs(ch.coefficients)
      o1, o2 = k1 - 1, k2 - 1
      (o1 + ch.onset <= N_ord && o2 + ch.onset <= N_ord) || continue
      scale =
        convert(SQA.CNum, ch.weight) *
        convert(SQA.CNum, inverse_drive_power(wd, ch.onset + o1 + o2))
      for j in 1:m_sup, i in 1:m_sup
        val = v1[support[i]] * conj(v2[support[j]])
        abs(val) <= drop_tol && continue
        c_num =
          abs(imag(val)) <= drop_tol ? convert(SQA.CNum, real(val)) : convert(SQA.CNum, val)
        K_full[i, j] = K_full[i, j] + c_num * scale
      end
    end
  end
  retained = KossakowskiMatrix[]
  for (ord_idx, Em) in pairs(E_mats)
    Cm = float_superoperator_kossakowski(Em, U_frame, d)
    Km = KossakowskiMatrix(undef, m_sup, m_sup)
    for j in 1:m_sup, i in 1:m_sup
      val = Cm[support[i], support[j]]
      Km[i, j] = if abs(val) <= drop_tol
        zero(SQA.CNum)
      elseif abs(imag(val)) <= drop_tol
        convert(SQA.CNum, real(val))
      else
        convert(SQA.CNum, val)
      end
    end
    push!(retained, Km)
  end
  lind = SQA.liouvillian(H_total, first.(jumps); rates=last.(jumps))
  finite_gen = SQA.SuperOperator(lind)
  cert = GKSLCertificate(
    :certified_float, methods, 1:N_ord, false, worst_err, nothing, SQA.CNum[]
  )
  realization = NativeRealization(
    basis,
    retained,
    K_full,
    lind,
    SQA.CNum[],
    SQA.CNum[],
    CertifiedFloatData(d, D, worst_err, methods),
    H_total,
    finite_gen,
    false,
    cert,
  )
  return FloquetExpansion(
    generator, micromotion_list, effective, gauge, order, realization, provenance
  )
end

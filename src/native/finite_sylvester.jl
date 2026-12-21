struct FiniteSylvesterFamily{T,R}
  d::Int
  D::Int
  M0::Matrix{T}
  commutant::Vector{Matrix{T}}
  commutant_entries::Vector{Vector{Tuple{Int,Int,T}}}
  frame_to_unit::Matrix{T}
  unit_to_frame::Matrix{T}
  tri_perm::Vector{Int}
  conj_perm::Vector{Int}
  conj_scale::Vector{R}
  trace_vec::Vector{T}
end

function is_pure_level_algebra(algebra::OperatorAlgebra)
  return !isempty(algebra.sites) && all(s -> s.kind == LEVEL_SITE, algebra.sites)
end

function level_hilbert_dimension(algebra::OperatorAlgebra)
  d = 1
  for site in algebra.sites
    d *= site.levels
  end
  return d
end

function level_monomial_matrix(algebra::OperatorAlgebra{T,R}, mon::Monomial) where {T,R}
  M = fill(one(T), 1, 1)
  for (s, site) in pairs(algebra.sites)
    off = algebra.offsets[s]
    loc = level_slot_matrix(site.levels, (mon[off + 1], mon[off + 2]), T)
    M = kron_exact(M, loc)
  end
  return M
end

function kron_exact(A::Matrix{T}, B::Matrix{T}) where {T}
  m1, n1 = size(A)
  m2, n2 = size(B)
  out = exact_zeros(T, m1 * m2, n1 * n2)
  for j1 in 1:n1, i1 in 1:m1
    a = A[i1, j1]
    iszero(a) && continue
    r0 = (i1 - 1) * m2
    c0 = (j1 - 1) * n2
    for j2 in 1:n2, i2 in 1:m2
      b = B[i2, j2]
      iszero(b) || (out[r0 + i2, c0 + j2] = a * b)
    end
  end
  return out
end

function level_superoperator_matrix(
  algebra::OperatorAlgebra{T,R}, S::AlgebraSuperoperator{T,R}, d::Int
) where {T,R}
  D = d * d
  M = exact_zeros(T, D, D)
  for ((X, Y), c) in S.terms
    iszero(c) && continue
    AX = level_monomial_matrix(algebra, X)
    AY = level_monomial_matrix(algebra, Y)
    AYt = Matrix(transpose(AY))
    for j1 in 1:d, i1 in 1:d
      b = AYt[i1, j1]
      iszero(b) && continue
      cb = c * b
      r0 = (i1 - 1) * d
      c0 = (j1 - 1) * d
      for j2 in 1:d, i2 in 1:d
        a = AX[i2, j2]
        iszero(a) || (M[r0 + i2, c0 + j2] += cb * a)
      end
    end
  end
  return M
end

function triangular_permutation(M::Matrix{T}) where {T}
  D = size(M, 1)
  indeg = zeros(Int, D)
  for i in 1:D, j in 1:D
    (i == j || iszero(M[i, j])) && continue
    indeg[i] += 1
  end
  order = Int[]
  used = falses(D)
  for _ in 1:D
    found = 0
    for i in 1:D
      if !used[i] && indeg[i] == 0
        found = i
        break
      end
    end
    found == 0 && return Int[]
    used[found] = true
    push!(order, found)
    for i in 1:D
      (i == found || iszero(M[i, found])) && continue
      indeg[i] -= 1
    end
  end
  return order
end

function level_exact_commutant(M0::Matrix{T}, ::Type{R}) where {T,R}
  D = size(M0, 1)
  powers = Matrix{T}[Matrix{T}(LinearAlgebra.I, D, D)]
  for _ in 1:(D - 1)
    push!(powers, exact_mul(powers[end], M0))
  end
  cols = exact_zeros(T, D * D, D)
  for (k, P) in pairs(powers)
    cols[:, k] = vec(P)
  end
  if length(exact_nullspace(cols)) == 0
    return powers
  end
  system = exact_zeros(T, D * D, D * D)
  for j in 1:D, i in 1:D
    col = i + (j - 1) * D
    for k in 1:D
      v = M0[k, i]
      iszero(v) || (system[k + (j - 1) * D, col] += v)
      w = M0[j, k]
      iszero(w) || (system[i + (k - 1) * D, col] -= w)
    end
  end
  basis_vecs = exact_nullspace(system)
  return Matrix{T}[reshape(v, D, D) for v in basis_vecs]
end

function level_hilbert_weights(algebra::OperatorAlgebra{T,R}) where {T,R}
  w = R[one(R)]
  for site in algebra.sites
    next = R[]
    for a in w, b in site.hilbert
      push!(next, a * b)
    end
    w = next
  end
  return w
end

function FiniteSylvesterFamily(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L0::AlgebraSuperoperator{T,R}
) where {T,R}
  algebra = representation.algebra
  d = level_hilbert_dimension(algebra)
  D = d * d
  n = length(representation.frame)
  M0 = level_superoperator_matrix(algebra, L0, d)
  commutant = level_exact_commutant(M0, R)
  commutant_entries = Vector{Tuple{Int,Int,T}}[exact_nonzeros(C) for C in commutant]
  frame_to_unit = exact_zeros(T, D, D)
  for μ in 1:n
    frame_to_unit[:, μ] = vec(level_monomial_matrix(algebra, representation.frame[μ]))
  end
  frame_to_unit[:, D] = vec(Matrix{T}(LinearAlgebra.I, d, d))
  unit_to_frame = exact_solve(frame_to_unit, Matrix{T}(LinearAlgebra.I, D, D))
  tri_perm = triangular_permutation(M0)
  hw = level_hilbert_weights(algebra)
  conj_perm = Vector{Int}(undef, D)
  conj_scale = Vector{R}(undef, D)
  for j in 1:d, i in 1:d
    conj_perm[i + (j - 1) * d] = j + (i - 1) * d
    conj_scale[i + (j - 1) * d] = hw[i] / hw[j]
  end
  trace_vec = exact_zeros(T, D)
  for i in 1:d
    trace_vec[i + (i - 1) * d] = one(T)
  end
  return FiniteSylvesterFamily{T,R}(
    d,
    D,
    M0,
    commutant,
    commutant_entries,
    frame_to_unit,
    unit_to_frame,
    tri_perm,
    conj_perm,
    conj_scale,
    trace_vec,
  )
end

function sylvester_solve_triangular(
  M0::Matrix{T}, ΔM::Matrix{T}, perm::Vector{Int}
) where {T}
  D = size(M0, 1)
  A = M0[perm, perm]
  B = ΔM[perm, perm]
  X = exact_zeros(T, D, D)
  for j in D:-1:1, i in 1:D
    rhs = B[i, j]
    for k in 1:(i - 1)
      a = A[i, k]
      iszero(a) || (rhs -= a * X[k, j])
    end
    for k in (j + 1):D
      a = A[k, j]
      iszero(a) || (rhs += X[i, k] * a)
    end
    gap = A[i, i] - A[j, j]
    if iszero(gap)
      iszero(rhs) || return nothing
      X[i, j] = zero(T)
    else
      X[i, j] = rhs / gap
    end
  end
  S = exact_zeros(T, D, D)
  for j in 1:D, i in 1:D
    S[perm[i], perm[j]] = X[i, j]
  end
  return S
end

function sylvester_solve_general(
  M0::Matrix{T}, ΔM::Matrix{T}, trace_vec::Vector{T}
) where {T}
  D = size(M0, 1)
  nvars = D * D
  rows = exact_zeros(T, nvars + D, nvars)
  rhs = exact_zeros(T, nvars + D)
  for j in 1:D, i in 1:D
    col = i + (j - 1) * D
    rhs[col] = ΔM[i, j]
    for k in 1:D
      v = M0[k, i]
      iszero(v) || (rows[k + (j - 1) * D, col] += v)
      w = M0[j, k]
      iszero(w) || (rows[i + (k - 1) * D, col] -= w)
    end
    tv = trace_vec[i]
    iszero(tv) || (rows[nvars + j, col] += tv)
  end
  solved = exact_rref_solve(rows, rhs)
  isnothing(solved) && return nothing
  x, _ = solved
  return reshape(x, D, D)
end

function sylvester_project_hp_tp(
  S::Matrix{T}, family::FiniteSylvesterFamily{T,R}
) where {T,R}
  D = family.D
  cp = family.conj_perm
  cs = family.conj_scale
  S_hp = exact_zeros(T, D, D)
  for j in 1:D, i in 1:D
    S_hp[i, j] = (S[i, j] + (cs[i] / cs[j]) * conj(S[cp[i], cp[j]])) / 2
  end
  tr_row = exact_zeros(T, D)
  for j in 1:D, i in 1:D
    tv = family.trace_vec[i]
    iszero(tv) || (tr_row[j] += tv * S_hp[i, j])
  end
  if all(iszero, tr_row)
    return S_hp
  end
  idx_tr = findfirst(!iszero, family.trace_vec)
  if !isnothing(idx_tr)
    α = tr_row[idx_tr] / family.trace_vec[idx_tr]
    if all(j -> tr_row[j] == α * family.trace_vec[j], 1:D)
      for i in 1:D
        S_hp[i, i] -= α
      end
      return S_hp
    end
  end
  return nothing
end

function sylvester_solve_exact(
  family::FiniteSylvesterFamily{T,R}, ΔM::Matrix{T}
) where {T,R}
  if !isempty(family.tri_perm)
    S_tri = sylvester_solve_triangular(family.M0, ΔM, family.tri_perm)
    if !isnothing(S_tri)
      S_proj = sylvester_project_hp_tp(S_tri, family)
      if !isnothing(S_proj) &&
        exact_mul(family.M0, S_proj) - exact_mul(S_proj, family.M0) == ΔM
        return S_proj
      end
    end
  end
  S_gen = sylvester_solve_general(family.M0, ΔM, family.trace_vec)
  isnothing(S_gen) && return nothing
  S_proj = sylvester_project_hp_tp(S_gen, family)
  isnothing(S_proj) && return nothing
  exact_mul(family.M0, S_proj) - exact_mul(S_proj, family.M0) == ΔM || return nothing
  return S_proj
end

function matrix_to_superoperator(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  S_M::Matrix{T},
) where {T,R}
  d = family.d
  D = family.D
  W = exact_zeros(T, D, D)
  for l in 1:d, k in 1:d, j in 1:d, i in 1:d
    v = S_M[i + (l - 1) * d, j + (k - 1) * d]
    iszero(v) || (W[i + (j - 1) * d, k + (l - 1) * d] = v)
  end
  U = family.unit_to_frame
  CB = exact_mul(U, W, Matrix(transpose(U)))
  algebra = representation.algebra
  n = length(representation.frame)
  id_mon = identity_monomial(algebra)
  mons = Monomial[representation.frame..., id_mon]
  terms = Dict{Tuple{Monomial,Monomial},T}()
  for b in 1:D, a in 1:D
    v = CB[a, b]
    iszero(v) || accumulate!(terms, (mons[a], mons[b]), v)
  end
  return AlgebraSuperoperator{T,R}(algebra, terms)
end

function finite_sylvester_candidates(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  sub::Vector{Int},
) where {T,R}
  algebra = representation.algebra
  n = length(representation.frame)
  m = length(sub)
  selected = falses(n)
  for μ in sub
    selected[μ] = true
  end
  cand_H = AlgebraOperator{T,R}[]
  cand_C = Tuple{Int,Int,Bool}[]
  Y_mats = Matrix{T}[]
  zero_frame = exact_zeros(T, n, n)
  for h in hermitian_generators(representation, selected)
    push!(cand_H, h)
    push!(cand_C, (0, 0, false))
    push!(
      Y_mats,
      level_superoperator_matrix(
        algebra, native_gksl(representation, h, zero_frame), family.d
      ),
    )
  end
  empty_H = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  for i in 1:m, j in i:m
    μ, ν = sub[i], sub[j]
    F = frame_operator(representation, μ)
    Gd = adjoint(frame_operator(representation, ν))
    norm1 = Gd * F
    D1 = sandwich(F, Gd) - (1 // 2) * left_action(norm1) - (1 // 2) * right_action(norm1)
    if i == j
      push!(cand_H, empty_H)
      push!(cand_C, (i, i, false))
      push!(Y_mats, level_superoperator_matrix(algebra, D1, family.d))
    else
      G = frame_operator(representation, ν)
      Fd = adjoint(frame_operator(representation, μ))
      norm2 = Fd * G
      D2 = sandwich(G, Fd) - (1 // 2) * left_action(norm2) - (1 // 2) * right_action(norm2)
      push!(cand_H, empty_H)
      push!(cand_C, (i, j, false))
      push!(Y_mats, level_superoperator_matrix(algebra, D1 + D2, family.d))
      push!(cand_H, empty_H)
      push!(cand_C, (i, j, true))
      push!(Y_mats, level_superoperator_matrix(algebra, im * D1 - im * D2, family.d))
    end
  end
  return cand_H, cand_C, Y_mats
end

function finite_sylvester_invariant_matrix(
  family::FiniteSylvesterFamily{T,R}, Y_mats::Vector{Matrix{T}}
) where {T,R}
  nc = length(family.commutant)
  ny = length(Y_mats)
  M = exact_zeros(R, 2 * nc, ny)
  for (j, Y) in pairs(Y_mats)
    for (i, entries) in pairs(family.commutant_entries)
      val = zero(T)
      for (a, b, x) in entries
        y = Y[b, a]
        iszero(y) || (val += x * y)
      end
      iszero(val) && continue
      M[2 * i - 1, j] = real(val)
      M[2 * i, j] = imag(val)
    end
  end
  return M
end

function solve_sylvester_on_subframe(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  CV::Matrix{T},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  sub::Vector{Int},
) where {T,R}
  algebra = representation.algebra
  n = length(representation.frame)
  m = length(sub)
  cand_H, cand_C, Y_mats = finite_sylvester_candidates(representation, family, sub)
  null = exact_nullspace(finite_sylvester_invariant_matrix(family, Y_mats))
  images = Matrix{T}[]
  for x in null
    Mat = exact_zeros(T, m, m)
    for k in eachindex(x)
      iszero(x[k]) && continue
      i, j, is_im = cand_C[k]
      i == 0 && continue
      if i == j
        Mat[i, i] += T(x[k])
      elseif !is_im
        Mat[i, j] += T(x[k])
        Mat[j, i] += T(x[k])
      else
        Mat[i, j] += im * T(x[k])
        Mat[j, i] -= im * T(x[k])
      end
    end
    push!(images, Mat)
  end
  target_sub = Matrix{T}(CV[sub, sub])
  known_sub = Matrix{T}(known[sub, sub])
  active_sub = Matrix{T}(active[sub, :])
  metric_sub = Matrix{T}(representation.metric[sub, sub])
  p = length(images)
  sub_solution = native_exact_static_solve(
    target_sub,
    known_sub,
    active_sub,
    R[real(w) for w in weights],
    images,
    metric_sub,
    Matrix{R}(LinearAlgebra.I, p, p),
  )
  H_defect = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  for (coordinate, x) in zip(sub_solution.coordinates, null), k in eachindex(cand_H)
    (cand_C[k][1] != 0 || iszero(x[k])) && continue
    H_defect += scale_operator(T(coordinate * x[k]), cand_H[k])
  end
  full_coefficient = embed_submatrix(T, n, sub, sub_solution.coefficient)
  defect = native_gksl(representation, H_defect, full_coefficient - CV)
  ΔM = level_superoperator_matrix(algebra, defect, family.d)
  S_M = sylvester_solve_exact(family, ΔM)
  isnothing(S_M) &&
    throw(NativePositivityError("finite Sylvester solve failed to invert ad_L0 on defect"))
  S = matrix_to_superoperator(representation, family, S_M)
  E = residual + native_commutator(L0, S)
  native_matches(representation, native_kossakowski(representation, E), full_coefficient) ||
    throw(ArgumentError("finite Sylvester static step failed Kossakowski reconstruction"))
  H_total = native_hamiltonian(representation, E)
  native_matches(
    representation, E, native_gksl(representation, H_total, full_coefficient)
  ) || throw(
    ArgumentError(
      "finite Sylvester static step failed Hamiltonian/Kossakowski reconstruction"
    ),
  )
  full_solution = ExactStaticSolution(
    sub_solution.coordinates,
    embed_subcolumns(T, n, sub, sub_solution.newborn),
    sub_solution.newborn_weights,
    embed_subcolumns(T, n, sub, sub_solution.correction),
    full_coefficient,
    embed_submatrix(T, n, sub, sub_solution.dark_residual),
  )
  return NativeStaticStep(E, S, H_total, full_solution)
end

function native_static_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
) where {T,R}
  n = length(representation.frame)
  CV = native_kossakowski(representation, residual)
  small = Int[
    μ for μ in 1:n if any(!iszero(CV[μ, ν]) || !iszero(known[μ, ν]) for ν in 1:n) ||
      any(!iszero(active[μ, j]) for j in axes(active, 2))
  ]
  try
    return solve_sylvester_on_subframe(
      representation, family, L0, residual, CV, known, active, weights, small
    )
  catch error
    error isa NativePositivityError || rethrow()
    length(small) == n && rethrow()
    return solve_sylvester_on_subframe(
      representation, family, L0, residual, CV, known, active, weights, collect(1:n)
    )
  end
end

function native_order_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  order::Int,
  last_order::Int,
  use_catalyst::Bool=false,
  has_catalyst::Bool=false,
) where {T,R}
  return native_static_step(representation, family, L0, residual, known, active, weights)
end

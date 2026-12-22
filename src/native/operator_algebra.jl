const BOSON_SITE = 1
const PHASE_SITE = 2
const LEVEL_SITE = 3
const SPIN_SITE = 4

struct AlgebraSite{R}
  kind::Int
  levels::Int
  hilbert::Vector{R}
end

boson_site(::Type{R}) where {R} = AlgebraSite{R}(BOSON_SITE, 0, R[])
phase_site(::Type{R}) where {R} = AlgebraSite{R}(PHASE_SITE, 0, R[])
spin_site(::Type{R}) where {R} = AlgebraSite{R}(SPIN_SITE, 0, R[])
function level_site(hilbert::Vector{R}) where {R}
  length(hilbert) >= 2 || throw(ArgumentError("a level site needs at least two levels"))
  all(>(0), hilbert) || throw(ArgumentError("a level site needs a positive Hilbert metric"))
  return AlgebraSite{R}(LEVEL_SITE, length(hilbert), hilbert)
end

site_width(site::AlgebraSite) = site.kind == SPIN_SITE ? 3 : 2

const Monomial = Vector{Int}
const MonomialTerms{T} = Vector{Tuple{Monomial,T}}
const Local2Terms{T} = Vector{Tuple{Tuple{Int,Int},T}}
const Local3Terms{T} = Vector{Tuple{NTuple{3,Int},T}}

struct OperatorAlgebra{T,R}
  sites::Vector{AlgebraSite{R}}
  offsets::Vector{Int}
  identity::Monomial
  products::Dict{Tuple{Monomial,Monomial},MonomialTerms{T}}
  adjoints::Dict{Monomial,MonomialTerms{T}}
  local2_products::Vector{Dict{Tuple{Tuple{Int,Int},Tuple{Int,Int}},Local2Terms{T}}}
  local3_products::Vector{Dict{Tuple{NTuple{3,Int},NTuple{3,Int}},Local3Terms{T}}}
  spin_cache::Dict{Tuple{Int,Int},Vector{Vector{BigInt}}}
end

function slot_offsets(sites::Vector{AlgebraSite{R}}) where {R}
  offsets = zeros(Int, length(sites))
  for s in 2:length(sites)
    offsets[s] = offsets[s - 1] + site_width(sites[s - 1])
  end
  return offsets
end

function OperatorAlgebra{T}(sites::Vector{AlgebraSite{R}}) where {T,R}
  offsets = slot_offsets(sites)
  n_slots = isempty(sites) ? 0 : offsets[end] + site_width(sites[end])
  ns = length(sites)
  return OperatorAlgebra{T,R}(
    sites,
    offsets,
    zeros(Int, n_slots),
    Dict{Tuple{Monomial,Monomial},MonomialTerms{T}}(),
    Dict{Monomial,MonomialTerms{T}}(),
    [Dict{Tuple{Tuple{Int,Int},Tuple{Int,Int}},Local2Terms{T}}() for _ in 1:ns],
    [Dict{Tuple{NTuple{3,Int},NTuple{3,Int}},Local3Terms{T}}() for _ in 1:ns],
    Dict{Tuple{Int,Int},Vector{Vector{BigInt}}}(),
  )
end

monomial_length(algebra::OperatorAlgebra) = length(algebra.identity)
identity_monomial(algebra::OperatorAlgebra) = copy(algebra.identity)

function site_slots(algebra::OperatorAlgebra, s::Int)
  offset = algebra.offsets[s]
  return (offset + 1):(offset + site_width(algebra.sites[s]))
end

function spin_poly_mul(p::Vector{BigInt}, q::Vector{BigInt})
  product = zeros(BigInt, length(p) + length(q) - 1)
  for (i, x) in pairs(p), (j, y) in pairs(q)
    product[i + j - 1] += x * y
  end
  return product
end

function spin_shifted_power(shift::Int, n::Int)
  return BigInt[binomial(big(n), m) * big(shift)^(n - m) for m in 0:n]
end

function spin_reordering(cache::Dict{Tuple{Int,Int},Vector{Vector{BigInt}}}, c::Int, d::Int)
  return get!(cache, (c, d)) do
    table = Matrix{Vector{Vector{BigInt}}}(undef, c + 1, d + 1)
    for j in 0:d, i in 0:c
      q = Vector{BigInt}[BigInt[1]]
      for k in 1:min(i, j)
        step = spin_poly_mul(table[i, j][k], BigInt[2 * (i - k) + j - 1, 2])
        combined = j .* step
        combined .*= -1
        if k <= min(i - 1, j)
          combined .+= table[i, j + 1][k + 1]
        end
        push!(q, combined)
      end
      table[i + 1, j + 1] = q
    end
    return table[c + 1, d + 1]
  end
end

function site_identity_reduction(site::AlgebraSite, i::Int, j::Int, ::Type{T}) where {T}
  N = site.levels
  (i, j) == (N, N) || return Local2Terms{T}([((i, j), one(T))])
  terms = Local2Terms{T}([((0, 0), one(T))])
  for m in 1:(N - 1)
    push!(terms, ((m, m), -one(T)))
  end
  return terms
end

function site_product(
  site::AlgebraSite, left::Tuple{Int,Int}, right::Tuple{Int,Int}, ::Type{T}
) where {T}
  if site.kind == LEVEL_SITE
    left == (0, 0) && return Local2Terms{T}([(right, one(T))])
    right == (0, 0) && return Local2Terms{T}([(left, one(T))])
    left[2] == right[1] || return Local2Terms{T}()
    return site_identity_reduction(site, left[1], right[2], T)
  end
  k1, l1 = left
  k2, l2 = right
  terms = Local2Terms{T}()
  phase = site.kind == PHASE_SITE ? -im : one(T)
  max_j = min(l1, k2)
  if max_j <= 8
    coeff = 1
    for j in 0:max_j
      c = T(coeff) * phase^j
      push!(terms, ((k1 + k2 - j, l1 + l2 - j), c))
      j < max_j && (coeff = (coeff * (l1 - j) * (k2 - j)) ÷ (j + 1))
    end
  else
    for j in 0:max_j
      c = T(binomial(big(l1), j) * binomial(big(k2), j) * factorial(big(j))) * phase^j
      push!(terms, ((k1 + k2 - j, l1 + l2 - j), c))
    end
  end
  return terms
end

function site_adjoint(site::AlgebraSite, monomial::Tuple{Int,Int}, ::Type{T}) where {T}
  k, l = monomial
  if site.kind == LEVEL_SITE
    monomial == (0, 0) && return Local2Terms{T}([((0, 0), one(T))])
    scale = T(site.hilbert[k] / site.hilbert[l])
    return Local2Terms{T}([
      (m, scale * c) for (m, c) in site_identity_reduction(site, l, k, T)
    ])
  elseif site.kind == BOSON_SITE
    return Local2Terms{T}([((l, k), one(T))])
  end
  return site_product(site, (0, l), (k, 0), T)
end

function spin_site_product(left::NTuple{3,Int}, right::NTuple{3,Int}, ::Type{T}) where {T}
  return spin_site_product(Dict{Tuple{Int,Int},Vector{Vector{BigInt}}}(), left, right, T)
end

function spin_site_product(
  cache::Dict{Tuple{Int,Int},Vector{Vector{BigInt}}},
  left::NTuple{3,Int},
  right::NTuple{3,Int},
  ::Type{T},
) where {T}
  a, b, c = left
  d, e, f = right
  terms = Local3Terms{T}()
  for (index, q) in pairs(spin_reordering(cache, c, d))
    k = index - 1
    poly = spin_poly_mul(
      spin_poly_mul(spin_shifted_power(d - k, b), q), spin_shifted_power(c - k, e)
    )
    for (m, x) in pairs(poly)
      iszero(x) || push!(terms, ((a + d - k, m - 1, c + f - k), T(x)))
    end
  end
  return terms
end

function spin_site_adjoint(monomial::NTuple{3,Int}, ::Type{T}) where {T}
  return Local3Terms{T}([((monomial[3], monomial[2], monomial[1]), one(T))])
end

function local_product(
  algebra::OperatorAlgebra{T}, s::Int, A::Monomial, B::Monomial
) where {T}
  site = algebra.sites[s]
  offset = algebra.offsets[s]
  if site.kind == SPIN_SITE
    left = (A[offset + 1], A[offset + 2], A[offset + 3])
    right = (B[offset + 1], B[offset + 2], B[offset + 3])
    return get!(algebra.local3_products[s], (left, right)) do
      return spin_site_product(algebra.spin_cache, left, right, T)
    end
  end
  left = (A[offset + 1], A[offset + 2])
  right = (B[offset + 1], B[offset + 2])
  return get!(algebra.local2_products[s], (left, right)) do
    return site_product(site, left, right, T)
  end
end

function local_adjoint(site::AlgebraSite, A::Monomial, offset::Int, ::Type{T}) where {T}
  if site.kind == SPIN_SITE
    return spin_site_adjoint((A[offset + 1], A[offset + 2], A[offset + 3]), T)
  end
  return site_adjoint(site, (A[offset + 1], A[offset + 2]), T)
end

function tensor_terms(algebra::OperatorAlgebra{T}, local_terms) where {T}
  result = MonomialTerms{T}([(Int[], one(T))])
  for terms in local_terms
    isempty(terms) && return MonomialTerms{T}()
    next = MonomialTerms{T}()
    sizehint!(next, length(result) * length(terms))
    for (monomial, c) in result, (slots, d) in terms
      push!(next, (append!(copy(monomial), slots), c * d))
    end
    result = next
  end
  return result
end

function monomial_product(algebra::OperatorAlgebra{T}, A::Monomial, B::Monomial) where {T}
  A == algebra.identity && return MonomialTerms{T}([(B, one(T))])
  B == algebra.identity && return MonomialTerms{T}([(A, one(T))])
  return get!(algebra.products, (A, B)) do
    local_terms = [local_product(algebra, s, A, B) for s in eachindex(algebra.sites)]
    return tensor_terms(algebra, local_terms)
  end
end

function monomial_adjoint(algebra::OperatorAlgebra{T}, A::Monomial) where {T}
  A == algebra.identity && return MonomialTerms{T}([(A, one(T))])
  return get!(algebra.adjoints, A) do
    local_terms = [
      local_adjoint(site, A, algebra.offsets[s], T) for (s, site) in pairs(algebra.sites)
    ]
    return tensor_terms(algebra, local_terms)
  end
end

function monomials_commute(algebra::OperatorAlgebra, A::Monomial, B::Monomial)
  for (s, site) in pairs(algebra.sites)
    off = algebra.offsets[s]
    if site.kind == BOSON_SITE || site.kind == PHASE_SITE
      k1, l1 = A[off + 1], A[off + 2]
      k2, l2 = B[off + 1], B[off + 2]
      (min(l1, k2) == 0 && min(l2, k1) == 0) || return false
    elseif site.kind == LEVEL_SITE
      a1, a2 = A[off + 1], A[off + 2]
      b1, b2 = B[off + 1], B[off + 2]
      ((a1 == 0 && a2 == 0) || (b1 == 0 && b2 == 0)) || return false
    else
      a1, a2, a3 = A[off + 1], A[off + 2], A[off + 3]
      b1, b2, b3 = B[off + 1], B[off + 2], B[off + 3]
      ((a1 == 0 && a2 == 0 && a3 == 0) || (b1 == 0 && b2 == 0 && b3 == 0)) || return false
    end
  end
  return true
end

function monomial_degree(algebra::OperatorAlgebra, A::Monomial)
  degree = 0
  for (s, site) in pairs(algebra.sites)
    site.kind == LEVEL_SITE && continue
    offset = algebra.offsets[s]
    degree += A[offset + 1] + A[offset + 2]
    site.kind == SPIN_SITE && (degree += A[offset + 3])
  end
  return degree
end

struct AlgebraOperator{T,R}
  algebra::OperatorAlgebra{T,R}
  terms::Dict{Monomial,T}
end

struct AlgebraSuperoperator{T,R}
  algebra::OperatorAlgebra{T,R}
  terms::Dict{Tuple{Monomial,Monomial},T}
end

function accumulate!(terms::Dict{K,T}, key::K, value) where {K,T}
  iszero(value) && return terms
  v = convert(T, value)
  idx = Base.ht_keyindex(terms, key)
  if idx > 0
    @inbounds updated = terms.vals[idx] + v
    if iszero(updated)
      delete!(terms, key)
    else
      @inbounds terms.vals[idx] = updated
    end
  else
    terms[key] = v
  end
  return terms
end

function algebra_operator(algebra::OperatorAlgebra{T,R}, pairs) where {T,R}
  terms = Dict{Monomial,T}()
  for (monomial, c) in pairs
    accumulate!(terms, Monomial(monomial), T(c))
  end
  return AlgebraOperator{T,R}(algebra, terms)
end

function Base.:+(A::AlgebraOperator{T,R}, B::AlgebraOperator{T,R}) where {T,R}
  terms = copy(A.terms)
  for (k, v) in B.terms
    accumulate!(terms, k, v)
  end
  return AlgebraOperator{T,R}(A.algebra, terms)
end

Base.:*(c::Number, A::AlgebraOperator{T}) where {T} = scale_operator(T(c), A)

function add_scaled!(terms::Dict{Monomial,T}, c::T, A::AlgebraOperator{T}) where {T}
  iszero(c) && return terms
  for (k, v) in A.terms
    accumulate!(terms, k, c * v)
  end
  return terms
end

function scale_operator(c::T, A::AlgebraOperator{T,R}) where {T,R}
  return AlgebraOperator{T,R}(A.algebra, add_scaled!(Dict{Monomial,T}(), c, A))
end

Base.:-(A::AlgebraOperator) = -1 * A
Base.:-(A::AlgebraOperator, B::AlgebraOperator) = A + (-B)
function Base.zero(A::AlgebraOperator{T,R}) where {T,R}
  return AlgebraOperator{T,R}(A.algebra, Dict{Monomial,T}())
end
Base.iszero(A::AlgebraOperator) = isempty(A.terms)
Base.:(==)(A::AlgebraOperator, B::AlgebraOperator) = A.terms == B.terms
Base.hash(A::AlgebraOperator, h::UInt) = hash(A.terms, h)

function Base.:*(A::AlgebraOperator{T,R}, B::AlgebraOperator{T,R}) where {T,R}
  terms = Dict{Monomial,T}()
  for (a, ca) in A.terms, (b, cb) in B.terms
    cab = ca * cb
    iszero(cab) && continue
    for (m, c) in monomial_product(A.algebra, a, b)
      accumulate!(terms, m, cab * c)
    end
  end
  return AlgebraOperator{T,R}(A.algebra, terms)
end

function Base.adjoint(A::AlgebraOperator{T,R}) where {T,R}
  terms = Dict{Monomial,T}()
  for (a, ca) in A.terms
    cc = conj(ca)
    for (m, c) in monomial_adjoint(A.algebra, a)
      accumulate!(terms, m, cc * c)
    end
  end
  return AlgebraOperator{T,R}(A.algebra, terms)
end

function algebra_identity(algebra::OperatorAlgebra{T,R}) where {T,R}
  return AlgebraOperator{T,R}(algebra, Dict(algebra.identity => one(T)))
end

Base.one(A::AlgebraOperator) = algebra_identity(A.algebra)

function add_sandwich!(
  S::AlgebraSuperoperator{T,R}, A::AlgebraOperator{T,R}, B::AlgebraOperator{T,R}
) where {T,R}
  for (a, ca) in A.terms, (b, cb) in B.terms
    accumulate!(S.terms, (a, b), ca * cb)
  end
  return S
end

function add_sandwich!(
  S::AlgebraSuperoperator{T,R}, A::AlgebraOperator{T,R}, B::AlgebraOperator{T,R}, c::T
) where {T,R}
  iszero(c) && return S
  for (a, ca) in A.terms
    scaled = c * ca
    for (b, cb) in B.terms
      accumulate!(S.terms, (a, b), scaled * cb)
    end
  end
  return S
end

function sandwich(A::AlgebraOperator{T,R}, B::AlgebraOperator{T,R}) where {T,R}
  S = AlgebraSuperoperator{T,R}(A.algebra, Dict{Tuple{Monomial,Monomial},T}())
  return add_sandwich!(S, A, B)
end

function add_adjoint_mirror!(
  target::AlgebraSuperoperator{T,R}, S::AlgebraSuperoperator{T,R}
) where {T,R}
  for ((a, b), c) in S.terms,
    (ma, ca) in monomial_adjoint(S.algebra, a),
    (mb, cb) in monomial_adjoint(S.algebra, b)

    accumulate!(target.terms, (mb, ma), conj(c) * cb * ca)
  end
  return target
end

left_action(A::AlgebraOperator) = sandwich(A, algebra_identity(A.algebra))
right_action(A::AlgebraOperator) = sandwich(algebra_identity(A.algebra), A)

function add_scaled_superoperator!(
  target::AlgebraSuperoperator{T,R}, scale::T, S::AlgebraSuperoperator{T,R}
) where {T,R}
  iszero(scale) && return target
  for (k, v) in S.terms
    accumulate!(target.terms, k, scale * v)
  end
  return target
end

function Base.:+(A::AlgebraSuperoperator{T,R}, B::AlgebraSuperoperator{T,R}) where {T,R}
  terms = copy(A.terms)
  for (k, v) in B.terms
    accumulate!(terms, k, v)
  end
  return AlgebraSuperoperator{T,R}(A.algebra, terms)
end

Base.:*(c::Number, A::AlgebraSuperoperator{T}) where {T} = scale_superoperator(T(c), A)

function scale_superoperator(scale::T, A::AlgebraSuperoperator{T,R}) where {T,R}
  terms = Dict{Tuple{Monomial,Monomial},T}()
  iszero(scale) && return AlgebraSuperoperator{T,R}(A.algebra, terms)
  sizehint!(terms, length(A.terms))
  for (k, v) in A.terms
    terms[k] = scale * v
  end
  return AlgebraSuperoperator{T,R}(A.algebra, terms)
end

Base.:*(A::AlgebraSuperoperator, c::Number) = c * A
Base.:-(A::AlgebraSuperoperator) = -1 * A
Base.:-(A::AlgebraSuperoperator, B::AlgebraSuperoperator) = A + (-B)
Base.:(==)(A::AlgebraSuperoperator, B::AlgebraSuperoperator) = A.terms == B.terms
Base.hash(A::AlgebraSuperoperator, h::UInt) = hash(A.terms, h)
Base.iszero(A::AlgebraSuperoperator) = isempty(A.terms)
function Base.copy(A::AlgebraSuperoperator{T,R}) where {T,R}
  return AlgebraSuperoperator{T,R}(A.algebra, copy(A.terms))
end

function Base.zero(A::AlgebraSuperoperator{T,R}) where {T,R}
  return AlgebraSuperoperator{T,R}(A.algebra, Dict{Tuple{Monomial,Monomial},T}())
end

function Base.one(A::AlgebraSuperoperator{T,R}) where {T,R}
  identity = A.algebra.identity
  return AlgebraSuperoperator{T,R}(A.algebra, Dict((identity, identity) => one(T)))
end

function Base.:*(A::AlgebraSuperoperator{T,R}, B::AlgebraSuperoperator{T,R}) where {T,R}
  algebra = A.algebra
  terms = Dict{Tuple{Monomial,Monomial},T}()
  for ((la, ra), ca) in A.terms, ((lb, rb), cb) in B.terms
    cab = ca * cb
    iszero(cab) && continue
    left = monomial_product(algebra, la, lb)
    right = monomial_product(algebra, rb, ra)
    for (l, cl) in left, (r, cr) in right
      accumulate!(terms, (l, r), cab * cl * cr)
    end
  end
  return AlgebraSuperoperator{T,R}(algebra, terms)
end

function superoperator_commutator(
  A::AlgebraSuperoperator{T,R}, B::AlgebraSuperoperator{T,R}
) where {T,R}
  algebra = A.algebra
  terms = Dict{Tuple{Monomial,Monomial},T}()
  for ((la, ra), ca) in A.terms, ((lb, rb), cb) in B.terms
    monomials_commute(algebra, la, lb) && monomials_commute(algebra, ra, rb) && continue
    cab = ca * cb
    iszero(cab) && continue
    for (l, cl) in monomial_product(algebra, la, lb),
      (r, cr) in monomial_product(algebra, rb, ra)

      accumulate!(terms, (l, r), cab * cl * cr)
    end
    neg_cab = -cab
    for (l, cl) in monomial_product(algebra, lb, la),
      (r, cr) in monomial_product(algebra, ra, rb)

      accumulate!(terms, (l, r), neg_cab * cl * cr)
    end
  end
  return AlgebraSuperoperator{T,R}(algebra, terms)
end

function native_commutator(
  A::AlgebraSuperoperator{T,R}, B::AlgebraSuperoperator{T,R}
) where {T,R}
  return superoperator_commutator(A, B)
end

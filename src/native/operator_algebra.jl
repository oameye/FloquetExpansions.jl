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

struct OperatorAlgebra{T,R}
  sites::Vector{AlgebraSite{R}}
  offsets::Vector{Int}
  identity::Monomial
  products::Dict{Tuple{Monomial,Monomial},MonomialTerms{T}}
  adjoints::Dict{Monomial,MonomialTerms{T}}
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
  len = isempty(sites) ? 0 : offsets[end] + site_width(sites[end])
  return OperatorAlgebra{T,R}(
    sites,
    offsets,
    zeros(Int, len),
    Dict{Tuple{Monomial,Monomial},MonomialTerms{T}}(),
    Dict{Monomial,MonomialTerms{T}}(),
    Dict{Tuple{Int,Int},Vector{Vector{BigInt}}}(),
  )
end

monomial_length(algebra::OperatorAlgebra) = length(algebra.identity)

identity_monomial(algebra::OperatorAlgebra) = algebra.identity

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

function spin_reordering(c::Int, d::Int)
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

function site_identity_reduction(site::AlgebraSite, i::Int, j::Int, ::Type{T}) where {T}
  N = site.levels
  (i, j) == (N, N) || return Tuple{Tuple{Int,Int},T}[((i, j), one(T))]
  terms = Tuple{Tuple{Int,Int},T}[((0, 0), one(T))]
  for m in 1:(N - 1)
    push!(terms, ((m, m), -one(T)))
  end
  return terms
end

function site_product(
  site::AlgebraSite, left::Tuple{Int,Int}, right::Tuple{Int,Int}, ::Type{T}
) where {T}
  if site.kind == LEVEL_SITE
    left == (0, 0) && return Tuple{Tuple{Int,Int},T}[(right, one(T))]
    right == (0, 0) && return Tuple{Tuple{Int,Int},T}[(left, one(T))]
    left[2] == right[1] || return Tuple{Tuple{Int,Int},T}[]
    return site_identity_reduction(site, left[1], right[2], T)
  end
  k1, l1 = left
  k2, l2 = right
  terms = Tuple{Tuple{Int,Int},T}[]
  phase = site.kind == PHASE_SITE ? -im : one(T)
  use_int = l1 <= 20 && k2 <= 20
  for j in 0:min(l1, k2)
    c = if use_int
      T(binomial(l1, j) * binomial(k2, j) * factorial(j)) * phase^j
    else
      T(binomial(big(l1), j) * binomial(big(k2), j) * factorial(big(j))) * phase^j
    end
    push!(terms, ((k1 + k2 - j, l1 + l2 - j), c))
  end
  return terms
end

function site_adjoint(site::AlgebraSite, monomial::Tuple{Int,Int}, ::Type{T}) where {T}
  k, l = monomial
  if site.kind == LEVEL_SITE
    monomial == (0, 0) && return Tuple{Tuple{Int,Int},T}[((0, 0), one(T))]
    scale = T(site.hilbert[k] / site.hilbert[l])
    return [(m, scale * c) for (m, c) in site_identity_reduction(site, l, k, T)]
  elseif site.kind == BOSON_SITE
    return Tuple{Tuple{Int,Int},T}[((l, k), one(T))]
  end
  return site_product(site, (0, l), (k, 0), T)
end

function spin_site_product(left::NTuple{3,Int}, right::NTuple{3,Int}, ::Type{T}) where {T}
  a, b, c = left
  d, e, f = right
  terms = Tuple{NTuple{3,Int},T}[]
  for (index, q) in pairs(spin_reordering(c, d))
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
  return Tuple{NTuple{3,Int},T}[((monomial[3], monomial[2], monomial[1]), one(T))]
end

function local_product(
  site::AlgebraSite, A::Monomial, B::Monomial, offset::Int, ::Type{T}
) where {T}
  if site.kind == SPIN_SITE
    left = (A[offset + 1], A[offset + 2], A[offset + 3])
    right = (B[offset + 1], B[offset + 2], B[offset + 3])
    return spin_site_product(left, right, T)
  end
  left = (A[offset + 1], A[offset + 2])
  right = (B[offset + 1], B[offset + 2])
  return site_product(site, left, right, T)
end

function local_adjoint(site::AlgebraSite, A::Monomial, offset::Int, ::Type{T}) where {T}
  if site.kind == SPIN_SITE
    return spin_site_adjoint((A[offset + 1], A[offset + 2], A[offset + 3]), T)
  end
  return site_adjoint(site, (A[offset + 1], A[offset + 2]), T)
end

function tensor_terms(::OperatorAlgebra{T}, local_terms) where {T}
  result = MonomialTerms{T}([(Int[], one(T))])
  for terms in local_terms
    isempty(terms) && return MonomialTerms{T}()
    next = MonomialTerms{T}()
    for (monomial, c) in result, (slots, d) in terms
      push!(next, (append!(copy(monomial), slots), c * d))
    end
    result = next
  end
  return result
end

function monomial_product(algebra::OperatorAlgebra{T}, A::Monomial, B::Monomial) where {T}
  return get!(algebra.products, (A, B)) do
    local_terms = [
      local_product(site, A, B, algebra.offsets[s], T) for (s, site) in pairs(algebra.sites)
    ]
    return tensor_terms(algebra, local_terms)
  end
end

function monomial_adjoint(algebra::OperatorAlgebra{T}, A::Monomial) where {T}
  return get!(algebra.adjoints, A) do
    local_terms = [
      local_adjoint(site, A, algebra.offsets[s], T) for (s, site) in pairs(algebra.sites)
    ]
    return tensor_terms(algebra, local_terms)
  end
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
  updated = haskey(terms, key) ? terms[key] + value : value
  iszero(updated) ? delete!(terms, key) : (terms[key] = updated)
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
  for (k, v) in A.terms
    accumulate!(terms, k, c * v)
  end
  return terms
end

function scale_operator(c::T, A::AlgebraOperator{T,R}) where {T,R}
  return AlgebraOperator{T,R}(A.algebra, add_scaled!(Dict{Monomial,T}(), c, A))
end

Base.:-(A::AlgebraOperator) = -1 * A
function Base.:-(A::AlgebraOperator{T,R}, B::AlgebraOperator{T,R}) where {T,R}
  terms = copy(A.terms)
  for (k, v) in B.terms
    accumulate!(terms, k, -v)
  end
  return AlgebraOperator{T,R}(A.algebra, terms)
end
function Base.zero(A::AlgebraOperator{T,R}) where {T,R}
  return AlgebraOperator{T,R}(A.algebra, Dict{Monomial,T}())
end
Base.iszero(A::AlgebraOperator) = isempty(A.terms)
Base.:(==)(A::AlgebraOperator, B::AlgebraOperator) = A.terms == B.terms

function Base.:*(A::AlgebraOperator{T,R}, B::AlgebraOperator{T,R}) where {T,R}
  terms = Dict{Monomial,T}()
  for (a, ca) in A.terms, (b, cb) in B.terms
    for (m, c) in monomial_product(A.algebra, a, b)
      accumulate!(terms, m, ca * cb * c)
    end
  end
  return AlgebraOperator{T,R}(A.algebra, terms)
end

function Base.adjoint(A::AlgebraOperator{T,R}) where {T,R}
  terms = Dict{Monomial,T}()
  for (a, ca) in A.terms
    for (m, c) in monomial_adjoint(A.algebra, a)
      accumulate!(terms, m, conj(ca) * c)
    end
  end
  return AlgebraOperator{T,R}(A.algebra, terms)
end

function algebra_identity(algebra::OperatorAlgebra{T,R}) where {T,R}
  return AlgebraOperator{T,R}(algebra, Dict(identity_monomial(algebra) => one(T)))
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
  for (k, v) in A.terms
    terms[k] = scale * v
  end
  return AlgebraSuperoperator{T,R}(A.algebra, terms)
end

Base.:*(A::AlgebraSuperoperator, c::Number) = c * A
Base.:-(A::AlgebraSuperoperator) = -1 * A
function Base.:-(A::AlgebraSuperoperator{T,R}, B::AlgebraSuperoperator{T,R}) where {T,R}
  terms = copy(A.terms)
  for (k, v) in B.terms
    accumulate!(terms, k, -v)
  end
  return AlgebraSuperoperator{T,R}(A.algebra, terms)
end
Base.:(==)(A::AlgebraSuperoperator, B::AlgebraSuperoperator) = A.terms == B.terms
Base.iszero(A::AlgebraSuperoperator) = isempty(A.terms)
function Base.copy(A::AlgebraSuperoperator{T,R}) where {T,R}
  return AlgebraSuperoperator{T,R}(A.algebra, copy(A.terms))
end

function Base.zero(A::AlgebraSuperoperator{T,R}) where {T,R}
  return AlgebraSuperoperator{T,R}(A.algebra, Dict{Tuple{Monomial,Monomial},T}())
end

function Base.one(A::AlgebraSuperoperator{T,R}) where {T,R}
  identity = identity_monomial(A.algebra)
  return AlgebraSuperoperator{T,R}(A.algebra, Dict((identity, identity) => one(T)))
end

function Base.:*(A::AlgebraSuperoperator{T,R}, B::AlgebraSuperoperator{T,R}) where {T,R}
  algebra = A.algebra
  terms = Dict{Tuple{Monomial,Monomial},T}()
  for ((la, ra), ca) in A.terms, ((lb, rb), cb) in B.terms
    cab = ca * cb
    left = monomial_product(algebra, la, lb)
    right = monomial_product(algebra, rb, ra)
    for (l, cl) in left
      cabl = cab * cl
      for (r, cr) in right
        accumulate!(terms, (l, r), cabl * cr)
      end
    end
  end
  return AlgebraSuperoperator{T,R}(algebra, terms)
end

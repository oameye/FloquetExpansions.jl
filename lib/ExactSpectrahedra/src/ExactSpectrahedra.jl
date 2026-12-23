module ExactSpectrahedra

using LinearAlgebra: LinearAlgebra
using Nemo: Nemo

include("flint_linalg.jl")
include("ldl_lyapunov.jl")
include("spectrahedron.jl")
include("api.jl")

export Spectrahedron,
  FeasibilityStrategy, MinNorm, MaxRank, SpectrahedronResult, FarkasCertificate, ExactLDL
export solve, isfeasible, coordinates, matrix, factorization, certificate
export ispsd, ispd, exact_ldl, lyapunov, hermitian_part

public exact_solve,
  exact_rref_solve,
  exact_particular_solve,
  exact_nullspace,
  exact_row_basis,
  exact_mul,
  exact_ldl_or_witness,
  exact_sign,
  exact_bit_height,
  exact_scalar_majorant,
  is_sign_error,
  flint_use_linear,
  flint_solve,
  flint_rref_solve,
  flint_nullspace,
  flint_row_basis

end

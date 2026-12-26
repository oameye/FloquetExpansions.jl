using Test
using ExactSpectrahedra
using ExplicitImports:
  check_all_explicit_imports_via_owners,
  check_all_qualified_accesses_via_owners,
  check_no_implicit_imports,
  check_no_self_qualified_accesses,
  check_no_stale_explicit_imports

@testset "ExplicitImports" begin
  @test check_no_implicit_imports(ExactSpectrahedra) === nothing
  @test check_no_stale_explicit_imports(ExactSpectrahedra) === nothing
  @test check_all_explicit_imports_via_owners(ExactSpectrahedra) === nothing
  @test check_all_qualified_accesses_via_owners(ExactSpectrahedra) === nothing
  @test check_no_self_qualified_accesses(ExactSpectrahedra) === nothing
end

using Test
using ExactSpectrahedra
using JET: JET

@testset "JET" begin
  JET.test_package(ExactSpectrahedra; target_modules=(ExactSpectrahedra,))
end

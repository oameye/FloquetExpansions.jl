using Test
using ExactSpectrahedra
using CheckConcreteStructs: all_concrete

@testset "no abstract struct fields" begin
  @test all_concrete(ExactSpectrahedra)
end

using Test
using ExactSpectrahedra
using Aqua: Aqua

@testset "Aqua" begin
  Aqua.test_all(ExactSpectrahedra; project_extras=false)
end

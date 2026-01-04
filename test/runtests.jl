using ProtContacts
using Test
using BioStructures # Ensure dependency is available for tests

@testset "ProtContacts.jl" begin
    map = ProtContacts.distance_map("1CRN")  # Small protein for testing
    @test size(map, 1) == 46  # 1CRN has 46 residues
    @test size(map, 2) == 46
    @test map[1,2] > 0.0  # Distances should be positive
    @test map[1,1] == 0.0  # Distance to self should be zero
end

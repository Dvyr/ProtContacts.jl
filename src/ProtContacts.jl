module ProtContacts

using BioStructures  # Import the dependency

export distance_map, euclidean  # Make your main function available

function euclidean(coord1, coord2)
    return sqrt(sum((coord1 .- coord2).^2))

end

"""
    distance_map(structure::AbstractStructure, metric::Function = euclidean; atoms="CA", model=1, chain="A")

Computes a distance map (matrix) for residues in the protein structure using a custom metric.
- `structure`: From BioStructures.read("protein.pdb", PDB)
- `metric`: A function like (coord1, coord2) -> distance (defaults to Euclidean)
- Returns: Matrix{Float64} where entry[i,j] is distance between residue i and j
"""
function distance_map(pdb_code::String, metric::Function = euclidean; atoms="CA", model=1, chain="A")
    # Get residues from the specified model and chain
    structure = BioStructures.retrievepdb(pdb_code)
    residues = collectresidues(structure[model][chain], standardselector)
    
    n = length(residues)
    dist_matrix = zeros(Float64, n, n)
    
    for i in 1:n
        coord_i = coordarray(residues[i][atoms])  # Get coordinates of specified atom (e.g., Cα)
        for j in i+1:n
            coord_j = coordarray(residues[j][atoms])
            dist = metric(coord_i, coord_j)  # Apply custom metric
            dist_matrix[i,j] = dist
            dist_matrix[j,i] = dist  # Symmetric
        end
    end
    # println(dist_matrix[:,1])
    return dist_matrix
end

end



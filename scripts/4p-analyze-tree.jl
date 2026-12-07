using Pkg
Pkg.activate("..")
using HyperdimensionalComputing
using Glob
using CSV
using DataFrames
using .Threads
using LinearAlgebra
using NewickTree
using AbstractTrees
using ProgressMeter
const PhyloHD = include("../src/PhyloHD.jl")
const PhyloTrees = include("../src/PhyloTrees.jl")

const RANKS = ["domain", "kingdom", "phylum", "class", "order"]
const TAXA = Dict(
    r => PhyloHD.colorstrip_taxa("../data/processed/itol/itol-colorstrip.rank-$(r).txt")
        for r in RANKS
)

function parse_filename(filename::String)
    _, params, _ = split(basename(filename), ".")
    params = Dict(split(params, "_"; keepempty = false) .|> p -> split(p, '=') .|> String |> Tuple)
    params["filename"] = filename
    #=display(params)=#
    return params
end

nws = glob("../data/processed/nws/*.nw") .|> parse_filename
pbar = Progress(length(nws), "Computing monophyly")
@threads for e in nws
    # Load tree and sort branches by leaf count
    t = (PhyloTrees.sort ∘ readnw ∘ readline)(e["filename"])

    # Compute tree statistics
    e["depth"] = string(treeheight(t))
    e["sackin"] = string(PhyloTrees.sackin_index(t; normalize = true))
    for rank in RANKS
        # Leaves with no assignment at this rank are excluded from the scoring rather
        # than pooled: they share the absence of a taxon, not a taxon.
        taxa = TAXA[rank]
        labels = Dict(l => taxa[name(l)] for l in getleaves(t) if haskey(taxa, name(l)))
        e["monophyly_$(rank)"] = string(PhyloTrees.clade_monophyly(t, labels))
        e["fmeasure_$(rank)"] = string(PhyloTrees.clade_fmeasure(t, labels))
        e["misplaced_$(rank)"] = string(PhyloTrees.clade_misplacement(t, labels))
        e["agreement_$(rank)"] = string(PhyloTrees.clade_agreement(t, labels))
    end

    next!(pbar)
end

df = DataFrame(nws)
CSV.write("../data/processed/stats/monophyly.csv", df);

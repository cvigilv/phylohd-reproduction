using Pkg

Pkg.activate("..")
using .Threads
using HyperdimensionalComputing
using Glob
using JLD2
using ProgressMeter

const PhyloHD = include("../src/PhyloHD.jl")

valid = PhyloHD.colorstrip_ids("../data/processed/itol/itol-colorstrip.rank-phylum.txt")
allssu = glob("../data/processed/ssu/*.fasta")
alllsu = glob("../data/processed/lsu/*.fasta")
allrp = glob("../data/raw/rp/*.fasta")

filter!(f -> first(splitext(basename(f))) in valid, allssu)
filter!(f -> first(splitext(basename(f))) in valid, alllsu)
filter!(f -> first(splitext(basename(f))) in valid, allrp)

@info "Found $(length(allssu)) files for rRNA SSU"
@info "Found $(length(alllsu)) files for rRNA LSU"
@info "Found $(length(allrp)) files for rProteins"

outdir = "../data/processed/hvs/"
params = Dict("vsa" => "", "encoder" => :kmer, "normalized" => false, "d" => "", "k" => "")
paramsorder = Dict("db" => 0, "set" => 1, "vsa" => 2, "d" => 3, "normalized" => 4, "encoder" => 5, "k" => 6)

# Helper to convert parameters into a string
params2str(p, ordering) = join(
    [
        "$k=$v"
            for (k, v)
            in sort(collect(p), by = kv -> (get(ordering, kv[1], Inf), kv[1]))
    ],
    '_'
)

# Compute MAP-I
HV = TernaryHV{Int32}
for D in [1_000, 10_000, 100_000]
    for k in [7, 9, 12, 16, 21]
        # Define parameters for file naming
        params["k"] = string(k)
        params["d"] = string(D)
        params["vsa"] = last(split(string(HV), '.'))

        # Compute basis hypervectors
        B_aa = PhyloHD.aminoacid_basis(D)
        B_nt = PhyloHD.nucleotide_basis(D)
        @info "Constructed basis hypervectors with type: $(eltype(B_aa))"

        # Encode
        params["set"] = "first"
        paramsstr = params2str(params, paramsorder)

        H_ssu = Vector{HV}(undef, length(allssu))
        pbar = Progress(length(allssu), "Encoding rRNA SSU sequences with D=$D & k=$k")
        elapsed = @elapsed Threads.@threads for i in eachindex(allssu)
            H_ssu[i] = PhyloHD.encodefirst(allssu[i], B_nt, k, HV)
            next!(pbar)
        end
        H_ssu = Dict(zip(allssu, H_ssu))
        JLD2.save(outdir * "panribosomal.db=ssu_$(paramsstr).jld2", H_ssu)
        @show "rRNA SSU D=$D k=$k = $elapsed"

        H_lsu = Vector{HV}(undef, length(alllsu))
        pbar = Progress(length(alllsu), "Encoding rRNA LSU sequences with D=$D & k=$k")
        elapsed = @elapsed Threads.@threads for i in eachindex(alllsu)
            H_lsu[i] = PhyloHD.encodefirst(alllsu[i], B_nt, k, HV)
            next!(pbar)
        end
        H_lsu = Dict(zip(alllsu, H_lsu))
        JLD2.save(outdir * "panribosomal.db=lsu_$(paramsstr).jld2", H_lsu)
        @show "rRNA LSU D=$D k=$k = $elapsed"
    end
end

for D in [1_000, 10_000, 100_000]
    for k in [3, 4, 5, 7, 9]
        B_aa = PhyloHD.aminoacid_basis(D)

        params["k"] = string(k)
        params["d"] = string(D)
        params["set"] = "all"
        paramsstr = params2str(params, paramsorder)

        H_rp = Vector{HV}(undef, length(allrp))
        pbar = Progress(length(allrp), "Encoding rProteins sequences with D=$D & k=$k")
        Threads.@threads for i in eachindex(allrp)
            H_rp[i] = PhyloHD.encodeall(allrp[i], B_aa, k, HV)
            next!(pbar)
        end
        H_rp = Dict(zip(allrp, H_rp))
        JLD2.save(outdir * "panribosomal.db=rps_$(paramsstr).jld2", H_rp)
    end
end

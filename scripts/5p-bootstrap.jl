using Pkg
Pkg.activate("..")

using Base.Threads
using CSV
using DataFrames
using FASTX
using LinearAlgebra
using ProgressMeter

const PhyloHD = include("../src/PhyloHD.jl")

# ----------------------------------------------------------------------------- Parameters
const DIMS = (1_000, 10_000, 100_000)
const VSA = :mapi
const N_REP = 100
const ENCODING_RAM_GIB = parse(Float64, get(ENV, "PHYLOHD_ENCODING_RAM_GIB", "16"))
const ENCODING_RAM_BYTES = floor(Int, ENCODING_RAM_GIB * 2^30)
const N_TEST = nothing     # organisms to use (`nothing` = whole dataset)
const SEED = 42            # master seed (reproducible sampling + replicates)
const USE_GPU = !("--cpu" in ARGS) && PhyloHD.gpu_available()  # Metal by default
const IQTREE_CMD = get(ENV, "IQTREE_CMD", "iqtree2")
const REPO = normpath(joinpath(@__DIR__, ".."))
const DATADIR = joinpath(REPO, "data")
const LEAFSET_FILE = joinpath(DATADIR, "processed", "itol", "itol-colorstrip.rank-phylum.txt")
const REPRESENTATIVES_FILE = joinpath(
    DATADIR,
    "processed",
    "stats",
    "tree_space_representatives.csv",
)
const OUTDIR = joinpath(DATADIR, "processed", "bootstrap")

# IQ-TREE maps bootstrap support onto the observed trees; stop now rather than after hours of replicates.
Sys.which(IQTREE_CMD) === nothing &&
    error("IQ-TREE not found at \"$(IQTREE_CMD)\"; put iqtree2 on PATH or set IQTREE_CMD")

# Marker sets to sweep, in the order the run visits them.
const MARKERSETS = (
    "ssu", "lsu", "rps",
    "ssu+lsu", "ssu+rps", "lsu+rps",
    "ssu+lsu+rps",
)

# Per-marker role, character basis, and the record-selection rule its `set=` filename field
# records. An rRNA marker contributes the single record `PhyloHD.select_record` picks, and
# ribosomal proteins contribute every record in the file concatenated.
const MARKERS = Dict(
    "ssu" => (role = :ssu, alphabet = :nt, set = "first"),
    "lsu" => (role = :lsu, alphabet = :nt, set = "first"),
    "rps" => (role = :rps, alphabet = :aa, set = "all"),
)

# ----------------------------------------------------------------------------- Helpers
ssu_fp(id) = joinpath(DATADIR, "processed", "ssu", "$(id).fasta")
lsu_fp(id) = joinpath(DATADIR, "processed", "lsu", "$(id).fasta")
rps_fp(id) = joinpath(DATADIR, "raw", "rp", "$(id).fasta")

# Sequence IO
"""
The rRNA sequence representing an organism: the first record whose lineage is resolved.
The first record in the file is not always the organism's own — an unplaced record can be
a contaminant filed under its name — so selection goes through the shared rule rather
than taking record one.
"""
read_marker(fp) = String(sequence(PhyloHD.select_record(fp)))

"Read and concatenate all sequences in FASTA file"
read_concat(fp) = open(FASTAReader, fp) do r
    io = IOBuffer(); for rec in r
        print(io, sequence(rec))
    end; String(take!(io))
end

save_tree(io, obs_path, r, tree) = r == 0 ? write(obs_path, tree) : println(io, tree)

"The markers a `db=` field names, in the order it names them."
markerset_parts(markerset) = String.(split(markerset, '+'))

"""
The k-mer sizes of the tree-space representative for each dimensionality and marker set.

`fig-tree-space.jl` writes one medoid per `(vsa, d, db)` group to `path`. These medoids
are the observed trees used as proxies for the groups' tree-space centroids.
"""
function representative_ksizes(path, vsa)
    rows = filter(:vsa => ==(String(vsa)), CSV.read(path, DataFrame))
    isempty(rows) && throw(ArgumentError("$(path) holds no $(vsa) representatives"))

    keys = [(r.d, r.db) for r in eachrow(rows)]
    allunique(keys) || throw(ArgumentError("$(path) has duplicate $(vsa) representatives"))
    return Dict(key => string(r.k) for (key, r) in zip(keys, eachrow(rows)))
end

"""
The single-scale k-mer scheme a `k=` field denotes for a marker set: one k per marker, in
the order the marker set names them.
"""
function kscheme(ksizes::AbstractString, parts)
    ks = parse.(Int, split(ksizes, '+'))
    length(ks) == length(parts) || throw(
        ArgumentError("k=$(ksizes) names $(length(ks)) sizes for markers $(join(parts, '+'))"),
    )
    return [(nothing, ks...)]
end

"""
Split replicate indices `0:n_rep` into the widest passes whose in-memory
`D × n_org × n_pass` Float32 store fits in `budget` bytes.
"""
function memory_rep_batches(n_rep, D, n_org, budget = ENCODING_RAM_BYTES)
    budget > 0 || throw(ArgumentError("encoding RAM budget must be positive"))
    bytes_per_column = Base.checked_mul(sizeof(Float32), Base.checked_mul(D, n_org))
    columns_per_pass = clamp(budget ÷ bytes_per_column, 1, n_rep + 1)
    return [lo:min(lo + columns_per_pass - 1, n_rep) for lo in 0:columns_per_pass:n_rep]
end

# ----------------------------------------------------------------------------- Main
"""
Encode every organism under one (D, marker set, k-scheme) combination and write the
observed tree, the replicate trees, and the IQ-TREE support tree. Returns `false` if the
combination was skipped because its support tree already exists.
"""
function run_combination(D, markerset, scheme, ids, SEQS)
    n_org = length(ids)
    parts = markerset_parts(markerset)
    setsig = join((MARKERS[p].set for p in parts), '+')
    tag = "db=$(markerset)_set=$(setsig)_vsa=$(VSA)_d=$(D)_encoder=kmer_k=$(PhyloHD.ksig(scheme))"
    obs_path = joinpath(OUTDIR, "tree=observed_$(tag).nwk")
    rep_path = joinpath(OUTDIR, "tree=replicates_$(tag).nwk")
    isfile(rep_path * ".suptree") && return false

    @info "Building IUPAC basis hypervectors" D vsa = VSA db = markerset
    bases = Dict(:nt => PhyloHD.nucleotide_basis(D), :aa => PhyloHD.aminoacid_basis(D))
    roles = PhyloHD.build_roles(D, (:ssu, :lsu, :rps))
    layout = [(MARKERS[p].role, SEQS[p], bases[MARKERS[p].alphabet]) for p in parts]
    normalize_before_bundle = length(parts) > 1

    passes = memory_rep_batches(N_REP, D, n_org)
    max_columns = maximum(length, passes)
    store_gib = sizeof(Float32) * D * n_org * max_columns / 2^30
    @info "Encoding + reconstructing observed + $N_REP replicate trees" D vsa = VSA db = markerset passes = length(passes) columns_per_pass = max_columns store_gib normalize_before_bundle gpu = USE_GPU threads = nthreads()

    # One pass at a time: the in-memory store holds every organism for only the current
    # replicate columns. Replicate trees from every pass accumulate in rep_path, which
    # IQ-TREE reads as one set of bootstrap replicates.
    open(rep_path, "w") do repio
        for (pass, reps) in enumerate(passes)
            A = Array{Float32, 3}(undef, D, n_org, length(reps))
            try
                p = Progress(n_org; desc = "Encoding $(tag) [pass $(pass)/$(length(passes))] ")
                @threads for i in 1:n_org
                    A[:, i, :] .= PhyloHD.encode_organism(
                        ids[i], [(role, seqs[i], basis) for (role, seqs, basis) in layout],
                        scheme, roles, VSA, D, reps; seed = SEED,
                        normed = normalize_before_bundle,
                    )
                    next!(p)
                end

                @showprogress desc = "Reconstructing $(tag) [pass $(pass)/$(length(passes))] " for (j, r) in enumerate(reps)
                    tree = try
                        # Keep the rooted NJ serialization used by 3p so the observed
                        # tree is byte-for-byte identical, not merely topologically equal.
                        PhyloHD.neighbor_joining_tree((@view A[:, :, j]), ids)
                    catch e
                        @warn "reconstruction failed" combination = tag replicate = r exception = e; ""
                    end
                    isempty(tree) || save_tree(repio, obs_path, r, tree)
                end
                flush(repio)
            finally
                A = nothing
                GC.gc()
            end
        end
    end
    @info "Saved trees" observed = obs_path replicates = rep_path

    # Use IQ-TREE to compute branch support
    try
        run(`$(IQTREE_CMD) -sup $(obs_path) $(rep_path)`)
        @info "Computed branch support with IQ-TREE2" combination = tag
    catch e
        @warn "Command failed" combination = tag exception = e
    end

    return true
end

function main()
    BLAS.set_num_threads(1)  # avoid oversubscription under @threads

    # Neighbor joining breaks ties in the order it receives organisms, so the leaf set is
    # sorted by a property of the data. The reconstruction sweep sorts identically, which
    # is what lets a support tree be compared to the tree it supports.
    markerfiles(id) = (ssu_fp(id), lsu_fp(id), rps_fp(id))
    ordered = PhyloHD.order_by_research_depth(
        PhyloHD.colorstrip_ids(LEAFSET_FILE), markerfiles
    )
    ids = isnothing(N_TEST) ? ordered : first(ordered, N_TEST)
    @info "Loading sequences for $(length(ids)) organisms"
    SEQS = Dict(
        "ssu" => [read_marker(ssu_fp(id)) for id in ids],
        "lsu" => [read_marker(lsu_fp(id)) for id in ids],
        "rps" => [read_concat(rps_fp(id)) for id in ids],
    )
    n_org = length(ids)
    @assert n_org ≥ 3 "Need ≥3 organisms to build a tree"
    @info "Using $(n_org) organisms with all three molecules"

    ksizes = representative_ksizes(REPRESENTATIVES_FILE, VSA)

    mkpath(OUTDIR)
    for D in DIMS, markerset in MARKERSETS
        key = (D, markerset)
        haskey(ksizes, key) || error(
            "$(REPRESENTATIVES_FILE) has no $(VSA) representative for d=$(D), db=$(markerset)",
        )
        scheme = kscheme(ksizes[key], markerset_parts(markerset))
        run_combination(D, markerset, scheme, ids, SEQS) ||
            @info "Skipping, support tree exists" D db = markerset k = PhyloHD.ksig(scheme)
    end

    return true
end

main()

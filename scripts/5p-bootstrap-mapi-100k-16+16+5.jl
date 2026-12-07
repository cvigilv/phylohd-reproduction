# One-off bootstrap run for the 100,000-dimensional MAP-I SSU+LSU+RPS
# reconstruction with k = 16+16+5.

using Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..")))

using Base.Threads
using FASTX
using LinearAlgebra
using ProgressMeter

const PhyloHD = include(joinpath(@__DIR__, "..", "src", "PhyloHD.jl"))

const D = 100_000
const VSA = :mapi
const SCHEME = [(nothing, 16, 16, 5)]
const N_REP = 100
const SEED = 42
const ENCODING_RAM_GIB = parse(Float64, get(ENV, "PHYLOHD_ENCODING_RAM_GIB", "16"))
const ENCODING_RAM_BYTES = floor(Int, ENCODING_RAM_GIB * 2^30)
const IQTREE_CMD = get(ENV, "IQTREE_CMD", "iqtree2")

# IQ-TREE maps bootstrap support onto the observed trees; stop now rather than after hours of replicates.
Sys.which(IQTREE_CMD) === nothing &&
    error("IQ-TREE not found at \"$(IQTREE_CMD)\"; put iqtree2 on PATH or set IQTREE_CMD")

const REPO = normpath(joinpath(@__DIR__, ".."))
const DATADIR = joinpath(REPO, "data")
const LEAFSET_FILE = joinpath(
    DATADIR,
    "processed",
    "itol",
    "itol-colorstrip.rank-phylum.txt",
)
const OUTDIR = joinpath(DATADIR, "processed", "bootstrap")
const TAG = "db=ssu+lsu+rps_set=first+first+all_vsa=mapi_d=100000_encoder=kmer_k=16+16+5"

ssu_fp(id) = joinpath(DATADIR, "processed", "ssu", "$(id).fasta")
lsu_fp(id) = joinpath(DATADIR, "processed", "lsu", "$(id).fasta")
rps_fp(id) = joinpath(DATADIR, "raw", "rp", "$(id).fasta")

read_marker(fp) = String(sequence(PhyloHD.select_record(fp)))

function read_concat(fp)
    return open(FASTAReader, fp) do reader
        io = IOBuffer()
        for record in reader
            print(io, sequence(record))
        end
        String(take!(io))
    end
end

function memory_rep_batches(n_rep, d, n_org, budget = ENCODING_RAM_BYTES)
    budget > 0 || throw(ArgumentError("encoding RAM budget must be positive"))
    bytes_per_column = Base.checked_mul(sizeof(Float32), Base.checked_mul(d, n_org))
    columns_per_pass = clamp(budget ÷ bytes_per_column, 1, n_rep + 1)
    return [lo:min(lo + columns_per_pass - 1, n_rep) for lo in 0:columns_per_pass:n_rep]
end

function main()
    BLAS.set_num_threads(1)
    PhyloHD.gpu_available() || error("This run requires a working Metal GPU")

    markerfiles(id) = (ssu_fp(id), lsu_fp(id), rps_fp(id))
    ids = PhyloHD.order_by_research_depth(
        PhyloHD.colorstrip_ids(LEAFSET_FILE),
        markerfiles,
    )
    length(ids) >= 3 || error("Need at least three organisms to build a tree")

    @info "Loading SSU, LSU, and ribosomal-protein sequences" organisms = length(ids)
    ssu = [read_marker(ssu_fp(id)) for id in ids]
    lsu = [read_marker(lsu_fp(id)) for id in ids]
    rps = [read_concat(rps_fp(id)) for id in ids]

    @info "Building IUPAC basis hypervectors" dimension = D vsa = VSA
    nucleotide_basis = PhyloHD.nucleotide_basis(D)
    aminoacid_basis = PhyloHD.aminoacid_basis(D)
    roles = PhyloHD.build_roles(D, (:ssu, :lsu, :rps))
    layout = (
        (:ssu, ssu, nucleotide_basis),
        (:lsu, lsu, nucleotide_basis),
        (:rps, rps, aminoacid_basis),
    )

    mkpath(OUTDIR)
    observed_path = joinpath(OUTDIR, "tree=observed_$(TAG).nwk")
    replicates_path = joinpath(OUTDIR, "tree=replicates_$(TAG).nwk")
    support_path = replicates_path * ".suptree"
    if isfile(support_path)
        @info "Support tree already exists; nothing to do" support_path
        return support_path
    end

    passes = memory_rep_batches(N_REP, D, length(ids))
    max_columns = maximum(length, passes)
    store_gib = sizeof(Float32) * D * length(ids) * max_columns / 2^30
    @info "Encoding observed data and bootstrap replicates" replicates = N_REP passes = length(passes) columns_per_pass = max_columns store_gib threads = nthreads()

    open(replicates_path, "w") do replicate_io
        for (pass_number, reps) in enumerate(passes)
            encodings = Array{Float32, 3}(undef, D, length(ids), length(reps))
            try
                progress = Progress(
                    length(ids);
                    desc = "Encoding $(TAG) [pass $(pass_number)/$(length(passes))] ",
                )
                @threads for i in eachindex(ids)
                    markers = [
                        (role, sequences[i], basis) for
                            (role, sequences, basis) in layout
                    ]
                    encodings[:, i, :] .= PhyloHD.encode_organism(
                        ids[i],
                        markers,
                        SCHEME,
                        roles,
                        VSA,
                        D,
                        reps;
                        seed = SEED,
                        normed = true,
                    )
                    next!(progress)
                end

                description = "Reconstructing $(TAG) [pass $(pass_number)/$(length(passes))] "
                @showprogress desc = description for (j, replicate) in enumerate(reps)
                    tree = PhyloHD.neighbor_joining_tree(
                        @view(encodings[:, :, j]),
                        ids,
                    )
                    if replicate == 0
                        PhyloHD.savenw(observed_path, tree)
                    else
                        println(replicate_io, tree)
                    end
                end
                flush(replicate_io)
            finally
                encodings = nothing
                GC.gc()
            end
        end
    end

    @info "Computing branch support with IQ-TREE 2" observed_path replicates_path
    run(`$(IQTREE_CMD) -sup $(observed_path) $(replicates_path)`)
    isfile(support_path) || error("IQ-TREE finished without creating $(support_path)")
    @info "Bootstrap run complete" support_path
    return support_path
end

main()

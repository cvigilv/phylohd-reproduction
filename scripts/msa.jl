#
# Alignment-based baseline: MAFFT alignment followed by FastTree inference, for the SSU
# and LSU markers over the same leaf set the hyperdimensional reconstructions use.
#
using Pkg

Pkg.activate("..")

using FASTX
using ProgressMeter

const PhyloHD = include("../src/PhyloHD.jl")

const LEAFSET = "../data/processed/itol/itol-colorstrip.rank-phylum.txt"
const OUTDIR = "../data/processed/msa"
const FASTTREE = "../bin/FastTree"

"""
    write_marker_fasta(path, marker, organisms)

Collect one sequence per organism into a single FASTA at `path`, named by NCBI taxon id.

Records come from `../data/processed/<marker>/<id>.fasta` through
`PhyloHD.select_record`, so the baseline aligns exactly the sequences the encoder
encodes. Sequences are written as stored — SILVA's RNA alphabet included, which MAFFT
and FastTree both accept under `-nt`.
"""
function write_marker_fasta(path::AbstractString, marker::AbstractString, organisms)
    writer = FASTAWriter(open(path, "w"))
    try
        @showprogress desc = "Collecting $(uppercase(marker))" for id in organisms
            record = PhyloHD.select_record("../data/processed/$(marker)/$(id).fasta")
            write(writer, FASTARecord(id, sequence(record)))
        end
    finally
        close(writer)
    end
    return path
end

# Invocations follow the versions recorded in the manuscript: MAFFT 7.526 and FastTree
# 2.2.0. `--auto` picks the strategy from the input size, so the two markers may align
# under different strategies; the log records which.
align(input, output) = run(pipeline(`mafft --thread -1 --auto $(input)`; stdout = output))
infer(alignment, output) = run(pipeline(`$(FASTTREE) -nt -gtr -gamma $(alignment)`; stdout = output))

organisms = PhyloHD.colorstrip_ids(LEAFSET)
@info "Building alignment-based baseline" leaves = length(organisms)

for marker in ["ssu", "lsu"]
    stem = "$(OUTDIR)/panribosomal.db=$(marker)_set=first"
    write_marker_fasta("$(stem).fasta", marker, organisms)
    align("$(stem).fasta", "$(stem).msa.fasta")
    infer("$(stem).msa.fasta", "$(stem).msa.nw")
    @info "Reconstructed $(uppercase(marker)) baseline tree" tree = "$(stem).msa.nw"
end

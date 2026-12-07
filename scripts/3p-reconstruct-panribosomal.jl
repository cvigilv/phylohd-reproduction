using Pkg

Pkg.activate("..")

using FASTX
using Glob
using HyperdimensionalComputing
using JLD2
using LinearAlgebra
using NewickTree
using ProgressMeter

const PhyloHD = include("../src/PhyloHD.jl")

# Helper to ensure hypervectors are the correct type and correctly named
safeload(H, T) = Dict(first(splitext(basename(k))) => T(v.v) for (k, v) in H)

# Load the leaf set in the fixed order every reconstruction presents to neighbor joining.
markerfiles(id) = (
    "../data/processed/ssu/$(id).fasta",
    "../data/processed/lsu/$(id).fasta",
    "../data/raw/rp/$(id).fasta",
)
lut = PhyloHD.order_by_research_depth(
    PhyloHD.colorstrip_ids("../data/processed/itol/itol-colorstrip.rank-phylum.txt"),
    markerfiles,
)

reconstruct(H, lut = lut) = PhyloHD.neighbor_joining_tree([H[org] for org in lut], lut)

pbar = Progress(3 * 3 * 5 * 5 * 5)
for D in [1_000, 10_000, 100_000]
    for k_nt in [7, 9, 12, 16, 21]
        # Load rRNA HVS
        fp_ssu = "../data/processed/hvs/panribosomal.db=ssu_set=first_vsa=TernaryHV{Int32}_d=$(D)_normalized=false_encoder=kmer_k=$(k_nt).jld2"
        fp_lsu = "../data/processed/hvs/panribosomal.db=lsu_set=first_vsa=TernaryHV{Int32}_d=$(D)_normalized=false_encoder=kmer_k=$(k_nt).jld2"
        H_ssu = safeload(JLD2.load(fp_ssu), TernaryHV{Int32})
        H_lsu = safeload(JLD2.load(fp_lsu), TernaryHV{Int32})

        # Single source reconstructions 3*2
        for (H, n) in zip([H_ssu, H_lsu], ["ssu", "lsu"])
            PhyloHD.savenw("../data/processed/nws/panribosomal.db=$(n)_set=first_vsa=mapi_d=$(D)_encoder=kmer_k=$(k_nt)_tree=NJ.nw", reconstruct(H))
            next!(pbar; desc = "$(uppercase(n)) $(D)-element MAP-I k=$(k_nt)")

            PhyloHD.savenw("../data/processed/nws/panribosomal.db=$(n)_set=first_vsa=mapt_d=$(D)_encoder=kmer_k=$(k_nt)_tree=NJ.nw", reconstruct(PhyloHD.normalize_all(H)))
            next!(pbar; desc = "$(uppercase(n)) $(D)-element MAP-T k=$(k_nt)")

            PhyloHD.savenw("../data/processed/nws/panribosomal.db=$(n)_set=first_vsa=mapb_d=$(D)_encoder=kmer_k=$(k_nt)_tree=NJ.nw", reconstruct(Dict(k => PhyloHD.to_bipolar(v) for (k, v) in H)))
            next!(pbar; desc = "$(uppercase(n)) $(D)-element MAP-B k=$(k_nt)")
        end

        # Double source reconstructions 3
        H = Dict(t => PhyloHD.encodemulti([H_ssu[t], H_lsu[t]], [:ssu, :lsu]; normed = true) for t in lut)
        PhyloHD.savenw("../data/processed/nws/panribosomal.db=ssu+lsu_set=first+first_vsa=mapi_d=$(D)_encoder=kmer_k=$(k_nt)+$(k_nt)_tree=NJ.nw", reconstruct(H))
        next!(pbar; desc = "SSU+LSU $(D)-element MAP-I k=$(k_nt)+$(k_nt)")

        H = Dict(t => normalize(PhyloHD.encodemulti([normalize(H_ssu[t]), normalize(H_lsu[t])], [:ssu, :lsu])) for t in lut)
        PhyloHD.savenw("../data/processed/nws/panribosomal.db=ssu+lsu_set=first+first_vsa=mapt_d=$(D)_encoder=kmer_k=$(k_nt)+$(k_nt)_tree=NJ.nw", reconstruct(H))
        next!(pbar; desc = "SSU+LSU $(D)-element MAP-T k=$(k_nt)+$(k_nt)")

        H = Dict(t => PhyloHD.encodemulti([PhyloHD.to_bipolar(H_ssu[t]), PhyloHD.to_bipolar(H_lsu[t])], [:ssu, :lsu]) for t in lut)
        PhyloHD.savenw("../data/processed/nws/panribosomal.db=ssu+lsu_set=first+first_vsa=mapb_d=$(D)_encoder=kmer_k=$(k_nt)+$(k_nt)_tree=NJ.nw", reconstruct(H))
        next!(pbar; desc = "SSU+LSU $(D)-element MAP-B k=$(k_nt)+$(k_nt)")

        for k_aa in [3, 4, 5, 7, 9]
            # Load rProteins HVs
            fp_rps = "../data/processed/hvs/panribosomal.db=rps_set=all_vsa=TernaryHV{Int32}_d=$(D)_normalized=false_encoder=kmer_k=$(k_aa).jld2"
            H_rps = safeload(JLD2.load(fp_rps), TernaryHV{Int32})

            # Single source 3
            PhyloHD.savenw("../data/processed/nws/panribosomal.db=rps_set=all_vsa=mapi_d=$(D)_encoder=kmer_k=$(k_aa)_tree=NJ.nw", reconstruct(H_rps))
            next!(pbar; desc = "RPS $(D)-element MAP-I k=$(k_aa)")

            PhyloHD.savenw("../data/processed/nws/panribosomal.db=rps_set=all_vsa=mapt_d=$(D)_encoder=kmer_k=$(k_aa)_tree=NJ.nw", reconstruct(PhyloHD.normalize_all(H_rps)))
            next!(pbar; desc = "RPS $(D)-element MAP-T k=$(k_aa)")

            PhyloHD.savenw("../data/processed/nws/panribosomal.db=rps_set=all_vsa=mapb_d=$(D)_encoder=kmer_k=$(k_aa)_tree=NJ.nw", reconstruct(Dict(k => PhyloHD.to_bipolar(v) for (k, v) in H_rps)))
            next!(pbar; desc = "RPS $(D)-element MAP-B k=$(k_aa)")

            # Double source reconstructions
            for (Hrna, n) in zip([H_ssu, H_lsu], ["ssu", "lsu"])
                H = Dict(t => PhyloHD.encodemulti([Hrna[t], H_rps[t]], [Symbol(n), :rps]; normed = true) for t in lut)
                PhyloHD.savenw("../data/processed/nws/panribosomal.db=$(n)+rps_set=first+all_vsa=mapi_d=$(D)_encoder=kmer_k=$(k_nt)+$(k_aa)_tree=NJ.nw", reconstruct(H))
                next!(pbar; desc = "$(uppercase(n))+RPS $(D)-element MAP-I k=$(k_nt)*$(k_nt)")

                H = Dict(t => normalize(PhyloHD.encodemulti([normalize(Hrna[t]), normalize(H_rps[t])], [Symbol(n), :rps])) for t in lut)
                PhyloHD.savenw("../data/processed/nws/panribosomal.db=$(n)+rps_set=first+all_vsa=mapt_d=$(D)_encoder=kmer_k=$(k_nt)+$(k_aa)_tree=NJ.nw", reconstruct(H))
                next!(pbar; desc = "$(uppercase(n))+RPS $(D)-element MAP-T k=$(k_nt)+$(k_nt)")

                H = Dict(t => PhyloHD.encodemulti([PhyloHD.to_bipolar(Hrna[t]), PhyloHD.to_bipolar(H_rps[t])], [Symbol(n), :rps]) for t in lut)
                PhyloHD.savenw("../data/processed/nws/panribosomal.db=$(n)+rps_set=first+all_vsa=mapb_d=$(D)_encoder=kmer_k=$(k_nt)+$(k_aa)_tree=NJ.nw", reconstruct(H))
                next!(pbar; desc = "$(uppercase(n))+LSU $(D)-element MAP-B k=$(k_nt)+$(k_nt)")
            end

            # Triple source reconstructions
            # MAP-I
            H = Dict(t => PhyloHD.encoderibosome(H_ssu[t], H_lsu[t], H_rps[t]; normed = true) for t in lut)
            PhyloHD.savenw("../data/processed/nws/panribosomal.db=ssu+lsu+rps_set=first+first+all_vsa=mapi_d=$(D)_encoder=kmer_k=$(k_nt)+$(k_nt)+$(k_aa)_tree=NJ.nw", reconstruct(H))
            next!(pbar; desc = "Ribosome $(D)-element MAP-I k=$(k_nt)+$(k_nt)+$(k_aa)")

            # MAP-T via normalization, i.e. applying the sign function over the MAP-I hypervectors
            H = Dict(t => normalize(PhyloHD.encoderibosome(normalize.([H_ssu[t], H_lsu[t], H_rps[t]])...)) for t in lut)
            PhyloHD.savenw("../data/processed/nws/panribosomal.db=ssu+lsu+rps_set=first+first+all_vsa=mapt_d=$(D)_encoder=kmer_k=$(k_nt)+$(k_nt)+$(k_aa)_tree=NJ.nw", reconstruct(H))
            next!(pbar; desc = "Ribosome $(D)-element MAP-T k=$(k_nt)+$(k_nt)+$(k_aa)")

            # Convert to MAP-B and save
            # MAP-B via thresholding, i.e. assigning true to all values greater than 0
            H = Dict(t => PhyloHD.encoderibosome(PhyloHD.to_bipolar.([H_ssu[t], H_lsu[t], H_rps[t]])...) for t in lut)
            PhyloHD.savenw("../data/processed/nws/panribosomal.db=ssu+lsu+rps_set=first+first+all_vsa=mapb_d=$(D)_encoder=kmer_k=$(k_nt)+$(k_nt)+$(k_aa)_tree=NJ.nw", reconstruct(H))
            next!(pbar; desc = "Ribosome $(D)-element MAP-B k=$(k_nt)+$(k_nt)+$(k_aa)")
        end
    end
end

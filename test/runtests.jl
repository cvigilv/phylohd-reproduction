using Test

const PhyloHD = include(joinpath(@__DIR__, "..", "src", "PhyloHD.jl"))

const PhyloTrees = include(joinpath(@__DIR__, "..", "src", "PhyloTrees.jl"))

using NewickTree: readnw, getleaves, name, nwstr, children, getroot
import FASTX
using HyperdimensionalComputing: BinaryHV, TernaryHV, bundle, shift
using LinearAlgebra: norm, normalize
using Random: bitrand, MersenneTwister

@testset "PhyloTrees" begin
    labelsof(tree, taxa) = Dict(l => taxa[name(l)] for l in getleaves(tree))
    twogroups = Dict("A" => "G1", "B" => "G1", "C" => "G2", "D" => "G2")

    @testset "clade_monophyly is unrooted" begin
        # {A,B} is one side of an edge, but the stored root separates them, so a
        # rooted subtree test would miss it.
        tree = readnw("((A:1,(C:1,D:1):1):1,B:1);")
        labels = labelsof(tree, twogroups)
        @test PhyloTrees.clade_monophyly(tree, labels) == 1.0
        @test PhyloTrees.clade_monophyly(tree, labels; weighted = false) == 1.0

        # Interleaving the groups leaves neither as a clade under any rooting.
        interleaved = readnw("((A:1,C:1):1,(B:1,D:1):1);")
        @test PhyloTrees.clade_monophyly(interleaved, labelsof(interleaved, twogroups)) == 0.0
    end

    @testset "clade_monophyly weighting" begin
        taxa = Dict(
            "A" => "big", "B" => "big", "C" => "big", "D" => "big",
            "E" => "solo", "F" => "pair", "G" => "pair", "H" => "far"
        )
        # "pair" is broken: F sits with the big clade and G with E.
        tree = readnw("(((A:1,B:1,C:1,D:1):1,F:1):1,(E:1,G:1):1,H:1);")
        labels = labelsof(tree, taxa)
        # Leaf-weighted: 4 + 1 + 0 + 1 recovered out of 8 leaves.
        @test PhyloTrees.clade_monophyly(tree, labels) == 0.75
        # Unweighted: 3 of 4 groups, two of them single-leaf.
        @test PhyloTrees.clade_monophyly(tree, labels; weighted = false) == 0.75
    end


    @testset "clade_fmeasure" begin
        # An exact clade scores 1 whichever side of the root it falls on.
        tree = readnw("((A:1,(C:1,D:1):1):1,B:1);")
        labels = labelsof(tree, twogroups)
        @test PhyloTrees.clade_fmeasure(tree, labels) == 1.0

        # X sits inside the ABC group and D outside it, so neither group is a clade.
        tree = readnw("(((A:1,B:1,C:1,X:1):1,D:1):1,(E:1,F:1):1);")
        taxa = Dict(
            "A" => "g", "B" => "g", "C" => "g", "D" => "g",
            "X" => "other", "E" => "other", "F" => "other"
        )
        labels = labelsof(tree, taxa)
        @test PhyloTrees.clade_monophyly(tree, labels) == 0.0

        # Best match for "g" (size 4) is {A,B,C,X,D}: 2*4/(5+4). For "other" (size 3) it
        # is {E,F}: 2*2/(2+3). Exact monophyly scores both zero; the F-measure does not.
        @test PhyloTrees.clade_fmeasure(tree, labels; weighted = false) ≈ (8 / 9 + 0.8) / 2
        @test PhyloTrees.clade_fmeasure(tree, labels) ≈ (4 * 8 / 9 + 3 * 0.8) / 7
        @test PhyloTrees.clade_fmeasure(tree, labels) > PhyloTrees.clade_monophyly(tree, labels)
    end


    @testset "clade_misplacement and clade_agreement" begin
        # Every group an exact clade: nothing to correct.
        tree = readnw("((A:1,(C:1,D:1):1):1,B:1);")
        labels = labelsof(tree, twogroups)
        @test PhyloTrees.clade_misplacement(tree, labels) == 0
        @test PhyloTrees.clade_agreement(tree, labels) == 1.0

        # One leaf of a four-member group sits outside it. Exact monophyly zeroes the group;
        # the charge is one correction for "g" and one for the group X belongs to.
        tree = readnw("(((A:1,B:1,C:1,X:1):1,D:1):1,(E:1,F:1):1);")
        taxa = Dict(
            "A" => "g", "B" => "g", "C" => "g", "D" => "g",
            "X" => "other", "E" => "other", "F" => "other"
        )
        labels = labelsof(tree, taxa)
        @test PhyloTrees.clade_monophyly(tree, labels) == 0.0
        @test PhyloTrees.clade_misplacement(tree, labels) == 2
        @test PhyloTrees.clade_agreement(tree, labels) == 1 - 2 / (7 - 2)

        # The charge tracks the number of misplaced leaves, not the size of the group hit.
        one = readnw("((A:1,B:1,C:1,D:1,E:1,X:1):1,(F:1,G:1):1);")
        two = readnw("((A:1,B:1,C:1,D:1,X:1,Y:1):1,(E:1,F:1):1);")
        big = Dict(
            "A" => "g", "B" => "g", "C" => "g", "D" => "g", "E" => "g",
            "X" => "h", "Y" => "h", "F" => "h", "G" => "h"
        )
        @test PhyloTrees.clade_misplacement(one, labelsof(one, big)) <
            PhyloTrees.clade_misplacement(two, labelsof(two, big))
    end

    @testset "clade_monophyly edge cases" begin
        tree = readnw("((A:1,B:1):1,(C:1,D:1):1);")
        @test PhyloTrees.clade_monophyly(tree, Dict()) == 0.0
        onegroup = Dict(l => "all" for l in getleaves(tree))
        @test PhyloTrees.clade_monophyly(tree, onegroup) == 1.0
        # Unlabeled leaves are excluded from both the groups and the normalization.
        partial = Dict(l => "G" for l in getleaves(tree) if name(l) in ("A", "B"))
        @test PhyloTrees.clade_monophyly(tree, partial) == 1.0
    end
end


@testset "PhyloHD" begin
    @testset "read_colorstrip" begin
        path = tempname()
        write(
            path,
            """
            DATASET_COLORSTRIP
            SEPARATOR SPACE
            DATASET_LABEL Class
            LEGEND_LABELS Myxococcia Candidatus_Entotheonellia
            COLOR #ffffff
            DATA
            48 #C721DD Myxococcia
            1429438 #BF5747 Candidatus Entotheonellia
            52 #FFFFFF -
            """
        )

        # Only the first two spaces delimit fields: the multi-word taxon survives whole.
        @test PhyloHD.read_colorstrip(path) ==
            ["48" => "Myxococcia", "1429438" => "Candidatus Entotheonellia", "52" => "-"]

        # Header lines above DATA never reach the caller, whatever their number, and an
        # unassigned organism is still part of the leaf set.
        @test PhyloHD.colorstrip_ids(path) == ["48", "1429438", "52"]

        # ...but is not a taxon, so it is absent from the ground-truth grouping.
        @test PhyloHD.colorstrip_taxa(path) ==
            Dict("48" => "Myxococcia", "1429438" => "Candidatus Entotheonellia")

        rm(path)
    end

    @testset "read_colorstrip rejects malformed input" begin
        noheader = tempname()
        write(noheader, "DATASET_COLORSTRIP\nSEPARATOR SPACE\n48 #C721DD Myxococcia\n")
        @test_throws "no DATA line" PhyloHD.read_colorstrip(noheader)
        rm(noheader)

        short = tempname()
        write(short, "DATA\n48 #C721DD\n")
        @test_throws "malformed colorstrip row" PhyloHD.read_colorstrip(short)
        rm(short)
    end

    @testset "select_record" begin
        # Mirrors the real defect in taxid 44745: a contaminant sequence filed under the
        # organism's own name, tagged Incertae Sedis, ahead of the organism's own record.
        path = tempname()
        write(
            path,
            """
            >MF683078.1.1525 Bacteria;Bacteroidota;NS11-12 marine group;Incertae Sedis;Haematococcus lacustris
            ACGT
            >KY364700.1.1789 Eukaryota;Archaeplastida;Chlorophyta;Haematococcus;Haematococcus lacustris
            TTTT
            """
        )
        @test String(FASTX.sequence(PhyloHD.select_record(path))) == "TTTT"
        rm(path)

        # A record with no marker is taken as-is, whatever its lineage looks like.
        barrnap = tempname()
        write(barrnap, ">GCF_019823105.1_16S OX=1017351\nGGGG\n")
        @test String(FASTX.sequence(PhyloHD.select_record(barrnap))) == "GGGG"
        rm(barrnap)

        # No usable record is an error, not a silently dropped organism.
        allbad = tempname()
        write(allbad, ">X Bacteria;Incertae Sedis;thing\nACGT\n")
        @test_throws "unresolved lineage" PhyloHD.select_record(allbad)
        rm(allbad)
    end

    @testset "order_by_research_depth" begin
        dir = mktempdir()
        # depth is the record count summed over an organism's marker files
        write(joinpath(dir, "a.ssu"), ">r1\nACGT\n>r2\nACGT\n")   # 2
        write(joinpath(dir, "a.rps"), ">p1\nMKV\n")                # 1  -> 3
        write(joinpath(dir, "b.ssu"), ">r1\nACGT\n")               # 1
        write(joinpath(dir, "b.rps"), ">p1\nMKV\n>p2\nMKV\n")     # 2  -> 3, ties with a
        write(joinpath(dir, "c.ssu"), ">r1\nACGT\n")               # 1
        write(joinpath(dir, "c.rps"), ">p1\nMKV\n>p2\nMKV\n>p3\nMKV\n")  # 3 -> 4
        files(id) = (joinpath(dir, "$(id).ssu"), joinpath(dir, "$(id).rps"))

        @test PhyloHD.count_records(joinpath(dir, "a.ssu")) == 2
        @test PhyloHD.research_depth(files("a")) == 3
        @test PhyloHD.research_depth(files("c")) == 4

        # Deepest first; "a" and "b" tie on depth and fall back to identifier order.
        @test PhyloHD.order_by_research_depth(["a", "b", "c"], files) == ["c", "a", "b"]

        # The order the identifiers arrive in must not survive into the result, or two
        # pipelines listing the same organisms differently would join them differently.
        for perm in (["b", "c", "a"], ["c", "b", "a"], ["a", "c", "b"])
            @test PhyloHD.order_by_research_depth(perm, files) == ["c", "a", "b"]
        end

        rm(dir; recursive = true)
    end

    @testset "build_basis is reproducible" begin
        # Codes standing for an even number of residues resolve a majority tie at random;
        # without deterministic seeding they differ between two identical calls.
        even = ['K', 'M', 'N', 'R', 'S', 'W', 'Y']
        b1 = PhyloHD.nucleotide_basis(512)
        b2 = PhyloHD.nucleotide_basis(512)
        @test all(b1[c].v == b2[c].v for c in keys(PhyloHD.ONEHOT_NT))
        @test all(haskey(b1, c) for c in even)

        # ...and the basis is a function of alphabet and dimensionality only, so drawing
        # other hypervectors in between does not move it.
        BinaryHV(; D = 512)
        bundle([BinaryHV(; D = 512) for _ in 1:2])
        @test all(PhyloHD.nucleotide_basis(512)[c].v == b1[c].v for c in keys(PhyloHD.ONEHOT_NT))

        # Different alphabets and dimensionalities are separate draws.
        @test length(first(values(PhyloHD.aminoacid_basis(256)))) == 256
        @test PhyloHD.aminoacid_basis(512)['A'].v != b1['A'].v
    end

    @testset "one-hot alphabet tables" begin
        @test PhyloHD.ONEHOT_NT['N'] == [1 1 1 1]
        @test sum(PhyloHD.ONEHOT_AA['*']) == 0
        @test sum(PhyloHD.ONEHOT_AA['X']) == length(PhyloHD.AA_ORDER)
        # Degenerate codes are the sum of the residues they stand for.
        @test PhyloHD.ONEHOT_AA['B'] == PhyloHD.ONEHOT_AA['N'] + PhyloHD.ONEHOT_AA['D']
        @test PhyloHD.ONEHOT_AA['Z'] == PhyloHD.ONEHOT_AA['Q'] + PhyloHD.ONEHOT_AA['E']
        @test PhyloHD.ONEHOT_AA['J'] == PhyloHD.ONEHOT_AA['I'] + PhyloHD.ONEHOT_AA['L']
    end

    @testset "taxonomy_is_clear" begin
        @test PhyloHD.taxonomy_is_clear("Eukaryota;Archaeplastida;Chlorophyta")
        @test !PhyloHD.taxonomy_is_clear("Bacteria;Bacteroidota;Incertae Sedis;x")
        @test !PhyloHD.taxonomy_is_clear("Bacteria;incertae sedis;x")
    end

    @testset "module surface" begin
        @test PhyloHD isa Module
        for name in names(PhyloHD)
            @test isdefined(PhyloHD, name)
        end
    end

    @testset "gpu_available" begin
        # Answers on any host, including one with no Metal device.
        @test PhyloHD.gpu_available() isa Bool
    end

    @testset "encode_kmers" begin
        D = 64
        basis = PhyloHD.nucleotide_basis(D)
        seq = "ACGTACGTAC"
        k = 3
        H = PhyloHD.encode_kmers(seq, basis, k)
        @test size(H) == (D, 1)
        @test eltype(H) == Int32

        # Brute-force reference: each k-mer binds shift(basis[c], i-1) for its i-th
        # character (matching `bindsequence`), summed and majority-centred.
        N = length(seq) - k + 1
        acc = zeros(Int, D)
        for t in 1:N
            v = falses(D)
            for (i, c) in enumerate(seq[t:(t + k - 1)])
                v .⊻= shift(basis[c], i - 1).v
            end
            acc .+= v
        end
        @test vec(H) == acc .- (N ÷ 2)

        # Replicate 0 (observed, all weights 1) reproduces the no-bootstrap encoding.
        Hb = PhyloHD.encode_kmers(seq, basis, k; reps = 0:3, seedbase = UInt(7))
        @test size(Hb) == (D, 4)
        @test Hb[:, 1] == vec(H)
    end

    @testset "bootstrap_weights" begin
        N = 8
        # Replicate 0 is the observed data: every position weighted once.
        @test PhyloHD.bootstrap_weights(N, 0, UInt(1)) == ones(Float32, N)
        # A resampled replicate still draws N positions with replacement.
        w = PhyloHD.bootstrap_weights(N, 3, UInt(1))
        @test sum(w) == N
        # The same (r, seedbase) always resamples identically.
        @test PhyloHD.bootstrap_weights(N, 3, UInt(1)) == w
        @test PhyloHD.bootstrap_weights(N, 3, UInt(2)) != w
    end

    @testset "encode / encodefirst / encodeall" begin
        D = 32
        basis = PhyloHD.nucleotide_basis(D)
        seq = "ACGTACGT"
        h = PhyloHD.encode(seq, basis, 3)
        @test h isa TernaryHV{Int32}
        @test h.v == vec(PhyloHD.encode_kmers(seq, basis, 3))

        # A FASTX record encodes its own sequence.
        rec = FASTX.FASTARecord("id", seq)
        @test PhyloHD.encode(rec, basis, 3).v == h.v

        path = tempname()
        write(path, ">r1 Bacteria;x\nACGTACGT\n")
        @test PhyloHD.encodefirst(path, basis, 3).v == h.v

        # `encodeall` concatenates every sequence line, header lines dropped.
        path2 = tempname()
        write(path2, ">r1\nACGT\n>r2\nACGT\n")
        @test PhyloHD.encodeall(path2, basis, 3).v == h.v
        rm(path); rm(path2)
    end

    @testset "tovsa and finalize_bundle" begin
        H = Int32[3 -1; -2 0; 5 2]
        @test PhyloHD.tovsa(H, Val(:mapi)) == Float32.(H)
        @test PhyloHD.tovsa(H, Val(:mapt)) == Float32[1 -1; -1 0; 1 1]
        @test PhyloHD.tovsa(H, Val(:bsc)) == Float32[1 -1; -1 -1; 1 1]

        @test PhyloHD.finalize_bundle(Float32.(H), Val(:mapi), UInt(1), [0, 1]) == Float32.(H)
        @test PhyloHD.finalize_bundle(Float32.(H), Val(:mapt), UInt(1), [0, 1]) ==
            clamp.(Float32.(H), -1, 1)

        # BSC breaks a zero tie with a reproducible coin flip, seeded from (seedbase, r).
        S = Float32[1 0; -1 0; 0.5 -0.5]
        B1 = PhyloHD.finalize_bundle(S, Val(:bsc), UInt(9), [0, 1])
        B2 = PhyloHD.finalize_bundle(S, Val(:bsc), UInt(9), [0, 1])
        @test B1 == B2
        @test B1[1, 1] == 1.0f0 && B1[2, 1] == 0.0f0    # non-tied entries unaffected
        @test B1[3, 1] == 1.0f0 && B1[3, 2] == 0.0f0
    end

    @testset "role_vec and build_roles" begin
        D = 32
        @test PhyloHD.role_vec(:ssu, D) == Float32.(TernaryHV{Int32}(:ssu; D = D).v)
        roles = PhyloHD.build_roles(D, (:ssu, :lsu))
        @test Set(keys(roles)) == Set((:ssu, :lsu))
        @test roles[:ssu] == PhyloHD.role_vec(:ssu, D)
    end

    @testset "encode_organism" begin
        D = 32
        B_nt = PhyloHD.nucleotide_basis(D)
        B_aa = PhyloHD.aminoacid_basis(D)
        roles = PhyloHD.build_roles(D, (:ssu, :lsu, :rps))
        scheme = [(nothing, 3, 3, 2)]
        S = PhyloHD.encode_organism(
            "org", "ACGTACGTACGT", "TTTTGGGGCCCC", "MKVLAQ",
            B_nt, B_aa, scheme, roles, :mapi, D, 0:2; seed = 42,
        )
        @test size(S) == (D, 3)
        # The same seed and id reproduce the same replicates.
        S2 = PhyloHD.encode_organism(
            "org", "ACGTACGTACGT", "TTTTGGGGCCCC", "MKVLAQ",
            B_nt, B_aa, scheme, roles, :mapi, D, 0:2; seed = 42,
        )
        @test S == S2

        # The three-sequence form is the SSU/LSU/rProtein marker list.
        markers = [(:ssu, "ACGTACGTACGT", B_nt), (:lsu, "TTTTGGGGCCCC", B_nt), (:rps, "MKVLAQ", B_aa)]
        @test PhyloHD.encode_organism("org", markers, scheme, roles, :mapi, D, 0:2; seed = 42) == S

        # A marker's replicates are seeded from its own role, so a marker contributes the
        # same columns whichever set it is bundled with — MAP-I bundling then adds up.
        Sssu = PhyloHD.encode_organism(
            "org", markers[1:1], [(nothing, 3)], roles, :mapi, D, 0:2; seed = 42,
        )
        Srest = PhyloHD.encode_organism(
            "org", markers[2:3], [(nothing, 3, 2)], roles, :mapi, D, 0:2; seed = 42,
        )
        @test Sssu .+ Srest == S

        # Match 3p's normalized MAP-I arithmetic exactly: normalize each Int32
        # replicate in Float64, role-bind and sum in Float64, then convert the completed
        # bundle to Float32 for gpu_similarity.
        Snormed = PhyloHD.encode_organism(
            "org", markers, scheme, roles, :mapi, D, 0:2; seed = 42, normed = true,
        )
        expected = zeros(Float64, size(Snormed))
        for ((role, seq, basis), k) in zip(markers, (3, 3, 2))
            component = PhyloHD.encode_kmers(
                seq, basis, k; reps = 0:2, seedbase = hash((42, "org", role)),
            )
            for (j, h) in enumerate(eachcol(component))
                @views expected[:, j] .+= (h ./ norm(h)) .* roles[role]
            end
        end
        @test Snormed == Float32.(expected)
        @test_throws ArgumentError PhyloHD.encode_organism(
            "org", markers, scheme, roles, :mapt, D, 0:2; seed = 42, normed = true,
        )

        @test_throws "2 k sizes for 1 markers" PhyloHD.encode_organism(
            "org", markers[1:1], [(nothing, 3, 3)], roles, :mapi, D, 0:2; seed = 42,
        )
    end

    @testset "encoderibosome and encodemulti agree" begin
        D = 16
        ssu = TernaryHV{Int32}(:x1; D = D)
        lsu = TernaryHV{Int32}(:x2; D = D)
        rp = TernaryHV{Int32}(:x3; D = D)
        @test PhyloHD.encoderibosome(ssu, lsu, rp).v ==
            PhyloHD.encodemulti([ssu, lsu, rp], [:ssu, :lsu, :rps]).v
    end

    @testset "normalize_all" begin
        D = 16
        dhv = Dict("a" => TernaryHV{Int32}([2, -3, 0, 5]), "b" => TernaryHV{Int32}([1, -1, 1, -1]))
        n = PhyloHD.normalize_all(dhv)
        @test n["a"].v == clamp.(dhv["a"].v, -1, 1)
        @test n["b"].v == dhv["b"].v
    end

    @testset "to_binary" begin
        h = TernaryHV{Int32}([1, -1, 0, 2, -3])
        @test PhyloHD.to_binary(h).v == Bool[1, 0, 0, 1, 0]
    end

    @testset "distance_transform" begin
        S = [0.9 0.1; 0.1 0.9]
        Dm = PhyloHD.distance_transform(S)
        # The shift clears the matrix minimum to -log(1) = 0, up to float roundoff — not
        # exactly `>= 0`. Entries at the minimum similarity (here, the diagonal) can come
        # out a shade negative; two *distinct* leaves landing there too (an off-diagonal
        # entry tying the minimum-shifted value) would give neighbor joining a negative
        # distance between them, which it does not handle. Harmless for the diagonal and
        # for near-duplicate real sequences, whose similarity is high but not exactly
        # tied with another pair's.
        @test all(Dm .> -1.0e-9)
        @test Dm[1, 2] > Dm[1, 1]                # lower similarity -> larger distance
        @test Dm == Dm'                          # symmetric input stays symmetric
    end

    @testset "unroot" begin
        # Both children of the root are internal; the first collapses into a trifurcation
        # and its branch length is absorbed into its own children's.
        nw = "((A:1,B:1):1,(C:1,D:1):1);"
        unrooted = PhyloHD.unroot(nw)
        tree = readnw(unrooted)
        @test length(getleaves(tree)) == 4
        @test length(children(getroot(tree))) == 3

        # A tree already at the root with one leaf child is left unchanged.
        trifurcation = "(A:1,B:1,C:1);"
        @test PhyloHD.unroot(trifurcation) == nwstr(readnw(trifurcation))
    end

    @testset "savenw" begin
        path = tempname()
        PhyloHD.savenw(path, "(A:1,B:1);")
        @test filesize(path) > 0
        @test read(path, String) == "(A:1,B:1);"
        rm(path)
    end

    @testset "neighbor_joining_tree" begin
        if PhyloHD.gpu_available()
            D = 64
            labels = ["A", "B", "C", "D"]
            # B is a close-but-not-exact copy of A (a few flipped bits); using an exact
            # duplicate would tie A–B's distance at the transform's minimum alongside the
            # diagonal, which neighbor joining does not handle (see distance_transform).
            rng = MersenneTwister(1)
            a = bitrand(rng, D)
            b = copy(a); b[1:6] .= .!b[1:6]
            c = bitrand(rng, D)
            d = bitrand(rng, D)
            hvs = BinaryHV.([a, b, c, d])
            nw = PhyloHD.neighbor_joining_tree(hvs, labels)
            tree = readnw(nw)
            @test Set(name.(getleaves(tree))) == Set(labels)
            # A and B are near-identical, so NJ must resolve them as a pair.
            @test any(
                n -> Set(name.(getleaves(n))) == Set(["A", "B"]),
                PhyloTrees.getpartitions(tree),
            )
        end
    end

    @testset "gpu_similarity" begin
        if PhyloHD.gpu_available()
            D = 16
            hvs = [TernaryHV{Int32}(:a; D = D), TernaryHV{Int32}(:a; D = D), TernaryHV{Int32}(:b; D = D)]
            S = PhyloHD.gpu_similarity(hvs)
            @test S[1, 2] ≈ 1.0
            @test S == S'

            b1 = BinaryHV(bitrand(D))
            b3 = BinaryHV(bitrand(D))
            Sb = PhyloHD.gpu_similarity([b1, b1, b3])
            @test Sb[1, 2] ≈ 1.0
            @test 0 <= Sb[1, 3] <= 1
        end
    end

    @testset "ksig and rep_batches" begin
        @test PhyloHD.ksig([(nothing, 7, 7, 3)]) == "7+7+3"
        @test PhyloHD.ksig([(:short, 7, 7, 3), (:long, 21, 21, 9)]) == "7+7+3+21+21+9"

        @test PhyloHD.rep_batches(100, 20) ==
            [0:20, 21:40, 41:60, 61:80, 81:100]
        @test PhyloHD.rep_batches(5, 20) == [0:5]
        @test_throws "batch must be" PhyloHD.rep_batches(10, 0)
    end
end

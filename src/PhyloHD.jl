"""
    PhyloHD

Hyperdimensional encoding of ribosomal sequences and phylogenetic reconstruction from
the resulting hypervectors.

The module is loaded by `include`, which returns it, so callers bind it to a name:

    const PhyloHD = include("src/PhyloHD.jl")

Exports document the public surface; they are not brought into scope by this form.
"""
module PhyloHD

using FASTX
using HyperdimensionalComputing
using LinearAlgebra
using Metal
using NeighborJoining
using NewickTree
using Random

export gpu_available, read_colorstrip, colorstrip_ids, colorstrip_taxa,
    taxonomy_is_clear, select_record,
    count_records, research_depth, order_by_research_depth,
    onehot2hv, build_basis, nucleotide_basis, aminoacid_basis,
    bootstrap_weights, encode_kmers, encode, encodefirst, encodeall,
    tovsa, finalize_bundle, role_vec, build_roles, encode_organism,
    encoderibosome, encodemulti, normalize_all, to_bipolar,
    gpu_similarity, distance_transform, neighbor_joining_tree, unroot, savenw,
    ksig, rep_batches

const UNASSIGNED_TAXON = "-"

"""
    read_colorstrip(path) -> Vector{Pair{String, String}}

Organism identifier and taxon assignment of every row of an iTOL `DATASET_COLORSTRIP`
file, in file order.

Rows follow `ID COLOR TAXON` under `SEPARATOR SPACE`. Taxon names routinely contain
spaces (`Candidatus Entotheonellia`), so only the first two spaces delimit fields;
splitting on every space silently truncates such names to their first word and merges
unrelated taxa. Rows carrying the unassigned marker `$UNASSIGNED_TAXON` are returned as
they appear — see [`colorstrip_taxa`](@ref) for the filtered view.

Throws if the file has no `DATA` line or a row has fewer than three fields.
"""
function read_colorstrip(path::AbstractString)
    lines = readlines(path)
    start = findfirst(==("DATA"), lines)
    isnothing(start) && throw(ArgumentError("no DATA line in colorstrip file $path"))
    return map(@view lines[(start + 1):end]) do line
        fields = split(line, ' '; limit = 3)
        length(fields) == 3 ||
            throw(ArgumentError("malformed colorstrip row in $path: $(repr(line))"))
        return String(fields[1]) => String(fields[3])
    end
end

"""
    colorstrip_ids(path) -> Vector{String}

Organism identifiers of an iTOL colorstrip file, in file order, including organisms
with no assignment at that rank. This is the leaf set the reconstructions are built on,
so the order is the row order of every similarity and distance matrix derived from it.
"""
colorstrip_ids(path::AbstractString) = first.(read_colorstrip(path))

"""
    colorstrip_taxa(path) -> Dict{String, String}

Map from organism identifier to taxon for an iTOL colorstrip file, used as the
ground-truth grouping when scoring a reconstruction.

Organisms marked `$UNASSIGNED_TAXON` are omitted rather than grouped: the marker records
the absence of an assignment at that rank, and treating it as a taxon would score a set
of unrelated organisms as though they formed a clade.
"""
function colorstrip_taxa(path::AbstractString)
    return Dict(
        id => taxon
            for (id, taxon) in read_colorstrip(path)
            if taxon != UNASSIGNED_TAXON
    )
end

"""
    count_records(path) -> Int

Number of FASTA records in `path`.
"""
count_records(path::AbstractString) = count(startswith('>'), eachline(path))

"""
    research_depth(paths) -> Int

How many database records an organism is represented by, summed over its marker files.

This stands in for how well studied an organism is: a well characterized organism has more
deposited rRNA and ribosomal-protein sequences than a draft assembly does.
"""
research_depth(paths) = sum(count_records, paths)

"""
    order_by_research_depth(ids, markerfiles) -> Vector{String}

`ids` sorted by decreasing [`research_depth`](@ref), ties broken by identifier.
`markerfiles(id)` returns the marker files belonging to one organism.

Neighbor joining resolves ties in its selection criterion by the order it receives
organisms in, so presenting the same organisms in a different order can yield a different
topology. Every reconstruction must therefore fix that order the same way, and it must
depend only on the data: the result here is a function of the set of identifiers and the
files behind them, never of the order `ids` arrives in.
"""
function order_by_research_depth(ids, markerfiles)
    depth = Dict(id => research_depth(markerfiles(id)) for id in ids)
    return sort(collect(ids); by = id -> (-depth[id], id))
end

const BASIS_SEED = 42

"""
IUPAC nucleotide codes as one-hot rows over `[A C G T]`. A degenerate code sets one bit
per base it stands for.
"""
const ONEHOT_NT = Dict(
    'A' => [1 0 0 0], 'C' => [0 1 0 0], 'G' => [0 0 1 0], 'T' => [0 0 0 1],
    'U' => [0 0 0 1], 'W' => [1 0 0 1], 'S' => [0 1 1 0], 'M' => [1 1 0 0],
    'K' => [0 0 1 1], 'R' => [1 0 1 0], 'Y' => [0 1 0 1], 'B' => [0 1 1 1],
    'D' => [1 0 1 1], 'H' => [1 1 0 1], 'V' => [1 1 1 0], 'N' => [1 1 1 1]
)

"The 20 canonical amino acids followed by pyrrolysine and selenocysteine."
const AA_ORDER = (
    'A', 'R', 'N', 'D', 'C', 'Q', 'E', 'G', 'H', 'I', 'L', 'K', 'M', 'F',
    'P', 'S', 'T', 'W', 'Y', 'V', 'O', 'U',
)

"""
Amino-acid codes as one-hot rows over [`AA_ORDER`](@ref). A stop codon carries no residue
and so sets no bit; `B`, `Z` and `J` set the residues they stand for; `X` stands for any.
"""
const ONEHOT_AA = let d = Dict{Char, Matrix{Int}}()
    n = length(AA_ORDER)
    for (i, c) in enumerate(AA_ORDER)
        d[c] = reshape(Int.(collect(1:n) .== i), 1, n)
    end
    d['*'] = zeros(Int, 1, n)
    for (c, members) in ('B' => ('N', 'D'), 'Z' => ('Q', 'E'), 'J' => ('I', 'L'))
        d[c] = reduce(+, d[m] for m in members)
    end
    d['X'] = ones(Int, 1, n)
    d
end

"""
    onehot2hv(row, T, D) -> T

One hypervector per set bit of a one-hot `row`, superposed. A code standing for several
residues therefore lands between the hypervectors of those residues.
"""
function onehot2hv(row::AbstractMatrix, ::Type{T}, D::Integer) where {T <: AbstractHV}
    sum(row) == 0 && return T(; seed = UInt(0), D = D)
    return bundle([T(; seed = hash(nothing, hash(i)), D = D) for i in findall(isone, vec(row))])
end

"""
    build_basis(onehot, role, D; seed = BASIS_SEED) -> Dict{Char, BinaryHV}

Character basis for one alphabet, binding the alphabet `role` into every letter so that
markers read over different alphabets occupy different subspaces.

`bundle` resolves majority ties at random, so a code standing for an *even* number of
residues draws a different hypervector on every call. The RNG is therefore reseeded here
from `seed`, `role` and `D` alone: the basis is a function of the alphabet and the
dimensionality, identical in every pipeline and on every run, rather than of how many
hypervectors happened to be drawn beforehand.
"""
function build_basis(onehot::AbstractDict, role::Symbol, D::Integer; seed = BASIS_SEED)
    Random.seed!(hash((seed, role, D)))
    r = BinaryHV(role; D = D)
    return Dict(c => bind(r, onehot2hv(row, BinaryHV, D)) for (c, row) in onehot)
end

"""
    nucleotide_basis(D) -> Dict{Char, BinaryHV}
    aminoacid_basis(D) -> Dict{Char, BinaryHV}

The two character bases the encoder reads sequences with.
"""
nucleotide_basis(D::Integer) = build_basis(ONEHOT_NT, :nt, D)
aminoacid_basis(D::Integer) = build_basis(ONEHOT_AA, :aa, D)

"""
    taxonomy_is_clear(description) -> Bool

Whether a SILVA record's description places it in a resolved lineage.

`Incertae Sedis` marks a rank SILVA could not resolve. In this dataset such records are
also where the misannotations sit — a per-organism file can hold a contaminant sequence
under the organism's name, and that record is the one carrying the marker.
"""
taxonomy_is_clear(description::AbstractString) = !occursin(r"[Ii]ncertae [Ss]edis", description)

"""
    select_record(path) -> FASTX.FASTA.Record

The record representing an organism in a per-organism marker FASTA: the first whose
description satisfies [`taxonomy_is_clear`](@ref).

Files hold one record per database hit, ordered as the database returned them, and the
first hit is not always the organism's own sequence. Every consumer of these files must
select identically or the trees they produce are not comparable.

Throws if no record qualifies, rather than returning a placeholder that would silently
drop the organism.
"""
function select_record(path::AbstractString)
    reader = FASTAReader(open(path))
    try
        for record in reader
            taxonomy_is_clear(description(record)) && return record
        end
    finally
        close(reader)
    end
    throw(ArgumentError("every record in $path has an unresolved lineage"))
end

"""
    gpu_available() -> Bool

Whether Metal-backed linear algebra can run on this machine.

Returns `false` both when no Metal device is present and when the Metal runtime fails
to initialize, so callers can select a CPU path instead of handling an exception.
"""
function gpu_available()
    return try
        Metal.functional()
    catch
        false
    end
end

"""
    bootstrap_weights(N, r, seedbase) -> Vector{Float32}

Resample weights for one bootstrap replicate over `N` k-mer positions. Replicate `0` is
the observed data (every weight 1); replicate `r > 0` draws `N` positions with
replacement, seeded from `(seedbase, r)` so a replicate resamples identically no matter
which pass encodes it.
"""
function bootstrap_weights(N::Integer, r::Integer, seedbase::UInt)
    r == 0 && return ones(Float32, N)
    w = zeros(Float32, N)
    rng = Random.MersenneTwister(hash((seedbase, r)))
    for _ in 1:N
        w[rand(rng, 1:N)] += 1.0f0
    end
    return w
end

"""
    encode_kmers(seq, basis, k; reps = 0:0, seedbase = UInt(0), block = 256) -> Matrix{Int32}

Rolling k-mer hypervector encoder: one D-length column per entry of `reps`, majority-
centred k-mer counts over a sliding window of `k` characters of `seq`, each bound through
`basis`.

`reps` lists replicate indices, where `0` is the observed sequence and any other value
resamples k-mer positions with replacement (see [`bootstrap_weights`](@ref)). The window
advances by unbinding the character leaving it and binding the one entering it, so the
D-length working vector for k-mer `t` is derived from k-mer `t-1` in `O(D)` rather than
recomputed in `O(kD)`; every column of a `block`-wide tile of k-mers is then produced by
one matrix multiplication against the resample-weight matrix, keeping memory `O(D ·
block)` rather than `O(D · N)`.
"""
function encode_kmers(
        seq::AbstractString, basis::AbstractDict{Char, <:AbstractHV}, k::Integer;
        reps::AbstractVector{<:Integer} = 0:0, seedbase::UInt = UInt(0), block::Integer = 256,
    )
    D = length(first(values(basis)))
    N = length(seq) - k + 1
    n = length(reps)
    M = Matrix{Float32}(undef, N, n)
    for (j, r) in enumerate(reps)
        M[:, j] .= bootstrap_weights(N, r, seedbase)
    end

    bshift = Dict(c => shift(v, k - 1) for (c, v) in basis)
    R = zeros(Float32, D, n)
    Vblk = Matrix{Float32}(undef, D, min(block, N))
    cur = copy(bindsequence([basis[c] for c in seq[begin:k]]).v)
    scratch = similar(cur)
    t = 1
    while t <= N
        bs = min(block, N - t + 1)
        for c in 1:bs
            tg = t + c - 1
            if tg > 1
                cur .⊻= basis[seq[tg - 1]].v                       # unbind char leaving the window
                circshift!(scratch, cur, -1)
                cur, scratch = scratch, cur                        # slide (reused buffer)
                cur .⊻= bshift[seq[tg + k - 1]].v                  # bind char entering the window
            end
            Vblk[:, c] .= cur
        end
        @views mul!(R, Vblk[:, 1:bs], M[t:(t + bs - 1), :], 1.0f0, 1.0f0)   # R += tile · M_tile
        t += bs
    end
    W = vec(sum(M; dims = 1))
    return Int32.(R .- (W' .÷ 2))                                  # majority-centre
end

"""
    encode(seq, basis, k, T = TernaryHV{Int32}) where {T <: AbstractHV} -> T
    encode(record::FASTX.FASTARecord, args...) -> T

The single observed hypervector for a sequence: [`encode_kmers`](@ref) with one column,
wrapped as `T`.
"""
function encode(
        seq::AbstractString, basis::AbstractDict{Char, <:AbstractHV}, k::Integer,
        ::Type{T} = TernaryHV{Int32},
    ) where {T <: AbstractHV}
    return T(vec(encode_kmers(seq, basis, k)))
end
encode(record::FASTX.FASTARecord, args...) = encode(String(FASTX.sequence(record)), args...)

"""
    encodefirst(path, basis, k, T = TernaryHV{Int32}) -> T

Hypervector for the record [`select_record`](@ref) selects from a per-organism marker
FASTA.
"""
encodefirst(path::AbstractString, args...) = encode(select_record(path), args...)

"""
    encodeall(path, basis, k, T = TernaryHV{Int32}) -> T

Hypervector for every sequence in `path` concatenated into one, used for ribosomal-protein
files that hold one record per paralog rather than one record per organism.
"""
function encodeall(path::AbstractString, args...)
    catseq = join(filter(!startswith('>'), readlines(path)))
    return encode(catseq, args...)
end

"""
    tovsa(H, ::Val{:mapi}) -> Matrix{Float32}
    tovsa(H, ::Val{:mapt}) -> Matrix{Float32}
    tovsa(H, ::Val{:bsc}) -> Matrix{Float32}

Map a k-mer count matrix into the element domain of a vector-symbolic architecture:
`:mapi` keeps the raw counts, `:mapt` takes the ternary sign, `:bsc` thresholds at zero.
BSC is carried as ±1 rather than `{0,1}` so that binding stays plain multiplication and
bundling stays the sign of a sum.
"""
tovsa(H::AbstractMatrix, ::Val{:mapi}) = Float32.(H)
tovsa(H::AbstractMatrix, ::Val{:mapt}) = Float32.(clamp.(H, -1, 1))
tovsa(H::AbstractMatrix, ::Val{:bsc}) = ifelse.(H .> 0, 1.0f0, -1.0f0)

"""
    finalize_bundle(S, vsa, seedbase, reps) -> Matrix{Float32}

Bring a bundled superposition back into its VSA's element domain: `:mapi` accumulates
without normalization, `:mapt` re-applies the ternary sign, `:bsc` takes the majority and
returns `{0,1}` so the Jaccard branch of [`gpu_similarity`](@ref) applies.

The BSC majority ties whenever an even number of components is bundled. Each column
breaks its ties from an RNG keyed by `seedbase` and that column's replicate index in
`reps`, so a replicate resolves identically no matter which pass encoded it.
"""
finalize_bundle(S::AbstractMatrix, ::Val{:mapi}, seedbase::UInt, reps) = S
finalize_bundle(S::AbstractMatrix, ::Val{:mapt}, seedbase::UInt, reps) = clamp.(S, -1.0f0, 1.0f0)
function finalize_bundle(S::AbstractMatrix, ::Val{:bsc}, seedbase::UInt, reps)
    B = S .> 0.0f0
    for (j, r) in enumerate(reps)
        ties = findall(iszero, view(S, :, j))
        isempty(ties) && continue
        rng = Random.MersenneTwister(hash((seedbase, r)))
        view(B, :, j)[ties] .= rand(rng, Bool, length(ties))
    end
    return Float32.(B)
end

"""
    role_vec(sym, D) -> Vector{Float32}

Molecule or k-mer-scale role as a deterministic ±1 vector, bound elementwise into a value
matrix. Drawn as `TernaryHV{Int32}`, so the same symbol yields the same role whether it is
consumed as a role vector here or as a hypervector via `TernaryHV{Int32}(sym; D)`
elsewhere.
"""
role_vec(sym::Symbol, D::Integer) = Float32.(TernaryHV{Int32}(sym; D = D).v)

"""
    build_roles(D, syms) -> Dict{Symbol, Vector{Float32}}

[`role_vec`](@ref) for every symbol in `syms`, keyed by symbol.
"""
build_roles(D::Integer, syms) = Dict(s => role_vec(s, D) for s in syms)

"""
    encode_organism(id, markers, scheme, roles, vsa, D, reps; seed, normed=false) -> Matrix{Float32}
    encode_organism(id, ssu, lsu, rps, B_nt, B_aa, scheme, roles, vsa, D, reps; seed, normed=false) -> Matrix{Float32}

Encode every (marker, k-mer scale) component of one organism, bind each into its marker
role — and, when the scheme names one, its scale role — then bundle the components into a
single `D × length(reps)` matrix in `vsa`'s element domain.

`markers` lists one `(role, sequence, basis)` triple per marker molecule; the
three-sequence form is the SSU/LSU/ribosomal-protein set under the roles `:ssu`, `:lsu`
and `:rps`. `scheme` lists `(scale_role_or_nothing, ks...)` tuples whose `ks` align with
`markers`; a scheme naming more than one entry superposes their scales in the same
subspace unless each names a distinct scale role.

With `normed=true`, each MAP-I component and replicate is divided by its Euclidean norm
in `Float64` before role binding and addition. The components are summed in `Float64` and
converted to `Float32` only after bundling, exactly matching the arithmetic seen by
[`gpu_similarity`](@ref) when `3p-reconstruct-panribosomal.jl` uses
[`encodemulti`](@ref).

Each marker draws its replicates from a seed of `(seed, id, role)`, so a marker resamples
identically whichever set of markers it is bundled with, and re-running the same
`(seed, id)` reproduces the same replicates.
"""
function encode_organism(
        id, markers, scheme, roles, vsa::Symbol, D::Integer, reps; seed,
        normed::Bool = false,
    )
    normed && vsa !== :mapi && throw(
        ArgumentError("normed=true implements the normalized MAP-I bundle only"),
    )
    V = Val(vsa)
    # The reconstruction sweep normalizes Int32 marker encodings and bundles them in
    # Float64; gpu_similarity then converts the completed matrix to Float32. Preserve
    # that operation order here so observed bootstrap encodings produce identical input.
    S = normed ? zeros(Float64, D, length(reps)) : zeros(Float32, D, length(reps))
    for (scale, ks...) in scheme
        length(ks) == length(markers) || throw(
            DimensionMismatch(
                "scheme entry names $(length(ks)) k sizes for $(length(markers)) markers"
            ),
        )
        σ = isnothing(scale) ? one(Float32) : roles[scale]
        for ((role, seq, basis), k) in zip(markers, ks)
            H = encode_kmers(seq, basis, k; reps, seedbase = hash((seed, id, role)))
            if normed
                for (j, h) in enumerate(eachcol(H))
                    @views S[:, j] .+= (h ./ norm(h)) .* roles[role] .* σ
                end
            else
                S .+= tovsa(H, V) .* roles[role] .* σ
            end
        end
    end
    S32 = normed ? Float32.(S) : S
    return finalize_bundle(S32, V, hash((seed, id, :tiebreak)), reps)
end

function encode_organism(
        id, ssu, lsu, rps, B_nt, B_aa, scheme, roles, vsa::Symbol, D::Integer, reps; seed,
        normed::Bool = false,
    )
    return encode_organism(
        id, ((:ssu, ssu, B_nt), (:lsu, lsu, B_nt), (:rps, rps, B_aa)),
        scheme, roles, vsa, D, reps; seed, normed,
    )
end


function encodemulti(H::Vector{Vector{Number}}, roles::AbstractVector{Symbol}; normed::Bool = false)
    D = length(first(H))
    if normed
        return only(sum([r .* (h ./ norm(h)) for (r, h) in zip([TernaryHV(s; D = D).v for s in roles], H)], dims = 1) ./ length(roles))
    else
        return only(sum([r .* h for (r, h) in zip([TernaryHV(s; D = D).v for s in roles], H)], dims = 1))
    end
end

"""
    encodemulti(H, roles) -> T

Bind each hypervector in `H` into its role symbol in `roles` and bundle the result — the
general form of [`encoderibosome`](@ref) for an arbitrary molecule subset.
"""
function encodemulti(H::AbstractVector{T}, roles::AbstractVector{Symbol}; normed::Bool = false) where {T <: AbstractHV}
    D = length(first(H))
    if normed
        return sum([r.v .* (h.v ./ norm(h.v)) for (r, h) in zip([T(s; D = D) for s in roles], H)], dims = 1) |> only
    else
        return hashtable([T(s; D = D) for s in roles], H)
    end
end

"""
    encoderibosome(ssu, lsu, rp) -> T

Bind SSU rRNA, LSU rRNA and ribosomal-proteins hypervectors each into their own molecule
role (`:ssu`, `:lsu`, `:rps`) and bundle the three, so SSU and LSU — which share the `:nt`
character basis — stay in distinct subspaces.
"""
function encoderibosome(ssu::T, lsu::T, rp::T; normed::Bool = false) where {T <: AbstractHV}
    return encodemulti([ssu, lsu, rp], [:ssu, :lsu, :rps]; normed = normed)
end


"""
    normalize_all(hvs) -> Dict

`normalize` applied to every value of a `Dict` of hypervectors — e.g. mapping MAP-I
encodings to MAP-T.
"""
normalize_all(hvs::AbstractDict) = Dict(k => LinearAlgebra.normalize(v) for (k, v) in hvs)

"""
    to_bipolar(hv::TernaryHV) -> BipolarHV

Threshold a MAP-I/MAP-T hypervector into its binary (BSC) form: positive entries set,
non-positive entries clear.
"""
to_bipolar(hv::TernaryHV) = BipolarHV([v > 0 ? 1 : -1 for v in hv.v])

"""
    gpu_similarity(M::AbstractMatrix) -> Matrix{Float64}
    gpu_similarity(hvs::AbstractVector{<:AbstractHV}) -> Matrix{Float64}

Pairwise similarity between the columns of `M` (one hypervector per column), computed on
the GPU.
"""
function gpu_similarity(M::AbstractMatrix)
    B = MtlMatrix(Float32.(M))
    G = collect(B' * B)
    s = sqrt.(max.(diag(G), eps(Float32)))
    return Float64.(clamp.(G ./ (s * s'), -1.0f0, 1.0f0))
end

function gpu_similarity(hvs::AbstractVector{<:AbstractHV})
    return gpu_similarity(reduce(hcat, getfield.(hvs, :v)))
end

"""
    distance_transform(S)

Apply the proposed distance transformation to similarity matrix `S`. Convert cosine similarity to
distance values going from 0 to infinity.

# Arguments
- `S::AbstractMatrix`: Similarity matrix
"""
function distance_transform(S)
    return -log.((S .- minimum(S)) ./ (maximum(S) - minimum(S)) .+ eps(eltype(S)))
end

"""
    unroot(tree::NewickTree.Node) -> NewickTree.Node
    unroot(nwk::AbstractString) -> String

Collapse the neighbor-joining root's bifurcation into a trifurcation, converting a rooted
binary Newick tree into its unrooted form. A tree already presenting a trifurcation at the
root, or whose root has no internal child, is returned unchanged.
"""
function unroot(tree::NewickTree.Node)
    root = getroot(tree)
    kids = children(root)
    length(kids) != 2 && return tree
    inline_idx = findfirst(c -> !isleaf(c), kids)
    isnothing(inline_idx) && return tree
    inline_child = kids[inline_idx]
    keep_child = kids[3 - inline_idx]
    absorbed = something(distance(inline_child), 0.0)
    for gc in children(inline_child)
        NewickTree.setdistance!(gc, something(distance(gc), 0.0) + absorbed)
    end
    root.children = [keep_child; children(inline_child)]
    NewickTree.setdistance!(root, NaN)
    return tree
end
unroot(nwk::AbstractString) = (nwstr ∘ unroot ∘ readnw)(nwk)

"""
    savenw(path, nw)

Write a Newick string to `path`, closing the stream before returning.
`write(open(path, "w+"), nw)` leaves the stream to be flushed at finalization, which can
silently produce a 0-byte file.
"""
savenw(path::AbstractString, nw::AbstractString) = open(io -> write(io, nw), path, "w")

"""
    neighbor_joining_tree(M, labels; unrooted = false) -> String
    neighbor_joining_tree(hvs::AbstractVector{<:AbstractHV}, labels; unrooted = false) -> String

Neighbor-joining Newick tree over the columns of `M` (one hypervector per column, the
orientation [`gpu_similarity`](@ref) expects), through [`distance_transform`](@ref).
`labels[j]` names column `j`. Pass `unrooted = true` to collapse the root bifurcation
([`unroot`](@ref)).
"""
function neighbor_joining_tree(
        M::AbstractMatrix,
        labels::AbstractVector{<:AbstractString};
        unrooted::Bool = false,
    )
    Dmat = distance_transform(gpu_similarity(M))
    nw = newickstring(dynamicNJ(Dmat), labels)
    return unrooted ? unroot(nw) : nw
end

function neighbor_joining_tree(
        vs::AbstractVector, labels::AbstractVector{<:AbstractString};
        unrooted::Bool = false,
    )
    M = reduce(hcat, vs)
    return neighbor_joining_tree(M, labels; unrooted)
end

function neighbor_joining_tree(
        hvs::AbstractVector{<:AbstractHV}, 
        labels::AbstractVector{<:AbstractString};
        unrooted::Bool = false,
    )
    return neighbor_joining_tree(getfield.(hvs, :v), labels; unrooted = unrooted)
end

"""
    ksig(scheme) -> String

k sizes of a k-mer scheme, joined for an output filename: `7+7+3`, or `7+7+3+21+21+9` for
a scheme superposing two scales.
"""
ksig(scheme) = join((join(ks, '+') for (_, ks...) in scheme), '+')

"""
    rep_batches(n_rep, batch) -> Vector{UnitRange{Int}}

Split `0:n_rep` into consecutive passes of at most `batch` replicates. Index 0 is the
observed data, so it rides along in the first pass and every later pass carries `batch`
replicates.
"""
function rep_batches(n_rep::Integer, batch::Integer)
    batch ≥ 1 || throw(ArgumentError("batch must be ≥ 1, got $batch"))
    passes = UnitRange{Int}[0:min(batch, n_rep)]
    t = min(batch, n_rep) + 1
    while t ≤ n_rep
        hi = min(t + batch - 1, n_rep)
        push!(passes, t:hi)
        t = hi + 1
    end
    return passes
end

end # module PhyloHD

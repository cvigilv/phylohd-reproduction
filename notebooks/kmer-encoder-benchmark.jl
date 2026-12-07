### A Pluto.jl notebook ###
# v0.20.24

using Markdown
using InteractiveUtils

# ╔═╡ dba50b10-59b7-11f1-b0a8-11169e64d1e6
begin
	using Pkg
	Pkg.add(url="https://github.com/MichielStock/HyperdimensionalComputing.jl", rev="main")
	Pkg.add([
		"AlgebraOfGraphics",
		"Glob",
		"DataFrames",
		"Chain",
		"CairoMakie",
		"Random",
		"NeighborJoining",
		"BenchmarkTools",
		"Metal",
		"Clustering",
		"PlutoUI"
	])
	using BenchmarkTools
	using Random
	using HyperdimensionalComputing
	using Glob
	using Chain
	using CairoMakie
	using Metal
	using Clustering
	using AlgebraOfGraphics
	using DataFrames
	using PlutoUI
	using Statistics

	PlutoUI.TableOfContents()
end;

# ╔═╡ 5d019b3f-6883-4087-b0b1-532a0e363e40
using Colors

# ╔═╡ e95ea362-2894-44bf-adec-5ea260772e6a
# Define basis hypervectors based on one-hot encoding of degenerated representations of IUPAC
function onehot2hv(M::Matrix{Int64}, HV::Type{<:AbstractHV}, D::Int; seed = nothing)
    sum(M) == 0 && return HV(; seed = UInt(0), D = D)
    return bundle([HV(; seed = hash(seed, hash(idx)), D = D) for idx in findall(isone, vec(M))])
end

# ╔═╡ 02f4ddd9-dd53-4442-be4e-655f7c52c366
onehot_nt = Dict(
    # Ref: [A C T G]
    'A' => [1 0 0 0], 'C' => [0 1 0 0], 'G' => [0 0 1 0], 'T' => [0 0 0 1],
    'U' => [0 0 0 1], 'W' => [1 0 0 1], 'S' => [0 1 1 0], 'M' => [1 1 0 0],
    'K' => [0 0 1 1], 'R' => [1 0 1 0], 'Y' => [0 1 0 1], 'B' => [0 1 1 1],
    'D' => [1 0 1 1], 'H' => [1 1 0 1], 'V' => [1 1 1 0], 'N' => [1 1 1 1]
)

# ╔═╡ 3a1f9c3c-5bb5-4449-8fc5-d6e8bfdccc43
onehot_aa = Dict(
    # Ref:  A R N D C Q E G H I L K M F P S T W Y V O U
    # Stop
    '*' => [0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0],
    # Canonical
    'A' => [1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0],
    'R' => [0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0],
    'N' => [0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0],
    'D' => [0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0],
    'C' => [0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0],
    'Q' => [0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0],
    'E' => [0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0],
    'G' => [0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0],
    'H' => [0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0],
    'I' => [0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0],
    'L' => [0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0],
    'K' => [0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0],
    'M' => [0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 0],
    'F' => [0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0],
    'P' => [0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0],
    'S' => [0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0],
    'T' => [0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0],
    'W' => [0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0],
    'Y' => [0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0],
    'V' => [0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0],
    # Extended
    'O' => [0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0], # Pyrrolysine/Pyr
    'U' => [0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1], # Selenocysteine/Sec
    # Degeneracies
    'B' => [0 0 1 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0], # Asx
    'Z' => [0 0 0 0 0 1 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0], # Glx
    'J' => [0 0 0 0 0 0 0 0 0 1 1 0 0 0 0 0 0 0 0 0 0 0], # Xle
    'X' => [1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1], # Any
)

# ╔═╡ 8c1b7f41-b319-4358-91de-0ae24488f04d
# Define encoding function based on n-grams, using an extension of
function encode(
        seq::String,
        B::Dict{Char, <:Union{BinaryHV, BipolarHV}},
        k::Int = 7
    )
    # Get encoder parameters

    # Compute n-gram hypervector using GenieHD method
    curr = bindsequence([B[c] for c in seq[begin:k]])   # 1. Define current n-gram in sequence as first in sequence
    r = zeros(Int, length(curr))                        # 2. Initialize accumulator for whole sequence
    r += curr.v                                         # 3. Add first n-gram to accumulator
    anchors = 2:(length(seq) - (k - 1))                 # 4. Define positions where n-gram starting from next position to first position
    @inbounds for left in anchors                       # 5. For each position
        right = left + (k - 1)                          # 5.1. Get last position in new n-gram
        curr *= B[seq[left - 1]]                        # 5.2. Unbind first hypervector in current n-gram
        shift!(curr, -1)                                # 5.3. Shift in opposite direction once
        curr *= shift(B[seq[right]], k - 1)             # 5.4. Bind next character into the last position of the n-gram
        r .+= curr.v                                    # 5.5. Add current hypervector to accumulator
    end
    return typeof(curr)(r .> (length(anchors) + 1) / 2) # 6. Convert to hypervector by thresholding based on half the total positions
end

# ╔═╡ 386b9854-8d78-4937-925f-51664d425c20
function encode(seq::String, basis::Dict{Char, TernaryHV{T}}, k::Int = 7) where {T <: Integer}
    # Convert HV to BinaryHV
    B = Dict(k => BinaryHV(v.v .> 0) for (k, v) in basis)

    # Get encoder parameters
    seq = String(sequence(record))

    # Initialize resulting hypervector
    curr = bindsequence([B[c] for c in seq[begin:k]])
    r = zeros(Int, length(curr))
    r += curr.v

    # Compute n-gram hypervector using modified GenieHD method
    anchors = 2:(length(seq) - (k - 1))
    @inbounds for left in anchors
        right = left + (k - 1)
        curr *= B[seq[left - 1]]
        shift!(curr, -1)
        curr *= shift(B[seq[right]], k - 1)
        r .+= curr.v
    end
    return TernaryHV{T}(r .- ((length(anchors) + 1) ÷ 2))
end

# ╔═╡ 4d0e5094-6315-44e3-91cc-b2b507614a4b
N = 100

# ╔═╡ c484ff6a-cfb0-41d2-bab3-50feb8167095
l = 2048

# ╔═╡ 1743cd65-4306-4605-98b6-e102ea5d76a3
begin
	df = []
	HV = BinaryHV
	for k in [7,9,12,15,21]
		for D in [1_000, 10_000, 100_000]
			s = join(rand('A':'Z', l))
			B = Dict(c => HV(:alpha; D = D) * HV(c; D = D) for c in 'A':'Z')
			old = @benchmark ngrams([$B[c] for c in $s], $k)
			new = @benchmark encode($s, $B, $k)
			append!(
				df,
				[
					(
						HV = HV,
						k = k, 
						D = D,
						mean_t = mean(old.times),
						std_t = std(old.times),
						mean_mem = mean(old.memory),
						std_mem = mean(old.memory),
						algo=:old
					),
					(
						HV = HV,
						k = k, 
						D = D,
						mean_t = mean(new.times),
						std_t = std(new.times),
						mean_mem = mean(new.memory),
						std_mem = std(new.memory),
						algo=:new
					)
				]
			)
		end
	end
end

# ╔═╡ a01cc384-3cc6-4858-a442-28326f9011bf
DataFrame(df)

# ╔═╡ 8e46ca3a-2857-4f32-90d9-e7be304b9afb
foo = @benchmark 1

# ╔═╡ a629d159-1dea-4b7a-93f5-ad72c0f2827e
foo.times

# ╔═╡ 4aadeb09-fd82-46f7-a8a4-625d6e34be9f
begin
	#HV = BinaryHV
	D = 100_000
	s = join(rand('A':'Z', l))
	B = Dict(c => HV(:alpha; D = D) * HV(c; D = D) for c in 'A':'Z')
end

# ╔═╡ a2b43e45-4db0-490f-b009-48fe2825ded9
a = @benchmark encode(s, B, 7)

# ╔═╡ 473f60b1-2e0f-47ce-918b-e0b47c0d796e
a.memory / 1048576

# ╔═╡ feb0ba00-aa3b-48af-b2c2-0f35fe2f057e
a.times

# ╔═╡ 8344477a-47d8-4da9-866a-0a5dcc1a6fc6
begin
	f = Figure()
	speed = draw!(
		f[1:2,1],
		data(df)
		* (
			
			mapping(
				:k => nonnumeric => "k-mer size",
				:mean_t => (x -> x/10^6) => "Avg. encoding time (ms) ↓", 
				color=:D => nonnumeric => "Dimensionality",
				linestyle=:algo => (x -> Dict(:new => "PhyloHD", :old => "Naive")[x]) => "Algorithm"
			)
			* visual(Lines, linewidth=2)
			+ mapping(
				:k => nonnumeric => "k-mer size",
				:mean_t => (x -> x/10^6) => "Avg. encoding time (ms) ↓",
				markersize=:std_t  => (x -> x/10^6) => "Std. dev.",
				color=:D => nonnumeric => "Dimensionality",
			) * visual(Scatter)
		),
		scales(
			Color = (; palette = colormap("Purples", 5)[2:4]),
			MarkerSize = (; sizerange = (5, 25), ticks = [25, 50, 75]),
			LineStyle = (; categories = ["PhyloHD", "Naive"])
		),
		axis=(;
			  yscale=log2,
			  yticks=([0.1, 1, 10, 100], ["0.1", "1", "10", "100"]),
			  yminorticks=collect(vec(([0.1, 1, 10, 100] * collect(1:10)')')),
			  yminorticksvisible=true,
			  limits=(0.75,5.25, nothing, nothing)
			 ),
	)
	
	mem = draw!(
		f[1:2,2],
		data(df)
			* (
				mapping(
					:k => nonnumeric => "k-mer size",
					:mean_mem => (x -> x/ 1048576) => "Avg. memory usage (MiB) ↓", 
					color=:D => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
					linestyle=:algo => (x -> Dict(:new => "PhyloHD", :old => "Naive")[x]) => "Algorithm"
				)
				* visual(Lines, linewidth=2)
				+ mapping(
					:k => nonnumeric => "k-mer size",
					:mean_mem => (x -> x / 1048576) => "Avg. memory usage (MiB) ↓",
					markersize=:std_t  => (x -> x / 1048576) => "Std. dev.",
					color=:D => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				) * visual(Scatter)
			),
			scales(
				Color = (; palette = colormap("Purples", 5)[2:4]),
				MarkerSize = (;sizerange = (5, 25), ticks = [25, 50, 75]),
				LineStyle = (; categories = ["PhyloHD", "Naive"])
			),
			axis=(;
				  yscale=log2,
				  yticks=([0.1, 1, 10, 100, 1000], ["0.1", "1", "10", "100", "1000"]),
				  yminorticks=collect(vec(([0.1, 1, 10, 100, 1000] * collect(1:10)')')),
				  yminorticksvisible=true,
				  limits=(0.75,5.25, nothing, nothing)
				 ),
	)
	legend!(
		f[3,1:2],
		mem,
		tellheight=false,
		tellwidth=false,
		nbanks=3,
		titleposition=:left,
		framevisible=false,
	)
	save("../papers/figures/kmer-encoder-benchmark.png", f)
	f
end

# ╔═╡ Cell order:
# ╠═dba50b10-59b7-11f1-b0a8-11169e64d1e6
# ╠═e95ea362-2894-44bf-adec-5ea260772e6a
# ╠═02f4ddd9-dd53-4442-be4e-655f7c52c366
# ╠═3a1f9c3c-5bb5-4449-8fc5-d6e8bfdccc43
# ╠═8c1b7f41-b319-4358-91de-0ae24488f04d
# ╠═386b9854-8d78-4937-925f-51664d425c20
# ╠═4d0e5094-6315-44e3-91cc-b2b507614a4b
# ╠═c484ff6a-cfb0-41d2-bab3-50feb8167095
# ╠═1743cd65-4306-4605-98b6-e102ea5d76a3
# ╠═a01cc384-3cc6-4858-a442-28326f9011bf
# ╠═8e46ca3a-2857-4f32-90d9-e7be304b9afb
# ╠═a629d159-1dea-4b7a-93f5-ad72c0f2827e
# ╠═4aadeb09-fd82-46f7-a8a4-625d6e34be9f
# ╠═a2b43e45-4db0-490f-b009-48fe2825ded9
# ╠═473f60b1-2e0f-47ce-918b-e0b47c0d796e
# ╠═feb0ba00-aa3b-48af-b2c2-0f35fe2f057e
# ╠═5d019b3f-6883-4087-b0b1-532a0e363e40
# ╠═8344477a-47d8-4da9-866a-0a5dcc1a6fc6

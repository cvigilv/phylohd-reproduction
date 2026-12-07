### A Pluto.jl notebook ###
# v0.20.24

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 872559f6-9bb0-11f1-bb50-239769766346
begin
    using Pkg
    Pkg.activate("..")
    using CSV, DataFrames, Chain
    using CairoMakie, AlgebraOfGraphics, Colors, ColorSchemes
    using Statistics
    using NewickTree
    using AbstractTrees
    using PhyloDistances
    using MultivariateStats
    using ProgressLogging
	using PlutoUI
	using BasicTreePlots

    const PhyloTrees = include("../src/PhyloTrees.jl")
end

# ╔═╡ 0e282d15-e4fe-4e1d-86aa-aeb94305e450
using LinearAlgebra

# ╔═╡ cf7366a9-a8a6-4f4d-9a6a-2e326b3a9258
using Clustering

# ╔═╡ ce41c921-75c4-45e2-af47-cbcfd781995a
vsas = ["MAP-B", "MAP-T", "MAP-I"]

# ╔═╡ 77259152-0dd1-4daa-83e6-613cc2959483
function interpret_vsa(r)
    if r.vsa == "mapb"
        return vsas[1]
    elseif r.vsa == "mapi"
        return vsas[3]
    elseif r.vsa == "mapt"
        return vsas[2]
    end
    return missing
end

# ╔═╡ 54af3580-d9b7-4dda-9385-8d4d48591342
function interpret_db(r)
    mapper = (
        "ssu" => "SSU",
        "lsu" => "LSU",
        "rps" => "rProteins",
    )
    return replace(r.db, mapper...)
end

# ╔═╡ 7a94e7c9-323a-4fb5-a492-19526529a217
begin
    df = CSV.read("../data/processed/stats/monophyly.csv", DataFrame)
	filter!(r -> r.vsa != "bsc", df)
    df.realvsa = map(interpret_vsa, eachrow(df))
    df.realdb = map(interpret_db, eachrow(df))
end

# ╔═╡ acfb6e91-6c51-48d6-837b-089db2d91066
function eta_hms(t0, tnow, total, done)
    s = round(Int, (tnow - t0) / done * (total - done))
    return string(
        lpad(s ÷ 3600, 2, '0'),
        ':',
        lpad(s % 3600 ÷ 60, 2, '0'),
        ':',
        lpad(s % 60, 2, '0')
    )
end

# ╔═╡ 36206f86-13dc-47e4-9638-a4d3d7233da8
df

# ╔═╡ cb429440-b13b-450d-9ace-412f67cb1f9b
function tocat(v)
    u = Dict(reverse.(enumerate(unique(v))))
    return [u[i] for i in v]
end

# ╔═╡ 4a34aa9a-987b-4696-af52-28aa182212fb
function int2marker(v)
    markers_labels = [
        :circle,
        :rect,
        :diamond,
        :utriangle,
    ]
    return [markers_labels[i] for i in v]
end

# ╔═╡ 28eb0b31-9fb7-4453-8834-d701fe49154f
unique(df.realdb)

# ╔═╡ e5d2f208-1eca-4c55-812d-c679875d7858
markerorder = [
	"SSU", "LSU", "rProteins",
	"SSU+LSU", "SSU+rProteins", "LSU+rProteins",
	"SSU+LSU+rProteins"
]

# ╔═╡ 8fa45139-b52a-4dbe-89eb-92507024961c
dborder = Dict(reverse.(enumerate(["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins", "LSU+rProteins", "SSU+LSU+rProteins"])))

# ╔═╡ 8e12593a-0889-4d07-8ef9-0ab36eb5b8c7
dfsel = @chain df begin
	filter(r -> r.vsa == "mapi" && r.d == 100_000, _)
end

# ╔═╡ 16b3d2ac-d8ff-4cae-89b6-9fba001a30e7
"""
    representative_tree(D, indices)

Select the medoid of `indices`: the observed tree with the smallest mean
Robinson-Foulds distance to the other trees in its marker-set group. A tree-space
centroid need not be an observed tree, so the medoid is used as the representative
tree. Mean-distance ties are broken by the smallest maximum distance to another
group member, then by input order if needed.
"""
function representative_tree(D::AbstractMatrix, indices::AbstractVector{<:Integer})
	length(indices) > 1 || throw(ArgumentError("a representative requires at least two trees"))
	within_group = @view D[indices, indices]
	mean_rf = vec(sum(within_group; dims=2)) ./ (length(indices) - 1)
	minimum_mean_rf = minimum(mean_rf)
	mean_ties = findall(==(minimum_mean_rf), mean_rf)
	maximum_rf = vec(maximum(within_group; dims=2))
	minimum_maximum_rf = minimum(maximum_rf[mean_ties])
	selected = first(filter(i -> maximum_rf[i] == minimum_maximum_rf, mean_ties))
	return (
		index=indices[selected],
		mean_rf=minimum_mean_rf,
		n_tied=length(mean_ties),
	)
end

# ╔═╡ 18f2c7cc-754b-403c-81fd-f89071eac31f


# ╔═╡ 819a027f-863a-483f-915e-61fba0a6ffa3
md"""
---

# Appendix
"""

# ╔═╡ 0ecd73ab-0671-457b-9a82-132a04d8d55f
begin
    "Collapse the NJ root bifurcation into a trifurcation (unrooted Newick)."
    function unroot(tree::Node)::Node
        root = NewickTree.getroot(tree); kids = children(root)
        length(kids) != 2 && return tree
        inline_idx = findfirst(c -> !isleaf(c), kids); isnothing(inline_idx) && return tree
        inline_child = kids[inline_idx]; keep_child = kids[3 - inline_idx]
        absorbed = something(distance(inline_child), 0.0)
        for gc in children(inline_child)
            NewickTree.setdistance!(gc, something(distance(gc), 0.0) + absorbed)
        end
        root.children = [keep_child; children(inline_child)]
        NewickTree.setdistance!(root, NaN)
        return tree
    end
    unroot(nwk::AbstractString)::String = (nwstr ∘ unroot ∘ readnw)(nwk)
end

# ╔═╡ 3240f377-05a3-4c59-963f-2c77c617f5f9
loadtree = unroot ∘ readnw ∘ readline

# ╔═╡ 03abacce-b02c-4fb4-b22f-4ae12625a811
begin
    trees = (unroot ∘ readnw ∘ readline).(df.filename)
    msa = (unroot ∘ readnw ∘ readline).(
        [
            "../data/processed/msa/panribosomal.db=ssu_set=first.msa.nw",
            "../data/processed/msa/panribosomal.db=lsu_set=first.msa.nw",
        ]
    )
    append!(trees, msa)
end

# ╔═╡ cd416801-0264-4860-bff6-517abcba3ead
begin
    n = length(trees)
    D = Matrix{Float64}(undef, n, n)

    metric = RobinsonFoulds(normalize=true)   # or RobinsonFoulds()

    t0 = time()
    N_REPS = n * (n - 1) ÷ 2

    @withprogress begin
        it = Threads.Atomic{Int}(0)
        Threads.@threads for i in 1:n
            for j in (i + 1):n
                d = metric(trees[i], trees[j])
                D[i, j] = d
                D[j, i] = d
                Threads.atomic_add!(it, 1)
                if it[] % 1000 == 0 || it[] == N_REPS
                    @logprogress "$(eta_hms(t0, time(), N_REPS, it[]))" it[] / N_REPS
                end
            end
            D[i, i] = 0.0
        end
    end
end

# ╔═╡ 0c14f3be-151a-403c-8fa1-66346141f9a4
begin
	global_mds = fit(MDS, D; distances=true, maxoutdim=2)
	xy = predict(global_mds)
end

# ╔═╡ 434f9a69-0d65-4d00-ab34-2aec9ab5604b
df[!, :x] = xy[1, begin:end-2]

# ╔═╡ 5c760ed8-0b36-4542-9134-53cd457a2b7e
df[!, :y] = xy[2, begin:end-2]

# ╔═╡ 7b9ceb59-4f92-472c-8ff6-3a2c2ab52868
begin
	tsel = map(r -> loadtree(r.filename), eachrow(dfsel))
	append!(tsel, msa)

	treedistfunc = PhyloDistances.RobinsonFoulds(; normalize=true)
	
	Dsel = zeros(length(tsel), length(tsel))
	N = (length(tsel) * (length(tsel)-1)) ÷ 2

	t02 = time()
    @withprogress begin
		iter = Threads.Atomic{Int}(0)
		Threads.@threads for i in 1:length(tsel)
			for j in (i + 1):length(tsel)
				Dsel[i,j] = Dsel[j,i] = treedistfunc(tsel[i], tsel[j])
				Threads.atomic_add!(iter, 1)
				@logprogress "$(eta_hms(t02, time(), N, iter[]))" iter[] / N
			end
			Dsel[i, i] = 0.0
		end
	end
	xysel = let
		M = fit(MDS, Dsel;  distances=true, maxoutdim=2)
		#@show stress(M)
		predict(M)
	end
end

# ╔═╡ e8e8d010-9124-4887-bb18-6f7012504d26
msa

# ╔═╡ 653e1efa-f142-4e21-a11f-c4e7538dfd5b
begin
	function analyze_tree_space!(df, msa)
		df[!, :xsubset] = zeros(nrow(df))
		df[!, :ysubset] = zeros(nrow(df))
		df[!, :representative] = falses(nrow(df))
		msapos = NamedTuple[]
		panel_metrics = NamedTuple[]
		panel_silhouettes = NamedTuple[]
		representative_rows = Int[]
		representative_mean_rf = Float64[]
		representative_ties = Int[]

		for d in [10^i for i in 3:5]
		for variant in ["b", "t", "i"]
			vsa = "map" * variant
			vsa_label = insert!(collect(uppercase(vsa)), 4, '-') |> join
			idx = findall(r -> r.d == d && r.vsa == vsa, eachrow(df))
			marker_sets = collect(df[idx, :realdb])
			n_hdc = length(idx)

			D = pairwise(
				RobinsonFoulds(; normalize=true),
				vcat(loadtree.(df[idx, :filename]), msa),
				symmetric=true,
			)
			M = fit(MDS, D; distances=true, maxoutdim=2)
			xysubset = predict(M)

			# Variance fractions use the sum of positive Gram eigenvalues. The
			# normalized RF matrix is non-Euclidean, so negative eigenvalues are
			# not treated as variance.
			eigenvalues = eigvals(Hermitian(dmat2gram(D)))
			positive_total = sum(filter(>(0), eigenvalues))
			plotted_eigenvalues = sort(eigenvalues, rev=true)[1:2]

			# Compute silhouettes from RF distances among PhyloHD trees only.
			# The two MSA trees are references, not members of marker-set groups.
			S = silhouettes(tocat(marker_sets), D[1:n_hdc, 1:n_hdc])
			marker_within_rf = Float64[]
			for marker_set in markerorder
				marker_idx = findall(==(marker_set), marker_sets)
				within_rf = mean(
					D[marker_idx[i], marker_idx[j]]
					for i in eachindex(marker_idx) for j in (i + 1):length(marker_idx)
				)
				representative = representative_tree(D, marker_idx)
				representative_row = idx[representative.index]
				df[representative_row, :representative] = true
				push!(representative_rows, representative_row)
				push!(representative_mean_rf, representative.mean_rf)
				push!(representative_ties, representative.n_tied)

				push!(marker_within_rf, within_rf)
				push!(panel_silhouettes, (
					vsa=vsa_label,
					dimension=d,
					marker_set=marker_set,
					silhouette=mean(S[marker_idx]),
					within_rf=within_rf,
					n=length(marker_idx),
				))
			end

			# Compare within-group RF distances among three-way reconstructions
			# with RF distances from three-way to single-marker reconstructions.
			triple_idx = findall(==("SSU+LSU+rProteins"), marker_sets)
			single_indices = Dict(
				marker_set => findall(==(marker_set), marker_sets)
				for marker_set in ("SSU", "LSU", "rProteins")
			)
			triple_intra_rf = mean(
				D[triple_idx[i], triple_idx[j]]
				for i in eachindex(triple_idx) for j in (i + 1):length(triple_idx)
			)
			triple_to_ssu_rf = mean(D[triple_idx, single_indices["SSU"]])
			triple_to_lsu_rf = mean(D[triple_idx, single_indices["LSU"]])
			triple_to_rproteins_rf = mean(D[triple_idx, single_indices["rProteins"]])
			triple_to_singles_rf = mean((
				triple_to_ssu_rf,
				triple_to_lsu_rf,
				triple_to_rproteins_rf,
			))

			push!(panel_metrics, (
				vsa=vsa_label,
				dimension=d,
				mds1_variance=plotted_eigenvalues[1] / positive_total,
				mds2_variance=plotted_eigenvalues[2] / positive_total,
				mds12_variance=sum(plotted_eigenvalues) / positive_total,
				silhouette=mean(S),
				marker_within_rf=mean(marker_within_rf),
				triple_intra_rf=triple_intra_rf,
				triple_to_ssu_rf=triple_to_ssu_rf,
				triple_to_lsu_rf=triple_to_lsu_rf,
				triple_to_rproteins_rf=triple_to_rproteins_rf,
				triple_to_singles_rf=triple_to_singles_rf,
				intra_inter_rf_ratio=triple_intra_rf / triple_to_singles_rf,
				n_hdc=n_hdc,
			))

			df[idx, :xsubset] = xysubset[1, begin:(end - 2)]
			df[idx, :ysubset] = xysubset[2, begin:(end - 2)]
			push!(
				msapos,
				(x=xysubset[1, end - 1], y=xysubset[2, end - 1], vsa=vsa_label, d=d, db="SSU"),
				(x=xysubset[1, end], y=xysubset[2, end], vsa=vsa_label, d=d, db="LSU"),
			)
			end
		end

		representatives = df[representative_rows, :]
		representatives[!, :mean_within_rf] = representative_mean_rf
		representatives[!, :n_representative_ties] = representative_ties

		return (
			msapos=msapos,
			panel_metrics=DataFrame(panel_metrics),
			silhouettes=DataFrame(panel_silhouettes),
			representatives=representatives,
		)
	end

	tree_space_results = analyze_tree_space!(df, msa)
	msapos = tree_space_results.msapos
	tree_space_panel_metrics = tree_space_results.panel_metrics
	tree_space_silhouettes = tree_space_results.silhouettes
	tree_space_representatives = tree_space_results.representatives
end

# ╔═╡ b9b41d8d-18f2-4582-bbb1-4951fdd8d5c6
select(
	tree_space_representatives,
	:realvsa,
	:d,
	:realdb,
	:k,
	:set,
	:mean_within_rf,
	:n_representative_ties,
	:filename,
)

# ╔═╡ b3828b7e-5ae8-4b5c-8879-767aa9eaf3dd
let
	f = draw(
		(
			data(df)
			* mapping(
				:x => "MDS1",
				:y => "MDS2",
				row = :realvsa,
				col = :d => (x -> "$(x ÷ 10^3)K") => "Dimensionality",
				color = :realdb => "Marker set",
				marker = :realdb => "Marker set",
				#markersize = :agreement_phylum
			)
			* visual(Scatter, markersize=10, alpha=0.5, legend = (; alpha=1))
		) + (
			mapping(
				xy[1, end-1] => "MDS1",
				xy[2, end-1] => "MDS1",
				#marker = ["SSU"] => "MSA",
			)
			* visual(Scatter, color=:black, markersize=15, marker='Ⓢ', label="MSA SSU", legend=(;title="MSA"))
		) + (
			mapping(
				xy[1, end] => "MDS1",
				xy[2, end] => "MDS2",
				#marker = ["LSU"] => "MSA",
			)
			* visual(Scatter, color=:black, markersize=15, marker='Ⓛ', label="MSA LSU")
		) + (
			data(tree_space_representatives)
			* mapping(
				:x => "MDS1",
				:y => "MDS2",
				row = :realvsa,
				col = :d => (x -> "$(x ÷ 10^3)K") => "Dimensionality",
				color = :realdb => "Marker set",
				marker = :realdb => "Marker set",
				#markersize = :agreement_phylum
			)
			* visual(Scatter, markersize=10, strokewidth=1, strokecolor=:black, alpha=0.5, legend = (; alpha=1, strokewidth=0, markersize=15))
		),
		scales(
			Row = (; categories = ["MAP-B", "MAP-T", "MAP-I"]),
			Col = (; categories = ["1K", "10K", "100K"]),
			Marker = (; categories = markerorder),
			Color = (; categories = markerorder,
					palette = AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]]
					)
		);
		figure =(;
				size = (800,600)),
		axis = (;
				aspect=1,
				xticksvisible=false,
				yticksvisible=false,
				xticklabelsvisible=false,
				yticklabelsvisible=false,
				xticks = range(extrema(df.x)..., length=5),
			    yticks = range(extrema(df.y)..., length=5),),
		legend= (;
				framevisible=false,)
	)
	save("../papers/figures/supfig_tree-space-global.svg", f)
end

# ╔═╡ 0055ba55-b6a0-43b4-b9cf-b8ce683eeff4
let
	dfsel[!, :x] = xysel[1,begin:end-2]
	dfsel[!, :y] = xysel[2,begin:end-2]

	px=150

	# Define plotting specification
	spec_msassu = (
		mapping(xysel[1, end-1] => "MDS1", xysel[2, end-1] => "MDS2")
		* visual(Scatter, color=:black, markersize=15, marker='Ⓢ', label="MSA SSU")
	)
	spec_msalsu = (
		mapping(xysel[1, end] => "MDS1", xysel[2, end] => "MDS2")
		* visual(Scatter, color=:black, markersize=15, marker='Ⓛ', label="MSA LSU")
	)

	spec_trees = (
		data(dfsel)
		* mapping(:x => "MDS1", :y => "MDS2", color = :realdb => "Marker set", marker = :realdb => "Marker set", markersize = :agreement_phylum => (x -> x*100) => "Agreement (%)")
	    * visual(Scatter, alpha=0.5, markersize=15)
	)

	representative_filenames = Set(
		filter(r -> r.vsa == "mapi" && r.d == 100_000, tree_space_representatives).filename
	)
	spec_representatives = (
		data(filter(:filename => in(representative_filenames), dfsel))
		* mapping(:x => "MDS1", :y => "MDS2", color = :realdb => "Marker set", marker = :realdb => "Marker set", markersize = :agreement_phylum => (x -> x*100) => "Agreement (%)")
		* visual(Scatter, strokewidth=1, strokecolor=:black, markersize=15)
	)

	# Draw
	f = draw(
		spec_msassu + spec_msalsu + spec_trees + spec_representatives,
		scales(
			Marker = (; categories = markerorder),
			Color = (; categories = markerorder,
					palette = AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]])
		);
		figure =(; size = (4*px,3*px)),
		axis = (; 
				aspect=1,
				xticksvisible=false,
				yticksvisible=false,
				xticklabelsvisible=false, 
				yticklabelsvisible=false,
			   	xticks = range(extrema(dfsel.x)..., length=5),
			    yticks = range(extrema(dfsel.y)..., length=5)),
		legend = (; framevisible=false)
	)
	save("../papers/figures/fig_tree-space-mapi.svg", f)
	f
end

# ╔═╡ f87d71f6-38bf-4801-ab64-ed0d6a383757
begin
	metric_columns = [
		:mds1_variance,
		:mds2_variance,
		:mds12_variance,
		:silhouette,
		:marker_within_rf,
		:triple_intra_rf,
		:triple_to_ssu_rf,
		:triple_to_lsu_rf,
		:triple_to_rproteins_rf,
		:triple_to_singles_rf,
		:intra_inter_rf_ratio,
	]
	tree_space_metric_summary = DataFrame(
		metric=string.(metric_columns),
		mean=[mean(tree_space_panel_metrics[!, col]) for col in metric_columns],
		std=[std(tree_space_panel_metrics[!, col]) for col in metric_columns],
		n=fill(nrow(tree_space_panel_metrics), length(metric_columns)),
	)

	tree_space_silhouette_summary = combine(
		groupby(tree_space_silhouettes, :marker_set),
		:silhouette => mean => :mean,
		:silhouette => std => :std,
		:within_rf => mean => :within_rf_mean,
		:within_rf => std => :within_rf_std,
		nrow => :n_panels,
	)
	sort!(tree_space_silhouette_summary, :marker_set, by=x -> dborder[x])

	tree_space_variance_by_dimension = combine(
		groupby(tree_space_panel_metrics, :dimension),
		:mds12_variance => mean => :variance_mean,
		:mds12_variance => std => :variance_std,
		:silhouette => mean => :silhouette_mean,
		:silhouette => std => :silhouette_std,
		:marker_within_rf => mean => :within_rf_mean,
		:marker_within_rf => std => :within_rf_std,
		:intra_inter_rf_ratio => mean => :intra_inter_mean,
		:intra_inter_rf_ratio => std => :intra_inter_std,
	)
	tree_space_variance_by_vsa = combine(
		groupby(tree_space_panel_metrics, :vsa),
		:mds12_variance => mean => :variance_mean,
		:mds12_variance => std => :variance_std,
		:silhouette => mean => :silhouette_mean,
		:silhouette => std => :silhouette_std,
		:marker_within_rf => mean => :within_rf_mean,
		:marker_within_rf => std => :within_rf_std,
		:intra_inter_rf_ratio => mean => :intra_inter_mean,
		:intra_inter_rf_ratio => std => :intra_inter_std,
	)

	CSV.write("../data/processed/stats/tree_space_panel_metrics.csv", tree_space_panel_metrics)
	CSV.write("../data/processed/stats/tree_space_silhouettes.csv", tree_space_silhouettes)
	CSV.write("../data/processed/stats/tree_space_metric_summary.csv", tree_space_metric_summary)
	CSV.write("../data/processed/stats/tree_space_silhouette_summary.csv", tree_space_silhouette_summary)
	CSV.write("../data/processed/stats/tree_space_representatives.csv", tree_space_representatives)
end

# ╔═╡ 7b1bf21e-a52d-4a79-9142-33a56190cd95
tree_space_metric_summary

# ╔═╡ d757c345-fb7d-4f14-a8ba-73157870965b
tree_space_silhouette_summary

# ╔═╡ 66321db1-b007-40ea-8b88-b1e1f08d6f29
(tree_space_variance_by_dimension, tree_space_variance_by_vsa)

# ╔═╡ d432d851-37cb-41f9-91f6-5c8c03152a12
tree_space_panel_metrics

# ╔═╡ cd667f8a-4eb8-4b64-82aa-3f7d37d69dde
tree_space_silhouettes_wide = unstack(
	tree_space_silhouettes,
	[:vsa, :dimension],
	:marker_set,
	:silhouette,
)

# ╔═╡ d333e8e5-039f-4899-976c-cd7e89bf7f31
let
	f = draw(
		# Specification
		(
			data(df)
			* mapping(
				:xsubset => "MDS1",
				:ysubset => "MDS2",
				row = :realvsa,
				col = :d => (x -> "$(x ÷ 10^3)K") => "Dimensionality",
				color = :realdb => "Marker set",
				marker = :realdb => "Marker set")
			* visual(
				Scatter,
				markersize=10,
				alpha=0.5,
				legend = (; alpha=1, strokecolor=:black, strokewidth=1)))
		+ (
			data(tree_space_representatives)
			* mapping(
				:xsubset => "MDS1",
				:ysubset => "MDS2",
				row = :realvsa,
				col = :d => (x -> "$(x ÷ 10^3)K") => "Dimensionality",
				color = :realdb => "Marker set",
				marker = :realdb => "Marker set")
			* visual(
				Scatter,
				markersize=10,
				strokewidth=1,
				strokecolor=:black,
				alpha=0.5, 
				legend = (; alpha=1, strokewidth=1, markersize=20)))
		+ (
			data(msapos)
				* mapping(
					:x => "MDS1",
					:y => "MDS2",
					row=:vsa, 
					col = :d => (x -> "$(x ÷ 10^3)K") => "Dimensionality")
				* visual(Scatter, markersize=15, marker=['Ⓢ', 'Ⓛ'])),
		# Order, shape and color of things
		scales(
			Row = (; categories = ["MAP-B", "MAP-T", "MAP-I"]),
			Col = (; categories = ["1K", "10K", "100K"]),
			Marker = (; categories = markerorder),
			Color = (; categories = markerorder,
				       palette = AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]]));
		# Plot customization
		figure = (; size = (800,600)),
		axis = (; aspect=1,
				  xticksvisible=false,
				  yticksvisible=false,
				  xticklabelsvisible=false, 
				  yticklabelsvisible=false,
				  xticks = range(extrema(df.xsubset)..., length=5),
			      yticks = range(extrema(df.ysubset)..., length=5)),
		legend= (; framevisible=false,))
	save("../papers/figures/fig_tree-space-per-vsa.svg", f)
	f
end

# ╔═╡ 35ff4851-9c44-4107-963d-a8b98e807bea
@bind t Select(tree_space_representatives.filename)

# ╔═╡ f6aae174-1561-480f-b054-a4df4c1c4ec2
let
	f = Figure()
	ax = Axis(f[1,1], aspect=1, autolimitaspect = 1)
	treeplot!(ax, readnw(readline(t)), layoutstyle=:unrooted_dendrogram
	)
	f
end

# ╔═╡ f45bcbc3-df64-4bcc-9bed-baf66a9348fe
Float64.(pairwise(RobinsonFoulds(normalize=false), trees[1:4]))

# ╔═╡ Cell order:
# ╠═872559f6-9bb0-11f1-bb50-239769766346
# ╠═ce41c921-75c4-45e2-af47-cbcfd781995a
# ╠═77259152-0dd1-4daa-83e6-613cc2959483
# ╠═54af3580-d9b7-4dda-9385-8d4d48591342
# ╠═7a94e7c9-323a-4fb5-a492-19526529a217
# ╠═3240f377-05a3-4c59-963f-2c77c617f5f9
# ╠═03abacce-b02c-4fb4-b22f-4ae12625a811
# ╠═acfb6e91-6c51-48d6-837b-089db2d91066
# ╠═cd416801-0264-4860-bff6-517abcba3ead
# ╠═0c14f3be-151a-403c-8fa1-66346141f9a4
# ╠═0e282d15-e4fe-4e1d-86aa-aeb94305e450
# ╠═cf7366a9-a8a6-4f4d-9a6a-2e326b3a9258
# ╠═36206f86-13dc-47e4-9638-a4d3d7233da8
# ╠═434f9a69-0d65-4d00-ab34-2aec9ab5604b
# ╠═5c760ed8-0b36-4542-9134-53cd457a2b7e
# ╠═cb429440-b13b-450d-9ace-412f67cb1f9b
# ╠═4a34aa9a-987b-4696-af52-28aa182212fb
# ╠═28eb0b31-9fb7-4453-8834-d701fe49154f
# ╠═e5d2f208-1eca-4c55-812d-c679875d7858
# ╠═b9b41d8d-18f2-4582-bbb1-4951fdd8d5c6
# ╠═b3828b7e-5ae8-4b5c-8879-767aa9eaf3dd
# ╠═8fa45139-b52a-4dbe-89eb-92507024961c
# ╠═8e12593a-0889-4d07-8ef9-0ab36eb5b8c7
# ╠═7b9ceb59-4f92-472c-8ff6-3a2c2ab52868
# ╠═0055ba55-b6a0-43b4-b9cf-b8ce683eeff4
# ╠═16b3d2ac-d8ff-4cae-89b6-9fba001a30e7
# ╠═18f2c7cc-754b-403c-81fd-f89071eac31f
# ╠═e8e8d010-9124-4887-bb18-6f7012504d26
# ╠═653e1efa-f142-4e21-a11f-c4e7538dfd5b
# ╠═f87d71f6-38bf-4801-ab64-ed0d6a383757
# ╠═d432d851-37cb-41f9-91f6-5c8c03152a12
# ╠═cd667f8a-4eb8-4b64-82aa-3f7d37d69dde
# ╠═7b1bf21e-a52d-4a79-9142-33a56190cd95
# ╠═d757c345-fb7d-4f14-a8ba-73157870965b
# ╠═66321db1-b007-40ea-8b88-b1e1f08d6f29
# ╠═f45bcbc3-df64-4bcc-9bed-baf66a9348fe
# ╠═d333e8e5-039f-4899-976c-cd7e89bf7f31
# ╠═35ff4851-9c44-4107-963d-a8b98e807bea
# ╠═f6aae174-1561-480f-b054-a4df4c1c4ec2
# ╟─819a027f-863a-483f-915e-61fba0a6ffa3
# ╠═0ecd73ab-0671-457b-9a82-132a04d8d55f

### A Pluto.jl notebook ###
# v0.20.24

using Markdown
using InteractiveUtils

# ╔═╡ b23aefce-f698-4b1d-b9d1-68fa0fba072b
begin
	using Pkg
	Pkg.activate("..")

	using Statistics
	using Random
	using Printf
	using CSV
	using StatsBase
	using BasicTreePlots
	using CairoMakie
	using AlgebraOfGraphics
	using Colors
	using NewickTree
	using AbstractTrees
	using PrettyTables
	using NeighborJoining
	using Chain
	using DataFrames

	const PhyloTrees = include("../src/PhyloTrees.jl")
end

# ╔═╡ 60080405-44db-45ea-8ac9-b0c241dd4f10
begin
	tree_space_representatives_file = joinpath(
		@__DIR__, "..", "data", "processed", "stats", "tree_space_representatives.csv"
	)
	bootstrap_directory = joinpath(@__DIR__, "..", "data", "processed", "bootstrap")
	medoid_rows = filter(
		:vsa => ==("mapi"),
		CSV.read(tree_space_representatives_file, DataFrame),
	)
	isempty(medoid_rows) && error("No MAP-I medoids in $(tree_space_representatives_file)")
	medoid_keys = [(row.d, string(row.db)) for row in eachrow(medoid_rows)]
	allunique(medoid_keys) || error(
		"Duplicate MAP-I dimensionality and marker-set rows in $(tree_space_representatives_file)"
	)
	sort!(medoid_rows, [:d, :db])
end

# ╔═╡ 99ad96a5-68eb-4017-a3f9-7515731fc84b
begin
	function medoid_support_file(row)
		filename = "tree=replicates_db=$(row.db)_set=$(row.set)_vsa=$(row.vsa)_d=$(row.d)_encoder=$(row.encoder)_k=$(row.k).nwk.suptree"
		return joinpath(bootstrap_directory, filename)
	end

	tree_files = medoid_support_file.(eachrow(medoid_rows))
	missing_tree_files = filter(!isfile, tree_files)
	isempty(missing_tree_files) || error(
		"Missing bootstrap support trees for tree-space medoids:\n" *
		join(missing_tree_files, '\n')
	)
end

# ╔═╡ f2619063-5d70-4f63-a6fb-4d68b4404461
trees = tree_files |> collect .|> readline .|> readnw .|> sort

# ╔═╡ 88ed0af9-55c6-467b-b310-3fd12be5081d
function parsefilename(filename)
	return @chain filename begin
		basename
		splitext
		first
		splitext
		first
		split('_')
		string.()
		split.('=')
		Dict{String,String}()
	end
end

# ╔═╡ da015096-75e5-4a41-bfd5-9b88dedf0fba
tree_stats = parsefilename.(tree_files)

# ╔═╡ 23c6a89b-2036-4c72-b0ec-172db71e8d9b


# ╔═╡ dcceb9f3-eb5d-4793-9f08-b907ea44f6bd
markerorder = ["ssu", "lsu", "rps", "", "ssu+lsu", "ssu+rps", "lsu+rps", "", "ssu+lsu+rps"]

# ╔═╡ 36b04a40-768e-4d28-aacb-a346dd9d749c
map(NewickTree.support, PreOrderDFS(trees[1])) |> filter(!isnan) |>mean

# ╔═╡ dde0099e-c9ee-4878-b9ba-b8b51eb6d2d2
meansupport(t) = map(NewickTree.support, PreOrderDFS(t)) |> filter(!isnan) |> mean

# ╔═╡ e61ca9ad-b783-4f18-b1b1-4a69787200e5
mediansupport(t) = map(NewickTree.support, PreOrderDFS(t)) |> filter(!isnan) |> median

# ╔═╡ 6d7e07ad-1f8d-4879-aed3-86b1a5c6ad5e
q1support(t) = map(NewickTree.support, PreOrderDFS(t)) |> filter(!isnan) |> x -> quantile(x, 0.25)

# ╔═╡ 5d1ad407-b2a5-48f8-9449-b0910f0b8f32
q3support(t) = map(NewickTree.support, PreOrderDFS(t)) |> filter(!isnan) |> x -> quantile(x, 0.75)

# ╔═╡ 3ec1de44-846e-4d8c-ad49-12a2b0132c98
iqrsupport(t) = q3support(t) .- q1support(t)

# ╔═╡ e1b0146c-6d78-4c9d-805e-b6d6adf7c6c8
stdsupport(t) = map(NewickTree.support, PreOrderDFS(t)) |> filter(!isnan) |> std

# ╔═╡ 25f90354-a739-42e8-a584-b378df969409
hcat(map(meansupport, trees), map(stdsupport, trees))

# ╔═╡ b4a78b82-78ac-4727-833d-211754451110
hcat(map(q1support, trees), map(mediansupport, trees), map(q3support, trees))

# ╔═╡ ba7bb104-0dc9-46df-a93e-eb255b5a8733
tree_stats

# ╔═╡ da151f08-4952-4209-acd3-f85136c2f695
let
D = map(zip(tree_stats, trees)) do (s,t)
	merge(
		s,
		Dict(
			"mean" => meansupport(t),
			"std" => stdsupport(t),
			"q1" => q1support(t),
			"median" => mediansupport(t),
			"q3" => q3support(t),
		)
	)
end
	draw(
		data(D)
		* mapping(:db => x -> findfirst(==(x), markerorder), :mean, dodge=:d)
		* visual(BarPlot),
		scales(
			DodgeX = (; categories=["1000", "10000", "100000"])
		),
		axis=(;
			 xticks=(1:9, markerorder))
	)
end

# ╔═╡ e13cfffe-1337-4519-88f1-85627e68da45
function describe_support(fp)
	tree = fp |> readline |> readnw
	S = filter(
		!isnan,
		map(
			n -> NewickTree.support(n),
			PreOrderDFS(tree)
		)
	)
	H = [
		sum(S .< 70) / length(S),
		sum(90 .> S .>= 70) / length(S),
		sum(95 .> S .>= 90) / length(S),
		sum(S .>= 95) / length(S)
	]
	G = ["s < 70", "s ≥ 70", "s ≥ 90", "s ≥ 95"]

	stats = parsefilename(fp)

	return merge(
			stats,
			Dict(
				"heights" => H,
				"group" => G, 
				"multi" => occursin("multi", fp),
				"dclass" => Int(log10(parse(Int, stats["d"]) ÷ 1000)),
				"dbclass" => findfirst(==(stats["db"]), markerorder)
			)
		)

end

# ╔═╡ 8f221379-75ed-43f5-a3fa-3332568e2563
df = DataFrame(reduce(vcat, describe_support.(tree_files)))

# ╔═╡ f8a8440e-96c5-494d-ad85-0416615c9117
collect(cgrad(:RdYlGn, 4, categorical=true))

# ╔═╡ 361f8abe-6de4-4add-a0f6-b736a8108559
prettymarker = ["SSU", "LSU", "rProteins", "",
				"SSU\n+LSU", "SSU\n+rProteins", "LSU\n+rProteins", "",
			    "SSU\n+LSU\n+rProteins"]

# ╔═╡ 09bfb63f-0410-4999-bc90-37868b60f16c
let
	px=100
	colors = collect(cgrad(:PiYG, 9, categorical=true))[[1,6,7,8]]
	f = Figure(size=(7px, 3px))
	ax = Axis(
		f[1,1],
		aspect=8.5/3,
		xticks=(1:9, prettymarker),
		yticks=(0:2, ["$(10^v)K" for v in 0:2]),
		xticklabelrotation=pi/2,
		xlabel="Marker set",
		ylabel="Dimensionality",
		yreversed=true,
		limits=(0.4,9.6, nothing, nothing)
	)
	hidespines!(ax)
	hidedecorations!(ax; label=false, ticklabels=false, grid=true)
	for r in eachrow(df)
		pie!(
			ax,
			r["dbclass"],
			r["dclass"],
			r["heights"],
			radius=0.45,
			color=colors,
			strokewidth=1,
			strokecolor=:white
		)
	end
	# Legend
	group_color = [PolyElement(color = color, strokecolor = :transparent)
    for color in colors]
	Legend(f[1,2], group_color, first(df).group, "Support";framevisible=false)
	save("../papers/figures/fig_bootstrap-comparison-mapi.svg", f)
	f
end

# ╔═╡ a6e4ecc7-9bdf-45bb-8129-ba94bbd39035
function describe_support2(fp)
	tree = fp |> readline |> readnw
	S = filter(!isnan, map(n -> NewickTree.support(n), PreOrderDFS(tree)))
	H = [
		sum(S .< 0.70) / length(S),
		sum(0.90 .> S .>= 0.70) / length(S),
		sum(0.95 .> S .>= 0.90) / length(S),
		sum(S .>= 0.95) / length(S)
	]
	G = ["s < 70", "s ≥ 70", "s ≥ 90", "s ≥ 95"]

	stats = parsefilename(fp)

	return merge(
			stats,
			Dict(
				"heights" => H,
				"group" => G, 
			)
		)

end

# ╔═╡ 3837aa47-30b0-42da-b915-9127d00baa86
DataFrame(reduce(vcat, describe_support2.(["../data/processed/msa/panribosomal.db=ssu_set=first.msa.nw", "../data/processed/msa/panribosomal.db=lsu_set=first.msa.nw"])))

# ╔═╡ b1295672-d5ba-49dc-a500-891ccc771c14
sort(df, [:d, :db])

# ╔═╡ d9b6e88f-a682-4d45-ab9e-a2c0a51c2d65
function supportclass(s)
	return if isnan(s)
		NaN
	elseif s < 70
		1
	elseif 70 <= s < 90
		2
	elseif 90 <= s < 95
		3
	elseif s >= 95
		4
	end
end

# ╔═╡ 5a5fdc43-0d64-4a07-bc7a-884981a69a24
let
	f = Figure(size=(700,300))
	colors = collect(cgrad(:PiYG, 9, categorical=true))[[1,6,7,8]]

	treeidx = findall(r -> r["db"] == "rps", tree_stats)
	for (i, idx) in enumerate(treeidx)
		@show tree_stats[idx]
		ax = Axis(f[:,i], aspect=1, title="1$('0'^(i-1))K")
		hidedecorations!(ax)
		hidespines!(ax)
		treeplot!(
			ax,
			trees[idx],
			layoutstyle = :unrooted_dendrogram,
			branchcolor = map(PreOrderDFS(trees[idx])) do n
				NewickTree.support(n)
				#s = supportclass(NewickTree.support(n))
				#isnan(s) ? (:gainsboro, 0.2) : colors[s]
			end,
			colormap=:RdYlGn_5,
			nan_color=(:gainsboro, 0.2),
			branchwidth=1
		)
	end
	f
end

# ╔═╡ ed335ebf-2206-4d04-92f8-52ebf194ee4e
tree_stats[findall(r -> r["db"] == "ssu", tree_stats)]

# ╔═╡ b7a2e6f4-143e-4ac2-9e4e-bc66247bd7d1
begin
	const BOOTSTRAP_MARKER_ORDER = [
		"ssu", "lsu", "rps", "ssu+lsu", "ssu+rps", "lsu+rps", "ssu+lsu+rps"
	]
	const BOOTSTRAP_MARKER_LABELS = Dict(
		"ssu" => "SSU",
		"lsu" => "LSU",
		"rps" => "rProteins",
		"ssu+lsu" => "SSU+LSU",
		"ssu+rps" => "SSU+rProteins",
		"lsu+rps" => "LSU+rProteins",
		"ssu+lsu+rps" => "SSU+LSU+rProteins",
	)

	marker_count(db) = count(==('+'), db) + 1
	dimensionality_label(d) = d == 1_000 ? "1K" : d == 10_000 ? "10K" : "100K"
	fusion_label(n) = n == 1 ? "Single" : n == 2 ? "Two-way" : "Three-way"
	fmt1(x) = @sprintf("%.1f", x)
	fmt3(x) = @sprintf("%.3f", x)
end

# ╔═╡ d1af8ca3-b92f-4f7a-b7af-5f44e9c60662
function bootstrap_statistics(file, representatives)
	config = parsefilename(file)
	tree = readnw(readline(file))
	supports = filter(!isnan, NewickTree.support.(collect(PreOrderDFS(tree))))
	d = parse(Int, config["d"])
	db = config["db"]
	matches = filter(eachrow(representatives)) do row
		string(row.db) == db && string(row.vsa) == config["vsa"] &&
		row.d == d && string(row.k) == config["k"]
	end
	length(matches) == 1 || error("Expected one medoid row for $(basename(file)); found $(length(matches))")
	match = only(matches)

	return (
		marker = db,
		marker_set = BOOTSTRAP_MARKER_LABELS[db],
		marker_count = marker_count(db),
		dimensionality = d,
		k = config["k"],
		internal_branches = length(supports),
		mean_support = mean(supports),
		median_support = median(supports),
		fraction_ge70 = 100 * mean(supports .>= 70),
		fraction_ge90 = 100 * mean(supports .>= 90),
		fraction_ge95 = 100 * mean(supports .>= 95),
		agreement_phylum = 100 * match.agreement_phylum,
		monophyly_phylum = 100 * match.monophyly_phylum,
	)
end

# ╔═╡ c14dd7fb-9a47-4037-90db-77d20705692a
begin
	bootstrap_grid = DataFrame(bootstrap_statistics.(tree_files, Ref(medoid_rows)))
	bootstrap_grid.marker_order = indexin(bootstrap_grid.marker, BOOTSTRAP_MARKER_ORDER)
	sort!(bootstrap_grid, [:dimensionality, :marker_order])
end

# ╔═╡ e729e626-62fe-4469-b88c-277db90bf2ea
bootstrap_dimensionality = combine(
	groupby(bootstrap_grid, :dimensionality),
	:mean_support => mean => :mean_support,
	:fraction_ge70 => mean => :fraction_ge70,
	:fraction_ge90 => mean => :fraction_ge90,
	:fraction_ge95 => mean => :fraction_ge95,
)

# ╔═╡ 45547e53-05c4-4556-88ce-a2a271e061e5
bootstrap_fusion = combine(
	groupby(bootstrap_grid, [:dimensionality, :marker_count]),
	nrow => :configurations,
	:mean_support => mean => :mean_support,
	:fraction_ge70 => mean => :fraction_ge70,
	:fraction_ge90 => mean => :fraction_ge90,
	:fraction_ge95 => mean => :fraction_ge95,
)

# ╔═╡ 2611299e-e2c6-4d99-a742-3f6f83d73116
function split_scale_statistics(file)
	config = parsefilename(file)
	tree = readnw(readline(file))
	nleaves = treebreadth(tree)
	values = Dict(
		"Shallow (2–10 taxa)" => Float64[],
		"Intermediate (11–100 taxa)" => Float64[],
		"Deep (>100 taxa)" => Float64[],
	)

	for node in PreOrderDFS(tree)
		s = NewickTree.support(node)
		isnan(s) && continue
		minor_side = min(treebreadth(node), nleaves - treebreadth(node))
		bin = minor_side <= 10 ? "Shallow (2–10 taxa)" :
			minor_side <= 100 ? "Intermediate (11–100 taxa)" : "Deep (>100 taxa)"
		push!(values[bin], s)
	end

	return [(
		marker = config["db"],
		dimensionality = parse(Int, config["d"]),
		split_scale = bin,
		branches = length(values[bin]),
		mean_support = mean(values[bin]),
		fraction_ge70 = 100 * mean(values[bin] .>= 70),
		fraction_ge90 = 100 * mean(values[bin] .>= 90),
		fraction_ge95 = 100 * mean(values[bin] .>= 95),
	) for bin in keys(values)]
end

# ╔═╡ 7ba57f25-416e-4fc3-89cb-d80c66e9ee68
begin
	bootstrap_depth_by_tree = DataFrame(reduce(vcat, split_scale_statistics.(sort(tree_files))))
	bootstrap_depth = combine(
		groupby(bootstrap_depth_by_tree, [:dimensionality, :split_scale]),
		:branches => mean => :mean_branches,
		:mean_support => mean => :mean_support,
		:mean_support => std => :sd_support,
		:fraction_ge70 => mean => :fraction_ge70,
		:fraction_ge90 => mean => :fraction_ge90,
		:fraction_ge95 => mean => :fraction_ge95,
		:fraction_ge95 => std => :sd_fraction_ge95,
	)
	depth_order = Dict(
		"Shallow (2–10 taxa)" => 1,
		"Intermediate (11–100 taxa)" => 2,
		"Deep (>100 taxa)" => 3,
	)
	bootstrap_depth.depth_order = getindex.(Ref(depth_order), bootstrap_depth.split_scale)
	sort!(bootstrap_depth, [:dimensionality, :depth_order])
end

# ╔═╡ bb45687a-118f-4c71-8d0f-322518f4c4d3
draw(
	data(bootstrap_depth_by_tree)
	* mapping(
		:split_scale => (x -> replace(x, " (" => "\n(")) => "",
		:mean_support => "Support (mean)",
		dodge=:dimensionality => nonnumeric => "D",
		color=:dimensionality => nonnumeric => "D"
	)
	* visual(BoxPlot),
	figure=(;),
	axis=(; aspect=3/2),
	legend=(; framevisible=false)
)

# ╔═╡ 1baccbfc-b0a3-4493-a2a8-ddef91e46ae1
bootstrap_depth_by_tree

# ╔═╡ 039c4c54-8a16-4357-9417-e207de8aecc5
draw(
	data(stack(bootstrap_depth_by_tree, [:fraction_ge70, :fraction_ge90, :fraction_ge95]))
	* mapping(
		:split_scale => (x -> split(split(x, "(")[2])[1]) => "Split scale (# leafs)",
		:value => "Proportion (%)",
		dodge=:dimensionality => nonnumeric => "D",
		color=:dimensionality => nonnumeric => "D",
		#row=:marker,
		col=:variable => (x -> replace(x, "fraction_ge" => "Support ≥ "))
	)
	* visual(BoxPlot),
	scales(
		Color = (; palette=collect(cgrad(:Purples, 10, categorical=true))[[3,5,7]])
	);
	figure=(; size=(3*200,1*300)),
	axis=(; aspect=1),
	legend=(; framevisible=false,
		   position=:bottom,
		   titleposition=:left)
)

# ╔═╡ 344e632d-fe54-4ecb-8d79-1e0eea7decf8
draw(
	data(stack(bootstrap_depth_by_tree, [:fraction_ge70, :fraction_ge90, :fraction_ge95]))
	* mapping(
		:split_scale => (x -> split(split(x, "(")[2])[1]) => "Split scale",
		:value => "Proportion (%)",
		dodge=:dimensionality => nonnumeric => "D",
		color=:dimensionality => nonnumeric => "D",
		row=:marker,
		col=:variable => (x -> replace(x, "fraction_ge" => "Support ≥ "))
	)
	* visual(BarPlot),
	scales(
		Color = (; palette=collect(cgrad(:Purples, 10, categorical=true))[[3,5,7]])
	);
	figure=(; size=(3*200,7*200)),
	axis=(; aspect=1),
	legend=(; framevisible=false,
		   position=:bottom,
		   titleposition=:left)
)

# ╔═╡ 04ac3e3b-4b8c-4cc5-965c-ba238d70eadd
draw(
	data(stack(bootstrap_depth_by_tree, [:fraction_ge70, :fraction_ge90, :fraction_ge95]))
	* mapping(
		:dimensionality => nonnumeric,
		:value => "Proportion (%)",
		dodge=:marker,
		color=:marker,
		row=:split_scale,
		col=:variable => (x -> replace(x, "fraction_ge" => "Support ≥ "))
	)
	* visual(BarPlot),
	scales(
		DodgeX = (; categories=filter(!isempty, markerorder)),
		Color = (; categories=filter(!isempty, markerorder), )#palette=collect(cgrad(:Purples, 10, categorical=true))[[3,5,7]])
	);
	figure=(; size=(3*200,3*200)),
	axis=(; aspect=1),
	legend=(; framevisible=false,
		   position=:bottom,
		   titleposition=:left)
)

# ╔═╡ 49a16736-87cc-41f1-be9d-2860c2a6028a
function exact_blocked_spearman(y, blocks)
	permutations3 = ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))
	x = repeat(collect(1.0:3.0), blocks)
	xrank = tiedrank(x)
	yrank = tiedrank(y)
	observed = cor(xrank, yrank)
	permuted = similar(yrank)
	hits = 0
	total = 0
	for choices in Iterators.product(ntuple(_ -> permutations3, blocks)...)
		for block in 1:blocks, j in 1:3
			permuted[3(block - 1) + j] = yrank[3(block - 1) + choices[block][j]]
		end
		hits += cor(xrank, permuted) >= observed - 1.0e-12
		total += 1
	end
	return observed, hits / total
end

# ╔═╡ 09833110-0817-4306-a2df-fb52a30fe652
function permutation_spearman(x, y; replicates = 10000, seed = 2026)
	rng = MersenneTwister(seed)
	observed = corspearman(x, y)
	permuted = copy(y)
	hits = 0
	for _ in 1:replicates
		shuffle!(rng, permuted)
		hits += abs(corspearman(x, permuted)) >= abs(observed) - 1.0e-12
	end
	return observed, (hits + 1) / (replicates + 1)
end

# ╔═╡ d10afcd8-b0b9-46cb-9698-362696aa37a8
begin
	trend_grid = sort(bootstrap_grid, [:marker, :dimensionality])
	@assert all(group.dimensionality == [1_000, 10_000, 100_000] for group in groupby(trend_grid, :marker))

	trend_rows = map(
		[
			("Mean support", :mean_support),
			("Branches ≥70%", :fraction_ge70),
			("Branches ≥90%", :fraction_ge90),
			("Branches ≥95%", :fraction_ge95),
		]
	) do (label, column)
		rho, p = exact_blocked_spearman(trend_grid[!, column], 7)
		(relation = "Dimensionality vs " * label, rho = rho, p = p,
		 method = "Exact one-sided permutation within marker set")
	end

	agreement_rho, agreement_p = permutation_spearman(
		bootstrap_grid.mean_support, bootstrap_grid.agreement_phylum; seed = 2026
	)
	monophyly_rho, monophyly_p = permutation_spearman(
		bootstrap_grid.mean_support, bootstrap_grid.monophyly_phylum; seed = 2027
	)
	bootstrap_associations = DataFrame(vcat(
		trend_rows,
		[
			(relation = "Mean support vs phylum agreement", rho = agreement_rho, p = agreement_p,
			 method = "Two-sided permutation (99,999 replicates)"),
			(relation = "Mean support vs phylum monophyly", rho = monophyly_rho, p = monophyly_p,
			 method = "Two-sided permutation (99,999 replicates)"),
		],
	))
end

# ╔═╡ c030ebaf-63ea-458a-9280-c8343fa81b71
function write_bootstrap_typst(path, grid, fusion, depth, associations)
	open(path, "w") do io
		println(io, "// Generated by figures/fig-bootstrap-comparison.jl. Do not edit by hand.\n")
		println(io, "#figure(\n  [\n    #set text(size: 6pt)\n    #table(\n      columns: 9,\n      align: (left, center, center, right, right, right, right, right, right),\n      inset: (x: 2.5pt, y: 2pt),\n      stroke: none,\n      table.hline(stroke: 0.7pt),")
		println(io, "      [Marker set], [D], [k], [Mean support], [≥70%], [≥90%], [≥95%], [Agreement], [Monophyly],")
		println(io, "      table.hline(stroke: 0.7pt),")
		for row in eachrow(grid)
			println(io, "      [$(row.marker_set)], [$(dimensionality_label(row.dimensionality))], [$(row.k)], [$(fmt1(row.mean_support))], [$(fmt1(row.fraction_ge70))], [$(fmt1(row.fraction_ge90))], [$(fmt1(row.fraction_ge95))], [$(fmt1(row.agreement_phylum))], [$(fmt1(row.monophyly_phylum))],")
		end
		println(io, "      table.hline(stroke: 0.7pt),\n    )\n  ],\n  caption: [*Branch support and phylum-level congruence for the 21 bootstrap reconstructions.* Support is the percentage of 100 k-mer bootstrap trees containing each internal split. Agreement and monophyly are the phylum-level metrics used in the congruence analysis. For each marker set and dimensionality, the table reports the k-mer setting whose observed tree is the medoid of its tree-space group.],\n)<Tbootstrap-grid>\n")

		println(io, "#figure(\n  [\n    #set text(size: 7pt)\n    #table(\n      columns: 7,\n      align: (center, left, center, right, right, right, right),\n      inset: (x: 4pt, y: 2.5pt),\n      stroke: none,\n      table.hline(stroke: 0.7pt),\n      [D], [Marker set class], [n], [Mean support], [≥70%], [≥90%], [≥95%],\n      table.hline(stroke: 0.7pt),")
		for row in eachrow(sort(fusion, [:dimensionality, :marker_count]))
			println(io, "      [$(dimensionality_label(row.dimensionality))], [$(fusion_label(row.marker_count))], [$(row.configurations)], [$(fmt1(row.mean_support))], [$(fmt1(row.fraction_ge70))], [$(fmt1(row.fraction_ge90))], [$(fmt1(row.fraction_ge95))],")
		end
		println(io, "      table.hline(stroke: 0.7pt),\n    )\n  ],\n  caption: [*Branch support by dimensionality and degree of marker fusion.* Values are means across the three single-marker or three two-way configurations. The three-way class contains one configuration. Comparisons within each dimensionality therefore hold hypervector capacity constant.],\n)<Tbootstrap-fusion>\n")

		println(io, "#figure(\n  [\n    #set text(size: 7pt)\n    #table(\n      columns: 7,\n      align: (center, left, right, right, right, right, right),\n      inset: (x: 4pt, y: 2.5pt),\n      stroke: none,\n      table.hline(stroke: 0.7pt),\n      [D], [Split scale], [Branches], [Mean support], [≥70%], [≥90%], [≥95%],\n      table.hline(stroke: 0.7pt),")
		for row in eachrow(depth)
			println(io, "      [$(dimensionality_label(row.dimensionality))], [$(row.split_scale)], [$(fmt1(row.mean_branches))], [$(fmt1(row.mean_support)) ± $(fmt1(row.sd_support))], [$(fmt1(row.fraction_ge70))], [$(fmt1(row.fraction_ge90))], [$(fmt1(row.fraction_ge95))],")
		end
		println(io, "      table.hline(stroke: 0.7pt),\n    )\n  ],\n  caption: [*Branch support by split scale.* Because the trees are unrooted, scale is the number of taxa on the smaller side of each internal split rather than distance from an arbitrary root. Values are means across the seven marker sets; support is shown as mean ± sample standard deviation. Branch counts are the mean number of splits per tree in each class.],\n)<Tbootstrap-depth>\n")

		println(io, "#figure(\n  [\n    #set text(size: 7pt)\n    #table(\n      columns: (1fr, auto, auto, 1.2fr),\n      align: (left, right, right, left),\n      inset: (x: 4pt, y: 2.5pt),\n      stroke: none,\n      table.hline(stroke: 0.7pt),\n      [Association], [Spearman ρ], [p], [Test],\n      table.hline(stroke: 0.7pt),")
		for row in eachrow(associations)
			p = row.p < 0.0001 ? @sprintf("%.1e", row.p) : @sprintf("%.4f", row.p)
			println(io, "      [$(row.relation)], [$(fmt3(row.rho))], [$p], [$(row.method)],")
		end
		println(io, "      table.hline(stroke: 0.7pt),\n    )\n  ],\n  caption: [*Monotonic trends in branch support and its association with taxonomic congruence.* Dimensionality tests permute the three dimensionality labels within each marker set and use the complete permutation distribution. Congruence tests permute grid-point labels.],\n)<Tbootstrap-associations>\n")
	end
end

# ╔═╡ 48ab98d3-4e02-432f-ace9-f963f10f5023
begin
	stats_directory = joinpath(@__DIR__, "..", "data", "processed", "stats")
	generated_directory = joinpath(@__DIR__, "..", "papers", "generated")
	mkpath(generated_directory)
	CSV.write(joinpath(stats_directory, "bootstrap_grid.csv"), select(bootstrap_grid, Not(:marker_order)))
	CSV.write(joinpath(stats_directory, "bootstrap_dimensionality.csv"), bootstrap_dimensionality)
	CSV.write(joinpath(stats_directory, "bootstrap_fusion.csv"), bootstrap_fusion)
	CSV.write(joinpath(stats_directory, "bootstrap_depth.csv"), select(bootstrap_depth, Not(:depth_order)))
	CSV.write(joinpath(stats_directory, "bootstrap_associations.csv"), bootstrap_associations)
	write_bootstrap_typst(
		joinpath(generated_directory, "bootstrap-tables.typ"),
		bootstrap_grid,
		bootstrap_fusion,
		bootstrap_depth,
		bootstrap_associations,
	)
end

# ╔═╡ 2157af3c-0040-416d-8e3d-4d913fd784d5
begin
	println("\nDimensionality summary")
	pretty_table(bootstrap_dimensionality)
	println("\nFusion summary")
	pretty_table(sort(bootstrap_fusion, [:dimensionality, :marker_count]))
	println("\nSplit-scale summary")
	pretty_table(bootstrap_depth)
	println("\nTrend and congruence tests")
	pretty_table(bootstrap_associations)
end

# ╔═╡ 4bf45c2a-8c1a-4a16-a729-f663dd9e4348
begin
	function branch_support_table(files)
		rows = NamedTuple[]
		for file in files
			config = parsefilename(file)
			tree = readnw(readline(file))
			d = parse(Int, config["d"])
			marker = config["db"]
			fusion = marker_count(marker)
			for node in PreOrderDFS(tree)
				support = NewickTree.support(node)
				isnan(support) && continue
				category = support < 70 ? "<70" :
					support < 90 ? "70–89" : support < 95 ? "90–94" : "≥95"
				push!(rows, (
					marker=marker,
					marker_count=fusion,
					dimensionality=d,
					support=support,
					support_class=category,
				))
			end
		end
		return DataFrame(rows)
	end

	branch_support = branch_support_table(tree_files)
	composition_by_tree = combine(
		groupby(branch_support, [:marker, :marker_count, :dimensionality, :support_class]),
		nrow => :branches,
	)
	transform!(
		groupby(composition_by_tree, [:marker, :dimensionality]),
		:branches => (x -> 100 .* x ./ sum(x)) => :fraction,
	)
	bootstrap_composition = combine(
		groupby(composition_by_tree, [:marker_count, :dimensionality, :support_class]),
		:fraction => mean => :fraction,
	)

	bootstrap_scale_by_tree = transform(
		bootstrap_depth_by_tree,
		:marker => ByRow(marker_count) => :marker_count,
	)
	bootstrap_fusion_plot = combine(
		groupby(bootstrap_grid, [:dimensionality, :marker_count]),
		:mean_support => mean => :mean_support,
		:mean_support => std => :sd_support,
		nrow => :configurations,
	)
	bootstrap_scale_fusion = combine(
		groupby(bootstrap_scale_by_tree, [:dimensionality, :marker_count, :split_scale]),
		:mean_support => mean => :mean_support,
		:mean_support => std => :sd_support,
		nrow => :configurations,
	)
end

# ╔═╡ 9296192e-0a5e-4815-b142-45978818be70
# ╠═╡ disabled = true
#=╠═╡
begin
	dimension_order = [1_000, 10_000, 100_000]
	dimension_positions = Dict(d => i for (i, d) in enumerate(dimension_order))
	fusion_order = [1, 2, 3]
	fusion_labels = Dict(1 => "Single", 2 => "Pairwise", 3 => "Three-way")
	fusion_colors = Dict(
		1 => colorant"#0072B2",
		2 => colorant"#CC79A7",
		3 => colorant"#E69F00",
	)
	fusion_markers = Dict(1 => :circle, 2 => :rect, 3 => :diamond)
	dimension_colors = Dict(
		1_000 => colorant"#FDD0A2",
		10_000 => colorant"#FD8D3C",
		100_000 => colorant"#D94801",
	)
	support_class_order = ["<70", "70–89", "90–94", "≥95"]
	support_class_labels = Dict(
		"<70" => "< 70",
		"70–89" => "70-89",
		"90–94" => "90-94",
		"≥95" => "≥ 95",
	)
	support_class_colors = Dict(
		"<70" => colorant"#D9D9D9",
		"70–89" => colorant"#9ECAE1",
		"90–94" => colorant"#4292C6",
		"≥95" => colorant"#084594",
	)

	px = 175
	bootstrap_summary_figure = Figure(size=(5*px, 4*px), fontsize=14)

	# A. Tree-level summaries retain the seven medoid reconstructions at each dimension.
	ax_overall = Axis(
		bootstrap_summary_figure[1, 1],
		title="Overall branch support",
		xlabel="Dimensionality",
		ylabel="Mean branch support (%)",
		xticks=(1:3, ["1K", "10K", "100K"]),
		limits=(0.55, 3.45, 25, 82),
		aspect=1,
	)
	Label(bootstrap_summary_figure[1, 1, TopLeft()], "A",
        fontsize = 24,
        font = :bold,
        padding = (0, 5, 5, 0),
        halign = :right)
	overall_offsets = Dict(1 => -0.25, 2 => 0.0, 3 => 0.25)
	for d in dimension_order, fusion in fusion_order
		summary = only(filter(
			r -> r.dimensionality == d && r.marker_count == fusion,
			bootstrap_fusion_plot,
		))
		x = dimension_positions[d] + overall_offsets[fusion]
		barplot!(
			ax_overall, [x], [summary.mean_support]; width=0.22,
			color=fusion_colors[fusion],
			strokecolor=fusion_colors[fusion], strokewidth=1,
		)
		values = filter(
			r -> r.dimensionality == d && r.marker_count == fusion,
			bootstrap_grid,
		).mean_support
		jitter = length(values) == 1 ? [0.0] : collect(range(-0.055, 0.055; length=length(values)))
		scatter!(
			ax_overall, x .+ jitter, values;
			color=fusion_colors[fusion], marker=fusion_markers[fusion],
			markersize=7, strokecolor=:white, strokewidth=0.7,
		)
		if isfinite(summary.sd_support)
			errorbars!(
				ax_overall, [x], [summary.mean_support], [summary.sd_support];
				color=:black, whiskerwidth=8, linewidth=1.2,
			)
		end
	end
	for fusion in fusion_order
		scatter!(
			ax_overall, [NaN], [NaN]; color=fusion_colors[fusion],
			marker=fusion_markers[fusion], markersize=10, label=fusion_labels[fusion],
		)
	end
	axislegend(
		ax_overall; 
		position=:lt,
		framevisible=false, 
		labelsize=10,
		padding=(0.5,0.5,0.5,0.5),
		patchlabelgap=0.1,
		rowgap=0.1
	)

	# B. Stacked bars replace the pie charts and preserve all four support classes.
	ax_composition = Axis(
		bootstrap_summary_figure[2, 1],
		title="Branch-support composition",
		xlabel="Dimensionality",
		ylabel="Internal branches (%)",
		xticks=(1:3, ["1K", "10K", "100K"]),
		yticks=0:25:100,
		limits=(0.55, 3.45, 0, 100),
		aspect=1,
	)
	Label(bootstrap_summary_figure[1, 2, TopLeft()], "B",
        fontsize = 24,
        font = :bold,
        padding = (0, 5, 5, 0),
        halign = :right)
	bar_offsets = Dict(1 => -0.23, 2 => 0.0, 3 => 0.23)
	composition_lookup = Dict(
		(row.dimensionality, row.marker_count, row.support_class) => row.fraction
		for row in eachrow(bootstrap_composition)
	)
	for d in dimension_order, fusion in fusion_order
		x = dimension_positions[d] + bar_offsets[fusion]
		bottom = 0.0
		for category in support_class_order
			height = get(composition_lookup, (d, fusion, category), 0.0)
			barplot!(
				ax_composition, [x], [bottom + height]; fillto=[bottom], width=0.25,
				color=support_class_colors[category], strokecolor=:white, strokewidth=0,
			)
			bottom += height
		end
		scatter!(
			ax_composition, [x], [5];
			color=fusion_colors[fusion], marker=fusion_markers[fusion],
			markersize=12, strokecolor=:white, strokewidth=0.7,
		)
	end
	support_elements = [PolyElement(color=support_class_colors[c]) for c in support_class_order]
	Legend(
		bootstrap_summary_figure[2, 2], support_elements,
		getindex.(Ref(support_class_labels), support_class_order), "Support";
		framevisible=false,
	)

	# C. The same interaction is resolved by the smaller side of each unrooted split.
	scale_grid = bootstrap_summary_figure[1, 2:4] = GridLayout()
	Label(bootstrap_summary_figure[1, 2:4, TopLeft()], "C",
        fontsize = 24,
        font = :bold,
        padding = (0, 5, 5, 0),
        halign = :right)
	scale_order = [
		"Shallow (2–10 taxa)",
		"Intermediate (11–100 taxa)",
		"Deep (>100 taxa)",
	]
	scale_axes = Axis[]
	for (i, scale) in enumerate(scale_order)
		ax = Axis(
			scale_grid[1, i],
			title=scale,
			xlabel="Dimensionality",
			ylabel=i == 1 ? "Mean branch support (%)" : "",
			xticks=(1:3, ["1K", "10K", "100K"]),
			yticks=0:20:100,
			limits=(0.55, 3.45, 0, 100),
			aspect=1,
		)
		push!(scale_axes, ax)
		for d in dimension_order, fusion in fusion_order
			summary = only(filter(
				r -> r.dimensionality == d && r.marker_count == fusion &&
					r.split_scale == scale,
				bootstrap_scale_fusion,
			))
			x = dimension_positions[d] + overall_offsets[fusion]
			barplot!(
				ax, [x], [summary.mean_support]; width=0.22,
				color=fusion_colors[fusion],
				strokecolor=fusion_colors[fusion], strokewidth=1,
			)
			values = filter(
				r -> r.dimensionality == d && r.marker_count == fusion &&
					r.split_scale == scale,
				bootstrap_scale_by_tree,
			).mean_support
			jitter = length(values) == 1 ? [0.0] : collect(range(-0.055, 0.055; length=length(values)))
			scatter!(
				ax, x .+ jitter, values;
				color=fusion_colors[fusion], marker=fusion_markers[fusion],
				markersize=6, strokecolor=:white, strokewidth=0.7,
			)
			if isfinite(summary.sd_support)
				errorbars!(
					ax, [x], [summary.mean_support], [summary.sd_support];
					color=:black, whiskerwidth=7, linewidth=1,
				)
			end
		end
	end
	linkyaxes!(scale_axes...)
	hideydecorations!.(scale_axes[2:end]; grid=false)

	# D. Support and taxonomic fit are shown for the same 21 medoids.
	association_grid = bootstrap_summary_figure[2, 3:4] = GridLayout()
	Label(bootstrap_summary_figure[2, 3:4, TopLeft()], "D",
        fontsize = 24,
        font = :bold,
        padding = (0, 5, 5, 0),
        halign = :right)
	ax_agreement = Axis(
		association_grid[1, 1],
		title="Support v/s agreement",
		xlabel="Phylum agreement (%)",
		ylabel="Mean branch support (%)",
		aspect=1,
	)
	ax_monophyly = Axis(
		association_grid[1, 2],
		title="Support v/s monophyly",
		xlabel="Monophyletic phyla (%)",
		ylabel="",
		aspect=1,
	)
	for row in eachrow(bootstrap_grid)
		style = (
			color=dimension_colors[row.dimensionality],
			marker=fusion_markers[row.marker_count],
			markersize=11,
			strokecolor=:black,
			strokewidth=0.5,
		)
		scatter!(ax_agreement, [row.agreement_phylum], [row.mean_support]; style...)
		scatter!(ax_monophyly, [row.monophyly_phylum], [row.mean_support]; style...)
	end
	linkyaxes!(ax_agreement, ax_monophyly)
	hideydecorations!(ax_monophyly; grid=false)
	agreement_result = only(filter(:relation => ==("Mean support vs phylum agreement"), bootstrap_associations))
	monophyly_result = only(filter(:relation => ==("Mean support vs phylum monophyly"), bootstrap_associations))
	text!(
		ax_agreement, 0.05, 0.95;
		text=@sprintf("ρ = %.3f\np = %.4f", agreement_result.rho, agreement_result.p),
		space=:relative, align=(:left, :top), fontsize=12,
	)
	text!(
		ax_monophyly, 0.05, 0.95;
		text=@sprintf("ρ = %.3f\np = %.4f", monophyly_result.rho, monophyly_result.p),
		space=:relative, align=(:left, :top), fontsize=12,
	)
	association_legends = association_grid[1, 3] = GridLayout()
	Legend(
		association_legends[1, 1],
		[MarkerElement(color=dimension_colors[d], marker=:circle, markersize=11) for d in dimension_order],
		[dimensionality_label(d) for d in dimension_order],
		"Dimensionality";
		framevisible=false,
	)
	Legend(
		association_legends[2, 1],
		[MarkerElement(color=:gray55, marker=fusion_markers[f], markersize=11) for f in fusion_order],
		getindex.(Ref(fusion_labels), fusion_order),
		"Marker set";
		framevisible=false,
	)

	rowgap!(bootstrap_summary_figure.layout, 18)
	colgap!(bootstrap_summary_figure.layout, 14)
	save(
		joinpath(@__DIR__, "..", "papers", "figures", "fig_bootstrap-summary-mapi.svg"),
		bootstrap_summary_figure,
	)
	bootstrap_summary_figure
end
  ╠═╡ =#

# ╔═╡ 72b19f79-cb3f-4686-900c-c3229f0a3228
bootstrap_scale_fusion

# ╔═╡ 0d335924-95b0-480c-8781-7c1fa8025387
begin
	dimension_order = [1_000, 10_000, 100_000]
	dimension_positions = Dict(d => i for (i, d) in enumerate(dimension_order))
	fusion_order = [1, 2, 3]
	fusion_labels = Dict(1 => "Single", 2 => "Pairwise", 3 => "Three-way")
	fusion_colors = Dict(
		1 => colorant"#0072B2",
		2 => colorant"#CC79A7",
		3 => colorant"#E69F00",
	)
	fusion_markers = Dict(1 => :circle, 2 => :rect, 3 => :diamond)
	dimension_colors = Dict(
		1_000 => colorant"#FDD0A2",
		10_000 => colorant"#FD8D3C",
		100_000 => colorant"#D94801",
	)
	support_class_order = ["<70", "70–89", "90–94", "≥95"]
	support_class_labels = Dict(
		"<70" => "< 70",
		"70–89" => "70-89",
		"90–94" => "90-94",
		"≥95" => "≥ 95",
	)
	support_class_colors = Dict(
		"<70" => colorant"#D9D9D9",
		"70–89" => colorant"#9ECAE1",
		"90–94" => colorant"#4292C6",
		"≥95" => colorant"#084594",
	)

	px = 175
	bootstrap_summary_figure = Figure(size=(4*px, 5*px), fontsize=14)

	# A. Tree-level summaries retain the seven medoid reconstructions at each dimension.
	ax_overall = Axis(
		bootstrap_summary_figure[1, 1],
		title="Overall branch support",
		xlabel="Dimensionality",
		ylabel="Mean branch support (%)",
		xticks=(1:3, ["1K", "10K", "100K"]),
		limits=(0.55, 3.45, 25, 82),
		aspect=1,
	)
	Label(bootstrap_summary_figure[1, 1, TopLeft()], "A",
        fontsize = 24,
        font = :bold,
        padding = (0, 5, 5, 0),
        halign = :right)
	overall_offsets = Dict(1 => -0.25, 2 => 0.0, 3 => 0.25)
	for d in dimension_order, fusion in fusion_order
		summary = only(filter(
			r -> r.dimensionality == d && r.marker_count == fusion,
			bootstrap_fusion_plot,
		))
		x = dimension_positions[d] + overall_offsets[fusion]
		barplot!(
			ax_overall, [x], [summary.mean_support]; width=0.22,
			color=fusion_colors[fusion],
			strokecolor=fusion_colors[fusion], strokewidth=1,
		)
		values = filter(
			r -> r.dimensionality == d && r.marker_count == fusion,
			bootstrap_grid,
		).mean_support
		jitter = length(values) == 1 ? [0.0] : collect(range(-0.055, 0.055; length=length(values)))
		scatter!(
			ax_overall, x .+ jitter, values;
			color=fusion_colors[fusion], marker=fusion_markers[fusion],
			markersize=7, strokecolor=:white, strokewidth=0.7,
		)
		if isfinite(summary.sd_support)
			errorbars!(
				ax_overall, [x], [summary.mean_support], [summary.sd_support];
				color=:black, whiskerwidth=8, linewidth=1.2,
			)
		end
	end
	for fusion in fusion_order
		scatter!(
			ax_overall, [NaN], [NaN]; color=fusion_colors[fusion],
			marker=fusion_markers[fusion], markersize=10, label=fusion_labels[fusion],
		)
	end
	axislegend(
		ax_overall; 
		position=:lt,
		framevisible=false, 
		labelsize=10,
		padding=(0.5,0.5,0.5,0.5),
		patchlabelgap=0.1,
		rowgap=0.1
	)

	# B. Stacked bars replace the pie charts and preserve all four support classes.
	ax_composition = Axis(
		bootstrap_summary_figure[1, 2],
		title="Branch-support composition",
		xlabel="Dimensionality",
		ylabel="Internal branches (%)",
		xticks=(1:3, ["1K", "10K", "100K"]),
		yticks=0:25:100,
		limits=(0.55, 3.45, 0, 100),
		aspect=1,
	)
	Label(bootstrap_summary_figure[1, 2, TopLeft()], "B",
        fontsize = 24,
        font = :bold,
        padding = (0, 5, 5, 0),
        halign = :right)
	bar_offsets = Dict(1 => -0.23, 2 => 0.0, 3 => 0.23)
	composition_lookup = Dict(
		(row.dimensionality, row.marker_count, row.support_class) => row.fraction
		for row in eachrow(bootstrap_composition)
	)
	for d in dimension_order, fusion in fusion_order
		x = dimension_positions[d] + bar_offsets[fusion]
		bottom = 0.0
		for category in support_class_order
			height = get(composition_lookup, (d, fusion, category), 0.0)
			barplot!(
				ax_composition, [x], [bottom + height]; fillto=[bottom], width=0.25,
				color=support_class_colors[category], strokecolor=:white, strokewidth=0,
			)
			bottom += height
		end
		scatter!(
			ax_composition, [x], [5];
			color=fusion_colors[fusion], marker=fusion_markers[fusion],
			markersize=12, strokecolor=:white, strokewidth=0.7,
		)
	end
	support_elements = [PolyElement(color=support_class_colors[c]) for c in support_class_order]
	Legend(
		bootstrap_summary_figure[1, 3], support_elements,
		getindex.(Ref(support_class_labels), support_class_order), "Support";
		framevisible=false,
	)

	# C. The same interaction is resolved by the smaller side of each unrooted split.
	scale_grid = bootstrap_summary_figure[2, 1:3] = GridLayout()
	Label(bootstrap_summary_figure[2, 1:3, TopLeft()], "C",
        fontsize = 24,
        font = :bold,
        padding = (0, 5, 5, 0),
        halign = :right)
	scale_order = [
		("Shallow", "2–10 taxa"),
		("Intermediate", "11–100 taxa"),
		("Deep", ">100 taxa"),
	]
	scale_axes = Axis[]
	for (i, scale) in enumerate(scale_order)
		ax = Axis(
			scale_grid[1, i],
			title=scale[1],
			subtitle=scale[2],
			xlabel="Dimensionality",
			ylabel=i == 1 ? "Mean branch support (%)" : "",
			xticks=(1:3, ["1K", "10K", "100K"]),
			yticks=0:20:100,
			limits=(0.55, 3.45, 0, 100),
			aspect=1,
		)
		push!(scale_axes, ax)
		for d in dimension_order, fusion in fusion_order
			@show "$(scale[1]) ($(scale[2]))"
			summary = only(filter(
				r -> r.dimensionality == d && r.marker_count == fusion &&
					r.split_scale == "$(scale[1]) ($(scale[2]))",
				bootstrap_scale_fusion,
			))
			x = dimension_positions[d] + overall_offsets[fusion]
			barplot!(
				ax, [x], [summary.mean_support]; width=0.22,
				color=fusion_colors[fusion],
				strokecolor=fusion_colors[fusion], strokewidth=1,
			)
			values = filter(
				r -> r.dimensionality == d && r.marker_count == fusion &&
					r.split_scale == scale,
				bootstrap_scale_by_tree,
			).mean_support
			jitter = length(values) == 1 ? [0.0] : collect(range(-0.055, 0.055; length=length(values)))
			scatter!(
				ax, x .+ jitter, values;
				color=fusion_colors[fusion], marker=fusion_markers[fusion],
				markersize=6, strokecolor=:white, strokewidth=0.7,
			)
			if isfinite(summary.sd_support)
				errorbars!(
					ax, [x], [summary.mean_support], [summary.sd_support];
					color=:black, whiskerwidth=7, linewidth=1,
				)
			end
		end
	end
	linkyaxes!(scale_axes...)
	hideydecorations!.(scale_axes[2:end]; grid=false)

	# D. Support and taxonomic fit are shown for the same 21 medoids.
	agreement_result = only(filter(:relation => ==("Mean support vs phylum agreement"), bootstrap_associations))
	monophyly_result = only(filter(:relation => ==("Mean support vs phylum monophyly"), bootstrap_associations))
	
	association_grid = bootstrap_summary_figure[3, 1:3] = GridLayout()
	Label(bootstrap_summary_figure[3, 1:3, TopLeft()], "D",
        fontsize = 24,
        font = :bold,
        padding = (0, 5, 5, 0),
        halign = :right)
	ax_agreement = Axis(
		association_grid[1, 1],
		title="Support v/s agreement",
		subtitle=@sprintf("ρ = %.3f; p-value = %.4f", agreement_result.rho, agreement_result.p),
		xlabel="Phylum agreement (%)",
		ylabel="Mean branch support (%)",
		aspect=1,
	)
	ax_monophyly = Axis(
		association_grid[1, 2],
		title="Support v/s monophyly",
		subtitle=@sprintf("ρ = %.3f; p-value = %.4f", monophyly_result.rho, monophyly_result.p),
		xlabel="Monophyletic phyla (%)",
		ylabel="",
		aspect=1,
	)
	for row in eachrow(bootstrap_grid)
		style = (
			color=dimension_colors[row.dimensionality],
			marker=fusion_markers[row.marker_count],
			markersize=11,
			strokecolor=:black,
			strokewidth=0.5,
		)
		scatter!(ax_agreement, [row.agreement_phylum], [row.mean_support]; style...)
		scatter!(ax_monophyly, [row.monophyly_phylum], [row.mean_support]; style...)
	end
	linkyaxes!(ax_agreement, ax_monophyly)
	hideydecorations!(ax_monophyly; grid=false)

	#=
	text!(
		ax_agreement, 0.05, 0.95;
		text=@sprintf("ρ = %.3f\npval = %.4f", agreement_result.rho, agreement_result.p),
		space=:relative, align=(:left, :top), fontsize=12,
	)
	text!(
		ax_monophyly, 0.05, 0.95;
		text=@sprintf("ρ = %.3f\npval = %.4f", monophyly_result.rho, monophyly_result.p),
		space=:relative, align=(:left, :top), fontsize=12,
	)
	=#
	association_legends = association_grid[1, 3] = GridLayout()
	Legend(
		association_legends[1, 1],
		[MarkerElement(color=dimension_colors[d], marker=:circle, markersize=11) for d in dimension_order],
		[dimensionality_label(d) for d in dimension_order],
		"Dimensionality";
		framevisible=false,
	)
	Legend(
		association_legends[2, 1],
		[MarkerElement(color=:gray55, marker=fusion_markers[f], markersize=11) for f in fusion_order],
		getindex.(Ref(fusion_labels), fusion_order),
		"Marker set";
		framevisible=false,
	)

	rowgap!(bootstrap_summary_figure.layout, 18)
	colgap!(bootstrap_summary_figure.layout, 14)
	save(
		joinpath(@__DIR__, "..", "papers", "figures", "fig_bootstrap-summary-mapi.svg"),
		bootstrap_summary_figure,
	)
	bootstrap_summary_figure
end

# ╔═╡ Cell order:
# ╠═b23aefce-f698-4b1d-b9d1-68fa0fba072b
# ╠═60080405-44db-45ea-8ac9-b0c241dd4f10
# ╠═99ad96a5-68eb-4017-a3f9-7515731fc84b
# ╠═f2619063-5d70-4f63-a6fb-4d68b4404461
# ╠═88ed0af9-55c6-467b-b310-3fd12be5081d
# ╠═da015096-75e5-4a41-bfd5-9b88dedf0fba
# ╠═23c6a89b-2036-4c72-b0ec-172db71e8d9b
# ╠═dcceb9f3-eb5d-4793-9f08-b907ea44f6bd
# ╠═36b04a40-768e-4d28-aacb-a346dd9d749c
# ╠═dde0099e-c9ee-4878-b9ba-b8b51eb6d2d2
# ╠═e61ca9ad-b783-4f18-b1b1-4a69787200e5
# ╠═6d7e07ad-1f8d-4879-aed3-86b1a5c6ad5e
# ╠═5d1ad407-b2a5-48f8-9449-b0910f0b8f32
# ╠═3ec1de44-846e-4d8c-ad49-12a2b0132c98
# ╠═e1b0146c-6d78-4c9d-805e-b6d6adf7c6c8
# ╠═25f90354-a739-42e8-a584-b378df969409
# ╠═b4a78b82-78ac-4727-833d-211754451110
# ╠═ba7bb104-0dc9-46df-a93e-eb255b5a8733
# ╠═da151f08-4952-4209-acd3-f85136c2f695
# ╠═e13cfffe-1337-4519-88f1-85627e68da45
# ╠═8f221379-75ed-43f5-a3fa-3332568e2563
# ╠═f8a8440e-96c5-494d-ad85-0416615c9117
# ╠═361f8abe-6de4-4add-a0f6-b736a8108559
# ╠═09bfb63f-0410-4999-bc90-37868b60f16c
# ╠═a6e4ecc7-9bdf-45bb-8129-ba94bbd39035
# ╠═3837aa47-30b0-42da-b915-9127d00baa86
# ╠═b1295672-d5ba-49dc-a500-891ccc771c14
# ╠═d9b6e88f-a682-4d45-ab9e-a2c0a51c2d65
# ╠═5a5fdc43-0d64-4a07-bc7a-884981a69a24
# ╠═ed335ebf-2206-4d04-92f8-52ebf194ee4e
# ╠═b7a2e6f4-143e-4ac2-9e4e-bc66247bd7d1
# ╠═d1af8ca3-b92f-4f7a-b7af-5f44e9c60662
# ╠═c14dd7fb-9a47-4037-90db-77d20705692a
# ╠═e729e626-62fe-4469-b88c-277db90bf2ea
# ╠═45547e53-05c4-4556-88ce-a2a271e061e5
# ╠═2611299e-e2c6-4d99-a742-3f6f83d73116
# ╠═7ba57f25-416e-4fc3-89cb-d80c66e9ee68
# ╠═bb45687a-118f-4c71-8d0f-322518f4c4d3
# ╠═1baccbfc-b0a3-4493-a2a8-ddef91e46ae1
# ╠═039c4c54-8a16-4357-9417-e207de8aecc5
# ╠═344e632d-fe54-4ecb-8d79-1e0eea7decf8
# ╠═04ac3e3b-4b8c-4cc5-965c-ba238d70eadd
# ╠═49a16736-87cc-41f1-be9d-2860c2a6028a
# ╠═09833110-0817-4306-a2df-fb52a30fe652
# ╠═d10afcd8-b0b9-46cb-9698-362696aa37a8
# ╠═c030ebaf-63ea-458a-9280-c8343fa81b71
# ╠═48ab98d3-4e02-432f-ace9-f963f10f5023
# ╠═2157af3c-0040-416d-8e3d-4d913fd784d5
# ╠═4bf45c2a-8c1a-4a16-a729-f663dd9e4348
# ╠═9296192e-0a5e-4815-b142-45978818be70
# ╠═72b19f79-cb3f-4686-900c-c3229f0a3228
# ╠═0d335924-95b0-480c-8781-7c1fa8025387

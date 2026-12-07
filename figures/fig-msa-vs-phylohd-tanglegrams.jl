### A Pluto.jl notebook ###
# v0.20.24

using Markdown
using InteractiveUtils

# ╔═╡ 2c2cba4f-0f64-4b3b-8f4a-33a2261b8847
begin
	using Pkg
	Pkg.activate("..")

	using AbstractTrees
	using BasicTreePlots
	using CairoMakie
	using Colors
	using NewickTree
	using PhyloDistances
end

# ╔═╡ 86d340e7-2afd-4ba6-96fa-2a293e38b4d9
using StatsBase

# ╔═╡ 2189b2c2-866e-478d-9e47-ad7c7d4531dc
md"""
# Single-component PhyloHD baselines and MSA comparison

The baseline reconstructions use MAP-T, 10K-dimensional hypervectors, 9-mers for
rRNA, and 5-mers for ribosomal proteins. The SSU tanglegram is rooted on the branch
separating Neomura from Bacteria.
"""

# ╔═╡ c931f199-1960-4b55-af33-d11a66bb97aa
begin
	baseline_specs = [
		(
			marker="SSU rRNA",
			short_marker="SSU",
			k=9,
			path="../data/processed/nws/panribosomal.db=ssu_set=first_vsa=mapt_d=10000_encoder=kmer_k=9_tree=NJ.nw",
		),
		(
			marker="LSU rRNA",
			short_marker="LSU",
			k=9,
			path="../data/processed/nws/panribosomal.db=lsu_set=first_vsa=mapt_d=10000_encoder=kmer_k=9_tree=NJ.nw",
		),
		(
			marker="Ribosomal proteins",
			short_marker="rProteins",
			k=5,
			path="../data/processed/nws/panribosomal.db=rps_set=all_vsa=mapt_d=10000_encoder=kmer_k=5_tree=NJ.nw",
		),
	]
	msa_specs = [
		(marker="SSU", path="../data/processed/msa/panribosomal.db=ssu_set=first.msa.nw"),
		(marker="LSU", path="../data/processed/msa/panribosomal.db=lsu_set=first.msa.nw"),
	]
end

# ╔═╡ e5d64f83-db5b-4542-a3ee-aa25a03a2246
begin
	function read_itol_strip(path)
		rows = map.(String, split.(readlines(path)[12:end]))
		Dict(
			row[1] => (color=row[2], label=replace(row[3], '_' => ' ')) for
			row in rows
		)
	end

	domain_lut = read_itol_strip("../data/processed/itol/itol-colorstrip.rank-domain.txt")
	kingdom_lut = read_itol_strip("../data/processed/itol/itol-colorstrip.rank-kingdom.txt")
	phylum_lut = read_itol_strip("../data/processed/itol/itol-colorstrip.rank-phylum_bw.txt")
	domain_colors = Dict(annotation.label => annotation.color for annotation in values(domain_lut))
end

# ╔═╡ a11fd3b5-f5a1-4d1f-99d3-918c74dc66b9
begin
	"Root a tree on the edge that separates Neomura from Bacteria."
	function root_at_neomura(tree, domain_lut)
		rooted = deepcopy(tree)
		leaves = getleaves(rooted)
		missing_taxa = setdiff(name.(leaves), keys(domain_lut))
		isempty(missing_taxa) || error("Missing domain annotations for $(join(missing_taxa, ", "))")

		neomura = filter(leaf -> domain_lut[name(leaf)].label != "Bacteria", leaves)
		bacteria = filter(leaf -> domain_lut[name(leaf)].label == "Bacteria", leaves)
		isempty(neomura) && error("The tree has no Neomura taxa")
		isempty(bacteria) && error("The tree has no bacterial taxa")

		for side in (neomura, bacteria)
			clade = reduce(NewickTree.getlca, side)
			Set(name.(getleaves(clade))) == Set(name.(side)) || continue
			newroot = NewickTree.set_outgroup!(clade)
			root_sides = Set.(name.(getleaves(child)) for child in children(newroot))
			any(==(Set(name.(neomura))), root_sides) ||
				error("Failed to place the root at the Neomura-Bacteria split")
			return BasicTreePlots.ladderize(newroot)
		end

		error("Neomura is not separated from Bacteria by one edge")
	end

	"Collapse a bifurcating root so unrooted tree metrics do not depend on root placement."
	function unroot_copy(tree)
		unrooted = deepcopy(tree)
		root = NewickTree.getroot(unrooted)
		root_children = children(root)
		length(root_children) == 2 || return unrooted

		inline_index = findfirst(child -> !isleaf(child), root_children)
		isnothing(inline_index) && return unrooted
		inline_child = root_children[inline_index]
		kept_child = root_children[3 - inline_index]
		absorbed_length = something(distance(inline_child), 0.0)
		for grandchild in children(inline_child)
			NewickTree.setdistance!(
				grandchild,
				something(distance(grandchild), 0.0) + absorbed_length,
			)
		end
		root.children = [kept_child; children(inline_child)]
		NewickTree.setdistance!(root, NaN)
		return unrooted
	end
end

# ╔═╡ d69636e2-70c0-443c-923b-6d1e40282d73
begin
	function homogeneous_groups(tree, annotation_lut)
		state = Dict{Any,Union{Nothing,String}}()
		for node in NewickTree.postwalk(tree)
			if isleaf(node)
				state[node] = annotation_lut[name(node)].label
			else
				child_groups = [state[child] for child in children(node)]
				state[node] = if !any(isnothing, child_groups) && allequal(child_groups)
					only(unique(child_groups))
				else
					nothing
				end
			end
		end
		return state
	end

	function convex_hull(points)
		hull_points = unique(Point2f.(points))
		length(hull_points) <= 1 && return hull_points
		sort!(hull_points; by=point -> (point[1], point[2]))
		cross(origin, a, b) =
			(a[1] - origin[1]) * (b[2] - origin[2]) -
			(a[2] - origin[2]) * (b[1] - origin[1])

		lower = Point2f[]
		for point in hull_points
			while length(lower) >= 2 && cross(lower[end - 1], lower[end], point) <= 0
				pop!(lower)
			end
			push!(lower, point)
		end
		upper = Point2f[]
		for point in Iterators.reverse(hull_points)
			while length(upper) >= 2 && cross(upper[end - 1], upper[end], point) <= 0
				pop!(upper)
			end
			push!(upper, point)
		end
		pop!(lower)
		pop!(upper)
		return append!(lower, upper)
	end

	function treehilight_convex!(
		axis,
		tree_plot,
		tree,
		annotation_lut,
		groups,
		group_colors;
		alpha=0.2,
	)
		state = homogeneous_groups(tree, annotation_lut)
		node_order = collect(PreOrderDFS(tree))
		parent_of = Dict(child => node for node in node_order for child in children(node))
		node_points = tree_plot.nodepoints[]
		branch_segments = tree_plot.branchsegments[]
		xpadding = 0.05 * tree_plot.maxtreedepth[]
		ypadding = 2
		angles = range(0, 2pi; length=32)[1:(end - 1)]

		for group in groups
			points = Point2f[]
			for (node, segment) in zip(node_order, branch_segments)
				state[node] == group || continue
				parent = get(parent_of, node, nothing)
				if !isnothing(parent) && state[parent] == group
					append!(points, Point2f.(filter(point -> all(isfinite, point), segment)))
				end
				push!(points, Point2f(node_points[node]))
			end
			isempty(points) && continue
			padded_points = [
				point + Point2f(xpadding * cos(angle), ypadding * sin(angle)) for
				point in points for angle in angles
			]
			hull_plot = poly!(
				axis,
				convex_hull(padded_points);
				color=(group_colors[group], alpha),
				strokewidth=0,
			)
			translate!(hull_plot, 0, 0, -1)
		end
		return tree_plot
	end

	function tangle_lines!(axis, left_taxa, right_taxa, color_lut; linewidth=0.5, alpha=0.25)
		Set(left_taxa) == Set(right_taxa) || error("Tanglegram trees have different taxa")
		right_positions = Dict(taxon => index for (index, taxon) in enumerate(right_taxa))
		for (left_position, taxon) in enumerate(left_taxa)
			lines!(
				axis,
				[0, 1],
				[left_position, right_positions[taxon]];
				color=(color_lut[taxon].color, alpha),
				linewidth,
			)
		end
		return axis
	end

	function tanglegram!(
		layout,
		phylohd,
		msa,
		quartet_distance,
		kingdom_lut,
		domain_lut,
		domain_colors,
	)
		#=
		Label(
			layout[2, 1:3],
			"Normalized quartet distance = $(round(quartet_distance; digits=3))";
			fontsize=10,
		)
		=#

		phylohd_axis = Axis(
			layout[1, 1];
			subtitle="PhyloHD",
			#titlesize=13,
			#xlabel="Distance",
			xlabelsize=11,
			xticks=(0:1),
			xticklabelsize=10,
			xtrimspine=true,
			xgridvisible=false,
			limits = (nothing, nothing, -10, nothing)
		)
		tangle_axis = Axis(layout[1, 2])
		msa_axis = Axis(
			layout[1, 3];
			subtitle="MSA",
			xreversed=true,
			#titlesize=13,
			#xlabel="Distance",
			xlabelsize=11,
			xticks=(0:1),
			xticklabelsize=10,
			xtrimspine=true,
			xgridvisible=false,
			limits = (nothing, nothing, -10, nothing)
		)


		# Build an invisible tree first so the hulls can be drawn behind the visible branches.
		phylohd_geometry = treeplot!(
			phylohd_axis,
			phylohd;
			layoutstyle=:dendrogram,
			branchwidth=0,
			branchcolor=:transparent,
		)
		msa_geometry = treeplot!(
			msa_axis,
			msa;
			layoutstyle=:dendrogram,
			branchwidth=0,
			branchcolor=:transparent,
		)
		highlighted_domains = ("Archaea", "Bacteria", "Eukaryota")
		treehilight_convex!(
			phylohd_axis,
			phylohd_geometry,
			phylohd,
			domain_lut,
			highlighted_domains,
			domain_colors,
		)
		treehilight_convex!(
			msa_axis,
			msa_geometry,
			msa,
			domain_lut,
			highlighted_domains,
			domain_colors,
		)

		phylohd_plot = treeplot!(
			phylohd_axis,
			phylohd;
			layoutstyle=:dendrogram,
			branchwidth=0.5,
			branchcolor=map(PreOrderDFS(phylohd)) do node
				colors = unique(kingdom_lut[name(leaf)].color for leaf in getleaves(node))
				length(colors) == 1 ? only(colors) : :black
			end,
		)
		msa_plot = treeplot!(
			msa_axis,
			msa;
			layoutstyle=:dendrogram,
			branchwidth=0.5,
			branchcolor=map(PreOrderDFS(msa)) do node
				colors = unique(kingdom_lut[name(leaf)].color for leaf in getleaves(node))
				length(colors) == 1 ? only(colors) : :black
			end,
		)

		tangle_lines!(
			tangle_axis,
			name.(getleaves(phylohd)),
			name.(getleaves(msa)),
			kingdom_lut,
		)

		nleaves = length(getleaves(phylohd))
		for axis in (phylohd_axis, tangle_axis, msa_axis)
			ylims!(axis, -50, nleaves + 0.5)
		end
		xlims!(tangle_axis, 0, 1)
		hideydecorations!.([phylohd_axis, msa_axis])
		for axis in (phylohd_axis, msa_axis)
			hidespines!(axis, :l, :r, :t)
		end
		hidedecorations!(tangle_axis)
		hidespines!(tangle_axis)
		colgap!(layout, 0)
		colsize!(layout, 1, Relative(0.33))
		colsize!(layout, 2, Relative(0.33))
		colsize!(layout, 3, Relative(0.33))
		return (phylohd_axis, tangle_axis, msa_axis)
	end
end

# ╔═╡ 3c4be758-1d8a-4387-a18b-264ff89da3bd
begin
	baseline_trees = NewickTree.readnw.(readline.(getproperty.(baseline_specs, :path)))
	phylohd_ssu_tree = root_at_neomura(first(baseline_trees), domain_lut)
	msa_trees = map(msa_specs) do spec
		root_at_neomura(NewickTree.readnw(readline(spec.path)), domain_lut)
	end
	marker_names = getproperty.(msa_specs, :marker)
end

# ╔═╡ 96070093-e80a-4354-a756-7e87e4eff597
begin
	baseline_labels = ["$(spec.marker)" for spec in baseline_specs]
	baseline_sublabels = ["$(spec.k)-mer" for spec in baseline_specs]
	mapt_10k_tree_files = sort!(filter(readdir("../data/processed/nws"; join=true)) do path
		endswith(path, ".nw") && occursin("_vsa=mapt_d=10000_", basename(path)) &&
			!occursin("+", basename(path))
	end)
end

# ╔═╡ 767315a0-7a94-4784-8134-57738bcb8400
begin
	function threaded_pairwise(metric, trees)
		n = length(trees)
		distances = zeros(Float64, n, n)
		pairs = [(row, column) for column in 2:n for row in 1:(column - 1)]
		Threads.@threads :dynamic for pair_index in eachindex(pairs)
			row, column = pairs[pair_index]
			value = metric(trees[row], trees[column])
			distances[row, column] = value
			distances[column, row] = value
		end
		return distances
	end

	function threaded_cross_distances(metric, left_trees, right_trees)
		distances = Matrix{Float64}(undef, length(left_trees), length(right_trees))
		indices = collect(CartesianIndices(distances))
		Threads.@threads :dynamic for index_index in eachindex(indices)
			index = indices[index_index]
			distances[index] = metric(left_trees[index[1]], right_trees[index[2]])
		end
		return distances
	end

	unrooted_msa = unroot_copy.(msa_trees)
	unrooted_baselines = unroot_copy.(baseline_trees)
	unrooted_all_phylohd =
		unroot_copy.(NewickTree.readnw.(readline.(mapt_10k_tree_files)))
	quartet_metric = QuartetDistance(; normalize=true)

	reference_taxa = Set(name.(getleaves(first(unrooted_msa))))
	all(
		tree -> Set(name.(getleaves(tree))) == reference_taxa,
		[unrooted_msa; unrooted_all_phylohd],
	) || error("The MAP-T 10K and MSA trees do not share one taxon set")

	all_phylohd_quartet = threaded_pairwise(quartet_metric, unrooted_all_phylohd)
	msa_phylohd_quartet = threaded_cross_distances(
		quartet_metric,
		unrooted_msa,
		unrooted_all_phylohd,
	)
	phylohd_quartet = [
		all_phylohd_quartet[row, column] for row in axes(all_phylohd_quartet, 1) for
		column in (row + 1):size(all_phylohd_quartet, 2)
	]
	msa_phylohd_quartet_values = vec(msa_phylohd_quartet)
	msa_ssu_phylohd_ssu_quartet = quartet_metric(unrooted_msa[1], unrooted_baselines[1])
	msa_ssu_lsu_quartet = quartet_metric(unrooted_msa[1], unrooted_msa[2])
end

# ╔═╡ 1b6ee036-c121-479f-aa37-4e1f58439840
let
	px = 250
	figure = Figure(size=(3px, 2px))
	baseline_layout = GridLayout(figure[1, 1])
	tanglegram_layout = GridLayout(figure[1, 2])
	#distribution_layout = GridLayout(figure[2, 1])

	# Unrooted plots
	baseline_axes = map(eachindex(baseline_trees)) do index
		axis = Axis(
			baseline_layout[(index+1)÷2-1, (index+1)%2+1];
			subtitle=baseline_specs[index].short_marker * " ($(baseline_specs[index].k)mer)",
			#titlesize=11,
			#subtitlesize=8,
			aspect=1,
			xautolimitmargin=(0.04, 0.04),
			yautolimitmargin=(0.04, 0.04),
		)
		treeplot!(
			axis,
			baseline_trees[index];
			layoutstyle=:unrooted_dendrogram,
			branchwidth=1,
			branchcolor=map(PreOrderDFS(baseline_trees[index])) do node
				colors = unique(phylum_lut[name(leaf)].color for leaf in getleaves(node))
				length(colors) == 1 ? only(colors) : :black
			end,
		)
		hidedecorations!(axis)
		hidespines!(axis)
		axis
	end
	Label(
		baseline_layout[0, 1, TopLeft()],
		"A.";
		#fontsize=20,
		font=:bold,
		padding=(0, 8, 0, 0),
	)
	Label(
		baseline_layout[0, 2, TopLeft()],
		"B.";
		#fontsize=20,
		font=:bold,
		padding=(0, 8, 0, 0),
	)
	Label(
		baseline_layout[1, 1, TopLeft()],
		"C.";
		#fontsize=20,
		font=:bold,
		padding=(0, 8, 0, 0),
	)

	# Tanglegram
	domain_order = ["Bacteria","Archaea", "Eukaryota"]
	tanglegram!(
		tanglegram_layout,
		phylohd_ssu_tree,
		msa_trees[1],
		msa_ssu_phylohd_ssu_quartet,
		kingdom_lut,
		domain_lut,
		domain_colors,
	)
	Label(
		tanglegram_layout[1, 1, TopLeft()],
		"E.";
		#fontsize=20,
		font=:bold,
		padding=(0, 8, 0, 0),
	)
	Legend(
		figure[2, :],
		[
			PolyElement(color=(domain_colors[domain], 0.25), strokewidth=0) for
			domain in domain_order
		],
		domain_order,
		"Domain";
		orientation=:horizontal,
		titleposition=:left,
		framevisible=false,
		#labelsize=9,
		#patchsize=(14, 8),
		tellwidth=false,
	)

	# Distribution
	distribution_values = [phylohd_quartet; msa_phylohd_quartet_values; msa_ssu_lsu_quartet]
	distance_minimum, distance_maximum = extrema(distribution_values)
	distance_padding = max(0.01, 0.10 * (distance_maximum - distance_minimum))
	distribution_axis = Axis(
		baseline_layout[1, 2];
		ylabel="nQuartet distance",
		ylabelsize=11,
		yticklabelsize=9,
		yticks=LinearTicks(3),
		xticks=(1:2, ["PhyloHD\nvs PhyloHD", "MSA\nvs PhyloHD"]),
		xticklabelsize=9,
		xgridvisible=false,
		aspect=1,
		limits=(
			0.45,
			2.55,
			-0.05, #max(0, distance_minimum - distance_padding),
			0.55 #min(1, distance_maximum + distance_padding),
		),
	)

	for (position, values, color) in zip(
		1:2,
		(phylohd_quartet, msa_phylohd_quartet_values),
		(colorant"#0072B2", colorant"#D55E00"),
	)
		violin!(
			distribution_axis,
			fill(position, length(values)),
			values;
			datalimits=extrema,
			scale=:width,
			width=0.78,
			color=(color, 0.30),
			strokecolor=color,
			strokewidth=0.8,
		)
		boxplot!(
			distribution_axis,
			fill(position, length(values)),
			values;
			width=0.18,
			show_outliers=false,
			color=(:white, 0.88),
			strokecolor=color,
			whiskercolor=color,
			mediancolor=color,
		)
		offsets = range(-0.11, 0.11; length=length(values))
		scatter!(
			distribution_axis,
			position .+ offsets,
			values;
			color,
			markersize=4,
		)
	end
	hlines!(
		distribution_axis,
		[msa_ssu_lsu_quartet];
		color=:black,
		linestyle=:dash,
		linewidth=1.5,
	)
	Label(
		baseline_layout[1, 2, TopLeft()],
		"D.";
		#fontsize=20,
		font=:bold,
		padding=(0, 8, 0, 0),
	)
	Legend(
		baseline_layout[1, 2],
		[LineElement(color=:black, linestyle=:dash, linewidth=1.5)],
		["SSU vs LSU (MSA)"];
		orientation=:horizontal,
		framevisible=false,
		labelsize=9,
		tellwidth=false,
		tellheight=false,
		  valign =:top,
		halign=:center
	)

	colsize!(figure.layout, 1, Relative(0.60))
	colsize!(figure.layout, 2, Relative(0.40))
	colgap!(figure.layout, 0)

	save("../papers/figures/fig-msa-vs-phylohd-tanglegrams.svg", figure)
	save("../papers/figures/fig-msa-vs-phylohd-tanglegrams.png", figure)
	figure
end

# ╔═╡ d28f512d-2820-409e-967f-b295a8ca99d1
msa_phylohd_quartet |> vec |> StatsBase.mean_and_std

# ╔═╡ d2ef15d6-09a7-4e19-ba0f-d81da6bb70b6
phylohd_quartet |> vec |> StatsBase.mean_and_std

# ╔═╡ b74f7153-baed-45ce-b199-631bf7316252
msa_ssu_lsu_quartet #|> vec |> StatsBase.mean_and_std

# ╔═╡ Cell order:
# ╠═2c2cba4f-0f64-4b3b-8f4a-33a2261b8847
# ╟─2189b2c2-866e-478d-9e47-ad7c7d4531dc
# ╠═c931f199-1960-4b55-af33-d11a66bb97aa
# ╠═e5d64f83-db5b-4542-a3ee-aa25a03a2246
# ╠═a11fd3b5-f5a1-4d1f-99d3-918c74dc66b9
# ╠═d69636e2-70c0-443c-923b-6d1e40282d73
# ╠═3c4be758-1d8a-4387-a18b-264ff89da3bd
# ╠═96070093-e80a-4354-a756-7e87e4eff597
# ╠═767315a0-7a94-4784-8134-57738bcb8400
# ╠═1b6ee036-c121-479f-aa37-4e1f58439840
# ╠═86d340e7-2afd-4ba6-96fa-2a293e38b4d9
# ╠═d28f512d-2820-409e-967f-b295a8ca99d1
# ╠═d2ef15d6-09a7-4e19-ba0f-d81da6bb70b6
# ╠═b74f7153-baed-45ce-b199-631bf7316252

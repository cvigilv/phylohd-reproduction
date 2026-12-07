### A Pluto.jl notebook ###
# v0.20.24

using Markdown
using InteractiveUtils

# ╔═╡ 611967b0-a5f2-11f1-a3e5-390ada2794ed
begin
	using Pkg
	Pkg.activate("..")
	using CSV, DataFrames, Chain
	using CairoMakie, AlgebraOfGraphics, Colors, ColorSchemes
	using Statistics
	using NewickTree
	using AbstractTrees
	using PhyloDistances
	using BasicTreePlots

	const PhyloHD = include("../src/PhyloHD.jl")
	const PhyloTrees = include("../src/PhyloTrees.jl")
end

# ╔═╡ ccc19dea-6fcc-4a50-a01d-fe8e1fb34b3e
begin
	df = CSV.read("../data/processed/stats/monophyly.csv", DataFrame)
	filter!(r -> r.vsa != "bsc", df)
end

# ╔═╡ f44f8cb3-2363-4d43-9aa1-8de6b0d0a52c
begin
	phylum_lut = let
		rows = map.(
			String,
			split.(readlines("../data/processed/itol/itol-colorstrip.rank-phylum.txt")[12:end]),
		)
		Dict(row[1] => (color=row[2], label=row[3]) for row in rows)
	end
	lut = Dict(taxon => annotation.color for (taxon, annotation) in phylum_lut)
end

# ╔═╡ 31adac24-b3db-4b00-bff9-e3358d8f7603
phylum2_lut = let
	rows = map.(
		String,
		split.(readlines("../data/processed/itol/itol-colorstrip.rank-kingdom.txt")[12:end]),
	)
	Dict(row[1] => (color=row[2], label=row[3]) for row in rows)
end

# ╔═╡ 34a47127-ffef-4dca-bb71-d71314d44ec1
lut_dom = let
	rows = map.(String, split.(readlines("../data/processed/itol/itol-colorstrip.rank-domain.txt")[12:end]))
	Dict(row[1] => (color=row[2], label=row[3]) for row in rows)
end

# ╔═╡ cd610baa-d149-401e-a1ea-e6aec217a6cf
lut_kingdom = let
	rows = map.(
		String,
		split.(readlines("../data/processed/itol/itol-colorstrip.rank-kingdom.txt")[12:end]),
	)
	Dict(row[1] => (color=row[2], label=row[3]) for row in rows)
end

# ╔═╡ a8e84d5b-d018-41bb-a50d-29afba588e02
class_lut = let
	rows = map.(
		String,
		split.(readlines("../data/processed/itol/itol-colorstrip.rank-class.txt")[12:end]),
	)
	Dict(row[1] => (color=row[2], label=row[3]) for row in rows)
end

# ╔═╡ 7d00214e-1b82-41d3-b286-6e792ab354fc
# ╠═╡ disabled = true
#=╠═╡
best = (sort ∘ readnw ∘ readline)((sort(df, :agreement_phylum) |> last).filename)
  ╠═╡ =#

# ╔═╡ bd364d12-225a-4421-9448-49546d2d5a2b
best = (sort ∘ readnw ∘ readline)("../data/processed/bootstrap/tree=replicates_db=ssu+lsu+rps_set=first+first+all_vsa=mapi_d=100000_encoder=kmer_k=16+16+5.nwk.suptree")

# ╔═╡ 0627deda-4b96-44e9-ac66-e800371d572c
domain_clades = map(("Archaea", "Eukaryota")) do domain
	candidates = [
		node for node in PreOrderDFS(best) if
		all(leaf -> lut_dom[name(leaf)].label == domain, getleaves(node))
	]
	isempty(candidates) && error("No $domain clade found")
	node = argmax(candidate -> length(getleaves(candidate)), candidates)
	domain_tip_count = count(leaf -> lut_dom[name(leaf)].label == domain, getleaves(best))
	length(getleaves(node)) == domain_tip_count || error("$domain is not monophyletic")
	(node=node, label=domain, color=lut_dom[name(first(getleaves(node)))].color)
end

# ╔═╡ 2c692a9a-8ee9-4da0-b655-f59f03539ae6
phylum_clades = let
	pure_clades = map(PreOrderDFS(best)) do node
		leaves = getleaves(node)
		phyla = unique([phylum_lut[name(leaf)].label for leaf in leaves])
		length(phyla) == 1 && only(phyla) != "-" || return nothing
		phylum = only(phyla)
		(
			node=node,
			label=replace(phylum, '_' => ' '),
			color=phylum_lut[name(first(leaves))].color,
			tip_count=length(leaves),
		)
	end
	filter!(!isnothing, pure_clades)
	filter!(x -> x.tip_count > 2, pure_clades)
	sort!(pure_clades; by=clade -> (-clade.tip_count, clade.label))

	largest = eltype(pure_clades)[]
	seen = Set{String}()
	for clade in pure_clades
		clade.label in seen && continue
		push!(largest, clade)
		push!(seen, clade.label)
	end
	map(largest) do clade
		organism_count = count(getleaves(best)) do leaf
			replace(phylum_lut[name(leaf)].label, '_' => ' ') == clade.label
		end
		merge(clade, (; organism_count))
	end
end

# ╔═╡ a13ea5a6-83ea-4c2d-b9ea-06c1fe6cd7d9
begin
	function last_common_ancestor(a, b)
		ancestors = Set{Any}()
		while !isnothing(a)
			push!(ancestors, a)
			a = NewickTree.parent(a)
		end
		while !isnothing(b)
			b in ancestors && return b
			b = NewickTree.parent(b)
		end
		error("Nodes do not belong to the same tree")
	end

	function last_common_ancestor(nodes)
		isempty(nodes) && throw(ArgumentError("Cannot find a common ancestor of an empty collection"))
		reduce(last_common_ancestor, nodes)
	end

	# Treat several clade roots as children of a synthetic common ancestor. This lets
	# treecladelabel! span a group that crosses the arbitrary root of an unrooted tree.
	struct GroupedClade{T}
		roots::Vector{T}
	end
	AbstractTrees.children(clade::GroupedClade) = clade.roots

	function BasicTreePlots.treecladelabel!(
			treeplot::Makie.Plot{BasicTreePlots.treeplot},
			nodes::AbstractVector{<:NewickTree.Node};
			label,
			kwargs...,
		)
		grouped_clade = GroupedClade(collect(nodes))
		nodepoints = copy(treeplot.nodepoints[])
		nodepoints[grouped_clade] = nodepoints[last_common_ancestor(nodes)]
		return BasicTreePlots.treecladelabel!(
			nodepoints;
			branchsegments=treeplot.branchsegments,
			tree=treeplot.tree,
			treelayoutstyle=treeplot.layoutstyle,
			cladelabels=[grouped_clade => label],
			kwargs...,
		)
	end
end

# ╔═╡ 4996b04e-cc00-4f17-9d85-22b041acde6c
let
	f = Figure(size=(800, 800))
	ax = Axis(
		f[1, 1],
		aspect=DataAspect(),
		xautolimitmargin=(0.12, 0.12),
		yautolimitmargin=(0.12, 0.12),
	)
	t = treeplot!(
		ax,
		best,
		layoutstyle=:unrooted_dendrogram,
		branchcolor=map(PreOrderDFS(best)) do n
			if isleaf(n)
				lut[name(n)]
			else
				cladecolors = unique([lut[name(c)] for c in getleaves(n)])
				length(cladecolors) > 1 ? :gray : only(cladecolors)
			end
		end,
	)

	plot_scale = t.maxtreedepth[]
	for clade in domain_clades
		treehilight!(
			t;
			nodes=[clade.node],
			color=clade.color,
			alpha=0.2,
			padding=0.02 * plot_scale,
		)
	end
	
	# Labels
	treecladelabel!(
		t;
		cladelabels=[domain_clades[1].node => domain_clades[1].label],
		color=domain_clades[1].color,
		lineoffset=0.06 * plot_scale,
		linepadding=0.02 * plot_scale,
		labelfont=:bold,
		labelfontsize=16,
		labeloffset=(-20, 5),
	)
	treecladelabel!(
		t;
		cladelabels=[domain_clades[2].node => domain_clades[2].label],
		color=domain_clades[2].color,
		lineoffset=0.06 * plot_scale,
		linepadding=0.02 * plot_scale,
		labelfont=:bold,
		labelfontsize=16,
		labelrotation=deg2rad(90),
		labeloffset=(-0, 5),
	)
	

	hidespines!(ax)
	hidedecorations!(ax)
	f
end

# ╔═╡ d19f4384-b196-46c6-8209-cbbbf067a572
highlighted_groups = let
	parent_lut = Dict{Any,Any}()
	for node in PreOrderDFS(best), child in children(node)
		parent_lut[child] = node
	end

	function maximal_pure_nodes(predicate)
		pure = Dict(
			node => all(predicate, getleaves(node)) for node in PreOrderDFS(best)
		)
		nodes = [
			node for node in PreOrderDFS(best) if pure[node] &&
			(!haskey(parent_lut, node) || !pure[parent_lut[node]])
		]
		sort!(nodes; by=node -> -length(getleaves(node)))
	end

	phylum(leaf) = phylum_lut[name(leaf)].label
	class(leaf) = class_lut[name(leaf)].label
	asgard_classes = Set([
		"Candidatus_Heimdallarchaeia_(ex_Rinke_et_al._2021)_(nom._nud.)",
		"Candidatus_Odinarchaeia",
		"Promethearchaeia",
	])
	pvc_phyla = Set([
		"Planctomycetota",
		"Verrucomicrobiota",
		"Chlamydiota",
		"Lentisphaerota",
		"Kiritimatiellota",
	])
	# These ecological categories are polyphyletic; use representative major lineages.
	extremophile_phyla = Set([
		"Aquificota",
		"Thermotogota",
		"Deinococcota",
		"Thermoproteota",
		"Thermoplasmatota",
	])
	chemolithotroph_phyla = Set(["Nitrososphaerota", "Nitrospirota", "Nitrospinota"])
	chemolithotroph_classes = Set(["Acidithiobacillia", "Hydrogenophilia"])

	definitions = [
		(
			label="Alphaproteobacteria",
			color="#007FB1",
			predicate=leaf -> class(leaf) == "Alphaproteobacteria",
		),
		(
			label="Betaproteobacteria",
			color="#008C00",
			predicate=leaf -> class(leaf) == "Betaproteobacteria",
		),
		(
			label="Gammaproteobacteria",
			color="#00008B",
			predicate=leaf -> class(leaf) == "Gammaproteobacteria",
		),
		(
			label="Asgard archaea",
			color="#6F4CD0",
			predicate=leaf -> class(leaf) in asgard_classes,
		),
		(
			label="PVC superphylum",
			color="#00919B",
			predicate=leaf -> phylum(leaf) in pvc_phyla,
		),
		(
			label="Extremophiles",
			color="#C44E52",
			predicate=leaf -> phylum(leaf) in extremophile_phyla || class(leaf) == "Halobacteria",
		),
		#=
		(
			label="Chemolithotrophs",
			color="#8A6D00",
			predicate=leaf -> phylum(leaf) in chemolithotroph_phyla ||
				class(leaf) in chemolithotroph_classes,
		),
		=#
	]

	groups = map(definitions) do definition
		nodes = maximal_pure_nodes(definition.predicate)
		isempty(nodes) && error("No $(definition.label) clade found")
		(
			label=definition.label,
			color=definition.color,
			nodes=nodes,
			label_node=first(nodes),
			tip_count=sum(node -> length(getleaves(node)), nodes),
		)
	end

	domains = map(domain_clades) do clade
		(
			label=clade.label == "Eukaryota" ? "Eukarya" : clade.label,
			color=clade.color,
			nodes=[clade.node],
			label_node=clade.node,
			tip_count=length(getleaves(clade.node)),
		)
	end
	vcat(collect(domains), groups)
end

# ╔═╡ bb3d7be8-5982-4023-bc00-dc1682c0ecaa
let # Main figure
	f = Figure(size=(1400, 1000))
	ax = Axis(
		f[1, 1],
		aspect=DataAspect(),
		xautolimitmargin=(0.2, 0.2),
		yautolimitmargin=(0.2, 0.25),
		xticks=(-2:-1, string.([0,1])),
		xticklabelsize=24,
		xtrimspine=true,
		xgridvisible=false,
		ygridvisible=false,
		spinewidth=3,
		xticksize=10,
		xtickwidth=3,
		yticksvisible=false,
		yticklabelsvisible=false
	)
	t = treeplot!(
		ax,
		best;
		layoutstyle=:unrooted_dendrogram,
		branchcolor=map(PreOrderDFS(best)) do n
			if isleaf(n)
				lut[name(n)]
			else
				cladecolors = unique([lut[name(c)] for c in getleaves(n)])
				length(cladecolors) > 1 ? :gray : only(cladecolors)
			end
		end,
		rotation=-deg2rad(77)
	)

	treescatter!(
		t, 
		color=map(PreOrderDFS(best)) do n
			if isleaf(n)
				(:black, 0)
			else
				s = NewickTree.support(n)
				if s > 70
					(:black, s/200)
				else
					(:black, 0)
				end
			end
		end,
		colormap=:Greys,
		nan_color=(:black, 0.0)
	)
	
	nodepoints = t.nodepoints[]
	tree_center = nodepoints[best]
	tree_radius = maximum(point -> hypot((point - tree_center)...), values(nodepoints))
	for clade in domain_clades
		treehilight!(
			t;
			nodes=[clade.node],
			color=clade.color,
			alpha=0.2,
			padding=0.0,
		)
	end

	min_organism_count, max_organism_count = extrema(
		clade.organism_count for clade in phylum_clades
	)
	log_count_span = log(max_organism_count) - log(min_organism_count)
	labels = map(phylum_clades) do clade
		leafpoints = [nodepoints[leaf] for leaf in getleaves(clade.node)]
		centroid = sum(leafpoints) / length(leafpoints)
		clade_root = nodepoints[clade.node]
		toward_root = clade_root - centroid
		if iszero(hypot(toward_root...))
			toward_root = tree_center - centroid
		end
		outward = -toward_root / hypot(toward_root...)
		clade_extent = maximum(leafpoints) do point
			sum((point - clade_root) .* outward)
		end
		anchor = clade_root + (clade_extent + 0.015 * tree_radius) * outward
		rotation = mod(atan(toward_root[2], toward_root[1]) + π / 2, π) - π / 2
		baseline = (cos(rotation), sin(rotation))
		alignment = sum(baseline .* outward) > 0 ? :left : :right
		fontsize = if iszero(log_count_span)
			8.0
		else
			8.0 + 16.0 * (log(clade.organism_count) - log(min_organism_count)) / log_count_span
		end
		(clade=clade, anchor=anchor, rotation=rotation, alignment=alignment, fontsize=fontsize)
	end

	for label in labels
		treelabels!(
			t;
			nodelabels=[
				label.clade.node => rich(label.clade.label; color=label.clade.color),
			],
			depth=(node, position) -> label.anchor,
			font=:regular,
			fontsize=label.fontsize,
			labelrotation=label.rotation,
			labelalign=(label.alignment, :center),
			labeloffset=(0, 0),
			guidesvisible=false,
		)
	end

	pvc_group = only(group for group in highlighted_groups if group.label == "PVC superphylum")
	treecladelabel!(
		t,
		pvc_group.nodes;
		label="PVC\nsuperphylum",
		color=:black,
		lineoffset=0.2 * tree_radius,
		linepadding=0.015 * tree_radius,
		labelfont=:bold,
		labelfontsize=16,
		labelrotation=deg2rad(90),
		labeloffset=(0, 0),
	)

	hidespines!(ax, :l, :r, :t)
	#hidedecorations!(ax)
	save("../papers/figures/fig-tol.svg", f)
	save("../papers/figures/fig-tol.png", f)
	f
end

# ╔═╡ a2b847ee-5a05-4ac9-b8a1-32392f355b35
lut

# ╔═╡ 1cd5b6ba-2e19-4c4b-aab0-be712d3eacee
lut_dom

# ╔═╡ 5bf4160e-d7da-4eaa-9578-65b9022b0aba
let # Main figure
	f = Figure(size=(1400, 1400))
	ax = Axis(
		f[1, 1],
		aspect=DataAspect(),
		autolimitaspect = 1,
		xautolimitmargin=(0.2, 0.2),
		yautolimitmargin=(0.01, 0.01),
	)
	t = treeplot!(
		ax,
		best;
		layoutstyle=:unrooted_dendrogram,
		branchcolor=map(PreOrderDFS(best)) do n
			if isleaf(n)
				lut_kingdom[name(n)].color
			else
				cladecolors = unique([lut_kingdom[name(c)].color for c in getleaves(n)])
				length(cladecolors) > 1 ? :gray : only(cladecolors)
			end
		end,
		rotation=-deg2rad(77)
	)

	nodepoints = t.nodepoints[]
	tree_center = nodepoints[best]
	tree_radius = maximum(point -> hypot((point - tree_center)...), values(nodepoints))
	for clade in domain_clades
		treehilight!(
			t;
			nodes=[clade.node],
			color=clade.color,
			alpha=0.2,
			padding=0.02 * tree_radius,
		)
	end

	min_organism_count, max_organism_count = extrema(
		clade.organism_count for clade in phylum_clades
	)
	log_count_span = log(max_organism_count) - log(min_organism_count)
	labels = map(phylum_clades) do clade
		leafpoints = [nodepoints[leaf] for leaf in getleaves(clade.node)]
		centroid = sum(leafpoints) / length(leafpoints)
		clade_root = nodepoints[clade.node]
		toward_root = clade_root - centroid
		if iszero(hypot(toward_root...))
			toward_root = tree_center - centroid
		end
		outward = -toward_root / hypot(toward_root...)
		clade_extent = maximum(leafpoints) do point
			sum((point - clade_root) .* outward)
		end
		anchor = clade_root + (clade_extent + 0.015 * tree_radius) * outward
		rotation = mod(atan(toward_root[2], toward_root[1]) + π / 2, π) - π / 2
		baseline = (cos(rotation), sin(rotation))
		alignment = sum(baseline .* outward) > 0 ? :left : :right
		fontsize = if iszero(log_count_span)
			8.0
		else
			8.0 + 16.0 * (log(clade.organism_count) - log(min_organism_count)) / log_count_span
		end
		(clade=clade, anchor=anchor, rotation=rotation, alignment=alignment, fontsize=fontsize)
	end

	for label in labels
		treelabels!(
			t;
			nodelabels=[
				label.clade.node => rich(label.clade.label; color=label.clade.color),
			],
			depth=(node, position) -> label.anchor,
			font=:regular,
			fontsize=label.fontsize,
			labelrotation=label.rotation,
			labelalign=(label.alignment, :center),
			labeloffset=(0, 0),
			guidesvisible=false,
		)
	end

	pvc_group = only(group for group in highlighted_groups if group.label == "PVC superphylum")
	treecladelabel!(
		t,
		pvc_group.nodes;
		label="PVC\nsuperphylum",
		color=:black,
		lineoffset=0.2 * tree_radius,
		linepadding=0.015 * tree_radius,
		labelfont=:bold,
		labelfontsize=16,
		labelrotation=deg2rad(90),
		labeloffset=(0, 0),
	)

	#hidespines!(ax)
	#hidedecorations!(ax)
	#save("../papers/figures/fig-tol.svg", f)
	#save("../papers/figures/fig-tol.png", f)
	f
end

# ╔═╡ e2c0934f-5449-450c-82c9-4965f106fbf6
let
	f = Figure(size=(1400, 1400))
	ax = Axis(
		f[1, 1],
		aspect=DataAspect(),
		xautolimitmargin=(0.2, 0.2),
		yautolimitmargin=(0.2, 0.2),
	)
	t = treeplot!(
		ax,
		best,
		layoutstyle=:unrooted_dendrogram,
		branchcolor=map(PreOrderDFS(best)) do node
			domain_colors = unique([
				lut_dom[name(leaf)].color for leaf in getleaves(node)
			])
			length(domain_colors) == 1 ? only(domain_colors) : "#777777"
		end,
	)

	nodepoints = t.nodepoints[]
	tree_center = nodepoints[best]
	tree_radius = maximum(point -> hypot((point - tree_center)...), values(nodepoints))
	for (index, group) in enumerate(highlighted_groups)
		treehilight!(
			t;
			nodes=group.nodes,
			color=group.color,
			alpha=index <= length(domain_clades) ? 0.12 : 0.24,
			padding=(index <= length(domain_clades) ? 0.01 : 0.01) * tree_radius,
			strokewidth=0,
		)
	end

	min_tip_count, max_tip_count = extrema(group.tip_count for group in highlighted_groups)
	log_count_span = log(max_tip_count) - log(min_tip_count)
	labels = map(highlighted_groups) do group
		leafpoints = [nodepoints[leaf] for leaf in getleaves(group.label_node)]
		centroid = sum(leafpoints) / length(leafpoints)
		clade_root = nodepoints[group.label_node]
		toward_root = clade_root - centroid
		if iszero(hypot(toward_root...))
			toward_root = tree_center - centroid
		end
		outward = -toward_root / hypot(toward_root...)
		clade_extent = maximum(leafpoints) do point
			sum((point - clade_root) .* outward)
		end
		anchor = clade_root + (clade_extent + 0.02 * tree_radius) * outward
		rotation = mod(atan(toward_root[2], toward_root[1]) + π / 2, π) - π / 2
		baseline = (cos(rotation), sin(rotation))
		alignment = sum(baseline .* outward) > 0 ? :left : :right
		fontsize = if iszero(log_count_span)
			8.0
		else
			8.0 + 8.0 * (log(group.tip_count) - log(min_tip_count)) / log_count_span
		end
		(
			group=group,
			anchor=anchor,
			rotation=rotation,
			alignment=alignment,
			fontsize=fontsize,
		)
	end

	for label in labels
		treelabels!(
			t;
			nodelabels=[
				label.group.label_node => rich(label.group.label; color=label.group.color),
			],
			depth=(node, position) -> label.anchor,
			font=:regular,
			fontsize=label.fontsize,
			labelrotation=label.rotation,
			labelalign=(label.alignment, :center),
			labeloffset=(0, 0),
			guidesvisible=false,
		)
	end

	hidespines!(ax)
	hidedecorations!(ax)
	save("../papers/figures/fig-tol-highlights.svg", f)
	save("../papers/figures/fig-tol-highlights.png", f)
	f
end

# ╔═╡ Cell order:
# ╠═611967b0-a5f2-11f1-a3e5-390ada2794ed
# ╠═ccc19dea-6fcc-4a50-a01d-fe8e1fb34b3e
# ╠═f44f8cb3-2363-4d43-9aa1-8de6b0d0a52c
# ╠═31adac24-b3db-4b00-bff9-e3358d8f7603
# ╠═34a47127-ffef-4dca-bb71-d71314d44ec1
# ╠═cd610baa-d149-401e-a1ea-e6aec217a6cf
# ╠═a8e84d5b-d018-41bb-a50d-29afba588e02
# ╠═7d00214e-1b82-41d3-b286-6e792ab354fc
# ╠═bd364d12-225a-4421-9448-49546d2d5a2b
# ╠═0627deda-4b96-44e9-ac66-e800371d572c
# ╠═4996b04e-cc00-4f17-9d85-22b041acde6c
# ╠═2c692a9a-8ee9-4da0-b655-f59f03539ae6
# ╠═d19f4384-b196-46c6-8209-cbbbf067a572
# ╠═a13ea5a6-83ea-4c2d-b9ea-06c1fe6cd7d9
# ╠═bb3d7be8-5982-4023-bc00-dc1682c0ecaa
# ╠═a2b847ee-5a05-4ac9-b8a1-32392f355b35
# ╠═1cd5b6ba-2e19-4c4b-aab0-be712d3eacee
# ╠═5bf4160e-d7da-4eaa-9578-65b9022b0aba
# ╠═e2c0934f-5449-450c-82c9-4965f106fbf6

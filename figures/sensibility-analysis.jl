### A Pluto.jl notebook ###
# v0.20.24

using Markdown
using InteractiveUtils

# ╔═╡ 11e3a4f0-5032-11f1-99ba-c3e05ccf2535
begin
	using Pkg
	Pkg.activate("..")
	using CSV, DataFrames, Chain
	using CairoMakie, AlgebraOfGraphics, Colors, ColorSchemes
	using Statistics
	using NewickTree
	using AbstractTrees
	using PhyloDistances

	const PhyloHD = include("../src/PhyloHD.jl")
	const PhyloTrees = include("../src/PhyloTrees.jl")
end

# ╔═╡ 1308c45d-f97d-45f3-b18e-e92b73464121
using StatsBase

# ╔═╡ 6927888f-f43c-45da-a3ce-886db4a48f77
vsas =["MAP-B", "MAP-T","MAP-I"]

# ╔═╡ e4c5a830-a872-485f-91f0-12d30666a511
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

# ╔═╡ b351023e-2227-4667-ac30-075bf58e89c9
function interpret_db(r)
	mapper = (
		"ssu" => "SSU",
		"lsu" => "LSU",
		"rps" => "rProteins"
	)
	return replace(r.db, mapper...)
	#=
	if r.db == "ssu+lsu+rps"
		return "Ribosome"
	elseif r.db == "rps"
		return "rProteins"
	else
		return uppercase(r.db)
	end
	=#
end

# ╔═╡ b9b978ae-ce67-447d-8bb6-62757a9158af
begin
	df = CSV.read("../data/processed/stats/monophyly.csv", DataFrame)
	filter!(r -> r.vsa != "bsc", df)
	df.realvsa = map(interpret_vsa, eachrow(df))
	df.realdb = map(interpret_db, eachrow(df))
end

# ╔═╡ cbc1c2c7-7258-406d-8c8e-99ea926cac5c
md"""
## Load MSA information and compute congruence metrics
"""

# ╔═╡ 4def21c6-d141-428b-8a50-ca2c543de8e1
lut = PhyloHD.colorstrip_taxa("../data/processed/itol/itol-colorstrip.rank-phylum.txt")

# ╔═╡ 52b5fb20-b4e7-4b5d-b751-42ac388d6a97
msa_ssu = (readnw ∘ readline)("../data/processed/msa/panribosomal.db=ssu_set=first.msa.nw")

# ╔═╡ 360331d7-31c8-4736-a5db-acaf5995f075
msa_lsu = (readnw ∘ readline)("../data/processed/msa/panribosomal.db=lsu_set=first.msa.nw")

# ╔═╡ ea22a83e-3b23-4248-bc13-2ef7c3ea070e
ssu_agreement = PhyloTrees.clade_agreement(
	msa_ssu,
    Dict(l => lut[name(l)] for l in getleaves(msa_ssu) if haskey(lut, name(l)))

)

# ╔═╡ a1f4acf9-164c-439a-b7e2-5d1df7321529
ssu_monophyly_phylum = PhyloTrees.clade_monophyly(
	msa_ssu,
    Dict(l => lut[name(l)] for l in getleaves(msa_ssu) if haskey(lut, name(l)))
)

# ╔═╡ a74221de-d6db-4edc-a893-40a0b5cea9c3
lsu_agreement = PhyloTrees.clade_agreement(
	msa_lsu,
    Dict(l => lut[name(l)] for l in getleaves(msa_lsu) if haskey(lut, name(l)))

)

# ╔═╡ 8ef99547-1705-4dbc-9746-66e26eb33f6a
lsu_monophyly_phylum = PhyloTrees.clade_monophyly(
	msa_lsu,
    Dict(l => lut[name(l)] for l in getleaves(msa_lsu) if haskey(lut, name(l)))

)

# ╔═╡ 42f46e8f-2cb7-49ae-9d21-ab5f3c9ca5dd
md"""
### PhyloHD congruency
"""

# ╔═╡ 2aec197c-1e58-40db-a6d0-7612a2827c1d
let

	f = draw(
		(
			data(@chain df begin
					filter(r -> (r.db ∈ ["ssu", "lsu", "rps"]), _)
					stack([
						:agreement_domain,
						:agreement_kingdom,
						:agreement_phylum,
						:agreement_class,
						:agreement_order
					])
					sort(:k, by=x -> parse.(Int, split(x, '+')))
				end)
			* mapping(
					:k => "k-mer size",
					:value => (x -> x*100) => "Monophyletic taxa (%)",
					marker = :realvsa => "VSA",
					linestyle = :realvsa => "VSA",
					color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
					col=:realdb,
					row=:variable => (x -> uppercasefirst(replace(x, "agreement_" => ""))) => "Taxon",
				)
			* visual(ScatterLines)
		) 
		,
		scales(
				Marker = (; categories = vsas),
				LineStyle = (; categories = vsas),
				Row = (; categories = ["Domain", "Kingdom", "Phylum", "Class", "Order"]),
				Col = (; categories = ["SSU", "LSU", "rProteins"]),
				Color = (; palette = cgrad(:acton, 7, categorical=true)[[6,4,2]])
			),
			figure=(; size=((400,400) .* 1.5)),
			axis=(;
				  limits=(nothing,nothing, 50, 110), 
				  yticks=0:25:100,
				  xticklabelsize=10
				 ),
			legend=(;
				   framevisible=false,
				   #titleposition=:left,
				   #position=:bottom,
				   #nbanks=3,
				   )
	)
	save("../papers/figures/monophyly_vs_kmer.components.png", f)
	f
end

# ╔═╡ 26af68b0-1bf9-42df-b736-12bde8df7d81
let
	f = draw(
		data(@chain df begin
				filter(r -> (r.db == "ssu+lsu"), _)
				stack([
					:agreement_domain,
					:agreement_kingdom,
					:agreement_phylum,
					:agreement_class,
					:agreement_order
				])
				sort(:k, by=x -> parse.(Int, split(x, '+')))
			end)
		* mapping(
				:k => "k-mer size combination (SSU+LSU)",
				:value => (x -> x*100) => "Monophyletic taxa (%)",
				marker = :realvsa => "VSA",
				linestyle = :realvsa => "VSA",
				color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				#row=:realdb,
				layout=:variable => (x -> uppercasefirst(replace(x, "agreement_" => ""))) => "Taxon",
			)
		* visual(ScatterLines),
		scales(
				X = (; palette=reduce(vcat, [[i + 7 .* i + j for j in 1:7] for i in 0:4])),
				Marker = (; categories = vsas),
				LineStyle = (; categories = vsas),
				Layout = (; categories =  ["Domain", "Kingdom", "Phylum", "Class", "Order"]),
				Color = (; palette = colormap("Purples", 5)[2:4])
			),
			figure=(; size=(600,380)),
			axis=(;
				  limits=(nothing,nothing, 40, 110), 
				  yticks=0:25:100,
				  xticklabelrotation=pi/2,
				  xticklabelsize=12,
				  aspect=1
				 ),
			legend=(;
				   framevisible=false,
				   #titleposition=:left,
				   #position=:bottom,
				   #nbanks=3,
				   )
	)
	#save("../papers/figures/monophyly_vs_kmer.ribosome.png", f)
	f
end

# ╔═╡ a8b81a77-6769-4c95-8e7e-73ac670a8f91
let
	f = draw(
		data(@chain df begin
				filter(r -> (r.db == "ssu+rps"), _)
				stack([
					:agreement_domain,
					:agreement_kingdom,
					:agreement_phylum,
					:agreement_class,
					:agreement_order
				])
				sort(:k, by=x -> parse.(Int, split(x, '+')))
			end)
		* mapping(
				:k => "k-mer size combination (SSU+rProteins)",
				:value => (x -> x*100) => "Monophyletic taxa (%)",
				marker = :realvsa => "VSA",
				linestyle = :realvsa => "VSA",
				color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				#row=:realdb,
				row=:variable => (x -> uppercasefirst(replace(x, "agreement_" => ""))) => "Taxon",
			)
		* visual(ScatterLines, alpha=0.5),
		scales(
				X = (; palette=reduce(vcat, [[i + 7 .* i + j for j in 1:7] for i in 0:6])),
				Marker = (; categories = vsas),
				LineStyle = (; categories = vsas),
				Row = (; categories =  ["Domain", "Kingdom", "Phylum", "Class", "Order"]),
				#Color = (; palette = colormap("Purples", 5)[2:4])
			),
			figure=(; size=(500,600)),
			axis=(;
				  limits=(nothing,nothing, 40, 110), 
				  yticks=0:25:100,
				  xticklabelrotation=pi/2,
				  xticklabelsize=8
				 ),
			legend=(;
				   framevisible=false,
				   #titleposition=:left,
				   #position=:bottom,
				   #nbanks=3,
				   )
	)
	#save("../papers/figures/monophyly_vs_kmer.ribosome.png", f)
	f
end

# ╔═╡ fb9bf3d4-3c8c-4e13-a430-c51cc2d998f4
ksat(k_nt) = trunc(k_nt * log(4)/log(20)) |> Int

# ╔═╡ d01a7cc7-a905-4f6c-8e1a-8d4ba6259fff
ksat.([7, 9, 12, 16, 21])

# ╔═╡ d64ca2ab-00a8-474d-b2ea-ace225e97667
let
	f = draw(
		data(@chain df begin
				filter(r -> (r.db == "lsu+rps"), _)
				stack([
					:agreement_domain,
					:agreement_kingdom,
					:agreement_phylum,
					:agreement_class,
					:agreement_order
				])
				sort(:k, by=x -> parse.(Int, split(x, '+')))
			end)
		* mapping(
				:k => "k-mer size combination (LSU+rProteins)",
				:value => (x -> x*100) => "Monophyletic taxa (%)",
				marker = :realvsa => "VSA",
				linestyle = :realvsa => "VSA",
				color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				#row=:realdb,
				row=:variable => (x -> uppercasefirst(replace(x, "agreement_" => ""))) => "Taxon",
			)
		* visual(ScatterLines, alpha=0.5),
		scales(
				X = (; palette=reduce(vcat, [[i + 7 .* i + j for j in 1:7] for i in 0:6])),
				Marker = (; categories = vsas),
				LineStyle = (; categories = vsas),
				Row = (; categories =  ["Domain", "Kingdom", "Phylum", "Class", "Order"]),
				#Color = (; palette = colormap("Purples", 5)[2:4])
			),
			figure=(; size=(500,600)),
			axis=(;
				  limits=(nothing,nothing, 40, 110), 
				  yticks=0:25:100,
				  xticklabelrotation=pi/2,
				  xticklabelsize=8
				 ),
			legend=(;
				   framevisible=false,
				   #titleposition=:left,
				   #position=:bottom,
				   #nbanks=3,
				   )
	)
	#save("../papers/figures/monophyly_vs_kmer.ribosome.png", f)
	f
end

# ╔═╡ 7296f66e-4aaa-4a56-905a-36b7ed9fc9a9
let
	f = draw(
		data(@chain df begin
				filter(r -> (r.db == "ssu+lsu+rps"), _)
				stack([
					:agreement_domain,
					:agreement_kingdom,
					:agreement_phylum,
					:agreement_class,
					:agreement_order
				])
				sort(:k, by=x -> parse.(Int, split(x, '+')))
			end)
		* mapping(
				:k => "k-mer size combination (SSU+LSU+rProteins)",
				:value => (x -> x*100) => "Agreement (%)",
				marker = :realvsa => "VSA",
				col = :realvsa => "VSA",
				color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				#row=:realdb,
				row=:variable => (x -> uppercasefirst(replace(x, "agreement_" => ""))) => "Taxon",
			)
		* visual(ScatterLines, alpha=0.5),
		scales(
				X = (; palette=reduce(vcat, [[i + 5 .* i + j for j in 1:5] for i in 0:7])),
				Marker = (; categories = vsas),
				Col = (; categories = vsas),
				Row = (; categories =  ["Domain", "Kingdom", "Phylum", "Class", "Order"]),
				#Color = (; palette = cgrad(:acton, 5, categorical=true)[2:4])
			),
			figure=(; size=(900,600)),
			axis=(;
				  limits=(nothing,nothing, 40, 110), 
				  yticks=0:25:100,
				  xticklabelrotation=pi/2,
				  xticklabelsize=8
				 ),
			legend=(;
				   framevisible=false,
				   #titleposition=:left,
				   #position=:bottom,
				   #nbanks=3,
				   )
	)
	save("../papers/figures/monophyly_vs_kmer.ribosome.png", f)
	f
end

# ╔═╡ 266e52fc-b155-46f3-9723-5adaec22802a
let
	px=250
	f = draw(
			data(df)
			* mapping(
				:misplaced_phylum => "Misplaced phyla", 
				:monophyly_phylum => (x -> x*100) => "Monophyletic phyla (%)", 
				color=:d => (x -> "$(x÷1000)K") => "Dimensionality", 
				marker=:d => (x -> "$(x÷1000)K") => "Dimensionality",
				col=:realvsa => "VSA"
			)
			* visual(Scatter, markersize=5, legend=(;markersize=15)),
		scales(
			#Color = (; palette = cgrad(:acton, 9, categorical=true)[[8,5,2]]),
			Col = (; categories = vsas)
		),
		figure=(;size=(3*px,1.5*px)),
		axis = (; aspect=1, xscale=log2, 
				xticks=(2 .^ collect(5:9), string.(2 .^ collect(5:9)))
				#xticks=([20, 50, 100, 500], string.([20,50,100,500]))
			   ),
		legend = (; 
				  framevisible=false,
			   titleposition=:left,
			   position=:bottom,)
	)
	f
end

# ╔═╡ 5a7a64f1-1c1b-4881-872e-7b3836880157
let
	px=250
	f = draw(
			data(df)
			* mapping(
				:misplaced_phylum => "Misplaced phyla", 
				:agreement_phylum => (x -> x*100) => "Agreement (%)", 
				color=:d => (x -> "$(x÷1000)K") => "Dimensionality", 
				marker=:d => (x -> "$(x÷1000)K") => "Dimensionality",
				col=:realvsa => "VSA"
			)
			* visual(Scatter, markersize=5, legend=(;markersize=15)),
		scales(
			#Color = (; palette = cgrad(:acton, 9, categorical=true)[[8,5,2]]),
			Col = (; categories = vsas)
		),
		figure=(;size=(3*px,1.5*px)),
		axis = (; aspect=1, #xscale=log2, 
				#xticks=(2 .^ collect(5:9), string.(2 .^ collect(5:9)))
				#xticks=([20, 50, 100, 500], string.([20,50,100,500]))
			   ),
		legend = (; 
				  framevisible=false,
			   titleposition=:left,
			   position=:bottom,)
	)
	f
end

# ╔═╡ 7ee067c3-8080-4c29-9aff-f0f1d0ddda57
let
	px=250
	f = draw(
			data(df)
			* mapping(
				:agreement_phylum => (x -> x*100) => "Agreement phyla (%)", 
				:monophyly_phylum => (x -> x*100) => "Monophyletic phyla (%)", 
				color=:d => (x -> "$(x÷1000)K") => "Dimensionality", 
				marker=:d => (x -> "$(x÷1000)K") => "Dimensionality",
				col=:realvsa => "VSA"
			)
			* visual(Scatter, markersize=5, legend=(;markersize=15)),
		scales(
			#Color = (; palette = cgrad(:acton, 9, categorical=true)[[8,5,2]]),
			Col = (; categories = vsas)
		),
		figure=(;size=(3*px,1.5*px)),
		axis = (; aspect=1, #xscale=log2, 
				#xticks=(2 .^ collect(5:9), string.(2 .^ collect(5:9)))
				#xticks=([20, 50, 100, 500], string.([20,50,100,500]))
			   ),
		legend = (; 
				  framevisible=false,
			   titleposition=:left,
			   position=:bottom,)
	)
	f
end

# ╔═╡ 4847cb82-f8e3-47e2-810c-863d966c0b02
let
	f = draw(
		data(@chain df begin
			sort(:k, by=x -> parse.(Int, split(x, '+')))
		end)
		* mapping(
			:realdb => (x -> replace(x, '+' => "\n+")) => "",
			:depth => "Tree depth",
			#:value => (x -> x*100) => "Monophyletic taxa (%) ↑",
			dodge = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			row=:realvsa,
			#col=:variable => (x -> uppercasefirst(replace(x, "monophyly_" => ""))) => "Taxon",
		)
		* visual(BoxPlot),
		scales(
			#Col = (; categories = ["Phylum", "Class"]),
			Row = (; categories = vsas),
			X = (; palette=[1, 2, 3, 4.5, 5.5, 6.5, 8], categories = ["SSU", "LSU", "rProteins", "SSU\n+LSU", "SSU\n+rProteins",  "LSU\n+rProteins", "SSU\n+LSU\n+rProteins"]),
			Color = (; palette = colormap("Purples", 5)[2:4])
		),
		figure=(; size=(400,500)),
		axis=(;
			  #limits=(nothing,nothing, 25, 95), 
			  #yticks=25:10:55,
			  xticklabelrotation=pi/2,
			  xticklabelsize=10,
			  #yscale=log10
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)
	for ax in f.grid
		vlines!(ax.axis, 3.75, linewidth=1, linestyle=:dash, color=:black)
		vlines!(ax.axis, 7.25, linewidth=1, linestyle=:dash, color=:black)
	end
	save("../papers/figures/phylospace_depth.png", f)
	f
end

# ╔═╡ b1305074-7f4a-4c46-8777-d9530d15fc82
let
	f = draw(
		data(@chain df begin
			sort(:k, by=x -> parse.(Int, split(x, '+')))
		end)
		* mapping(
			:realdb => (x -> replace(x, '+' => "\n+")) => "",
			:sackin => "Sackin",
			#:value => (x -> x*100) => "Monophyletic taxa (%) ↑",
			dodge = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			row=:realvsa,
			#col=:variable => (x -> uppercasefirst(replace(x, "monophyly_" => ""))) => "Taxon",
		)
		* visual(BoxPlot),
		scales(
			#Col = (; categories = ["Phylum", "Class"]),
			Row = (; categories = vsas),
			X = (; palette=[1, 2, 3, 4.5, 5.5, 6.5, 8], categories = ["SSU", "LSU", "rProteins", "SSU\n+LSU", "SSU\n+rProteins",  "LSU\n+rProteins", "SSU\n+LSU\n+rProteins"]),
			Color = (; palette = colormap("Purples", 5)[2:4])
		),
		figure=(; size=(700,500)),
		axis=(;
			  #limits=(nothing,nothing, 25, 95), 
			  #yticks=25:10:55,xticklabelrotation=-pi/6
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)
	for ax in f.grid
		vlines!(ax.axis, 3.75, linewidth=1, linestyle=:dash, color=:black)
		vlines!(ax.axis, 7.25, linewidth=1, linestyle=:dash, color=:black)
	end
	save("../papers/figures/phylospace_sackin.png", f)
	f
end

# ╔═╡ 76e236ac-2dd3-46ab-a33d-9c28bff33e59
let
	f = draw(
		data(@chain df begin
			sort(:k, by=x -> parse.(Int, split(x, '+')))
		end)
		* mapping(
			:realdb => (x -> count('+', x)+1) => "# Marker sets",
			:depth => "Tree depth",
			dodge = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			row=:realvsa,
		)
		* visual(BoxPlot),
		scales(
			#Col = (; categories = ["Phylum", "Class"]),
			Row = (; categories = vsas),
			#X = (; palette=[1, 2, 3, 4.5, 5.5, 6.5, 8], categories = ["SSU", "LSU", "rProteins", "SSU\n+LSU", "SSU\n+rProteins",  "LSU\n+rProteins", "SSU\n+LSU\n+rProteins"]),
			Color = (; palette = colormap("Purples", 5)[2:4])
		),
		figure=(; size=(400,500)),
		axis=(;
			  xticklabelrotation=pi/2,
			  xticklabelsize=10
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)
	#=
	for ax in f.grid
		vlines!(ax.axis, 3.75, linewidth=1, linestyle=:dash, color=:black)
		vlines!(ax.axis, 7.25, linewidth=1, linestyle=:dash, color=:black)
	end
	=#
	#save("../papers/figures/phylospace_depth.png", f)
	f
end

# ╔═╡ 763e6086-8139-45f3-adf9-6c1952596932
let
	f = draw(
		data(@chain df begin
			sort(:k, by=x -> parse.(Int, split(x, '+')))
		end)
		* mapping(
			:realdb => (x -> count('+', x)+1) => "# Marker sets",
			:depth => "Tree depth",
			dodge = :realvsa,
			color = :realvsa,
			row=:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
		)
		* visual(BoxPlot),
		scales(
			DodgeX = (; categories = vsas),
			Color = (; categories = vsas),
		),
		figure=(; size=(400,500)),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)
	#=
	for ax in f.grid
		vlines!(ax.axis, 3.75, linewidth=1, linestyle=:dash, color=:black)
		vlines!(ax.axis, 7.25, linewidth=1, linestyle=:dash, color=:black)
	end
	=#
	#save("../papers/figures/phylospace_depth.png", f)
	f
end

# ╔═╡ 77dedd6a-a285-4fdc-8139-611ed57bd011
let
	f = draw(
		data(@chain df begin
			sort(:k, by=x -> parse.(Int, split(x, '+')))
			filter(x -> !occursin(x.k, "3"), eachrow(_))
		end)
		* mapping(
			:realdb => (x -> replace(x, '+' => "\n+")) => "",
			:depth => "Tree depth",
			dodge = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			row=:realvsa,
		)
		* visual(BoxPlot),
		scales(
			#Col = (; categories = ["Phylum", "Class"]),
			Row = (; categories = vsas),
			X = (; palette=[1, 2, 3, 4.5, 5.5, 6.5, 8], categories = ["SSU", "LSU", "rProteins", "SSU\n+LSU", "SSU\n+rProteins",  "LSU\n+rProteins", "SSU\n+LSU\n+rProteins"]),
			Color = (; palette = colormap("Purples", 5)[2:4])
		),
		figure=(; size=(400,500)),
		axis=(;
			  xticklabelrotation=pi/2,
			  xticklabelsize=10
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)
	for ax in f.grid
		vlines!(ax.axis, 3.75, linewidth=1, linestyle=:dash, color=:black)
		vlines!(ax.axis, 7.25, linewidth=1, linestyle=:dash, color=:black)
	end
	save("../papers/figures/phylospace_depth.png", f)
	f
end

# ╔═╡ 111542df-c36a-47eb-8b6c-84e43a0e7987
@chain df begin
			sort(:k, by=x -> parse.(Int, split(x, '+')))
			filter(x -> !occursin("3", x.k) && !occursin("4", x.k) && !occursin("21", x.k), eachrow(_))
		end

# ╔═╡ 5acd8dc2-b321-40bf-aa28-584186236940
15*log(4)/log(20)

# ╔═╡ 5229e91d-1821-44c8-99b4-61ac2c6eb1b6
lsu_agreement, ssu_agreement

# ╔═╡ dccfe78e-8ef6-44e4-abee-e95c5c978e8e
let
	f = draw(
		(
			data(@chain df begin
				sort(:k, by=x -> parse.(Int, split(x, '+')))
				#filter(x -> !occursin("3", x.k) && !occursin("21", x.k), eachrow(_)) # 3-mers are very unstable, therefore we opt to ignore them from this analysis
			end)
			* mapping(
				:realdb => (x -> replace(x, '+' => "\n+")) => "Marker set",
				:agreement_phylum => (x -> x*100) => "Phyla aggrement (%)",
				dodge = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				row=:realvsa,
				#col=:variable => (x -> uppercasefirst(replace(x, "monophyly_" => ""))) => "Taxon",
			)
			* visual(BoxPlot)
		) + (
			mapping(
				[ssu_agreement * 100, lsu_agreement * 100] => "Phyla aggrement (%)",
			) *
			visual(HLines, linestyle=:dot, linewidth=1)
		),
		scales(
			#Col = (; categories = ["Phylum", "Class"]),
			Row = (; categories = vsas),
			X = (; palette=[1, 2, 3, 4.5, 5.5, 6.5, 8], categories = ["SSU", "LSU", "rProteins", "SSU\n+LSU", "SSU\n+rProteins",  "LSU\n+rProteins", "SSU\n+LSU\n+rProteins"]),
			#Color = (; palette = cgrad(:Accent, 7, categorical=true))
			#Color = (; palette = colormap("Greens", 9)[[2,4,6]])
			#Color = (; palette = cgrad(:acton, 4, categorical=true))
		),
		figure=(; size=(400,500)),
		axis=(;
			  xticklabelrotation=pi/2,
			  xticklabelsize=10
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:left,
			   position=:top,
			   )
	)
	for ax in f.grid
		vlines!(ax.axis, 3.75, linewidth=1, linestyle=:dash, color=:black)
		vlines!(ax.axis, 7.25, linewidth=1, linestyle=:dash, color=:black)
	end
	save("../papers/figures/phylospace_phylum.png", f)
	f
end

# ╔═╡ 791b6272-b704-4347-a956-2289e75231ce
let
	f = draw(
		data(@chain df begin
			sort(:k, by=x -> parse.(Int, split(x, '+')))
		end)
		* mapping(
			:realdb => (x -> replace(x, '+' => "\n+")) => "",
			:agreement_phylum => (x -> x*100) => "Agreement with NCBI (%)",
			
			dodge = :realvsa => "VSA",
			color = :realvsa => "VSA",
			row = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			#dodge = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			#color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			#row=:realvsa,
			#col=:variable => (x -> uppercasefirst(replace(x, "monophyly_" => ""))) => "Taxon",
		)
		* visual(BoxPlot),
		scales(
			#Col = (; categories = ["Phylum", "Class"]),
			DodgeX = (; categories = vsas),
			X = (; palette=[1, 2, 3, 4.5, 5.5, 6.5, 8], categories = ["SSU", "LSU", "rProteins", "SSU\n+LSU", "SSU\n+rProteins",  "LSU\n+rProteins", "SSU\n+LSU\n+rProteins"]),
			Color = (; categories = vsas),
		),
		figure=(; size=(500,500)),
		axis=(;
			  xticklabelrotation=pi/2,
			  xticklabelsize=10
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)
	for ax in f.grid
		vlines!(ax.axis, 3.75, linewidth=1, linestyle=:dash, color=:black)
		vlines!(ax.axis, 7.25, linewidth=1, linestyle=:dash, color=:black)
	end
	#save("../papers/figures/phylospace_phylum.png", f)
	f
end

# ╔═╡ 4cf63df5-f7eb-462d-8803-204c7699575d
let
	f = draw(
		data(@chain df begin
			sort(:k, by=x -> parse.(Int, split(x, '+')))
		end)
		* mapping(
			:realvsa => "",
			:agreement_phylum => (x -> x*100) => "Monophyletic taxa (%) ↑",
			dodge = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			color = :d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
			layout=:realdb => (x -> replace(x, '+' => "\n+")) => "",
		)
		* visual(BoxPlot),
		scales(
			X = (; categories = vsas),
			Layout = (; palette=[(1,1), (2,1), (3,1), (1,2), (2,2), (3,2), (2,3)], categories = ["SSU", "LSU", "rProteins", "SSU\n+LSU", "SSU\n+rProteins",  "LSU\n+rProteins", "SSU\n+LSU\n+rProteins"]),
			Color = (; palette = colormap("Purples", 5)[2:4])
		),
		figure=(; size=(600,600)),
		axis=(;
			  xticklabelrotation=pi/2,
			  xticklabelsize=10,
			  #aspect=3/2
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)

	save("../papers/figures/phylospace_phylum_inv.png", f)
	f
end

# ╔═╡ 6c7cdf26-5c1b-4edd-a582-ecf287645494
let
	f = draw(
		data(@chain df begin
			sort(:k, by=x -> parse.(Int, split(x, '+')))
		end)
		* mapping(
			:d => (x -> string(x)[begin:end-3] * "K") => "D",
			:monophyly_phylum => (x -> x*100) => "Monophyletic taxa (%) ↑",
			dodge = :realvsa => "VSA",
			color = :realvsa => "VSA",
			layout=:realdb => ""# => (x -> replace(x, '+' => "\n+")) => "",
		)
		* visual(BoxPlot),
		scales(
			DodgeX = (; categories = vsas),
			Layout = (; palette=[(1,1), (1,2), (1,3), (2,1), (2,2), (2,3), (3,2)], categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = vsas),
		),
		figure=(; size=(600,600)),
		axis=(;
			  #xticklabelrotation=pi/2,
			  xticklabelsize=12
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)

	#save("../papers/figures/phylospace_phylum_inv.png", f)
	f
end

# ╔═╡ e782d348-f229-4a7c-8803-3f29ed15a931
markerorder = [
	"SSU", "LSU", "rProteins",
	"SSU+LSU", "SSU+rProteins", "LSU+rProteins",
	"SSU+LSU+rProteins"
]

# ╔═╡ 8137ca52-8dfa-49b5-9b26-3af47dd02486
let
	f = draw(
		(
			mapping(
				100 .* [ssu_agreement, lsu_agreement] => "Agreement (%)",
			) *
			visual(HLines, linestyle=:dot, linewidth=1)
		) + (
			data(@chain df begin
				sort(:k, by=x -> parse.(Int, split(x, '+')))
			end)
			* mapping(
				:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				:agreement_phylum => (x -> x*100) => "Agreement (%)",
				dodge = :realdb => "Marker set",
				row = :realvsa => "VSA",
				color=:realdb => "Marker set"
			)
			* visual(BoxPlot)
		),
		scales(
			Row = (; categories = vsas),
			DodgeX = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"], palette=AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]])
		),
		
		figure=(; size=(450,600)),
		axis=(;
			  #xticklabelrotation=pi/2,
			  xticklabelsize=12,
			  limits=(nothing, nothing, 45, 105)
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
				nbanks=3
			   )
	)

	save("../papers/figures/phylospace_agreement_phylum.png", f)
	f
end

# ╔═╡ 8f0e56ad-a3d1-45d1-8b82-f6371e89d2dd
let
	f = draw(
		(
			mapping(
				100 .* [ssu_monophyly_phylum, lsu_monophyly_phylum] => "Monophyletic taxa (%)",
			) *
			visual(HLines, linestyle=:dot, linewidth=1)
		) + (
			data(@chain df begin
				sort(:k, by=x -> parse.(Int, split(x, '+')))
			end)
			* mapping(
				:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				:monophyly_phylum => (x -> x * 100) => "Monophyletic taxa (%)",
				dodge = :realdb => "Marker set",
				row = :realvsa => "VSA",
				color=:realdb => "Marker set"
			)
			* visual(BoxPlot)
		),
		
		scales(
			Row = (; categories = vsas),
			DodgeX = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"], palette=AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]])
		),
		
		figure=(; size=(500,600)),
		axis=(;
			  #xticklabelrotation=pi/2,
			  xticklabelsize=12
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
				nbanks=3
			   )
	)

	save("../papers/figures/phylospace_monophyly_phylum.png", f)
	f
end

# ╔═╡ 14bcfb20-48df-49fc-bcbc-93264220123c
let
	figuregrid = draw(
		# Dimensionality splits
		mapping([1.5, 2.5]) * visual(VLines, linestyle=:dash, linewidth=1)

		# Gray span 10K
		  + mapping([1.5], [2.5]) * visual(VSpan, color="#f9f9f9")

		# MSA agreements
		+ (
			mapping([100 .* ssu_agreement] => "Agreement (%)")
			* visual(HLines, linestyle=:dot, label="MSA SSU")
		)
		+ (
			mapping([100 .* lsu_agreement] => "Agreement (%)")
			* visual(HLines, linestyle=:dash, label="MSA LSU")
		)

		# Boxplots
		+ (
			data(@chain df begin
				sort(:k, by=x -> parse.(Int, split(x, '+')))
			end)
			* mapping(
				:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				:agreement_phylum => (x -> x*100) => "Agreement (%)",
				dodge = :realdb => "Marker set",
				row = :realvsa => "VSA",
				color=:realdb => "Marker set"
			)
			* visual(BoxPlot)
		),
		
		scales(
			Row = (; categories = vsas),
			DodgeX = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"], palette=AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]]
					 )
		),
		
		figure=(; size=(750,450)),
		axis=(;
			  #xticklabelrotation=pi/2,
			  xticklabelsize=12,
			  limits=(nothing, nothing, nothing, 101),
			  xgridvisible=false,
			  ygridvisible=false
			 ),
		legend=(;
				show=false,
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)

	figure = figuregrid.figure

	g = draw!(
		figure[:, end+1],
		# Dimensionality splits
		mapping([1.5, 2.5]) * visual(VLines, linestyle=:dash, linewidth=1)

		# Gray span 10K
		  + mapping([1.5], [2.5]) * visual(VSpan, color="#f9f9f9")

		# MSA monophyly
		+ (
			mapping(
				[100 .* ssu_monophyly_phylum] => "Monophyletic taxa (%)",
			) *
			visual(HLines, linestyle=:dot, label="MSA SSU")
		)
		+ (
			mapping(
				[100 .* lsu_monophyly_phylum] => "Monophyletic taxa (%)",
			) *
			visual(HLines, linestyle=:dash, label="MSA LSU")
		)

		# Boxplots
		+ (
			data(@chain df begin
				sort(:k, by=x -> parse.(Int, split(x, '+')))
			end)
			* mapping(
				:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				:monophyly_phylum => (x -> x * 100) => "Monophyletic taxa (%)",
				dodge = :realdb => "Marker set",
				row = :realvsa => "VSA",
				color=:realdb => "Marker set"
			)
			* visual(BoxPlot)
		),
		
		scales(
			Row = (; categories = vsas),
			DodgeX = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"], palette=AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]]
					 )
		),
		
		axis=(;
			  #xticklabelrotation=pi/2,
			  xticklabelsize=12,
			  limits = (nothing, nothing, -1, 81),
			xgridvisible=false,
			  ygridvisible=false
			 ),
	)
	legend!(
		figure[:, end+1],
		g;
		framevisible=false
	) 

	Label(figure[1, 1, TopLeft()], "A", font = :bold, fontsize = 24, halign = :left)
	Label(figure[1, 2, TopLeft()], "B", font = :bold, fontsize = 24, halign = :left)


	save("../papers/figures/fig_congruence.svg", figure)
	figure
end

# ╔═╡ 8aeb9aff-fbc1-4690-b1db-4cfd521f3702
let
	figuregrid = draw(
		# Dimensionality splits
		mapping([1.5, 2.5]) * visual(VLines, linestyle=:dash, linewidth=1)

		# Gray span 10K
		  #+ mapping([1.5], [2.5]) * visual(VSpan, color="#f9f9f9")

		# MSA agreements
		+ (
			mapping([-10], [100 .* maximum(ssu_agreement)])
			* visual(HSpan, alpha=0.1, label="MSA SSU")
		)
		+ (
			mapping([-10], [100 .* maximum(lsu_agreement)])
			* visual(HSpan, alpha=0.1, label="MSA LSU")
		)

		# Boxplots
		+ (
			data(@chain df begin
				sort(:k, by=x -> parse.(Int, split(x, '+')))
			end)
			* mapping(
				:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				:agreement_phylum => (x -> x*100) => "Agreement (%)",
				dodge = :realdb => "Marker set",
				row = :realvsa => "VSA",
				color=:realdb => "Marker set"
			)
			* visual(BoxPlot)
		),
		
		scales(
			Row = (; categories = vsas),
			DodgeX = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"], palette=AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]]
					 )
		),
		
		figure=(; size=(750,450)),
		axis=(;
			  #xticklabelrotation=pi/2,
			  xticklabelsize=12,
			  limits=(nothing, nothing, 39, 101),
			  xgridvisible=false,
			  ygridvisible=false
			 ),
		legend=(;
				show=false,
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)

	figure = figuregrid.figure

	g = draw!(
		figure[:, end+1],
		# Dimensionality splits
		mapping([1.5, 2.5]) * visual(VLines, linestyle=:dash, linewidth=1)

		# Gray span 10K
		  #+ mapping([1.5], [2.5]) * visual(VSpan, color="#f9f9f9")

		# MSA monophyly
		+ (
			mapping(
				[0], [100 .* maximum(ssu_monophyly_phylum)],
			) *
			visual(HSpan, alpha=0.1, label="MSA SSU")
		)
		+ (
			mapping(
				[0], [100 .* maximum(lsu_monophyly_phylum)] => "Monophyletic taxa (%)",
			) *
			visual(HSpan, alpha=0.1, label="MSA LSU")
		)

		# Boxplots
		+ (
			data(@chain df begin
				sort(:k, by=x -> parse.(Int, split(x, '+')))
			end)
			* mapping(
				:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				:monophyly_phylum => (x -> x * 100) => "Monophyletic taxa (%)",
				dodge = :realdb => "Marker set",
				row = :realvsa => "VSA",
				color=:realdb => "Marker set"
			)
			* visual(BoxPlot)
		),
		
		scales(
			Row = (; categories = vsas),
			DodgeX = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"], palette=AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]]
					 )
		),
		
		axis=(;
			  #xticklabelrotation=pi/2,
			  xticklabelsize=12,
			  limits = (nothing, nothing, -1, 81),
			xgridvisible=false,
			  ygridvisible=false
			 ),
	)
	legend!(
		figure[:, end+1],
		g;
		framevisible=false
	) 

	Label(figure[1, 1, TopLeft()], "A", font = :bold, fontsize = 24, halign = :left)
	Label(figure[1, 2, TopLeft()], "B", font = :bold, fontsize = 24, halign = :left)


	save("../papers/figures/fig_congruence.svg", figure)
	figure
end

# ╔═╡ 7586404f-dde5-4147-ac47-c162cf778dfa
@chain df begin
	sort(:k, by=x -> parse.(Int, split(x, '+')))
	filter(r -> r.vsa == "mapt", _)
	#typeof
	groupby([:vsa, :d, :db])
	combine(
		:agreement_phylum .=> [mean, std, median, extrema], 
		:monophyly_phylum .=> [mean, std, median, extrema]
	)
end

# ╔═╡ 6e844f9c-5429-4d16-b172-59b82ea7fec4
markerorder

# ╔═╡ 19204fde-0c34-43f0-8b2d-5ace04e338c4
markerorder2 = [
	"SSU", "LSU", "rProteins", "",
	"SSU+LSU", "SSU+rProteins", "LSU+rProteins", "",
	"SSU+LSU+rProteins"
]

# ╔═╡ 58760e43-378b-485e-b14e-2460e45bb86a
iqr(x) = percentile(x, 75) - percentile(x, 25)

# ╔═╡ bdb5a6d3-a6f0-4ae6-b665-320ceea44510
let
	draw(
		(
			data(@chain df begin
				sort(:k, by=x -> parse.(Int, split(x, '+')))
				groupby([:realvsa, :d, :realdb])
				combine(
					:agreement_phylum .=> [mean, std, median, extrema, iqr], 
					:monophyly_phylum .=> [mean, std, median, extrema, iqr]
				)
			end)
			* mapping(
				:realdb => (x -> findfirst(==(x), markerorder2)) => "Marker set",
				:d => (x -> log10(x ÷ 1000)) => "Dimensionality",
				markersize = :agreement_phylum_iqr => (x -> x*100) => "IQR (%)",
				color = :agreement_phylum_median => (x -> x*100) => "Agreement (%)",
				row = :realvsa => "VSA",
			)
			* visual(Scatter, strokewidth=1, legend=(; color = :gainsboro))
			+ mapping([4,8] ) * visual(VLines, linestyle=:dash, linewidth=1)
		),
		scales(
			Row = (; categories = vsas),
			Color = (; colorrange=(75,100), colormap=:Oranges),
			MarkerSize = (; sizerange = (10, 40))
		),
		
		figure=(; size=(500,500)),
		axis=(;
			  xticks = (1:9, replace.(markerorder2, "+" => "\n+")),
			  xticklabelrotation=pi/2,
			  xticklabelsize=10,
			  yticks = (0:2, ["1K", "10K", "100K"]),
			  limits=(0.25, 9.75, -0.75, 2.75),
			  yreversed=true
			  
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:left,
			   position=:bottom,
			   )
	)
end

# ╔═╡ 1ab219bf-479b-4411-88be-776c2d48f49a
let
	draw(
		(
			data(@chain df begin
				sort(:k, by=x -> parse.(Int, split(x, '+')))
				#filter(r -> r.vsa == "mapt", _)
				#typeof
				groupby([:realvsa, :d, :realdb])
				combine(
					:agreement_phylum .=> [mean, std, median, extrema, iqr], 
					:monophyly_phylum .=> [mean, std, median, extrema, iqr]
				)
			end)
			* mapping(
				:realdb => (x -> findfirst(==(x), markerorder2)) => "Marker set",
				:d => (x -> log10(x ÷ 1000)) => "Dimensionality",
				markersize = :monophyly_phylum_iqr => (x -> abs((-)(x...))*100) => "IQR (%)",
				color = :monophyly_phylum_median => (x -> x*100) => "Monophyletic taxa (%; median)",
				row = :realvsa => "VSA",
			)
			* visual(Scatter, strokewidth=1, legend = (; color=:gainsboro))
			+ mapping([4,8] ) * visual(VLines, linestyle=:dash, linewidth=1)
		),
		scales(
			Row = (; categories = vsas),
			Color = (; colorrange=(0,100), colormap=:Blues),
			MarkerSize = (; sizerange = (10, 40))
		),
		
		figure=(; size=(500,500)),
		axis=(;
			  xticks = (1:9, replace.(markerorder2, "+" => "\n+")),
			  xticklabelrotation=pi/2,
			  xticklabelsize=10,
			  yticks = (0:2, ["1K", "10K", "100K"]),
			  yreversed=true,
			  limits=(0.25, 9.75, -0.75, 2.75)
			  
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:left,
			   position=:bottom,
			   )
	)
end

# ╔═╡ 4a036128-b9fa-45db-9262-00cd2a575fdd
let
	# Two panel dotplot
	summary = @chain df begin
		sort(:k, by=x -> parse.(Int, split(x, '+')))
		groupby([:realvsa, :d, :realdb])
		combine(
			:agreement_phylum .=> [median, iqr],
			:monophyly_phylum .=> [median, iqr]
		)
	end

	monophyly_color_range = extrema(100 .* summary.monophyly_phylum_median)
	agreement_color_range = extrema(100 .* summary.agreement_phylum_median)
	monophyly_msa_mean = 100 * mean((ssu_monophyly_phylum, lsu_monophyly_phylum))
	agreement_msa_mean = 100 * mean((ssu_agreement, lsu_agreement))
	centered_colormap(scheme, range, center) = cgrad(
		scheme,
		[0.0, (center - range[1]) / (range[2] - range[1]), 1.0],
	)
	monophyly_colormap = centered_colormap(:RdYlGn_5, monophyly_color_range, monophyly_msa_mean)
	agreement_colormap = centered_colormap(:RdYlGn_5, agreement_color_range, agreement_msa_mean)

	# Give both panels the same IQR-to-marker-size scale.
	iqr_limits = extrema(100 .* vcat(
		summary.monophyly_phylum_iqr,
		summary.agreement_phylum_iqr,
	))
	iqr_scale_limits = data((; x=[1.0, 1.0], y=[0.0, 0.0], iqr=collect(iqr_limits))) *
		mapping(:x, :y, markersize=:iqr => "IQR (%)") *
		visual(Scatter, visible=false)

	# Shade the three two-marker fusion columns.
	fusion_background = mapping([4], [8]) * visual(VSpan, color=(:gray, 0.08), strokewidth=0)
	fusion_separators = mapping([4, 8]) * visual(VLines, linestyle=:dash, linewidth=1)

	monophyly_plot = fusion_background + fusion_separators + iqr_scale_limits + (
		data(summary) *
		mapping(
			:realdb => (x -> findfirst(==(x), markerorder2)) => "Marker set",
			:d => (x -> log10(x ÷ 1000)) => "Dimensionality",
			markersize = :monophyly_phylum_iqr => (x -> x * 100) => "IQR (%)",
			color = :monophyly_phylum_median => (x -> x * 100) => "Monophyletic taxa (%; median)",
			row = :realvsa => "VSA",
		) *
		visual(Scatter, strokewidth=1, legend=(; color=:gainsboro))
	)

	agreement_plot = fusion_background + fusion_separators + iqr_scale_limits + (
		data(summary) *
		mapping(
			:realdb => (x -> findfirst(==(x), markerorder2)) => "Marker set",
			:d => (x -> log10(x ÷ 1000)) => "Dimensionality",
			markersize = :agreement_phylum_iqr => (x -> x * 100) => "IQR (%)",
			color = :agreement_phylum_median => (x -> x * 100) => "Agreement (%; median)",
			row = :realvsa => "VSA",
		) *
		visual(Scatter, strokewidth=1, legend=(; color=:gainsboro))
	)

	axis_options = (;
		xticks=(1:9, replace.(markerorder2, "+" => "\n+")),
		xticklabelrotation=pi / 2,
		xticklabelsize=10,
		yticks=(0:2, ["1K", "10K", "100K"]),
		yreversed=true,
		limits=(0.25, 9.75, -0.75, 2.75),
		xgridvisible=false,
		ygridvisible=false,
		aspect=7/3,
		xlabel="Marker set",
		ylabel="Dimensionality"
	)

	figure = Figure(; size=(700, 600))
	monophyly_position = figure[1, 1]
	agreement_position = figure[1, 2]

	monophyly_grid = draw!(
		monophyly_position[2, 1],
		monophyly_plot,
		scales(
			Row=(; categories=vsas, legend=false),
			Color=(; colorrange=monophyly_color_range, colormap=monophyly_colormap),
			MarkerSize=(; sizerange=(12, 36)),
		);
		axis=axis_options,
	)
	colorbar!(
		monophyly_position[1, 1],
		monophyly_grid;
		vertical=false,
		size=10,
		width=Relative(0.5),
	)

	agreement_grid = draw!(
		agreement_position[2, 1],
		agreement_plot,
		scales(
			Row=(; categories=vsas),
			Color=(; colorrange=agreement_color_range, colormap=agreement_colormap),
			MarkerSize=(; sizerange=(8, 32)),
		);
		axis=merge(axis_options, (; yticklabelsvisible=false, ylabel="")),
	)
	colorbar!(
		agreement_position[1, 1],
		agreement_grid;
		vertical=false,
		size=10,
		width=Relative(0.5),
	)
	legend!(
		figure[2, 1:2],
		monophyly_grid;
		order=[:MarkerSize],
		orientation=:horizontal,
		framevisible=false,
		titleposition=:left,
	)

	Label(figure[1, 1, TopLeft()], "A", font=:bold, fontsize=24, halign=:left)
	Label(figure[1, 2, TopLeft()], "B", font=:bold, fontsize=24, halign=:left)

	save("../papers/figures/fig_congruence_bubbles.svg", figure)
	figure
end

# ╔═╡ 07d4d9a8-5e2a-431e-a9c3-0101d1771a45
let
	# Two panel dotplot
	summary = @chain df begin
		sort(:k, by=x -> parse.(Int, split(x, '+')))
		groupby([:realvsa, :d, :realdb])
		combine(
			:agreement_phylum .=> [mean, std],
			:monophyly_phylum .=> [mean, std]
		)
	end

	monophyly_color_range = extrema(100 .* summary.monophyly_phylum_mean)
	agreement_color_range = extrema(100 .* summary.agreement_phylum_mean)
	monophyly_msa_mean = 100 * mean((ssu_monophyly_phylum, lsu_monophyly_phylum))
	agreement_msa_mean = 100 * mean((ssu_agreement, lsu_agreement))
	centered_colormap(scheme, range, center) = cgrad(
		scheme,
		[0.0, (center - range[1]) / (range[2] - range[1]), 1.0],
	)
	monophyly_colormap = centered_colormap(:RdYlGn_5, monophyly_color_range, monophyly_msa_mean)
	agreement_colormap = centered_colormap(:RdYlGn_5, agreement_color_range, agreement_msa_mean)

	# Give both panels the same IQR-to-marker-size scale.
	iqr_limits = extrema(100 .* vcat(
		summary.monophyly_phylum_std,
		summary.agreement_phylum_std,
	))
	iqr_scale_limits = data((; x=[1.0, 1.0], y=[0.0, 0.0], iqr=collect(iqr_limits))) *
		mapping(:x, :y, markersize=:iqr => "IQR (%)") *
		visual(Scatter, visible=false)

	# Shade the three two-marker fusion columns.
	fusion_background = mapping([4], [8]) * visual(VSpan, color=(:gray, 0.08), strokewidth=0)
	fusion_separators = mapping([4, 8]) * visual(VLines, linestyle=:dash, linewidth=1)

	monophyly_plot = fusion_background + fusion_separators + iqr_scale_limits + (
		data(summary) *
		mapping(
			:realdb => (x -> findfirst(==(x), markerorder2)) => "Marker set",
			:d => (x -> log10(x ÷ 1000)) => "Dimensionality",
			markersize = :monophyly_phylum_std => (x -> x * 100) => "IQR (%)",
			color = :monophyly_phylum_mean => (x -> x * 100) => "Monophyletic taxa (%; median)",
			row = :realvsa => "VSA",
		) *
		visual(Scatter, strokewidth=1, legend=(; color=:gainsboro))
	)

	agreement_plot = fusion_background + fusion_separators + iqr_scale_limits + (
		data(summary) *
		mapping(
			:realdb => (x -> findfirst(==(x), markerorder2)) => "Marker set",
			:d => (x -> log10(x ÷ 1000)) => "Dimensionality",
			markersize = :agreement_phylum_std => (x -> x * 100) => "IQR (%)",
			color = :agreement_phylum_mean => (x -> x * 100) => "Agreement (%; median)",
			row = :realvsa => "VSA",
		) *
		visual(Scatter, strokewidth=1, legend=(; color=:gainsboro))
	)

	axis_options = (;
		xticks=(1:9, replace.(markerorder2, "+" => "\n+")),
		xticklabelrotation=pi / 2,
		xticklabelsize=10,
		yticks=(0:2, ["1K", "10K", "100K"]),
		yreversed=true,
		limits=(0.25, 9.75, -0.75, 2.75),
		xgridvisible=false,
		ygridvisible=false,
		aspect=7/3,
		xlabel="Marker set",
		ylabel="Dimensionality"
	)

	figure = Figure(; size=(700, 600))
	monophyly_position = figure[1, 1]
	agreement_position = figure[1, 2]

	monophyly_grid = draw!(
		monophyly_position[2, 1],
		monophyly_plot,
		scales(
			Row=(; categories=vsas, legend=false),
			Color=(; colorrange=monophyly_color_range, colormap=monophyly_colormap),
			MarkerSize=(; sizerange=(12, 36)),
		);
		axis=axis_options,
	)
	colorbar!(
		monophyly_position[1, 1],
		monophyly_grid;
		vertical=false,
		size=10,
		width=Relative(0.5),
	)

	agreement_grid = draw!(
		agreement_position[2, 1],
		agreement_plot,
		scales(
			Row=(; categories=vsas),
			Color=(; colorrange=agreement_color_range, colormap=agreement_colormap),
			MarkerSize=(; sizerange=(8, 32)),
		);
		axis=merge(axis_options, (; yticklabelsvisible=false, ylabel="")),
	)
	colorbar!(
		agreement_position[1, 1],
		agreement_grid;
		vertical=false,
		size=10,
		width=Relative(0.5),
	)
	legend!(
		figure[2, 1:2],
		monophyly_grid;
		order=[:MarkerSize],
		orientation=:horizontal,
		framevisible=false,
		titleposition=:left,
	)

	Label(figure[1, 1, TopLeft()], "A", font=:bold, fontsize=24, halign=:left)
	Label(figure[1, 2, TopLeft()], "B", font=:bold, fontsize=24, halign=:left)

	#save("../papers/figures/fig_congruence_bubbles.svg", figure)
	figure
end

# ╔═╡ daef2e78-9b26-437e-af88-3d6f7b3509b2
@chain df begin
	sort(:agreement_phylum)
	groupby([:realdb, :realvsa, :d])
	combine(last)
end

# ╔═╡ c02a513c-1cf6-4df9-998e-8f3d1b1d4618
let
	figuregrid = draw(
		(
		mapping([100 .* ssu_agreement] => "Agreement (%)")
		* visual(HLines, linestyle=:dot, linewidth=1, label="MSA SSU")
		) + (
		mapping([100 .* lsu_agreement] => "Agreement (%)")
		*visual(HLines, linestyle=:dash, linewidth=1, label="MSA LSU")
		) + (
			data(@chain df begin
				sort(:agreement_phylum)
				groupby([:realdb, :realvsa, :d])
				combine(last)
			end)
			* mapping(
				:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				:agreement_phylum => (x -> x*100) => "Agreement (%)",
				dodge = :realdb => "Marker set",
				row = :realvsa => "VSA",
				color=:realdb => "Marker set"
			)
			* visual(BarPlot)
		),
		scales(
			Row = (; categories = vsas),
			DodgeX = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"], palette=AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]]
					 )
		),
		
		figure=(; size=(800,500)),
		axis=(;
			  #xticklabelrotation=pi/2,
			  xticklabelsize=12,
			  limits=(nothing, nothing, 80, 101)
			 ),
		legend=(;
				show=false,
			   framevisible=false,
			   titleposition=:top,
			   position=:bottom,
			   )
	)

	figure = figuregrid.figure

	g = draw!(
		figure[:, end+1],
		(
			mapping(
				[100 .* ssu_monophyly_phylum] => "Monophyletic taxa (%)",
			) *
			visual(HLines, linestyle=:dot, linewidth=1, label="MSA SSU")
		) + (
			mapping(
				[100 .* lsu_monophyly_phylum] => "Monophyletic taxa (%)",
			) *
			visual(HLines, linestyle=:dash, linewidth=1, label="MSA LSU")
		) + (
			data(@chain df begin
				sort(:agreement_phylum)
				groupby([:realdb, :realvsa, :d])
				combine(last)
			end)
			* mapping(
				:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				:monophyly_phylum => (x -> x * 100) => "Monophyletic taxa (%)",
				dodge = :realdb => "Marker set",
				row = :realvsa => "VSA",
				color=:realdb => "Marker set"
			)
			* visual(BarPlot)
		),
		
		scales(
			Row = (; categories = vsas),
			DodgeX = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"], palette=AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]]
					 )
		),
		
		axis=(;
			  #xticklabelrotation=pi/2,
			  xticklabelsize=12,
			  limits = (nothing, nothing, 0, 105)
			 ),
	)
	legend!(
		figure[:, end+1],
		g;
		framevisible=false
	) 

	Label(figure[1, 1, TopLeft()], "A", font = :bold, fontsize = 24, halign = :left)
	Label(figure[1, 2, TopLeft()], "B", font = :bold, fontsize = 24, halign = :left)


	figuregrid
end

# ╔═╡ 3e967c1e-4db3-4c12-ad1c-f667445d221b
let
	f = draw(
		(
			mapping(
				100 .* [ssu_agreement, lsu_agreement] => "Agreement with NCBI (%)",
			) *
			visual(HLines, linestyle=:dot, linewidth=1)
		) + (
			data(@chain df begin
				sort(:agreement_phylum)
				groupby([:realdb, :realvsa, :d])
				combine(last)
			end)
			* mapping(
				:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				:agreement_phylum => (x -> x * 100) => "Agreement with NCBI (%)",
				dodge = :realdb => "Marker set",
				row = :realvsa => "VSA",
				color=:realdb => "Marker set"
			)
			* visual(BarPlot)
		),
		
		scales(
			Row = (; categories = vsas),
			DodgeX = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"], palette=AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]]
					),
			#Color = (; categories = ["BSC", "MAP-T", "MAP-I"]),
		),
		
		figure=(; size=(600,400)),
		axis=(;
			  #xticklabelrotation=pi/2,
			  limits = (nothing, nothing, 75, 100),
			  xticklabelsize=12
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   #position=:bottom,
			   )
	)

	save("../papers/figures/phylospace_agreement_phylum_max.png", f)
	f
end

# ╔═╡ ceff1e2b-9531-4c00-bb6d-8abbd0ba6abc
let
	f = draw(
		(
			mapping(
				100 .* [ssu_agreement, lsu_agreement] => "Agreement with NCBI (%)",
			) *
			visual(HLines, linestyle=:dot, linewidth=1)
		) + (
			data(@chain df begin
				sort(:agreement_phylum)
				groupby([:realdb, :realvsa, :d])
				combine(first)
			end)
			* mapping(
				:d => (x -> string(x)[begin:end-3] * "K") => "Dimensionality",
				:agreement_phylum => (x -> x * 100) => "Agreement with NCBI (%)",
				dodge = :realdb => "Marker set",
				row = :realvsa => "VSA",
				color=:realdb => "Marker set"
			)
			* visual(BarPlot)
		),
		
		scales(
			Row = (; categories = vsas),
			DodgeX = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"]),
			Color = (; categories = ["SSU", "LSU", "rProteins", "SSU+LSU", "SSU+rProteins",  "LSU+rProteins", "SSU+LSU+rProteins"], palette=AlgebraOfGraphics.wongcolors()[[1,7,6,3,4,2,5]]
					),
			#Color = (; categories = ["BSC", "MAP-T", "MAP-I"]),
		),
		
		figure=(; size=(600,400)),
		axis=(;
			  #xticklabelrotation=pi/2,
			  limits = (nothing, nothing, 45, 105),
			  xticklabelsize=12
			 ),
		legend=(;
			   framevisible=false,
			   titleposition=:top,
			   #position=:bottom,
			   )
	)

	save("../papers/figures/phylospace_agreement_phylum_min.png", f)
	f
end

# ╔═╡ db5410f0-ab26-4313-b1e8-7f564c93a16b
[1:3..., 5:7..., 9]

# ╔═╡ b7d1c1e5-6c17-4b2a-9048-b2f40c15dfe5
order_db = ["ssu", "lsu", "rps", "ssu+lsu", "ssu+rps", "lsu+rps", "ssu+lsu+rps"]

# ╔═╡ abf28f64-2ce2-4b44-bc96-024b14687d15
@chain df begin
	#filter(r -> r.vsa == "mapt", _)
	filter(r -> r.d == 100_000, _)
	filter(r -> r.db == "ssu+lsu+rps", _)
	sort([:agreement_phylum, :agreement_order])
	groupby([:vsa])
	combine(last)
	#_[!, :k]
end

# ╔═╡ 6f7b662b-4b9e-4a5b-b591-f3da5dad2c11
tocompare = @chain df begin
	filter(r -> r.vsa == "mapt", _)
	filter(r -> r.d == 100_000, _)
	filter(
		r -> (r.db == "ssu" && r.k == "16") ||
			 (r.db == "lsu" && r.k == "16") ||
			 (r.db == "rps" && r.k == "7") ||
			 (r.db == "ssu+lsu" && r.k == "16+16") ||
			 (r.db == "ssu+rps" && r.k == "16+7") ||
			 (r.db == "lsu+rps" && r.k == "16+7") ||
			 (r.db == "ssu+lsu+rps" && r.k == "16+16+7"),
		_
	)
	sort([:monophyly_phylum])
	groupby([:db])
	combine(last)
	sort([:db], by=x -> findfirst(y -> x == y, order_db))
end

# ╔═╡ 869528c2-ea9a-43a4-b4f7-0293939e40b7
@chain df begin
	filter(r -> r.vsa == "mapi", _)
	filter(r -> r.d == 100_000, _)
	filter(
		r -> (r.db == "ssu" && r.k == "16") ||
			 (r.db == "lsu" && r.k == "16") ||
			 (r.db == "rps" && r.k == "7") ||
			 (r.db == "ssu+lsu" && r.k == "16+16") ||
			 (r.db == "ssu+rps" && r.k == "16+7") ||
			 (r.db == "lsu+rps" && r.k == "16+7") ||
			 (r.db == "ssu+lsu+rps" && r.k == "16+16+7"),
		_
	)
	sort([:monophyly_phylum])
	groupby([:db])
	combine(last)
	sort([:db], by=x -> findfirst(y -> x == y, order_db))
end

# ╔═╡ f1c1b447-7996-4784-9776-6686ea31f0e1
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

# ╔═╡ 8d5f8c53-7917-48f8-8846-ee23b7351a3a
let
	tocompare = @chain df begin
		filter(r -> r.vsa == "mapi", _)
		filter(r -> r.d == 10_000, _)
		filter(
			r -> (r.db == "ssu" && r.k == "9") ||
				 (r.db == "lsu" && r.k == "9") ||
				 (r.db == "rps" && r.k == "5") ||
				 (r.db == "ssu+lsu" && r.k == "9+9") ||
				 (r.db == "ssu+rps" && r.k == "9+5") ||
				 (r.db == "lsu+rps" && r.k == "9+5") ||
				 (r.db == "ssu+lsu+rps" && r.k == "9+9+5"),
			_
		)
		sort([:monophyly_phylum])
		groupby([:db])
		combine(last)
		sort([:db], by=x -> findfirst(y -> x == y, order_db))
	end
end

# ╔═╡ 7446c2b5-ae79-4c83-904a-ca01c6f7ffb5


# ╔═╡ 5343bcba-7281-41be-81f3-ab37e20fa03a


# ╔═╡ Cell order:
# ╠═11e3a4f0-5032-11f1-99ba-c3e05ccf2535
# ╠═6927888f-f43c-45da-a3ce-886db4a48f77
# ╠═e4c5a830-a872-485f-91f0-12d30666a511
# ╠═b351023e-2227-4667-ac30-075bf58e89c9
# ╠═b9b978ae-ce67-447d-8bb6-62757a9158af
# ╟─cbc1c2c7-7258-406d-8c8e-99ea926cac5c
# ╠═4def21c6-d141-428b-8a50-ca2c543de8e1
# ╠═52b5fb20-b4e7-4b5d-b751-42ac388d6a97
# ╠═360331d7-31c8-4736-a5db-acaf5995f075
# ╠═ea22a83e-3b23-4248-bc13-2ef7c3ea070e
# ╠═a1f4acf9-164c-439a-b7e2-5d1df7321529
# ╠═a74221de-d6db-4edc-a893-40a0b5cea9c3
# ╠═8ef99547-1705-4dbc-9746-66e26eb33f6a
# ╟─42f46e8f-2cb7-49ae-9d21-ab5f3c9ca5dd
# ╠═2aec197c-1e58-40db-a6d0-7612a2827c1d
# ╠═26af68b0-1bf9-42df-b736-12bde8df7d81
# ╠═a8b81a77-6769-4c95-8e7e-73ac670a8f91
# ╠═fb9bf3d4-3c8c-4e13-a430-c51cc2d998f4
# ╠═d01a7cc7-a905-4f6c-8e1a-8d4ba6259fff
# ╠═d64ca2ab-00a8-474d-b2ea-ace225e97667
# ╠═7296f66e-4aaa-4a56-905a-36b7ed9fc9a9
# ╠═266e52fc-b155-46f3-9723-5adaec22802a
# ╠═5a7a64f1-1c1b-4881-872e-7b3836880157
# ╠═7ee067c3-8080-4c29-9aff-f0f1d0ddda57
# ╠═4847cb82-f8e3-47e2-810c-863d966c0b02
# ╠═b1305074-7f4a-4c46-8777-d9530d15fc82
# ╠═76e236ac-2dd3-46ab-a33d-9c28bff33e59
# ╠═763e6086-8139-45f3-adf9-6c1952596932
# ╠═77dedd6a-a285-4fdc-8139-611ed57bd011
# ╠═111542df-c36a-47eb-8b6c-84e43a0e7987
# ╠═5acd8dc2-b321-40bf-aa28-584186236940
# ╠═5229e91d-1821-44c8-99b4-61ac2c6eb1b6
# ╠═dccfe78e-8ef6-44e4-abee-e95c5c978e8e
# ╠═791b6272-b704-4347-a956-2289e75231ce
# ╠═4cf63df5-f7eb-462d-8803-204c7699575d
# ╠═6c7cdf26-5c1b-4edd-a582-ecf287645494
# ╠═e782d348-f229-4a7c-8803-3f29ed15a931
# ╠═8137ca52-8dfa-49b5-9b26-3af47dd02486
# ╠═8f0e56ad-a3d1-45d1-8b82-f6371e89d2dd
# ╠═14bcfb20-48df-49fc-bcbc-93264220123c
# ╠═8aeb9aff-fbc1-4690-b1db-4cfd521f3702
# ╠═7586404f-dde5-4147-ac47-c162cf778dfa
# ╠═6e844f9c-5429-4d16-b172-59b82ea7fec4
# ╠═19204fde-0c34-43f0-8b2d-5ace04e338c4
# ╠═1308c45d-f97d-45f3-b18e-e92b73464121
# ╠═58760e43-378b-485e-b14e-2460e45bb86a
# ╠═bdb5a6d3-a6f0-4ae6-b665-320ceea44510
# ╠═1ab219bf-479b-4411-88be-776c2d48f49a
# ╠═4a036128-b9fa-45db-9262-00cd2a575fdd
# ╠═07d4d9a8-5e2a-431e-a9c3-0101d1771a45
# ╠═daef2e78-9b26-437e-af88-3d6f7b3509b2
# ╠═c02a513c-1cf6-4df9-998e-8f3d1b1d4618
# ╠═3e967c1e-4db3-4c12-ad1c-f667445d221b
# ╠═ceff1e2b-9531-4c00-bb6d-8abbd0ba6abc
# ╠═db5410f0-ab26-4313-b1e8-7f564c93a16b
# ╠═b7d1c1e5-6c17-4b2a-9048-b2f40c15dfe5
# ╠═abf28f64-2ce2-4b44-bc96-024b14687d15
# ╠═6f7b662b-4b9e-4a5b-b591-f3da5dad2c11
# ╠═869528c2-ea9a-43a4-b4f7-0293939e40b7
# ╠═f1c1b447-7996-4784-9776-6686ea31f0e1
# ╠═8d5f8c53-7917-48f8-8846-ee23b7351a3a
# ╠═7446c2b5-ae79-4c83-904a-ca01c6f7ffb5
# ╠═5343bcba-7281-41be-81f3-ab37e20fa03a

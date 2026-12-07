using Pkg

Pkg.activate("..")

using CSV, DataFrames
using NCBITaxonomy
using FASTX
using ProgressMeter
using JSON
using HTTP
using CodecZlib
using Downloads
using .Threads

# Outputs
const RP_OUT = "../data/raw/rp"
const SSU_OUT = "../data/processed/ssu"
const LSU_OUT = "../data/processed/lsu"
const LUT_OUT = "../data/processed/taxids.tsv"

# COG2024 archaeal-infill inputs (staged under data/raw/cogs)
const COGDIR = "../data/raw/cogs"
const ORG_CSV = joinpath(COGDIR, "cog-24.org.csv")
const COG_CSV = joinpath(COGDIR, "cog-24.cog.csv")
const RPS_TSV = joinpath(COGDIR, "cogs.rps.tsv")
const FAA = joinpath(COGDIR, "COGorg24.faa")
const GENOMES = joinpath(COGDIR, "genomes")
const REMAP_CACHE = joinpath(COGDIR, "taxid_remap.tsv")
const COG_FTP = "https://ftp.ncbi.nih.gov/pub/COG/COG2024/data"
const ARCH_CATS = Set(
    [
        "ASGARDARCHAEOTA", "CRENARCHAEOTA", "EURYARCHAEOTA",
        "NITROSOSPHAEROTA", "THERMOPLASMATOTA", "OTHER_ARCHAEA",
    ]
)

# SILVA helper functions
"""
    taxmap2df(filepath::String) -> DataFrame

Parse SILVA taxmap file and return a table with accession, path, taxid, and organism name.
"""
function taxmap2df(filepath::String)
    df = CSV.read(
        filepath, DataFrame,
        delim = '\t',
        header = true,
        comment = "#",
        types = String,
        silencewarnings = true
    )
    if ncol(df) >= 4
        rename!(
            df,
            "primaryAccession" => "accession",
            "submitted_name" => "organism_name",
            "Unclassified;" => "path"
        )
        select!(df, [:accession, :path, :organism_name])
    else
        error("Unexpected taxmap format with $(ncol(df)) columns")
    end
    return df
end

"""
    path2taxid(filepath::String) -> Dict{String,Int}

Convert tax path file to a mapper from NCBI Species taxonomic path to taxon ID.
"""
function path2taxid(filepath::String)
    df = CSV.read(
        filepath, DataFrame,
        delim = '\t',
        header = [:path, :taxid, :rank],
        comment = "#",
        silencewarnings = true
    )
    return Dict(r.path => r.taxid for r in eachrow(df))
end

"""
    extractorganisms(df::DataFrame, mapper::Dict{String, Int}) -> Dict{String,Dict}

Extract organisms with maximum coverage strategy, prioritizing phylogenetic diversity over strict quality.
"""
function extractorganisms(df::DataFrame, mapper::Dict{String, Int})
    organisms = Dict{String, Dict{Symbol, Any}}()
    for row in eachrow(df)
        # Check if organism has a name
        name = strip(row.organism_name)
        isempty(name) && continue

        # Minimum quality filter
        occursin(
            r"unidentified|environmental|uncultured|metagenome|unclassified",
            lowercase(name)
        ) && continue
        occursin(
            r"unidentified|environmental|uncultured|metagenome|unclassified",
            lowercase(row.path)
        ) && continue

        # Store accession with metadata
        organisms[row.accession] = Dict(
            :taxid => mapper[row.path],
            :name => name
        )
    end

    return organisms
end

"""
    diversity(organisms::Dict) -> Dict{Symbol,Int}

Get taxonomic diversity statistics
"""
function diversity(organisms::Dict)
    domains = Set{NCBITaxon}()
    kingdoms = Set{NCBITaxon}()
    phyla = Set{NCBITaxon}()
    classes = Set{NCBITaxon}()
    orders = Set{NCBITaxon}()
    families = Set{NCBITaxon}()
    genera = Set{NCBITaxon}()
    species = Set{NCBITaxon}()

    for (_, info) in organisms
        tax = Dict(info[:ncbi])
        haskey(tax, :domain) && push!(domains, tax[:domain])
        haskey(tax, :kingdom) && push!(kingdoms, tax[:kingdom])
        haskey(tax, :phylum) && push!(phyla, tax[:phylum])
        haskey(tax, :class) && push!(classes, tax[:class])
        haskey(tax, :order) && push!(orders, tax[:order])
        haskey(tax, :family) && push!(families, tax[:family])
        haskey(tax, :genus) && push!(genera, tax[:genus])
        haskey(tax, :species) && push!(species, tax[:species])
    end

    return Dict(
        :n_domains => length(domains),
        :n_kingdoms => length(kingdoms),
        :n_phyla => length(phyla),
        :n_classes => length(classes),
        :n_orders => length(orders),
        :n_families => length(families),
        :n_genera => length(genera),
        :n_species => length(species),
    )
end

"""
    taxid2ranks(taxid::Int) -> Vector{Pair{Symbol,NCBITaxon}}

Get major taxonomic ranks for a given NCBI taxon ID
"""
function taxid2ranks(taxid::Int)
    l = map(lineage(taxon(taxid))) do r
        if rank(r) ∈ [:domain, :kingdom, :phylum, :class, :order, :family, :genus, :species]
            rank(r) => r
        end
    end
    return filter(!isnothing, l)
end

# UniProt helper functions
const UNIPROT_RP_FILTER = "(keyword:KW-0689) AND (go:0003735) AND (protein_name:ribosomal)"
const RP_PATTERN = r"[Rr]ibosomal.*protein ([buea]?\w+)"

"""
    is_ribosomal_protein(description::AbstractString) -> Bool

Return `true` if the protein description names a specific ribosomal protein
(e.g. "50S ribosomal protein L2"), matching `RP_PATTERN`. Applied to every
protein source so all kept proteins are directly comparable.
"""
function is_ribosomal_protein(description::AbstractString)::Bool
    return occursin(RP_PATTERN, description)
end

"""
    download_ribosomal_proteins(taxon_id, output_file; retries, delay) -> Nothing

Download ribosomal proteins for a given NCBI taxonomy ID from UniProt.
Fallback function for individual downloads when batch fails.
"""
function download_ribosomal_proteins(
        taxon_id::Int,
        output_file::String;
        retries::Int = 3,
        delay::Float64 = 0.35
    )
    query = "(organism_id:$taxon_id) AND $UNIPROT_RP_FILTER"
    url = "https://rest.uniprot.org/uniprotkb/stream"
    params = Dict("query" => query, "format" => "fasta")

    success = false
    for attempt in 1:retries
        try
            response = HTTP.get(url, query = params, readtimeout = 30)
            decompressed = transcode(GzipDecompressor(), response.body)
            body = String(decompressed)
            if length(body) > 0
                # Keep only records naming a specific ribosomal protein
                rp_records = FASTA.Record[]
                for r in FASTAReader(IOBuffer(body))
                    is_ribosomal_protein(description(r)) && push!(rp_records, r)
                end
                if !isempty(rp_records)
                    FASTA.Writer(open(output_file, "w")) do io
                        for r in rp_records
                            write(io, r)
                        end
                    end
                    success = true
                end
                break
            end
        catch e
            print(e)
            if attempt == retries
                @debug "Query failed: $query" exception = e
            end
            sleep(delay * attempt)
        end
    end

    return if !success
        error("Couldn't download ribosomal proteins for taxon $taxon_id")
    end
end

"""
    count_ribosomal_proteins(taxon_id; retries, delay) -> Int

Get the number of ribosomal proteins for a given NCBI taxonomy ID via a
lightweight HEAD-like request (size=0) to UniProt, reading X-Total-Results.
"""
function count_ribosomal_proteins(
        taxon_id::Int;
        retries::Int = 3,
        delay::Float64 = 0.35
    )
    query = "(organism_id:$taxon_id) AND $UNIPROT_RP_FILTER"
    url = "https://rest.uniprot.org/uniprotkb/search"
    params = Dict("query" => query, "format" => "json", "size" => "0")

    for attempt in 1:retries
        try
            response = HTTP.get(url, query = params, readtimeout = 15)
            for (name, value) in response.headers
                if lowercase(name) == "x-total-results"
                    return parse(Int, value)
                end
            end
            return 0
        catch e
            if attempt == retries
                @debug "Count query failed for taxon $taxon_id" exception = e
                return 0
            end
            sleep(delay * attempt)
        end
    end
    return 0
end

"""
    select_best_taxids(rrna_organisms) -> Set{Int}

For each species, select the taxon ID with the most ribosomal proteins in UniProt.
Returns the set of selected taxon IDs.
"""
function select_best_taxids(rrna_organisms::Dict{String, Dict{Symbol, Any}})
    # Group accessions by species-level taxon
    species_to_taxids = Dict{String, Set{Int}}()
    for (acc, info) in rrna_organisms
        ncbi_ranks = Dict(info[:ncbi])
        species_key = if haskey(ncbi_ranks, :species)
            string(ncbi_ranks[:species])
        else
            # No species rank — use the taxid directly as a unique key
            "taxid_$(info[:taxid])"
        end
        if !haskey(species_to_taxids, species_key)
            species_to_taxids[species_key] = Set{Int}()
        end
        push!(species_to_taxids[species_key], info[:taxid])
    end

    # For species with multiple taxids, pick the one with the most RP
    unique_taxids = Set{Int}()
    ambiguous_species = Dict{String, Set{Int}}()
    for (sp, taxids) in species_to_taxids
        if length(taxids) == 1
            push!(unique_taxids, first(taxids))
        else
            ambiguous_species[sp] = taxids
        end
    end

    if !isempty(ambiguous_species)
        all_ambiguous_taxids = collect(reduce(union, values(ambiguous_species)))
        @info "Counting ribosomal proteins for $(length(all_ambiguous_taxids)) ambiguous taxon IDs across $(length(ambiguous_species)) species..."
        taxid_counts = Dict{Int, Int}()
        pbar_count = Progress(length(all_ambiguous_taxids); showspeed = true, desc = "Counting RP: ")
        lk = ReentrantLock()
        @threads for tid in all_ambiguous_taxids
            c = count_ribosomal_proteins(tid)
            lock(lk) do
                taxid_counts[tid] = c
            end
            next!(pbar_count)
        end

        for (sp, taxids) in ambiguous_species
            best_tid = first(taxids)
            best_count = get(taxid_counts, best_tid, 0)
            for tid in taxids
                c = get(taxid_counts, tid, 0)
                if c > best_count
                    best_tid = tid
                    best_count = c
                end
            end
            push!(unique_taxids, best_tid)
        end
    end

    @info "Selected $(length(unique_taxids)) unique taxon IDs from $(length(species_to_taxids)) species"
    return unique_taxids
end

"""
    uniprot_protein_name(entry::Dict) -> String

Extract the protein name from a UniProt JSON entry, falling back through
recommended and submitted names.
"""
function uniprot_protein_name(entry::Dict)
    return try
        entry["proteinDescription"]["recommendedName"]["fullName"]["value"]
    catch
        try
            entry["proteinDescription"]["submittedName"][1]["fullName"]["value"]
        catch
            "Unknown protein"
        end
    end
end

"""
    json_to_fasta(entry::Dict) -> String

Convert a UniProt JSON entry to a FASTA-formatted string.
"""
function json_to_fasta(entry::Dict)
    accession = entry["primaryAccession"]
    entry_name = get(entry, "uniProtkbId", accession)
    organism = get(get(entry, "organism", Dict()), "scientificName", "Unknown")
    org_id = get(get(entry, "organism", Dict()), "taxonId", 0)
    protein_name = uniprot_protein_name(entry)
    sequence = get(get(entry, "sequence", Dict()), "value", "")
    header = "sp|$accession|$entry_name $protein_name OS=$organism OX=$org_id"
    return ">$header\n$sequence\n"
end

"""
    download_ribosomal_proteins_batch(taxon_ids, output_dir; retries, delay) -> Set{Int}

Download ribosomal proteins for a batch of NCBI taxonomy IDs from UniProt
using a single combined OR query with JSON format. Parses the response,
groups proteins by organism, converts to FASTA, and saves per-taxon files.

Returns the set of taxon IDs that were successfully downloaded (had proteins).
"""
function download_ribosomal_proteins_batch(
        taxon_ids::Vector{Int},
        output_dir::String;
        retries::Int = 3,
        delay::Float64 = 0.5
    )
    # Build combined OR query
    org_clause = "(" * join(["organism_id:$tid" for tid in taxon_ids], " OR ") * ")"
    query = "$org_clause AND $UNIPROT_RP_FILTER"
    url = "https://rest.uniprot.org/uniprotkb/search"
    fields = "accession,id,protein_name,organism_name,organism_id,sequence"

    # Paginated download — collect all results
    all_entries = Dict{String, Any}[]

    for attempt in 1:retries
        try
            all_entries = Dict{String, Any}[]
            # First page
            params = Dict(
                "query" => query,
                "format" => "json",
                "fields" => fields,
                "size" => "500"
            )
            response = HTTP.get(url, query = params, readtimeout = 60)
            body = String(transcode(GzipDecompressor(), response.body))
            data = JSON.parse(body)
            append!(all_entries, data["results"])

            # Follow pagination via Link header
            while true
                next_url = nothing
                for (name, value) in response.headers
                    if lowercase(name) == "link"
                        m = match(r"<([^>]+)>;\s*rel=\"next\"", value)
                        if m !== nothing
                            next_url = m.captures[1]
                        end
                    end
                end
                next_url === nothing && break
                response = HTTP.get(next_url, readtimeout = 60)
                body = String(transcode(GzipDecompressor(), response.body))
                data = JSON.parse(body)
                append!(all_entries, data["results"])
            end
            break  # Success — exit retry loop
        catch e
            if attempt == retries
                @warn "Batch query failed for taxon IDs: $taxon_ids" exception = e
                return Set{Int}()
            end
            sleep(delay * attempt)
        end
    end

    # Group entries by organism taxon ID
    by_organism = Dict{Int, Vector{Dict{String, Any}}}()
    for entry in all_entries
        org_id = try
            entry["organism"]["taxonId"]
        catch
            continue
        end
        if !haskey(by_organism, org_id)
            by_organism[org_id] = Dict{String, Any}[]
        end
        push!(by_organism[org_id], entry)
    end

    # Write FASTA files per organism, keeping only named ribosomal proteins
    successful = Set{Int}()
    for (org_id, entries) in by_organism
        rp_entries = filter(e -> is_ribosomal_protein(uniprot_protein_name(e)), entries)
        isempty(rp_entries) && continue
        output_file = joinpath(output_dir, "$org_id.fasta")
        open(output_file, "w") do io
            for entry in rp_entries
                write(io, json_to_fasta(entry))
            end
        end
        push!(successful, org_id)
    end

    return successful
end

# NCBI COG in-fill helper functions
"""Download `url` → `path` (atomic) if not already present."""
function ensure_file(path, url)
    isfile(path) && return path
    @info "downloading $(basename(path)) …"
    tmp = path * ".part"
    Downloads.download(url, tmp)
    mv(tmp, path; force = true)
    return path
end

"""
    resolve_taxid(orig, name, cache) -> Int | Nothing

Return a **current** NCBI taxid that NCBITaxonomy can place. COG2024 carries some stale/merged ids
(e.g. 1379040→1126236) that would otherwise crash lineage lookups. Strategy: (1) keep `orig` if it
already resolves; (2) else map merged→current via the NCBI taxonomy API and validate; (3) else fall back
to a name lookup. `cache` memoizes across rows.
"""
function resolve_taxid(orig::Integer, name::AbstractString, cache::Dict{Int, Int})
    haskey(cache, orig) && return cache[orig]
    if (
            try
                taxon(orig); true
            catch
                false
            end
        )
        return cache[orig] = orig
    end
    try
        url = "https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/taxon/$orig"
        body = sprint(io -> Downloads.download(url, io))
        cur = Int(JSON.parse(body)["taxonomy_nodes"][1]["taxonomy"]["tax_id"])
        taxon(cur)                       # throws if not in backbone
        return cache[orig] = cur
    catch
    end
    try
        t = taxon(replace(name, '_' => ' '); strict = false)
        t === nothing || return cache[orig] = t.id
    catch
    end
    return nothing
end

"""Remap `archaea.taxid` in place to current NCBI ids; drop unresolved rows; cache & return remaps."""
function normalize_taxids!(archaea::DataFrame)
    cache = Dict{Int, Int}()
    if isfile(REMAP_CACHE)
        for r in CSV.File(REMAP_CACHE; delim = '\t', header = [:old, :new, :name], skipto = 2)
            cache[r.old] = r.new
        end
    end
    remaps = Tuple{Int, Int, String}[]
    newids = Vector{Union{Int, Missing}}(undef, nrow(archaea))
    for (i, row) in enumerate(eachrow(archaea))
        r = resolve_taxid(row.taxid, row.organism, cache)
        newids[i] = r === nothing ? missing : r
        (r !== nothing && r != row.taxid) && push!(remaps, (row.taxid, r, row.organism))
    end
    archaea.taxid = newids
    n_drop = count(ismissing, newids)
    dropmissing!(archaea, :taxid)
    archaea.taxid = Int.(archaea.taxid)
    if !isempty(remaps)
        open(REMAP_CACHE, "w") do io
            println(io, "old\tnew\tname")
            for (o, n, nm) in unique(remaps)
                println(io, "$o\t$n\t$nm")
            end
        end
    end
    return remaps, n_drop
end

"""Stream cog-24.cog.csv once; keep ribosomal-protein rows for the given assemblies."""
function archaeal_rp_hits(cog_csv, assemblies::Set, rp_cogs::Set)
    rows = NamedTuple{(:accession, :assembly, :cog), NTuple{3, String}}[]
    open(cog_csv) do io
        for line in eachline(io)
            f = split(line, ',')
            length(f) < 7 && continue
            (f[2] in assemblies && f[7] in rp_cogs) || continue
            push!(rows, (accession = String(f[3]), assembly = String(f[2]), cog = String(f[7])))
        end
    end
    return DataFrame(rows)
end

"""Stream `faa`, returning accession → sequence for ids in `accessions`."""
function load_sequences(faa, accessions::Set{String})
    seqs = Dict{String, String}()
    reader = open(FASTAReader, faa)
    for rec in reader
        id = identifier(rec)
        if id in accessions
            seqs[id] = sequence(String, rec)
            length(seqs) == length(accessions) && break
        end
    end
    close(reader)
    return seqs
end

"""Write one RP FASTA per taxid (append+dedup by accession when `append`)."""
function write_rp_fastas(hits::DataFrame, seqs::Dict, outdir; append::Bool = false)
    written = Dict{Int, Int}()
    for g in groupby(hits, :taxid)
        taxid = first(g.taxid)
        path = joinpath(outdir, "$(taxid).fasta")

        have = Set{String}()
        if append && isfile(path)
            for rec in open(FASTAReader, path)
                id = identifier(rec)
                push!(have, occursin('|', id) ? String(split(id, '|')[2]) : String(id))
            end
        end
        open(path, append ? "a" : "w") do io
            n = length(have)
            for r in eachrow(unique(g, :accession))
                (haskey(seqs, r.accession) && !(r.accession in have)) || continue
                println(io, ">cog|$(r.accession)|$(r.cog) $(r.cogname) OS=$(r.organism) OX=$(taxid)")
                println(io, seqs[r.accession])
                push!(have, r.accession)
                n += 1
            end
            written[taxid] = n
        end
    end
    return written
end

"""Download+unzip the genome FASTA for an assembly accession (cached). → path | nothing."""
function fetch_genome(acc; workdir = GENOMES)
    fna_dir = joinpath(workdir, acc, "ncbi_dataset", "data", acc)
    if isdir(fna_dir)
        existing = filter(f -> endswith(f, ".fna"), readdir(fna_dir; join = true))
        isempty(existing) || return first(existing)
    end
    zip = joinpath(workdir, "$(acc).zip")
    url = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$(acc)/download?include_annotation_type=GENOME_FASTA"
    try
        isfile(zip) || Downloads.download(url, zip)
        run(pipeline(`unzip -o -q $zip -d $(joinpath(workdir, acc))`, stdout = devnull, stderr = devnull))
        fnas = filter(f -> endswith(f, ".fna"), readdir(fna_dir; join = true))
        return isempty(fnas) ? nothing : first(fnas)
    catch e
        @warn "genome fetch failed" acc exception = e
        return nothing
    end
end

"""barrnap (archaeal HMMs) → (longest 16S, longest 23S) as strings."""
function extract_rrna(fna)
    outseq = tempname() * ".fna"
    run(pipeline(`barrnap --kingdom arc --quiet --outseq $outseq $fna`, stdout = devnull, stderr = devnull))
    ssu, lsu = "", ""
    for rec in open(FASTAReader, outseq)
        id = identifier(rec); s = sequence(String, rec)
        startswith(id, "16S_rRNA") && length(s) > length(ssu) && (ssu = s)
        startswith(id, "23S_rRNA") && length(s) > length(lsu) && (lsu = s)
    end
    rm(outseq; force = true)
    return (ssu = ssu, lsu = lsu)
end

"""For each taxid, try every assembly; keep the longest 16S/23S found. Skips taxids that already have both."""
function backfill_rrna(genomes::DataFrame)
    rep = DataFrame(taxid = Int[], ssu_len = Int[], lsu_len = Int[])
    groups = collect(groupby(genomes, :taxid))
    pbar = Progress(length(groups); desc = "rRNA: ", showspeed = true)
    for g in groups
        taxid = first(g.taxid)
        ssu_p = joinpath(SSU_OUT, "$(taxid).fasta")
        lsu_p = joinpath(LSU_OUT, "$(taxid).fasta")
        if !(isfile(ssu_p) && isfile(lsu_p))
            ssu, lsu, ssu_from, lsu_from = "", "", "", ""
            for acc in g.assembly
                fna = fetch_genome(acc)
                fna === nothing && continue
                r = extract_rrna(fna)
                length(r.ssu) > length(ssu) && ((ssu, ssu_from) = (r.ssu, acc))
                length(r.lsu) > length(lsu) && ((lsu, lsu_from) = (r.lsu, acc))
                isempty(ssu) || isempty(lsu) || break
            end
            isempty(ssu) || open(io -> (println(io, ">$(ssu_from)_16S OX=$(taxid)"); println(io, ssu)), ssu_p, "w")
            isempty(lsu) || open(io -> (println(io, ">$(lsu_from)_23S OX=$(taxid)"); println(io, lsu)), lsu_p, "w")
            push!(rep, (taxid, length(ssu), length(lsu)))
        end
        next!(pbar)
    end
    finish!(pbar)
    return rep
end

# Deduplication and minification helper functions
"""Number of FASTA records in a file."""
function nrecords(fp)
    reader = FASTAReader(open(fp))
    n = 0
    for _ in reader
        n += 1
    end
    close(reader)
    return n
end

# Pipeline
function main()
    # Ensure output paths exist
    mkpath(RP_OUT)
    mkpath(SSU_OUT)
    mkpath(LSU_OUT)

    @info "Step 1: SILVA SSU ∩ LSU organism set"
    @info "  Loading SSU information"
    ssu_path2taxid = path2taxid("../data/raw/tax_ncbi-species_ssu_ref_nr99_138.2.txt")
    ssu_taxmap = taxmap2df("../data/raw/taxmap_ncbi_ssu_ref_nr99_138.2.txt")
    ssu_organisms = extractorganisms(ssu_taxmap, ssu_path2taxid)

    @info "  Loading LSU information"
    lsu_path2taxid = path2taxid("../data/raw/tax_ncbi-species_lsu_ref_nr99_138.2.txt")
    lsu_taxmap = taxmap2df("../data/raw/taxmap_ncbi_lsu_ref_nr99_138.2.txt")
    lsu_organisms = extractorganisms(lsu_taxmap, lsu_path2taxid)

    @info "  Determining organism set via intersection of SSU and LSU..."
    rrna_organisms = Dict{String, Dict{Symbol, Any}}()
    for (accession, ssu_info) in ssu_organisms
        haskey(lsu_organisms, accession) && (rrna_organisms[accession] = ssu_info)
    end
    @info "  Organisms present in both SSU and LSU: $(length(rrna_organisms))"

    @info "  Getting main taxonomic ranks for each organism from NCBI"
    n_rrna_orgs = length(rrna_organisms)
    pbar = Progress(n_rrna_orgs; showspeed = true)
    @threads for (k, v) in collect(rrna_organisms)
        try
            v[:ncbi] = taxid2ranks(v[:taxid])
        catch
            delete!(rrna_organisms, k)
        end
        next!(pbar)
    end
    @info "  Successfully mapped NCBI taxonomy to $(length(rrna_organisms))/$(n_rrna_orgs) organisms"

    @info "  Selecting best taxon ID per species (by UniProt ribosomal-protein count)..."
    best_taxids = select_best_taxids(rrna_organisms)
    n_before_filter = length(rrna_organisms)
    filter!(p -> p.second[:taxid] in best_taxids, rrna_organisms)
    @info "  Filtered organisms: $(length(rrna_organisms))/$(n_before_filter) (kept best taxon per species)"

    @info "Step 2: dump SSU & LSU rRNA (before RP)"
    @info "  Dumping SSU rRNA for the organism set"
    for r in FASTAReader(open("../data/raw/SILVA_138.2_SSURef_NR99_tax_silva.fasta"))
        accession = split(identifier(r), '.')[1]
        ischloroplast = occursin(";Chloroplast;", description(r))
        ismitochondria = occursin(";Mitochondria;", description(r))
        if !ischloroplast && !ismitochondria && accession in keys(rrna_organisms)
            taxid = rrna_organisms[accession][:taxid]
            FASTA.Writer(open(joinpath(SSU_OUT, "$(taxid).fasta"), "a+")) do io
                write(io, r)
            end
        end
    end

    @info "  Dumping LSU rRNA for the organism set"
    for r in FASTAReader(open("../data/raw/SILVA_138.2_LSURef_NR99_tax_silva.fasta"))
        accession = split(identifier(r), '.')[1]
        ischloroplast = occursin(";Chloroplast;", description(r))
        ismitochondria = occursin(";Mitochondria;", description(r))
        if !ischloroplast && !ismitochondria && accession in keys(rrna_organisms)
            taxid = rrna_organisms[accession][:taxid]
            FASTA.Writer(open(joinpath(LSU_OUT, "$(taxid).fasta"), "a+")) do io
                write(io, r)
            end
        end
    end

    @info "Step 3: UniProt ribosomal proteins"
    @info "  Counting ribosomal proteins per taxon ID to pre-filter empty ones..."
    all_taxids = unique([v[:taxid] for (_, v) in rrna_organisms])
    taxids_to_download = filter(tid -> !isfile(joinpath(RP_OUT, "$tid.fasta")), all_taxids)
    @info "  $(length(all_taxids) - length(taxids_to_download)) taxon IDs already downloaded, $(length(taxids_to_download)) to check"

    taxid_rp_counts = Dict{Int, Int}()
    lk_counts = ReentrantLock()
    pbar_counts = Progress(length(taxids_to_download); showspeed = true, desc = "Counting RP: ")
    @threads for tid in taxids_to_download
        c = count_ribosomal_proteins(tid)
        lock(lk_counts) do
            taxid_rp_counts[tid] = c
        end
        next!(pbar_counts)
    end

    taxids_with_rp = filter(tid -> get(taxid_rp_counts, tid, 0) > 9, taxids_to_download)
    taxids_empty = filter(tid -> get(taxid_rp_counts, tid, 0) < 10, taxids_to_download)
    @info "  Pre-filter: $(length(taxids_with_rp)) taxon IDs have ribosomal proteins, $(length(taxids_empty)) skipped"
    if !isempty(taxids_empty)
        empty_set = Set(taxids_empty)
        filter!(p -> !(p.second[:taxid] in empty_set), rrna_organisms)
    end

    @info "  Downloading ribosomal proteins from UniProt in batches of 50..."
    chunks = [taxids_with_rp[i:min(i + 49, end)] for i in 1:50:length(taxids_with_rp)]
    failed_taxids = Int[]
    pbar = Progress(length(chunks); showspeed = true, desc = "Batch download: ")
    for chunk in chunks
        batch_result = download_ribosomal_proteins_batch(chunk, RP_OUT)
        for tid in chunk
            if !(tid in batch_result) && !isfile(joinpath(RP_OUT, "$tid.fasta"))
                try
                    download_ribosomal_proteins(tid, joinpath(RP_OUT, "$tid.fasta"))
                catch e
                    @warn "  Failed to download RP for taxon $tid (batch + individual)" exception = e
                    push!(failed_taxids, tid)
                end
            end
        end
        next!(pbar)
    end
    if !isempty(failed_taxids)
        failed_set = Set(failed_taxids)
        filter!(p -> !(p.second[:taxid] in failed_set), rrna_organisms)
        @warn "  Removed $(length(failed_taxids)) taxon IDs that could not be downloaded"
    end
    @info "  UniProt ribosomal proteins ready for $(length(rrna_organisms)) organisms"
    display(diversity(rrna_organisms))

    @info "Step 4: COG2024 archaeal infill"
    @info "  COG2024 archaeal infill (proteins + barrnap rRNA)"
    if all(isfile, (RPS_TSV, FAA))
        mkpath(GENOMES)
        ensure_file(ORG_CSV, "$COG_FTP/cog-24.org.csv")
        ensure_file(COG_CSV, "$COG_FTP/cog-24.cog.csv")

        archaea = let
            df = CSV.read(ORG_CSV, DataFrame; header = [:assembly, :organism, :taxid, :category])
            filter!(:category => c -> c in ARCH_CATS, df)
            df
        end
        remaps, n_drop = normalize_taxids!(archaea)
        @info "  NCBI Taxonomy identifier normalization" remapped = length(remaps) dropped = n_drop

        rpcogs = CSV.read(RPS_TSV, DataFrame; header = [:norg, :nprot, :cog, :cat, :name], delim = '\t')
        rp_cog_set = Set(String.(rpcogs.cog))
        rp_cog_name = Dict(String(r.cog) => String(r.name) for r in eachrow(rpcogs))

        @info "  Streaming COG assignments for ribosomal proteins"
        cog_hits = let
            df = archaeal_rp_hits(COG_CSV, Set(archaea.assembly), rp_cog_set)
            df = leftjoin(df, archaea, on = :assembly)
            df.cogname = getindex.(Ref(rp_cog_name), df.cog)
            filter!(r -> is_ribosomal_protein(r.cogname), df)   # same regex as UniProt
            df
        end
        @info "  Loading sequences from COGorg24.faa"
        cog_seqs = load_sequences(FAA, Set(cog_hits.accession))
        cog_written = write_rp_fastas(cog_hits, cog_seqs, RP_OUT; append = true)
        @info "  Wrote COG ribosomal proteins" taxids = length(cog_written) proteins = sum(values(cog_written))

        @info "  Extracting rRNA (barrnap) for archaeal taxids missing SSU/LSU"
        backfill_rrna(archaea)
    else
        @warn "COG infill skipped — missing staged inputs $(RPS_TSV) / $(FAA)"
    end

    @info "Step 5: keep to one organism per genus"
    @info "  Keeping one organism per genus, ranked by total (SSU+LSU+RP) records"
    present(dir) = Set(parse.(Int, first.(splitext.(readdir(dir)))))
    common = intersect(present(SSU_OUT), present(LSU_OUT), present(RP_OUT))

    rows = DataFrame(taxid = Int[], ssu = Int[], lsu = Int[], rp = Int[], genus = String[])
    for tid in common
        ranks = try
            Dict(taxid2ranks(tid))
        catch
            continue
        end
        (haskey(ranks, :phylum) && haskey(ranks, :genus)) || continue
        s = nrecords(joinpath(SSU_OUT, "$tid.fasta"))
        l = nrecords(joinpath(LSU_OUT, "$tid.fasta"))
        p = nrecords(joinpath(RP_OUT, "$tid.fasta"))
        (p > 9 && l > 0 && s > 0) || continue
        push!(rows, (tid, s, l, p, string(ranks[:genus])))
    end
    rows.total = rows.ssu .+ rows.lsu .+ rows.rp
    best = combine(groupby(sort(rows, :total, rev = true), :genus), first)
    @info "  Kept $(nrow(best)) organisms from $(nrow(rows)) candidates"

    open(LUT_OUT, "w") do io
        for t in sort(best.taxid)
            println(io, t)
        end
    end
    @info "  Wrote taxids to $(LUT_OUT)"
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end

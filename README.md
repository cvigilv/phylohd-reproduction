# PhyloHD: alignment-free, multimodal phylogenetic reconstruction with hyperdimensional computing

Code for the paper:

> Vigil-Vásquez C, Stock M, Devos D. Alignment-free, multimodal phylogenetic reconstruction with hyperdimensional computing. DOI not yet available.

PhyloHD encodes each molecular component of an organism (here SSU rRNA, LSU rRNA and the ribosomal proteins) as a hypervector, combines the components into one hypervector per organism by binding and bundling, and builds a neighbor-joining tree from the cosine distances between organisms. No alignment or orthology assignment is needed.

This repository holds the code to rebuild the pan-ribosomal dataset of 1,476 organisms, run the 855 reconstructions and the k-mer bootstrap, and draw every figure and table in the paper. The curated dataset and all results are on Zenodo: https://doi.org/10.5281/zenodo.24942648.

## Contents

```
src/PhyloHD.jl         encoders, distances, neighbor joining, k-mer bootstrap
src/PhyloTrees.jl      tree scoring against taxonomy (monophyly, agreement), branch support, consensus, rooting
test/runtests.jl       unit tests for both modules
scripts/               data generation, encoding, reconstruction, bootstrap (run in order)
figures/               Pluto notebooks that draw Figs 2-6 and write the S1 Text tables
notebooks/             Pluto notebooks for the organism labels, S1 Fig A and S1 Fig B
papers/figures/        Fig 1 as submitted (TIFF)
data/raw/cogs/         the list of ribosomal-protein COGs and a taxid remapping table
```

`src/` holds two modules loaded with `include`, not a registered package. Every script and notebook loads them by relative path.

## Requirements

- **Julia 1.12.** Use 1.12 exactly. The basis hypervectors are seeded from Julia's `hash`, which changed in 1.13, so other versions give different hypervectors and different trees. The paper's results were produced with 1.12.6, the version recorded in `Manifest.toml`. With [juliaup](https://github.com/JuliaLang/juliaup): `juliaup add 1.12`, then call `julia +1.12`.
- **External programs**, used by some steps only:

  | Program | Version used | Needed by |
  |---|---|---|
  | `wget` | any | `scripts/0-download-panribosomal.sh` |
  | barrnap | 0.9 | `scripts/1-generate-panribosomal.jl` |
  | MAFFT | 7.526 | `scripts/msa.jl` |
  | FastTree | 2.2.0 | `scripts/msa.jl` |
  | IQ-TREE 2 | 2.4.0 | `scripts/5p-bootstrap*.jl` |

- **GPU (optional).** `src/PhyloHD.jl` uses Apple's Metal for the bootstrap matrix products when a Metal device is available. `scripts/5p-bootstrap.jl` falls back to the CPU with `--cpu`. `scripts/5p-bootstrap-mapi-100k-16+16+5.jl` stops without Metal.
- **Hardware used for the paper:** MacBook Air (2024), Apple M3, 16 GB RAM.

## Installation

```bash
git clone https://github.com/cvigilv/phylohd-reproduction.git
cd phylohd-reproduction
julia +1.12 --project=. -e 'using Pkg; Pkg.instantiate()'
```

Use `Pkg.instantiate()`, not `Pkg.update()` or `Pkg.resolve()`. `instantiate` installs the exact versions in `Manifest.toml`; the other two may move packages to newer versions. Four dependencies are installed from GitHub rather than the General registry: HyperdimensionalComputing.jl, KEGGAPI.jl, BasicTreePlots.jl and PhyloDistances.jl (see `[sources]` in `Project.toml`), which computes the Robinson-Foulds and quartet distances.

Check the installation:

```bash
julia +1.12 --project=. test/runtests.jl
```

`NCBITaxonomy.jl` downloads the NCBI taxonomy dump on first use. Set `NCBITAXONOMY_PATH` to choose where it is stored:

```bash
export NCBITAXONOMY_PATH="$HOME/.cache/ncbitaxonomy"
```

## Reproducing the figures from the deposited results

This is the fast route. It redraws every figure and table from the Zenodo files without rerunning the reconstructions.

1. Download the six archives from https://doi.org/10.5281/zenodo.24942648 (`sequences`, `taxonomy`, `trees`, `msa`, `bootstrap` and `stats`, each a `.tar.gz`) and unpack them at the repository root. This creates `data/processed/` and `data/raw/rp/`:

   ```bash
   for f in /path/to/download/*.tar.gz; do tar -xzf "$f"; done
   ```

2. Open each notebook in `figures/` with Pluto, or run it as a script from inside `figures/`:

   ```bash
   cd figures
   julia +1.12 --project=.. fig-panribosomal-tol.jl
   ```

   The notebooks call `Pkg.activate("..")`, so they use the repository environment, and they read and write paths relative to `figures/`.

| Paper item | Notebook | Output |
|---|---|---|
| Fig 1 | none (schematic) | `papers/figures/Fig1.tif`, the final figure as submitted |
| Fig 2 | `figures/fig-msa-vs-phylohd-tanglegrams.jl` | `papers/figures/fig-msa-vs-phylohd-tanglegrams.{svg,png}` |
| Fig 3 | `figures/sensibility-analysis.jl` | `papers/figures/fig_congruence.svg` |
| Fig 4, tree-space tables in S1 Text | `figures/fig-tree-space.jl` | `papers/figures/fig_tree-space-per-vsa.svg`, `data/processed/stats/tree_space_*.csv` |
| Fig 5, branch-support tables in S1 Text | `figures/fig-bootstrap-comparison.jl` | `papers/figures/fig_bootstrap-summary-mapi.svg`, `data/processed/stats/bootstrap_*.csv` |
| Fig 6 | `figures/fig-panribosomal-tol.jl` | `papers/figures/fig-tol.{svg,png}` |
| S1 Fig A | `notebooks/1-describe-panribosomal.jl` | dataset description plot |
| S1 Fig B | `notebooks/kmer-encoder-benchmark.jl` | encoder benchmark plot |

S1 Fig B measures run time and memory, so its numbers depend on the machine.

## Running the full pipeline

Run the Julia scripts from inside `scripts/`: they activate the environment with `Pkg.activate("..")` and use paths relative to that folder. Start Julia with several threads (`-t auto`); encoding, reconstruction and the bootstrap are multithreaded.

| Step | Command (from `scripts/` unless noted) | Writes to `data/` |
|---|---|---|
| 1. Download SILVA 138.2 | `bash 0-download-panribosomal.sh` | `raw/SILVA_*`, `raw/tax*_138.2.txt` |
| 2. Build the dataset | `julia +1.12 -t auto 1-generate-panribosomal.jl` | `processed/ssu/`, `processed/lsu/`, `raw/rp/`, `processed/taxids.tsv` |
| 3. Assign taxonomy | open `notebooks/1-describe-panribosomal.jl` in Pluto | `processed/itol/` |
| 4. Encode | `julia +1.12 -t auto 2p-encode-panribosomal.jl` | `processed/hvs/` (about 9 GB) |
| 5. Reconstruct 855 trees | `julia +1.12 -t auto 3p-reconstruct-panribosomal.jl` | `processed/nws/` |
| 6. Alignment-based baseline | `julia +1.12 -t auto msa.jl` | `processed/msa/` |
| 7. Score the trees | `julia +1.12 -t auto 4p-analyze-tree.jl` | `processed/stats/monophyly.csv` |
| 8. Tree space | run `figures/fig-tree-space.jl` | `processed/stats/tree_space_*.csv` |
| 9. Bootstrap | `julia +1.12 -t auto 5p-bootstrap.jl` (add `--cpu` without Metal) | `processed/bootstrap/` |
| 10. Bootstrap for Fig 6 | `julia +1.12 -t auto 5p-bootstrap-mapi-100k-16+16+5.jl` | `processed/bootstrap/` |
| 11. Figures | the remaining notebooks, as in the previous section | `papers/figures/`, `processed/stats/` |

Notes on individual steps:

- **Step 1** finds the repository root with `git rev-parse`, so run it inside the cloned repository.
- **Step 2** queries UniProt, NCBI Datasets and the COG2024 FTP site, and downloads archaeal genome assemblies for barrnap. It needs network access; our run wrote its output over about 40 minutes. These services change over time, so a rerun can return a slightly different set of sequences than the one deposited on Zenodo. To reproduce the paper exactly, start from the deposited FASTA files at step 4.
- **Step 3** is a notebook, not a script. It assigns NCBI taxonomy to each organism and writes the `itol/` label files that define the 1,476 organisms; every later step reads them. The paper used the NCBI taxonomy retrieved on 2026-07-06. A newer dump can change names or ranks.
- **Step 8** comes before the bootstrap because `5p-bootstrap.jl` reads the representative configurations from `stats/tree_space_representatives.csv`.
- **Steps 9 and 10** call IQ-TREE to map bootstrap support onto the observed trees. Both scripts run `iqtree2` from `PATH`, or the program named in the `IQTREE_CMD` environment variable, and stop at startup if neither is found:

  ```bash
  IQTREE_CMD=/path/to/iqtree2 julia +1.12 -t auto 5p-bootstrap.jl
  ```

  Both scripts read `PHYLOHD_ENCODING_RAM_GIB` (default 16) to cap the memory used while encoding replicates. Both use seed 42.
- **Step 6** calls `mafft` from `PATH` and FastTree from `../bin/FastTree`. Put a FastTree 2.2.0 binary there, or edit the `FASTTREE` constant in `msa.jl`.

Approximate run times on the MacBook Air above, taken from the timestamps of the output files written for the paper:

| Step | Time |
|---|---|
| 2. Build the dataset | at least 40 min, limited by the network |
| 4. Encode | about 1 h |
| 5. Reconstruct 855 trees | about 30 min |
| 6. Alignment-based baseline | about 15 min |
| 9. Bootstrap, 21 configurations | about 6.5 h: about 1 min per configuration at 1K, 2–5 min at 10K, 15–85 min at 100K |
| 10. Bootstrap for Fig 6 | about 1.5 h |

Steps 3, 7 and 8 and the figure notebooks were not timed.

## Data layout

```
data/
├── raw/
│   ├── rp/{taxid}.fasta            ribosomal proteins per organism
│   └── cogs/                       COG2024 inputs to step 2
└── processed/
    ├── ssu/{taxid}.fasta           SSU rRNA per organism
    ├── lsu/{taxid}.fasta           LSU rRNA per organism
    ├── taxids.tsv                  candidate NCBI taxids
    ├── itol/                       organism list and taxonomy labels per rank
    ├── hvs/                        hypervectors (not deposited; step 4 rebuilds them)
    ├── nws/                        855 PhyloHD trees
    ├── msa/                        MAFFT alignments and FastTree trees
    ├── bootstrap/                  observed trees, replicates, support-annotated trees
    └── stats/                      tables behind the figures
```

Leaves in every tree are named by NCBI taxid. Tree file names record the parameters, for example `panribosomal.db=ssu+lsu+rps_set=first+first+all_vsa=mapi_d=100000_encoder=kmer_k=16+16+5_tree=NJ.nw`:

- `db`: marker set (`ssu`, `lsu`, `rps` for ribosomal proteins, joined by `+` when bundled);
- `set`: which sequences per organism (`first` rRNA copy, `all` ribosomal proteins);
- `vsa`: vector symbolic architecture (`mapb`, `mapt`, `mapi` for MAP-B, MAP-T, MAP-I);
- `d`: hypervector dimensionality;
- `k`: k-mer size for each marker, in `db` order.

## Citation

If you use this code, please cite the paper above. `CITATION.cff` holds the citation in machine-readable form.

## License

Code: MIT, see `LICENSE`. The data on Zenodo are under CC BY 4.0.

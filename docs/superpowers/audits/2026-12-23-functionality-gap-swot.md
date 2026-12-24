# Functionality, gap and SWOT audit, 2026-12-23

Scope: the whole toolkit at `main` 4adbd97 (v0.15.0), read for what it does rather than for defects:
what each of the 46 commands does in the code, how mature it is, what a user of comparable tools would
expect and not find, which reported figures are scientifically questionable, and the state of
distribution and maintenance. Four read-only reviews ran in parallel (stages 0-2; stages 3-6 and the
store; analysis and reporting; engineering and operations); the findings below that concern code were
checked against the source. Nothing in the repository was changed. The earlier audits
(`2026-10-12-code-audit.md`, `2026-10-21-*.md`) and the CHANGELOG were read so that fixed defects are not
reported again.

## 1. Measurements

| Measure | Value at 4adbd97 |
|---|---|
| Package | 157 modules, 43,337 lines (27,765 SLOC) |
| Tests | 147 files, 69,263 lines; 4,339 pass, 4 deselected (network); 219 s; 96% line coverage |
| `make check` | all gates pass, 12 s |
| Complexity | 0 functions at rank D; 104 at rank C against `MAX_RANK_C` = 104 (no headroom) |
| Lint exemptions | B902 25 modules, D101-D103 64 modules (29 and 67 at the tech-debt audit) |
| CI | ci.yml, smoke.yml (nightly), audit.yml (weekly), CodeQL green; release.yml green, PyPI job skipped |
| Distribution | GitHub releases only (18, v0.4.0-v0.15.0); not on PyPI or bioconda; no container; no `CITATION.cff` |
| Contributors | one person; 83% of all commits and 97% since 2026-09-01 carry an AI co-author line |
| Last commit | 2026-11-24 |

Tech-debt items of 2026-10-21: D4, D5 and D7 are fixed; D3 is partly done; D1, D2, D6 and D9 are open (D1
and D6 have grown: `data/sra/accession.py` 783 lines, `data/sra/store_handoff.py` 738); D8 is overdue
(`cli/commands/renamed.py:15` names 0.13.0 as the removal release).

## 2. Maturity by stage

| Stage | Commands | Assessment |
|---|---|---|
| 0. Genomes | `genome_search`, `genome_download`, `genome_prepare` | Solid. `genome_prepare` largely repeats `genome_download`; its manifest has no reader. |
| 1. Screen | `branchwater_search`, `parse_containment` | Solid client (threshold applied client-side, cache keyed on sketch, threshold and server). One genome per call; `use_branchwater` only copies files. |
| 1b. Metadata | `download_metadata`, `parse_metadata` and five counting and plotting commands | Fetching is solid. `single_sample` writes no file; `plot_metadata_counts` does nothing without `--save-format`. |
| 2. Select | `select_datasets`, `blacklist` | Solid; one exact-match metadata filter; no grouping by BioSample or BioProject. |
| 3. Download | `download_sra`, `sra_info`, `sra_validate` | Download is solid (staged publish, spot-count verdicts, locks, exit codes). `sra_validate` reads the first record per file only; `--md5` needs a store. |
| 4. QC | `sra_profile`, `sra_report`, `sra_sketch` | Usable. Grades use fixed thresholds that suit Illumina data. |
| 5-6. Extract, assemble | `extract_target_reads` | Usable with caveats: one reference, `-x sr` by default, MAPQ 0 kept, no identity filter, megahit only. |
| Store | nine `store_*` commands | The most mature part: catalogue, journal and reindex, staged copies, GC guard. |
| State, reporting | `status`, `results_table`, `runs`, `project_report` | Solid. |
| Analysis | `diversity_analysis`, `taxonomic_summary`, `interactive_plot`, `validate_taxonomy` | Generic community-ecology tools applied to a table they do not fit (section 3). |

## 3. Defects found

1. **`max_containment` is analysed as a genome.** `parse_containment` adds a numeric `max_containment`
   column (`data/branchwater.py:450`); `read_matrix` drops only non-numeric columns
   (`data/defaults.py:74`) and no analysis module removes it. With one genome and four samples,
   `diversity_analysis` reported 2 observed species and Shannon = ln 2 for every sample.
2. **Containment is documented and used as abundance.** `docs/analysis_commands.md:8` and the README
   example present `parsed_containment.txt` as an abundance matrix. Containment saturates at 1, does not
   sum over genomes, and related genomes share k-mers. `taxonomic_summary` sums containments per taxon
   (`data/taxonomy.py:452`): two genomes of one genus at 0.9 and 0.8 give 1.7. With one target genome every
   sample's alpha diversity is 0.
3. **`genome_fraction_estimate` is a length ratio.** It is total contig length over reference length
   (`cli/commands/extraction_assembly.py:139`); it counts off-target and redundant contigs and can exceed 1.
4. **Assembly GC is stored as a fraction** (`data/assembly.py:313`), against the project rule that GC is in
   percent; `results_table` converts it (`processing/results.py:86`), the registry does not.
5. **Placeholder QC figures.** `vector_contamination` is always 0.0 (`sra/quality.py:310`); the QC
   recommendations in `sra/analytics.py` are called only by tests; the quality grade rates every Nanopore
   run fair or poor.
6. **Documentation contradicts the code.** `docs/pipeline_overview.md:40` says `genome_download` records
   nothing in the registry; it does (`cli/commands/genome.py:242-249`).
7. **Renamed-command pointers past their removal release** (D8).
8. **Inconsistent positive controls.** `download_test_genome` fetches *Rickettsia prowazekii*; the
   zero-result warning of `branchwater_search` recommends *Salmonella* LT2.

## 4. Gap analysis

| Area | Current state | Expected (comparable tools) | Impact | Effort |
|---|---|---|---|---|
| Misattribution to relatives | single-reference mapping, MAPQ 0 kept, no identity filter, default containment 0.1 (cANI about 0.90) | competitive mapping (CoverM), identity filters, expected against observed breadth (inStrain) | High: extracted reads are not by themselves evidence of the target | M |
| Presence call | breadth at >= 1x and mean depth | a stated presence or absence call (breadth, depth, ANI from reads) | High | M |
| Prevalence denominator | the funnel starts at the hits; the number of metagenomes searched is not recorded | prevalence by environment, host, place and time | High for surveillance | M |
| Provenance | Branchwater server URL, index snapshot, GTDB release and mapper version not recorded (megahit only); stages 0-2 write no run log | every database and tool version recorded | High for publication | S |
| Metadata selection | one exact-match column; no BioSample or BioProject grouping | several criteria, ranges, patterns, de-replication | M | S-M |
| Download sources | NCBI `fasterq-dump` only; md5 computed locally | ENA HTTPS or Aspera with ENA md5, cloud buckets (nf-core/fetchngs) | M | M |
| Long reads | download works; `--preset` chosen by hand; megahit accepts long reads unguarded | preset from the platform; a long-read assembler | M | S-M |
| Preprocessing | no trimming, no host-read removal | fastp, host depletion | M | M |
| Assembly follow-up | contig statistics only | reference comparison (MetaQUAST), CheckM2 | M | M |
| Batch screening | one genome per `branchwater_search` | manifest or pangenome search | M | S |
| Distribution | none outside GitHub | PyPI, bioconda, BioContainer, citation | High for adoption | S |
| Workflow managers | SLURM templates in `docs/hpc.md` | nf-core module or Snakemake wrapper | M | M (container first) |
| Exports | TSV | MultiQC, BIOM or phyloseq, RO-Crate | L-M | S-M |

## 5. SWOT

**Strengths.** Data safety (staged publish, store copy verified before a project folder is replaced,
journal-backed catalogue that `store_reindex` rebuilds). Operability (exit codes designed for batch
resubmission, signal handling that stops tool process groups, `doctor --for`, resume by re-running).
Project state (typed registry, `status --next`, run log with `runs --diff`, `results_table` with breadth,
depth and mapping rate). Engineering discipline (gates whose budgets only shrink, 96% coverage,
multiprocess tests with fake tools, nightly live smoke test). Statistical care in places (Holm
correction, corrected PERMANOVA, Chao1 refused for fractions, client-side threshold).

**Weaknesses.** The analysis commands do not fit the data the pipeline produces (defects 1-2). Read
extraction has no guard against reads of related organisms and makes no presence call. Provenance is
incomplete at the screening stage, on which the scientific claims rest. Several commands are vestigial or
overlap (`single_sample`, `use_branchwater`, `validate_taxonomy`, `genome_prepare`, the plugin's copies of
four commands). The rank-C budget has no headroom and the SRA download layer is near its size ceiling.
One maintainer; the planning record (16,300 lines) is larger than the user documentation (2,500 lines).

**Opportunities.** A narrower scope: prevalence surveillance of one genome across public metagenomes,
which no other tool combines with a shared store and a verified presence call. Low-cost distribution: the
release workflow already supports PyPI trusted publishing; bioconda and a BioContainer follow, then a
workflow-manager wrapper. Data already present and unused by any analysis: the abundance-tracking sketches
of `sra_sketch` and the per-genome mapping figures. A `CITATION.cff`, a Zenodo DOI and an application note
built on the Wolbachia positive control.

**Threats.** One external service: Branchwater has had an outage that returned zero results with exit 0;
there is no local index and no automatic positive control. The index changes over time and its snapshot
is not recorded; a re-search rewrites the registry's screening entries. Without competitive mapping or an
identity filter, the extracted-read evidence is open to the objection of misattribution. A Python 3.12
floor without a container, and POSIX-only behaviour, raise the cost of trying the tool on HPC systems.
With one maintainer and no activity since 2026-11-24, the gates and planning records assume an
AI-assisted workflow that a new contributor may find hard to take over.

## 6. Priorities

1. Correctness (0.16.0): defects 1-4, 6 and 7. Decided on 2026-12-23: `diversity_analysis` refuses a
   parsed containment table (a `ValidationError`, exit 2), `taxonomic_summary` takes the largest
   containment per taxon instead of the sum, and `interactive_plot` refuses only its alpha-diversity
   plot for such a table. The implementation plan is
   `docs/superpowers/plans/2026-12-23-analysis-correctness.md`.
2. Provenance: record the Branchwater server URL, query date, signature hash, GTDB release and mapper
   version; opt stages 0-2 into the run log.
3. Extraction validity: identity and aligned-fraction filters, an optional competitive reference set,
   expected against observed breadth, an explicit presence call; preset from the platform; refuse megahit
   for long reads.
4. Distribution: `PYPI_PUBLISH`, `CITATION.cff`, a bioconda recipe.
5. Structure: the D1 split before any new SRA feature (ENA download, long-read assembly).

Defects 5 and 8 are left for a later round.

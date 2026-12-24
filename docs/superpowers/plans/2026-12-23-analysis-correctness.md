# Analysis correctness (0.16.0) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Fix the correctness defects 1-4, 6 and 7 of the 2026-12-23 functionality audit and release them as
0.16.0.

**Architecture:** Seven tasks. Task 1 makes the matrix reader drop the containment summary columns and adds a
detector for a parsed containment table; Tasks 2 and 3 use that detector in the analysis commands (refuse
diversity, take the maximum per taxon). Tasks 4 and 5 rename two assembly figures, keeping registries written by
0.15.0 readable. Task 6 removes the renamed-command pointers. Task 7 corrects one documentation line and
prepares the release.

**Tech Stack:** Python 3.12, pandas, pytest; scikit-learn/scipy (`analysis` extra) and plotly (`interactive`
extra) for Tasks 2-3; conda environment `metaquest`.

**Spec:** `docs/superpowers/audits/2026-12-23-functionality-gap-swot.md`, section 3 (defects 1-4, 6, 7) and the
decision recorded in section 6, item 1. Defects 5 and 8 are out of scope.

**Why 0.16.0:** Task 2 makes two commands refuse an input they accepted, Tasks 4 and 5 rename a
`results_table` column and a registry key, and Task 6 removes seven hidden command names.

## Global Constraints

- Branch `fix/analysis-correctness` off `main` (e4cfe4b). Stage files by name; never `git add -A`.
- Run as `cd /Users/andreassjodin/Code/prepare && conda run -n metaquest <cmd>`; the cwd resets between calls.
- Test first, watched failing, then the smallest fix (CLAUDE.md).
- Module ceiling 800 lines. No new radon rank C (`MAX_RANK_C` = 104 has no headroom), no rank D. A branch
  added to an existing rank-B function that would push it to C goes into a helper.
- Errors: raise the class from `core/exceptions.py`; a refused input is a `ValidationError` (exit 2).
  Exit codes 0, 1, 2, 3, 4, 130 only. Atomic writes, ASCII only, no `print(`.
- Tests that need scikit-learn/scipy or plotly skip when the extra is absent.
- Modest scientific language in messages and documentation. Update README, `docs/` and CHANGELOG
  (`[Unreleased]`) in the same task as the behaviour change.
- `make check` and `make test` before each commit.

## Review Focus

1. A user's own abundance table (no `max_containment` column) is accepted by every analysis command exactly as
   in 0.15.0, including one whose values all lie in 0-1.
2. A parsed containment table is recognised whether it is tab-separated (`.txt`/`.tsv`) or comma-separated
   (`.csv`), and whether or not `max_containment_annotation` is present.
3. A registry written by 0.15.0 (`gc` as a 0-1 fraction, `genome_fraction_estimate`) gives the same
   `results_table` values after the upgrade, in the renamed column.
4. `taxonomic_summary --min-abundance` on a containment table still drops genomes below the threshold before
   the maximum is taken, and a taxon with no genome left is absent from that sample's row (0 after fill).
5. `interactive_plot --plot-type pca` and `heatmap` on a parsed containment table still work and no longer
   include a `max_containment` column.

Tests for each line: 1 and 2 in Task 1 and Task 2, 3 in Tasks 4 and 5, 4 in Task 3, 5 in Task 2.

---

### Task 1: The matrix reader drops containment summary columns (defect 1)

**Files:** Modify `prepare/data/defaults.py`; Test `tests/test_data_defaults.py`.

**Interfaces:**
- Produces: `CONTAINMENT_SUMMARY_COLUMNS: Tuple[str, str] = ("max_containment", "max_containment_annotation")`;
  `is_containment_table(path: Union[str, Path]) -> bool` (True when the header holds `max_containment`; reads
  the header row only, with the same separator rule as `read_matrix`); `read_matrix` also drops both summary
  columns, logging their names at INFO with the dropped text columns.

- [ ] **Step 1: Tests in `TestReadMatrix`.** Update `test_tsv_from_parse_containment_drops_text_columns` to
  assert `list(df.columns) == ["GCF_A", "GCF_B"]`. Add `test_is_containment_table`: True for that `.txt` file,
  True for the same table written as `.csv` without `max_containment_annotation`, False for
  `"\tsp1\tsp2\nS1\t0.2\t0.8\n"` in `abundance.txt` (Review Focus 1, 2).
- [ ] **Step 2:** Run `pytest tests/test_data_defaults.py -v`; expected: the updated test and the new one FAIL.
- [ ] **Step 3:** Implement in `data/defaults.py`; update the `read_matrix` docstring.
- [ ] **Step 4:** Run the file again; expected PASS. Run `pytest tests/test_cli_commands_advanced_analysis.py
  tests/test_diversity.py -q`; expected PASS (no caller relied on the column).
- [ ] **Step 5:** In `docs/analysis_commands.md:7`, say that the analysis commands leave out `max_containment`
  and `max_containment_annotation`. Commit: `fix: analysis commands no longer read max_containment as a genome`.

### Task 2: Diversity refuses a parsed containment table (defect 2)

**Files:** Modify `prepare/cli/commands/advanced_analysis.py` (`DiversityAnalysisCommand.execute`, the
`diversity` branch of `InteractivePlotCommand.execute`), `prepare/plugins/sourmash_plugin.py`
(`PrepareDiversityPlugin.main`: read with `read_matrix`/`read_table` instead of `pd.read_csv`), README,
`docs/analysis_commands.md`; Test `tests/test_cli_commands_advanced_analysis.py`, `tests/test_sourmash_plugin.py`.

**Interfaces:**
- Consumes: `is_containment_table`, `read_matrix` (Task 1).
- Produces: `refuse_containment_for_diversity(path: Union[str, Path]) -> None` in
  `prepare/processing/diversity.py`, raising `ValidationError` with this text:
  `"{name} is a parsed containment table (it has a max_containment column). Containment is the fraction of a
  genome's k-mers found in a sample, not a relative abundance, so diversity indices computed from it have no
  clear meaning. Supply a table of abundances, for example read counts per genome."` where `name` is the
  file name.

- [ ] **Step 1: Tests.** `diversity_analysis` on the parsed containment fixture of `TestTaxonomicSummaryWithEnrichMap`
  raises `ValidationError` (the command re-raises it) matching `"not a relative abundance"`, and writes no
  `alpha_diversity.csv`; the same for `interactive_plot --plot-type diversity --color-by site` (returns 2
  through `self.fail`); `interactive_plot --plot-type pca` on that table returns 0 and the plotted frame has
  columns `["GCF_1", "GCF_2"]` (patch `create_interactive_pca` and inspect its first argument; Review Focus 5);
  `diversity_analysis` on a user table with 0-1 values and no `max_containment` returns 0 (Review Focus 1);
  `sourmash scripts prepare_diversity` on the containment table exits 2.
- [ ] **Step 2:** Run the two test files; expected: the refusals FAIL (the commands compute and write output).
- [ ] **Step 3:** Call `refuse_containment_for_diversity(args.abundance_file)` before `read_matrix` in
  `diversity_analysis` and the plugin, and at the top of the `diversity` branch of `interactive_plot`
  (`args.data_file`). The plugin's existing `except Exception` path already maps the error to exit 2.
- [ ] **Step 4:** Run both files, then `pytest -q tests/test_optional_imports.py`; expected PASS.
- [ ] **Step 5:** Docs: in `docs/analysis_commands.md:8` replace "The parsed containment table has this shape,
  so it can be used as an abundance matrix." with a sentence saying containment is not an abundance, that
  `diversity_analysis` and the diversity plot refuse the parsed containment table, and that the PCA, t-SNE and
  heatmap plots accept it as a table of values. CHANGELOG `### Changed`. Commit:
  `fix: diversity analysis refuses a containment table`.

### Task 3: `taxonomic_summary` takes the largest containment per taxon (defect 2)

**Files:** Modify `prepare/data/taxonomy.py` (`_summarize_sample_taxonomy`, `create_taxonomic_summary`,
`analyze_taxonomic_composition`), `prepare/cli/commands/advanced_analysis.py` (`TaxonomicSummaryCommand.execute`),
README line 196, `docs/analysis_commands.md:112-122`; Test `tests/test_cli_commands_advanced_analysis.py`,
`tests/test_taxonomy.py`.

**Interfaces:**
- Consumes: `is_containment_table`, `read_matrix` (Task 1).
- Produces: keyword `aggregate: str = "sum"` on the three functions above, `"sum"` or `"max"`; any other
  value raises `ValidationError`. The command passes `aggregate="max"` when `is_containment_table`, and logs
  once at INFO that containment is summarised by its largest value per taxon.

- [ ] **Step 1: Tests.** Extend `test_parsed_containment_plus_taxonomy_tsv`: the genus CSV has exactly the
  column `Wolbachia`, with S1 = 0.9 (was 1.0 as a sum) and S2 = 0.7, and no `Unclassified_genus` column. In
  `tests/test_taxonomy.py`: `create_taxonomic_summary(df, tax, "genus", 0.001, aggregate="max")` on two genomes
  of one genus at 0.9 and 0.8 gives 0.9; `aggregate="sum"` gives 1.7 (unchanged default); with
  `min_abundance=0.85` the maximum is 0.9 and with `min_abundance=0.95` the sample has 0 for the genus (Review
  Focus 4); `aggregate="mean"` raises `ValidationError`.
- [ ] **Step 2:** Run both files; expected: the max cases FAIL.
- [ ] **Step 3:** Implement; the per-taxon update is `max(previous, value)` for `"max"`.
- [ ] **Step 4:** Run both files; expected PASS.
- [ ] **Step 5:** Docs: `docs/analysis_commands.md` states that a parsed containment table is summarised by
  the largest containment of the genomes in each taxon, and an abundance table by the sum. CHANGELOG
  `### Changed`. Commit: `fix: taxonomic summary of containment takes the largest value per taxon`.

### Task 4: `genome_fraction_estimate` becomes `assembly_length_ratio` (defect 3)

**Files:** Modify `prepare/cli/commands/extraction_assembly.py:139`, `prepare/processing/results.py:50,195`,
`prepare/data/registry.py:549` (docstring), `docs/project_state.md:111`; Test `tests/test_processing_results.py`,
`tests/test_cli_read_extraction.py:1255`, `tests/test_data_registry.py:536-552`, `tests/test_registry_blocks.py`.

**Interfaces:**
- Produces: the assembly stats key and the `results_table` column `assembly_length_ratio` (total contig length
  divided by reference length, None without a reference length). `results_table` reads
  `assembly_length_ratio`, else the legacy `genome_fraction_estimate`.

- [ ] **Step 1: Tests.** A new assembly records `assembly_length_ratio` and no `genome_fraction_estimate`;
  `results_table` on `tests/fixtures/registry_v0.4.0.json` (which holds `genome_fraction_estimate: 0.8`)
  writes `assembly_length_ratio = 0.8` (Review Focus 3); the `results_table` column list has
  `assembly_length_ratio` and not `genome_fraction_estimate`. Update the existing assertions listed under Files.
- [ ] **Step 2:** Run the four files; expected: the new assertions FAIL.
- [ ] **Step 3:** Implement the rename and the fallback.
- [ ] **Step 4:** Run the four files; expected PASS.
- [ ] **Step 5:** `docs/project_state.md:111`: `assembly_length_ratio` is "total contig length divided by the
  reference length; it counts every contig and can exceed 1, so it is not a genome fraction". CHANGELOG
  `### Changed` names the old column. Commit: `fix: name the assembly length ratio for what it is`.

### Task 5: Assembly GC is stored in percent (defect 4)

**Files:** Modify `prepare/data/assembly.py:268,313,321` (`summarise_contigs`), `prepare/processing/results.py:86-91,209`;
Test `tests/test_read_extraction.py:1444-1471`, `tests/test_processing_results.py`.

**Interfaces:**
- Produces: `summarise_contigs` returns `gc_percent` (0-100, two decimals; 0.0 for an empty file) instead of
  `gc`. `results_table` column `assembly_gc_percent` reads `gc_percent`, else converts a legacy `gc` fraction.

- [ ] **Step 1: Tests.** `summarise_contigs` on a contig `GGCCAATT` gives `gc_percent == 50.0` and no `gc` key;
  an empty file gives `gc_percent == 0.0`; `results_table` gives `assembly_gc_percent == 42.5` both for an
  assembly holding `gc_percent: 42.5` and for one holding the 0.15.0 key `gc: 0.425` (Review Focus 3).
- [ ] **Step 2:** Run both files; expected: the new assertions FAIL.
- [ ] **Step 3:** Implement. `registry_scan.py` and `registry_reconcile.py` record what `summarise_contigs`
  returns, so they need no change; confirm with `grep -rn '"gc"' prepare` that no other reader remains.
- [ ] **Step 4:** Run both files and `pytest -q tests/test_registry_assembly.py tests/test_data_registry.py`;
  expected PASS.
- [ ] **Step 5:** CHANGELOG `### Changed`: the registry's assembly GC is in percent under `gc_percent`, as
  everywhere else. Commit: `fix: record assembly GC in percent`.

### Task 6: Remove the renamed-command pointers (defect 7)

**Files:** Delete `prepare/cli/commands/renamed.py`, `tests/test_cli_renamed.py`; Modify `prepare/cli/main.py:78,143`,
`tests/test_cli_main.py:80-106`, `docs/ARCHITECTURE.md:644`, `docs/hpc.md:128`, `CLAUDE.md:38-40`,
`scripts/check_docs_commands.py:5-9` (docstring only); Test `tests/test_cli_main.py`.

**Interfaces:** None. `BaseCommand.hidden` stays; no command uses it after this task.

- [ ] **Step 1: Tests.** Replace the two renamed-command tests with
  `test_removed_command_names_are_unknown`: for each of `sra_stats`, `sra_profile_quality`, `sra_dashboard`,
  `sra_compare`, running `main([name])` exits 2 and the name is not among the registered command names.
- [ ] **Step 2:** Run `pytest tests/test_cli_main.py -v`; expected: the new test FAILS (the names are registered).
- [ ] **Step 3:** Remove the module, its import and its registration.
- [ ] **Step 4:** Run `pytest tests/test_cli_main.py tests/test_optional_imports.py -q` and
  `python scripts/check_docs_commands.py`; expected PASS.
- [ ] **Step 5:** Docs: drop "a renamed command" from the exit-code 2 rows of `ARCHITECTURE.md` and `hpc.md`,
  and the renamed-command sentence of `CLAUDE.md`. CHANGELOG `### Removed`. Commit:
  `refactor: remove the pre-0.5.0 command name pointers`.

### Task 7: Documentation correction and release 0.16.0 (defect 6)

**Files:** Modify `docs/pipeline_overview.md:39-40`, `pyproject.toml:7`, `prepare/__init__.py:10`, `CHANGELOG.md`,
`docs/superpowers/README.md`, `docs/superpowers/audits/2026-12-23-functionality-gap-swot.md` (section 6, item 1).

- [ ] **Step 1:** `docs/pipeline_overview.md`: `genome_download` records each downloaded genome in the
  registry and keeps a manifest an earlier `genome_prepare` recorded; it writes no manifest itself.
- [ ] **Step 2:** Version 0.16.0 in both files; CHANGELOG `[Unreleased]` becomes `[0.16.0] - <date>` with a
  one-paragraph summary naming the audit; a fresh empty `[Unreleased]`.
- [ ] **Step 3:** Index: add this plan's row (`plan`, `0.16.0`, `done`); the audit row becomes
  `0.16.0 (defects 1-4, 6, 7); priorities 2-5 and defects 5, 8 are open` with status `open`. In the audit,
  replace "The implementation plan is not yet written." with this plan's path.
- [ ] **Step 4:** Run `make check` (expected: "Version 0.16.0 is consistent", all gates pass) and `make test`
  (expected: all pass).
- [ ] **Step 5:** Commit: `release: 0.16.0`. Push, pull request, merge and tag wait for the user's approval.

# Arena-style repository page for supalign (Rust MSA, out of catalog)

Status: checked 2026-11-15 against `<nelli-bio-bench>` (read-only). N = that repo, A = `$N/analysis`.
Proofs and scratch scripts: `<session scratch>/arena-style/` (call it SCR; may be cleared).
Nothing below was run for the two LLM steps. Claims marked "unverified" were not run.

## 1. Pipeline map

Setup (outside N; `-B` and no pyc): `export PYTHONDONTWRITEBYTECODE=1; W=<workdir>; cd $W;`
`PY="uv run --no-project --with numpy --with scipy --with pyyaml --with jsonschema --with pygments python -B"`.
`run.py` of both packages imports numpy, scipy, yaml, jsonschema (toolrepo `designs.py:16`); this set ran offline in SCR.
Repo paths that are relative resolve against N (`algsim/evidence.py:40-46`), so always pass absolute paths.

| # | Step | Entry point | In -> out | Kind |
|---|---|---|---|---|
| 0 | Clean tool tree | by hand: `src/`, `Cargo.toml`, `Cargo.lock`, `run.sh`, `build.sh`; no `target/` | `$W/supalign-tool/` | manual |
| 1 | Extract | `$PY $A/algsim/run.py pipeline --task msa --name supalign --source $W/supalign-tool --entry $W/supalign-tool/run.sh --out $W/algsim/msa/supalign --anonymize-name '(?<!\w)supalign(?!\w)' --exclude target` runs 1-7 (`pipeline.py:30,59`) | source -> `extraction.json` | LLM |
| 2 | Verify | `verify` (same command; manual: `run.py verify X.json --schema --task msa --source-root DIR`) | checks schema, 11 rows, every snippet on cited lines (15-120 chars) | det. |
| 3 | Anonymise | `pipeline.py:374-384`; manual `run.py anonymize X.json OUT.json --rep-id X01 --task msa` | `anonymised.json` (drops tool, extractor, source_root, file) | det. |
| 4 | Codebook | `codebook_text` (`codebook.py:48`); scope rules = `algsim/prompts/scope_rules_generic_v1.md` (`pipeline.py:433-437`, msa has no own scope file) | `codebook.yaml`, `scope_rules.md` | det. |
| 5 | Map | same command | codebook + scope + `input.json` -> `mapping.json` | LLM |
| 6 | Check mapping | `run.py check-mapping M.json --input anonymised.json --task msa` (`run.py:82-106`) | schema, concepts, slots, evidence refs, duplicates | det. |
| 7 | Score | `run.py score --task msa --name supalign --extraction E --mapping M --out DIR` | `report/tool_report.json` (algsim-tool-report/2), `design_card.md`, `component_matches.csv`, `rus_components.csv` | det. |
| 8 | Inventory entry | hand-written JSON (section 6); `inventory()` (`inventory.py:32-60`) only lists rows of `rankings.csv` with kind `ai`, so it cannot create our entry | `$W/inventory.json` | manual |
| 9 | Flow author | `$PY $A/toolrepo/run.py flow-author --inventory $W/inventory.json --repo msa-supalign --task msa --extraction $W/algsim/msa/supalign/extraction.json --report $W/algsim/msa/supalign/report/tool_report.json --out $W/figures --agent claude` (`run.py:293-304`) | -> `$W/figures/msa-supalign/flow.json`, `flow_run.json` | LLM |
| 10 | Flow render | `run.py flow-render FLOW --tool-dir $W/supalign-tool --ontology-task msa --report REPORT --out $W/figures/msa-supalign/flow.svg` (`run.py:271-280,330-353`; `flow.py:41-64`) | `flow.svg` + `figures.json` keys flow_* | det. |
| 11 | Ontology figure | `run.py ontology-figure --report REPORT --task msa --inventory $W/inventory.json --repo msa-supalign --feed FEEDDIR --out $W/figures/msa-supalign/ontology.svg` (`ontology_figure.py:71`) | `ontology.svg` + `figures.json` ontology_* keys | det. |
| 12 | Card | `cp report/design_card.md $W/figures/msa-supalign/` (`build.py:144-146`) | `design_card.md` | det. |
| 13 | Stage | `toolrepo.stage.stage(listing, out, [repo], figures=, site_url=None, license_file=, catalog=, force=True)` (`stage.py:22`); CLI `run.py stage` exists but reads N's `website/catalog.json` (`run.py:151-153`) | `README.md`, `tool/`, `docs/`, `.toolrepo.json` | det. |
| 14 | Usage check, publish | `run.py usage-check`, `run.py publish` (bwrap, pixi envs, GitHub). Not run, out of scope | | |

`build` (`build.py:50-172`) chains 9-13 for a catalog category. Do not use it here: it reads `report.inputs.extraction.path` and resolves it at the repo root (`build.py:197`), but `portable_path` stores an `external:...` id for files outside N (`evidence.py:27-37`). It also calls `write_previews` (needs `rsvg-convert`, `previews.py:11-41`), which the README does not need.

### LLM steps

- Step 1: prompt `$A/algsim/prompts/extraction_v2.md`, task rows `config/msa/questionnaire.md`, `TASK.md` = `$N/benches/msa/TASK.md`, wrapper = `--entry` copied as `wrapper.sh` (`sessions.py:57-80`). Output `extraction.json` in `$W/algsim/msa/supalign/sessions/extract-<uuid>/`, schema `schemas/extraction.schema.json`. Checks: `check_extraction` (schema + all anchors, `pipeline.py:125-134`) inside the repair loop.
- Step 5: prompt `mapping_v2.md`; session sees only `codebook.yaml`, `scope_rules.md`, `input.json` (`sessions.py:83-92`). Output `mapping.json`, schema `mapping.schema.json`; check = `check_mapping` (`pipeline.py:137-144`).
- Launch (`sessions.py:166-172`, `config/agents.yaml:2-7`): `subprocess.run(argv, input=prompt, cwd=session_dir)` with `claude -p --restricted --tools Read,Write,Edit,Glob,Grep --permission-mode acceptEdits --permission-prompts none --model claude-opus-5-5 --output-format json --session-id <uuid>`. `--agent codex` uses `gpt-6.1-sol`, effort high, file isolation by prompt only (`agents.yaml:8-14`). `--extract-model`, `--map-model` override. Whether the installed `claude` accepts `--restricted` and `--permission-prompts`: unverified.
- Repair: up to 2 resumed sessions with the error text (`sessions.py:124-163`). Run record: `run.json`.
- Step 9: prompt `$A/toolrepo/prompts/flow_v1.md` (text between the two `---` lines, `flow_author.py:163`), plus `flow_format.md`, `TASK.md`, `extraction.json`, `components.json` (slot, method, mechanism from the report), `source/` copy (`flow_author.py:133-188`). Agents: `claude` (default `claude-opus-5-5`), `codex`, `codex-xhigh` (`agents.yaml:15-21`, "for the flow diagrams"). The child env drops `AIO_*`, `CLAUDECODE`, `CLAUDE_CODE_EFFORT_LEVEL` (`flow_author.py:174-185`). Accept test `_accept` (`flow_author.py:96-121`): fixes tool, category, source.files, author.model; runs `check_flow` with task and report; warns about report methods no stage names. 2 repair rounds. Output `flow.json`, receipt `flow_run.json`.
- Anchors (flow): `_evidence` (`flow.py:233-248`) uses algsim `check_anchor` plus a literal, unnormalised substring test on one line.

## 2. msa task configuration (`$A/algsim/config/msa/`)

- `task.yaml` (status draft; ontology sha256 `0f6b59f1...6576`; prompts `extraction_v2`, `mapping_v2`; `tool_noun` "multiple sequence aligner"; `reference.id: msa_sota_v1`).
- Ontology `ontology_v1.yaml`: 9 slots (pairwise_distance, guide_tree, sequence_weighting, residue_scoring, gap_model, alignment_algorithm, assembly_strategy, iterative_refinement, auxiliary_evidence), 58 methods, draft. Hash on disk equals the recorded hash (checked).
- Library `reference/msa_sota_v1.json` (117 885 B, 2026-11-11): muscle 5.3 (7 components), famsa 2.4.1 (11), mafft 7.526 (16), clustalo 1.2.4 (11), kalign 3.6.0 (10). Manifest `reference/tools.yaml`; extractions and mappings in `reference/{extractions,mappings}/`. `models.extract/map` are empty lists in `tools.yaml`.
- Prior art `prior_art_v1.yaml`; literature `references.yaml`; questionnaire `questionnaire.md` (11 rows, `task.yaml:13-24`); codebook generated from the ontology; anonymise list `task.yaml:37-74` (existing arena tool names only).
- Scoring is ready: `require_reference("msa")` passes (library file present, hash recorded; `task.py:42-53`). The algsim README line "the other eight categories are ready to build their libraries" (`README.md:5-6`) is stale for msa. Proof: `run.py score --task msa` on the famsa reference extraction and mapping ran and wrote a valid report (SCR/pseudo-score/). `verify` of the reference extractions needs full upstream sources: famsa 216/0, muscle 167/0, clustalo 218/0 anchors fail-free against the code-overlap copies; kalign 1 and mafft 34 anchors miss because that copy keeps only source suffixes (no `CMakeLists.txt`, `core/mafft.tmpl`). Not needed to score a new tool.
- Draft status does not block commands (`task.py:26-28`; `DraftTaskError` is defined but unused). Figures say "draft ontology".

## 3. Flow figure

Format `toolrepo-flow/1` (`flow_format.md`, `flow.schema.json`):
- Top level: schema_version, tool, category, source.files, author{model,date}, inputs, outputs, stages, rows, loops, bypass; no unknown fields. Controller sets tool, category, source, author (`flow_author.py:104-115`).
- inputs 1-4 (id, label <=14 chars, format, read bool); outputs 1-3 (label <=14).
- stages 4-14: id, title <=30 chars, detail <=110, methods (distinct `slot/family/method` paths from `components.json`), condition (null or starts "If"), drops (null or text; whole "Drops: ..." line <=40), reads (input ids), evidence (>=1 of file, [first,last], snippet 15-120 chars verbatim on one line of the range).
- rows 1-12, each 1-2 stage ids, each stage exactly once; loops <=2 (label <=40, no overlap/nest); bypass <=2 (label <=24, downward, no overlap).
- Tags: no tag field. The eyebrow above each card is derived from `methods` (<=2 humanised slot names in ontology order, then the condition, <=40 chars, `flow_svg.py:55`). An orange diamond marks a stage whose method is in `report.rus.unexplained_components` (`flow.py:142-148,160`); without `--report` no diamonds are drawn.
- Fit checks use a character-width model (`svg.py:17-59`, `flow.py:139-230`); overflow is an error, never truncated.
- Render: `render_flow(flow, tool_dir, output, ontology_task="msa", report=report)` (`flow.py:41`) writes the SVG and merges `flow_has_accent_key, flow_stage_count, flow_stage_titles, tool, category` into `figures.json` beside it (`svg.py:121-135`). Check only: `run.py flow-check`.
- Caption (stage.py:339-353) says "summarised by an LLM from the benchmarked source".

## 4. Ontology figure

`ontology_figure(report_path, task, listing, repo, feed, output)` (`ontology_figure.py:71-125`) needs: (a) validated report whose ontology and library hashes match the task and whose reference tool set equals the library (`:75-82,157-180`); (b) one listing entry with `repo`, `name`, `category`, `rank`, `standing` (`:83-86`); (c) `FEED/rankings.csv` with rows ranking=software, category=msa and exactly one `kind=reference` row, plus `kind=sota` rows for score bars of the five references (`:87-95`, `_columns` `:187-238`); (d) feed date = `listing["generated_at"][:10]`; (e) optional `labels/msa.yaml` overrides.
No rank, no scores: supported. With all three `standing` values None the figure prints "No scored runs" (`ontology_svg.py:88-94`), the unranked column is drawn with the border colour (`:183`), and the alt text reads "X is not ranked in msa (no scored comparison)" (`ontology_figure.py:131-141`). Needed wrapper: a hand-written entry (section 6) with `rank: null`, `standing: {combined,quality,speed: {value,low,high: null}, ranked_tools: 26}`, `baseline` same shape, and `generated_at` set to the feed date. No code change needed.
Feed on this machine: `work/toolrepo/feed` (the default) does not exist. A usable feed is `$N/tasks/carbon-high-20261111-release-1025/preview-v7/release-zfxeagqx/api/` (`rankings.csv`, baseline 51.4/58.9/36.0, same as the shipped PlaitMSA page, date 2026-11-11).
`figures.json` ontology keys: ontology_task, feed_date, ontology_row_count, tool_method_count, ontology_outside_count, ontology_alt. `stage` requires the first five (`stage.py:168-178`).
`design_card.md` is the `score` output unchanged (compare SCR/pseudo-score with the shipped PlaitMSA card). S at method level, RUS, "Not measured", provenance come from the report (`card.py`).
`design-export` (`designs.py`, `run.py:74-96`) writes category-wide website JSON; it is not part of a repository page.

## 5. Code overlap

- Number: `entry["code_overlap_any"]` -> README line `Code overlap with established packages: X%.` (`stage.py:291-295`, `readme.md.template:34`). Entry value comes from the feed tool `code_overlap_any` or `code_overlap.any` (`inventory.py:123-126`). Feed value comes from `website/code-overlap.json` via `website/publish.py:761-777,1196`. A tool with no measurement gets no line.
- Producer: `$N/scripts/code_overlap.py` (token measure), documented in `docs/explanation/benchmark-reporting.md:124-139`. Method (`code_overlap.py:1-24,167-183`): pygments lexer per file (`.rs` -> RustLexer, `:98`); drop comments, docstrings, whitespace; identifiers -> ID, numbers -> NUM, strings -> STR; a token counts if it lies in a run of k=40 tokens (windows with fewer than D=8 distinct symbols ignored) that also occurs in one file of an established package of the same category and same language family; "any" = union over the category's packages (`:315-353,376-394`). Files in `test`/`tests` directories are skipped (`:82,210`). Published parameters: k=40, D=8, pygments 2.21.0, noise floor p95 0.74 % (`website/code-overlap.json`, `method`).
- Reference packages for msa: Clustal Omega 1.2.4, FAMSA 2.4.1, Kalign 3.6.0, MAFFT 7.526, MUSCLE 5.3 (`scripts/code_overlap_sources.toml:198-258`), sources at `$N/work/code-overlap/sources/`.
- Result for supalign: 0.0 %, and it is 0.0 % by construction. Only C, C++ and CUDA match each other; "other languages match only themselves" (`benchmark-reporting.md:132`), and none of the five msa packages has a `.rs` file (0 files each, checked). No catalog tool is written in Rust, so the 0.0 % says nothing about code reuse; it means "no comparable-language source". Do not print it as evidence of originality. Choices: omit the line (leave `code_overlap_any` out of the entry), or print it with that qualifier (needs a local template edit, section 6).
- Command (read-only, from SCR; supalign tree 16 `.rs` files, 54 810 tokens): `$PY SCR/overlap_proof.py SCR/tool-tree`. Core: load `scripts/code_overlap.py` with importlib; `files = co.tokenize_tree(tree)`; for each msa package `co.tokenize_tree(co.package_root(p), families={"rust"})`; `co.OverlapTally(files,(40,8),names).add(name, co.build_index(pf,40))`; `co.percent(result.covered_any, result.total)`. Do not call `load_package_tokens` (it writes an npz cache under N). Official route (writes into N, so not run): put the tree at `submissions/msa/<name>/` with `<name>.json` {"catalog_key": ...}, add a catalog entry, then `code_overlap.py measure --k 40 --min-distinct 8`; or the overlay wrapper `manuscript-work/biocode-arena/notebooks/overlap_from_repos.py OVERLAY token measure --k 40 --min-distinct 8 --output OUT.json`. Pin k and D, else calibration over a one-tool set may pick other values (`:440-447`).
- Semantic measure (functions via tree-sitter, cosine >= 0.82, `drafting/draft.md:303,388`): code lives in `analysis/codesim`, which is absent from this checkout (`overlap_from_repos.py:40,52`). It does not feed the README.

## 6. README template (`readme.md.template`, `stage.py:235-298`)

Variables: from the entry (`_cell`-escaped; None prints "Not recorded"): name, summary, category, language, loc, rank, catalog_key, artifact_sha256; builders (list of model/name/effort); ranked_tools, combined/quality/speed and baseline_* (from `standing`, `baseline`, i.e. `rankings.csv`); date (= `generated_at[:10]`, printed as "feed of DATE"); provenance (`_provenance`, `stage.py:401-431`); overlap; omissions (left-out build products); build, build_warning, contract, page, usage (`usage/msa.md` + `_toolchain.md`); flow, comparison (from `docs/*.svg` and `figures.json`, `stage.py:328-377`); algorithm (catalog `points` or `algorithm`, `:274-279`).
Catalog-dependent: summary, language, loc, builders, rank, standing, baseline, ranked_tools, date, site_path, algorithm bullets, code_overlap_any, catalog_key (all of `website/catalog.json` plus the feed).
Entry fields `stage` needs: category, name, catalog_key, repo, summary, language, loc, builders, artifact_sha256 (= `nbb.audit.artifact_sha256(source_dir)`, `stage.py:143-149`), record_hashes, provenance, standing, baseline, rank, site_path, source_dir, status "ready", optional code_overlap_any, kind "scored".
Proof: `stage()` with a hand-built entry staged SCR/stage-out/msa-pseudotool (README, tool/, docs/, LICENSE, `.toolrepo.json`). Script `SCR/stage_proof.py` (`PYTHONPATH=$N:$A/toolrepo:$A/algsim TMPDIR=<scratch>`).
What reads wrongly for an unbenchmarked tool: "Rank Not recorded of 26 in the msa Software Ranking, feed of DATE", three "Not recorded" score cells, provenance "benchmarked source ... equals the artifact hash of the published run records" (`stage.py:412-415`), caption "from the benchmarked source" and "The benchmark built and ran the tool" (`usage/_toolchain.md`). The `candidate` kind (`stage.py:434-448`) drops both figures. Fix without touching N: copy `$A/toolrepo/toolrepo` to `$W/toolrepo_local`, edit `readme.md.template` lines 11-17 and `_provenance`/captions there, and put it first on `PYTHONPATH`. Editing README.md after staging breaks the seal (`stage.py:69-73`, `publish.py:_check_files`).
`flow.svg` must be newer than `flow.json` (`stage.py:189-191`): render after authoring, never copy with older mtime.

## 7. Proof (commands run, all under SCR; N untouched)

1. `PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$A/toolrepo:$A/algsim taskset -c 8-15 python3 -B render_flow_proof.py <msa-plaitmsa> SCR/plaitmsa-out` (system python 3.14: yaml 6.0.3, jsonschema 4.19.2): `check_flow errors: []`; `cmp` with shipped `docs/flow.svg` = IDENTICAL, sha256 `eb27fdab...a12`; `figures.json` flow_* keys identical.
2. Same through the CLI (`$PY $A/toolrepo/run.py flow-render ... --ontology-task msa`): CLI_IDENTICAL; `flow-check`: "12 stages, no errors".
3. All 18 msa checkouts with a `flow.json` (`render_all.py`): 0 check errors; 12 byte-identical without `--report`; the 6 that differ (helixweave, posteriorweave, profile-stitch, resichord, threadalign, triocons) are exactly those with `flow_has_accent_key: true`: the shipped SVG has orange diamonds (`#D55E00`), the re-render has none (no report). So a report is needed for exact figures when a stage method lies outside the library. `msa-cborg-ultra-high-gpu-20261114-v1` has no flow.json.
4. Ontology figure of PlaitMSA: cannot be re-rendered. It needs `tool_report.json`, which is not in the checkout (only `design_card.md`), and no msa report exists in N (`work/algsim` absent; only binning pytest fixtures). Needed path would be `work/algsim/msa/plaitmsa/report/tool_report.json`. Substitute proof: scored the famsa reference extraction as "Pseudotool" (`run.py score --task msa ... --source-root $N/work/code-overlap/sources/famsa/FAMSA-2.4.1`, S to famsa 0.7381, RUS 0.000), then `ontology_figure` with rank None and no scores via `onto_proof.py` and via CLI `ontology-figure` (outputs byte-identical): `ontology.svg` shows "No scored runs"; figures.json alt "Pseudotool is not ranked in msa (no scored comparison). It uses 10 ontology methods; 0 are outside the reference library."
5. Overlap: k=40, D=8: 0.0 % against all five msa packages (0 `.rs` files in each); against Rust packages of other categories: metaMDBG 0.0, myloasm 0.0, strobealign 0.2 %; self overlap 95.4 % (sanity).
6. Gate: `toolrepo.gate.scan` on the scratch tree (src, examples, Cargo.toml): passed, no refusals; tree hash `b591f3bb...`.
7. N check: `find analysis nbb scripts website docs benches -newer <first script>` returned nothing. (`work/public/` changes during the session come from another process.)

## 8. Open problems and risks

1. Model files: supalign runs best with `--model enc.sesp` (`main.rs:14-17,49-51`). The gate refuses any file with NUL bytes in its first 8 KiB (`gate.py:109-120`), and ELF/archives are removed or refused. Ship weights elsewhere or build a tool tree without them; then the default run and the mapped methods change. Decide the exact default command before step 1: the extractor maps only what `run.sh` executes.
2. `run.sh`/`build.sh` contract `<in.fasta> <out.afa> <threads>` does not exist in supalign (its CLI is `supalign in out --threads N`). The flow prompt and usage text assume `source/run.sh` (`flow_v1.md:18`, `usage/msa.md`). A wrapper is required (SCR/tool-tree has a draft; unrun).
3. `target/` (111 MB) pushes the source over the 50 MiB copy limit and would leave the session allowed to see build output (`sessions.py:23,62-71`). Use the clean tree or `--exclude target`. `*.md`, `*.txt`, `tool.json` are excluded from the extractor by default (`sessions.py:24`).
4. Anonymisation is best effort (`anonymize.py:11-13`). Add `--anonymize-name` for `supalign`, and the crate path appears in `use supalign::...` snippets. Method words like "protein language model" still hint at tools.
5. Ontology gaps: learned residue similarity maps to `residue_scoring/neural_residue_similarity` (`ontology_v1.yaml:203-211`); anything else goes to `unmapped`. Draft ontology, no expert review; one mapping moves RUS by up to 0.08 (algsim README:227); repeat mappings (`replicates`) are advisable.
6. Anchors: snippets must be 15-120 chars on one line; rustfmt-wrapped lines and macro bodies often break this. Both extract and flow repair loops allow only 2 retries, then the step fails. A flow check also needs a literal match, stricter than extraction.
7. No rank or scores: README and provenance text assume a benchmark (section 6). The catalog key, `site_path` and feed date are invented; use a clear key such as `msa/human/supalign` and do not link a site page. Any "Rank"/"Speed" claim must be removed.
8. Code overlap 0.0 % is a language artefact (section 5). Alternatives: omit; or measure against a Rust-capable reference set (none in the manifest).
9. Feed on this machine is a preview dir, not `work/toolrepo/feed`; baseline numbers and the 26-tool count are those of 2026-11-11.
10. Extractor/mapper model: reference library has no recorded models (`tools.yaml`); shipped cards name gpt-6-astra. Using a different model changes comparability. The repo rules route review to another model family; this recipe leaves that to the owner.
11. Unverified: `claude --restricted/--permission-prompts` flags in the installed CLI; `usage-check` sandbox for Rust (`cargo` offline, vendored crates `rayon`, `memmap2`); `publish` (needs GitHub org and login).

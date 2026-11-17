# Code overlap of supalign 0.1.1 with the five established MSA packages: methods

Results: `docs/code_overlap.json`. Run date 2026-11-15, rerun on 2026-11-16 on the published
source of version 0.1.1. `$TREE` = the tracked files of `supalign/` at commit `82f46ac`
(`git archive`; 16 `.rs` files measured: 15 in `src/` and one example; the `tests` directory
is skipped).
Packages: Clustal Omega 1.2.4, FAMSA 2.4.1, Kalign 3.6.0, MAFFT 7.526, MUSCLE 5.3.

## Result in one block
- Token measure (k=40, D=8): 0 of 55,566 tokens, 0.0 % for each package and for any.
  None of the five packages holds a Rust file (0 files each), so no family matches.
- Semantic measure (threshold 0.82): 226 functions extracted, 203 kept (>= 40 tokens,
  50,304 tokens). Any: 1 function, 77 tokens, 0.2 % (0.153 %). Kalign 0.2 %; Clustal Omega,
  FAMSA, MAFFT, MUSCLE 0.0 %. The one pair: `horizontal_sum` (`src/kernels.rs`) with
  Kalign `hsum256_ps_avx` (`euclidean_dist.c`), cosine 0.8474.
- Sweep for any: 0.75 gives 2.9 % (1,466 tokens), 0.80 1.2 % (590), 0.82 0.2 % (77),
  0.85 and 0.90 0.0 %.
- Earlier runs gave the same matched pair: commit `939ce08` without the example file
  (54,437 tokens; 220 extracted, 197 kept, 49,191 tokens; 0.157 %) and commit `b069b19`,
  version 0.1.0 (55,194 tokens; 223 extracted, 200 kept, 49,935 tokens; 0.154 %).

## Commands (scratch directory `codesim-run/` in the session scratchpad)
1. Token driver (exact counts added to the earlier `overlap_proof.py`):
   `cd scratch-token; PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 taskset -c 0-7 uv run --no-project --with numpy --with scipy --with pyyaml --with jsonschema --with pygments python -B token_overlap.py $TREE > token_result.json`
   Resolved: Python 3.13.13, numpy 2.5.5, pygments 2.21.0 (same as `website/code-overlap.json`).
   The unmodified `overlap_proof.py` gave the same percentages (`token_run.log`).
2. Semantic environment (outside the benchmark repository, versions pinned to the
   pilot's `uv.lock` so cache keys match): `uv venv --python 3.12 venv`, then
   `uv pip install --python venv/bin/python numpy==2.5.4 pygments==2.21.0 tree-sitter==0.26.1 tree-sitter-{c==0.24.2,cpp==0.23.4,python==0.25.0,rust==0.24.2,go==0.25.0,java==0.23.5} torch==2.15.0 sentence-transformers==6.3.0 transformers==5.22.2 huggingface-hub==2.4.0 tokenizers==0.23.3 safetensors==0.8.0`.
   Python 3.12.13.
3. Semantic run, GPU (main result):
   `PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 HF_HUB_OFFLINE=1 CUDA_VISIBLE_DEVICES=GPU-c2b26c86-ed5d-6065-7705-5dca3ef17ea6 PYTHONPATH=<bench worktree>:<bench worktree>/analysis/codesim taskset -c 0-7 venv/bin/python -B codesim_measure.py $TREE --work work --device cuda:0`
4. Same with `CUDA_VISIBLE_DEVICES=""`, `--work work-cpu --device cpu` (float32 cross-check).
5. `venv/bin/python -B assemble_results.py <scratch> docs/code_overlap.json`.

## Existing code called (all read-only on the benchmark repository)
- `scripts/code_overlap.py` of the main checkout (token measure): `load_manifest`,
  `category_packages`, `package_root`, `tokenize_tree`, `build_index`, `OverlapTally`,
  `source_paths`, `percent`. Not called: `load_package_tokens` (writes a cache).
- `scripts/code_overlap.py` of the pilot worktree (semantic part, imported by codesim):
  `normalize_tokens` and `source_paths` are unchanged against the main checkout (`diff` shows added near-measure code and changes to the catalog loader and CLI only).
- `codesim.extraction.extract_source` (also with `min_tokens=0` to count dropped functions),
  `codesim.embedding.cache_key / require_cache / embed_tree / load_model`,
  `codesim.similarity.best_matches / top_pairs / reference_range`.
  `embed_tree` wrote only to my `--work/embeddings`.
- Not called: `run.py` (hard-codes the cache in the worktree), `build_output`, `calibrate`.
  Instead my driver does the cache lookup, copy and embed steps (`reuse_caches`,
  `embed_missing`) and the shares, counts and sweep (`share`, `measure`); no source lines were pasted.

## Cache reuse
The five package caches were found in the pilot's `work/code-overlap/embeddings/` under
the same keys and copied (read) into my scratch cache. Only the supalign tree was embedded.
Check: my `reference_range` output for msa equals the pilot's `repos-semantic.json`
`reference_range.msa` (17.4, 3.4, 8.9, 8.6, 7.1), so cache, code and versions agree.

## Reference range and noise (threshold 0.82)
- Each package against the other four, computed here: Clustal Omega 17.4 % (37,369 of
  215,337 tokens), FAMSA 3.4 % (14,604 of 428,768), Kalign 8.9 % (14,429 of 162,000),
  MAFFT 8.6 % (52,534 of 612,557), MUSCLE 7.1 % (14,926 of 211,316). Min 3.4, median 8.6, max 17.4.
- Noise of the token measure: quoted, not recomputed. `website/code-overlap.json` of
  nelli-bio-bench (working tree at commit `402928f`, read on 2026-11-17 UTC),
  `method.noise_floor_p95` = 0.74 % (median 0.0) for runs of 40 tokens with at least 8
  distinct symbols.
- Unrelated-category noise: quoted, not recomputed. `work/code-overlap/pilot/repos-semantic.json`,
  `method.noise_floor_p95` = 1.25 % (median 0.0, 9,000 samples, threshold 0.82). The older
  `pilot/semantic.json` gives p95 1.04 % at 0.82 from `method.calibration` (6,861 samples).
- PlaitMSA (quoted): `repos-semantic.json`, `tools["msa/agent/claude-fable-5-2/15ec08e8..."]`
  (catalog key of `overlay/msa/msa-plaitmsa.json`): any 20.3 %, 20 units, 16,437 tokens.
  The 27 msa agent tools in that file have any = 0.0 to 58.6 %, median 20.3 %.

## Runtime
Token run 2.4 s; semantic GPU run 13.2 s (embedding 12.0 s, fp16, cuda:0); CPU float32 run 360.8 s.

## Deviations and limits
- The threshold is fixed at 0.82 as specified. The pilot's `semantic.json` chose 0.81 by
  its noise rule and `repos-semantic.json` 0.82; I ran no calibration.
- Device mix: the pilot caches record no device; supalign was embedded in fp16 on the GPU.
  The CPU float32 run gives the same matched function and shares at all five thresholds;
  the largest absolute difference in a function's best cosine is 0.00042.
- Functions over 2,048 model tokens are truncated (supalign: 2 of 203), as in the method.
- "Extracted" counts all outermost functions with any weight (226); the 23 below 40
  tokens weigh 659 tokens and are excluded from every share.
- Token measure uses tokens of whole files (55,566); semantic shares use only the tokens of
  kept functions (50,304); the two denominators differ, as the pilot README states.
- A semantic match is similar code, not copied code: the match is a short vector helper by name.
- Rust packages of other categories in the manifest: metaMDBG (4 files, 0 tokens matched),
  myloasm (42 files, 0), strobealign (52 files, 94 tokens, 0.2 %).

## Driver scripts (scratch directory `codesim-run/`)
`token_overlap.py`, `codesim_measure.py`, `assemble_results.py` (and the earlier `overlap_proof.py`).

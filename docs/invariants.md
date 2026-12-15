# Implicit invariants — `immunopipe`

Scope: `immunopipe` pipeline definition, config validation, and MCP config generation. The full pipeline process list (processes.py, 1971 lines) is large; invariants below cover the audited config/validation/generation core and flag version-pinning assumptions.

Status legend: **proven** = step-by-step argument from cited lines (plus tests where noted); **argued-only** = argued from cited lines and/or a bounded hypothesis search, not a proof; **counterexample found** = minimized failing case saved as an `xfail` test in `tests/test_invariants.py`; **unverified** = not established.

| ID | Invariant | Location | Status | Opt-relevant | Evidence |
|----|-----------|----------|--------|--------------|----------|
| INV-1 | Host/VM immunopipe version mismatch is warned about but not enforced | `immunopipe/validate_config.py:90-112` | argued-only | No | Argument: `on_start` compares `IMMUNOPIPE_HOST_VERSION` env against `__version__` and logs warnings only (102-112); no exception/exit. Version pinning across the pwwang stack relies on metadata constraints (`immunopipe` pyproject pins `argx<0.5,>=0.4.7`, `biopipen<2,>=1.7.1`; inventory task t_a00abde8 verified metadata matches venv). Flagged as version-pinning assumption. |
| INV-2 | `validate_config` mutates the imported global `pipen_args.config` object (adds `has_vdj`, fills LoadingRNAFromSeurat env flags) and returns that same object | `immunopipe/validate_config.py:118-280` | argued-only | YES — global mutation; calling validation twice or caching config surface must account for these writes | Argument: line 134 writes `config.has_vdj = True`; lines 196-198 set `LoadingRNAFromSeurat.envs.*`; gbatch branch returns `config` early (201-214); SampleInfo branch derives `config.has_vdj` from header (232-237). Side effects persist into pipeline argument parsing. Argued-only. |
| INV-3 | `has_vdj` derivation: absent `TOrBCellSelection` means all cells are T cells: `SeuratClusteringOfAllCells` is an error, `ClusterMarkersOfAllCells`/`TopExpressingGenesOfAllCells` are warnings; with `LoadingRNAFromSeurat`, `has_vdj = 'SampleInfo' in config` | `immunopipe/validate_config.py:137-199` | proven | No | Argument: error/warning branches at 137-163; LoadingRNAFromSeurat sets prepared/clustered defaults and `has_vdj = 'SampleInfo' in config` (193-199). Argued from code; existing tests cover config validation in `tests/` (some process tests fail for unrelated missing R package DoubletFinder per baseline). |
| INV-4 | `TOMLGenerator._deep_merge(a, b)` recursively merges nested dicts; scalar and list values in `b` replace those in `a` | `immunopipe/mcp/toml_generator.py:296-313` | proven | No | Argument: lines 296-313: for keys in both whose values are both dict, recurse; otherwise assign `b`'s value; keys only in `a` are retained. Deterministic test `test_toml_deep_merge` added. |
| INV-5 | `get_config_surface()` caches the pipeline config surface globally in `_CONFIG_SURFACE` after first build | `immunopipe/mcp/options.py:600-622` | argued-only | YES — global memo keyed by nothing; pipeline class/docstring changes after first call are invisible | Argument: documented at 603-604 ('The result is cached, as building the pipeline is expensive'); global `_CONFIG_SURFACE` at 611. For a long-lived MCP server where pipeline code is fixed this is fine; for tests or dynamic pipelines the cache is stale. Flagged for caching review; no counterexample test authored. |
| INV-6 | `merge_configs(base, new)` returns TOML text; comments/formatting from both inputs are not preserved | `immunopipe/mcp/toml_generator.py:163-197; immunopipe/mcp/toml_generator.py:20-27` | argued-only | No | Argument: parse via `_toml_loads` then `_deep_merge` then `_toml_dumps` (163-197); comment lines are dropped by TOML parsing. Observed `merge_configs('a = 1\n', 'b = 2\n')` -> `a = 1\nb = 2\n` (no comments in input to drop, but code path has no comment preservation). Argued-only. |

## Details
### INV-1
- Invariant: Host/VM immunopipe version mismatch is warned about but not enforced
- Location: `immunopipe/validate_config.py:90-112`
- Status: **argued-only**
- Optimization relevance: No
- Evidence: Argument: `on_start` compares `IMMUNOPIPE_HOST_VERSION` env against `__version__` and logs warnings only (102-112); no exception/exit. Version pinning across the pwwang stack relies on metadata constraints (`immunopipe` pyproject pins `argx<0.5,>=0.4.7`, `biopipen<2,>=1.7.1`; inventory task t_a00abde8 verified metadata matches venv). Flagged as version-pinning assumption.

### INV-2
- Invariant: `validate_config` mutates the imported global `pipen_args.config` object (adds `has_vdj`, fills LoadingRNAFromSeurat env flags) and returns that same object
- Location: `immunopipe/validate_config.py:118-280`
- Status: **argued-only**
- Optimization relevance: YES — global mutation; calling validation twice or caching config surface must account for these writes
- Evidence: Argument: line 134 writes `config.has_vdj = True`; lines 196-198 set `LoadingRNAFromSeurat.envs.*`; gbatch branch returns `config` early (201-214); SampleInfo branch derives `config.has_vdj` from header (232-237). Side effects persist into pipeline argument parsing. Argued-only.

### INV-3
- Invariant: `has_vdj` derivation: absent `TOrBCellSelection` means all cells are T cells: `SeuratClusteringOfAllCells` is an error, `ClusterMarkersOfAllCells`/`TopExpressingGenesOfAllCells` are warnings; with `LoadingRNAFromSeurat`, `has_vdj = 'SampleInfo' in config`
- Location: `immunopipe/validate_config.py:137-199`
- Status: **proven**
- Optimization relevance: No
- Evidence: Argument: error/warning branches at 137-163; LoadingRNAFromSeurat sets prepared/clustered defaults and `has_vdj = 'SampleInfo' in config` (193-199). Argued from code; existing tests cover config validation in `tests/` (some process tests fail for unrelated missing R package DoubletFinder per baseline).

### INV-4
- Invariant: `TOMLGenerator._deep_merge(a, b)` recursively merges nested dicts; scalar and list values in `b` replace those in `a`
- Location: `immunopipe/mcp/toml_generator.py:296-313`
- Status: **proven**
- Optimization relevance: No
- Evidence: Argument: lines 296-313: for keys in both whose values are both dict, recurse; otherwise assign `b`'s value; keys only in `a` are retained. Deterministic test `test_toml_deep_merge` added.

### INV-5
- Invariant: `get_config_surface()` caches the pipeline config surface globally in `_CONFIG_SURFACE` after first build
- Location: `immunopipe/mcp/options.py:600-622`
- Status: **argued-only**
- Optimization relevance: YES — global memo keyed by nothing; pipeline class/docstring changes after first call are invisible
- Evidence: Argument: documented at 603-604 ('The result is cached, as building the pipeline is expensive'); global `_CONFIG_SURFACE` at 611. For a long-lived MCP server where pipeline code is fixed this is fine; for tests or dynamic pipelines the cache is stale. Flagged for caching review; no counterexample test authored.

### INV-6
- Invariant: `merge_configs(base, new)` returns TOML text; comments/formatting from both inputs are not preserved
- Location: `immunopipe/mcp/toml_generator.py:163-197; immunopipe/mcp/toml_generator.py:20-27`
- Status: **argued-only**
- Optimization relevance: No
- Evidence: Argument: parse via `_toml_loads` then `_deep_merge` then `_toml_dumps` (163-197); comment lines are dropped by TOML parsing. Observed `merge_configs('a = 1\n', 'b = 2\n')` -> `a = 1\nb = 2\n` (no comments in input to drop, but code path has no comment preservation). Argued-only.

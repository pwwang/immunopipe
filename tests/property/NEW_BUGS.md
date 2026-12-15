# New bugs found in current code

## 1. `TOMLGenerator.generate_full_config` mutates caller-owned process config dicts

`immunopipe/mcp/toml_generator.py` assigns `process_dict = process_config` and then sets
`process_dict["enabled"] = True` whenever the dict only uses `in`/`out`/`envs` keys, so
the caller's nested dictionary is modified in place.

### Minimal reproducer

```python
from immunopipe.mcp.toml_generator import TOMLGenerator

configs = {"SampleInfo": {"in": {"infile": ["sample.txt"]}}}
TOMLGenerator().generate_full_config(process_configs=configs)
print(configs)
```

- **Expected:** `configs` is unchanged:
  `{'SampleInfo': {'in': {'infile': ['sample.txt']}}}`
- **Actual:** `configs` becomes
  `{'SampleInfo': {'in': {'infile': ['sample.txt']}, 'enabled': True}}`

## 2. `select-markers --filter` option is parsed but ignored

`immunopipe/cli_utils/__init__.py` defines `-f/--filter` for `select-markers`, but
`immunopipe/cli_utils/select_markers.py` never reads `args.filter` and does not include
any filter expression in the generated R script. Two invocations differing only in
`--filter` render identical scripts and filter nothing.

### Minimal reproducer

```python
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import immunopipe.cli_utils.select_markers as select_markers

with TemporaryDirectory() as tmp:
    out = Path(tmp)
    marker = (
        out / "ClusterMarkers" / "sample.markers" / "Cluster"
        / "seurat_clusters_1" / "markers.tsv"
    )
    marker.parent.mkdir(parents=True)
    marker.write_text("p_val\tavg_log2FC\n0.01\t2.0\n")

    scripts = []
    select_markers.run_r = lambda rscript, script: (scripts.append(script), (0, "", ""))[1]
    base = dict(outdir=str(out), rscript="Rscript", top_n=10,
                order_by="desc(avg_log2FC)")
    select_markers.select_markers(
        SimpleNamespace(**base, filter="p_val_adj < 0.05")
    )
    select_markers.select_markers(
        SimpleNamespace(**base, filter="p_val_adj < 1e-10")
    )
    print(scripts[0] == scripts[1], "filter" in scripts[0])
```

- **Expected:** the requested filter expression is applied to the marker selection in the
  generated script (so different filters produce different scripts).
- **Actual:** prints `True False` — both scripts are identical and contain no filter.

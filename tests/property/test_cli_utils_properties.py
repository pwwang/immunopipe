"""General invariants for immunopipe CLI utility commands."""

import ast
import json
from pathlib import Path
from types import SimpleNamespace

from hypothesis import HealthCheck, given, settings, strategies as st

SETTINGS = settings(
    max_examples=50,
    deadline=None,
    database=None,
    suppress_health_check=[HealthCheck.function_scoped_fixture],
)


def _write_signature(workdir: Path, outfile: str) -> None:
    sig = workdir / "SeuratPreparing" / "0" / "job.signature.toml"
    sig.parent.mkdir(parents=True, exist_ok=True)
    sig.write_text(
        "[output.data]\n"
        f"outfile = {json.dumps(outfile, ensure_ascii=False)}\n"
    )


@given(
    parts=st.lists(
        st.text(alphabet="abcXYZ019-_é☃Ω", min_size=1, max_size=6),
        min_size=1,
        max_size=3,
    )
)
@SETTINGS
def test_cli_utils_resolve_mounted_seurat_paths(tmp_path, monkeypatch, parts):
    """`/mnt/disks/.cwd` output paths resolve relative to the signature workdir."""
    import immunopipe.cli_utils.check_dim as check_dim_mod
    import immunopipe.cli_utils.check_genes as check_genes_mod

    base = tmp_path.resolve() / "cwd"
    workdir = base / "a" / "b"
    rel = Path(*parts) / "obj.qs"
    local = base / rel
    local.parent.mkdir(parents=True, exist_ok=True)
    local.write_text("obj")

    mounted = "/mnt/disks/.cwd/" + rel.as_posix()
    _write_signature(workdir, mounted)

    captured = []

    def fake_run_r(rscript, script):
        captured.append((rscript, script))
        return (0, "", "")

    monkeypatch.setattr(check_dim_mod, "run_r", fake_run_r)
    monkeypatch.setattr(check_genes_mod, "run_r", fake_run_r)

    check_dim_mod.check_dim(SimpleNamespace(workdir=str(workdir), rscript="Rscript"))
    assert len(captured) == 1
    script = captured[-1][1]
    joined = script if isinstance(script, str) else "\n".join(script)
    assert str(local.parent) in joined
    assert "/mnt/disks/.cwd" not in joined

    captured.clear()
    check_genes_mod.check_genes(
        SimpleNamespace(
            workdir=str(workdir),
            rscript="Rscript",
            genes="CD3D,CD3E",
            assay="RNA",
        )
    )
    assert len(captured) == 1
    script = captured[-1][1]
    joined = script if isinstance(script, str) else "\n".join(script)
    assert str(local) in joined
    assert "/mnt/disks/.cwd" not in joined


@given(
    use_file=st.booleans(),
    genes=st.lists(
        st.text(alphabet="abcXYZ019-_é☃Ω", min_size=0, max_size=6),
        min_size=0,
        max_size=8,
    ),
)
@SETTINGS
def test_check_genes_quotes_and_deduplicates(tmp_path, monkeypatch, use_file, genes):
    """Gene inputs (inline or file) become deduplicated, quoted R strings."""
    import immunopipe.cli_utils.check_genes as mod

    workdir = tmp_path / "work"
    srt = tmp_path / "obj.qs"
    srt.write_text("obj")
    _write_signature(workdir, str(srt.resolve()))

    expected = {gene.strip() for gene in genes if gene.strip()}
    if use_file:
        gfile = tmp_path / "genes.txt"
        lines = []
        for idx, gene in enumerate(genes):
            if gene == "":
                lines.append("")
            elif idx % 2 == 0:
                lines.append(gene)
            else:
                lines.append(f"{gene}\tignored\tcolumns")
        gfile.write_text("\n".join(lines))
        genes_arg = "file://" + str(gfile)
    else:
        genes_arg = ",".join(
            (" " + gene + " ") if idx % 2 else gene
            for idx, gene in enumerate(genes)
        )

    captured = []

    def fake_run_r(rscript, script):
        captured.append(script)
        return (0, "", "")

    monkeypatch.setattr(mod, "run_r", fake_run_r)
    mod.check_genes(
        SimpleNamespace(
            workdir=str(workdir),
            rscript="Rscript",
            genes=genes_arg,
            assay=None,
        )
    )

    lines = captured[-1]
    line = next(item for item in lines if item.startswith("genes <- "))
    inner = line[len("genes <- c(") : -1]
    parsed = ast.literal_eval("[" + inner + "]") if inner.strip() else []
    assert set(parsed) == expected
    assert len(parsed) == len(expected)
    assert all(isinstance(gene, str) for gene in parsed)


@given(
    top_n=st.integers(min_value=1, max_value=500),
    order_by=st.text(
        alphabet="abcXYZ019-_ ().,",
        min_size=1,
        max_size=25,
    ),
)
@SETTINGS
def test_select_markers_generates_deterministic_script(
    tmp_path, monkeypatch, top_n, order_by
):
    """select-markers renders the marker paths and options deterministically."""
    import immunopipe.cli_utils.select_markers as mod

    out = tmp_path / "out"
    marker = (
        out
        / "ClusterMarkers"
        / "sample.markers"
        / "Cluster"
        / "seurat_clusters_1"
        / "markers.tsv"
    )
    marker.parent.mkdir(parents=True, exist_ok=True)
    marker.write_text("p_val\tavg_log2FC\n0.001\t2.0\n")

    scripts = []

    def fake_run_r(rscript, script):
        scripts.append(script)
        return (0, "", "")

    monkeypatch.setattr(mod, "run_r", fake_run_r)
    args = SimpleNamespace(
        outdir=str(out),
        rscript="Rscript",
        top_n=top_n,
        order_by=order_by,
        filter="p_val_adj < 0.05",
    )

    mod.select_markers(args)
    mod.select_markers(args)

    assert len(scripts) == 2
    assert scripts[0] == scripts[1]
    script = scripts[0]
    assert f"top_n <- {top_n}" in script
    assert f'order_by <- "{order_by}"' in script
    assert f'"{marker}"' in script

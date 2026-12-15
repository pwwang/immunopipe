"""General invariants for pipeline/process metadata and defaults."""

import re
import subprocess
import sys
from pathlib import Path


def test_inhouse_torbcellselection_defaults():
    """The in-house selection process has valid selector, gene, and kmeans defaults."""
    from immunopipe.inhouse import TOrBCellSelection

    envs = TOrBCellSelection.envs
    assert "selector" in envs
    assert envs.get("ignore_vdj") is False

    genes = envs.get("indicator_genes")
    assert isinstance(genes, (list, tuple)) and len(genes) >= 1
    assert all(isinstance(gene, str) and gene for gene in genes)

    kmeans = envs.get("kmeans")
    assert isinstance(kmeans, dict)
    nstart = kmeans.get("nstart")
    assert isinstance(nstart, int) and nstart >= 1


def test_clustermarkers_default_requires_upregulated_significant_markers():
    """The default significant-marker expression keeps only up-regulated markers."""
    import immunopipe.processes as processes

    sigmarkers = processes.ClusterMarkers.envs.get("sigmarkers")
    assert isinstance(sigmarkers, str) and sigmarkers
    assert re.search(r"avg_log2FC\s*>\s*0", sigmarkers)
    assert re.search(r"p_val_adj\s*<", sigmarkers)


def test_clustermarkers_case_groups_by_current_identity():
    """The default Cluster case groups by the current identity (`group_by = None`)."""
    import immunopipe.processes as processes

    cases = processes.ClusterMarkers.envs.get("cases")
    assert isinstance(cases, dict) and "Cluster" in cases
    assert cases["Cluster"].get("group_by") is None


def test_clustermarkers_allmarker_plots_use_log2fc_heatmap_defaults():
    """Default all-marker plots are log2FC heatmaps with positive select/cutoff."""
    import immunopipe.processes as processes

    plots = processes.ClusterMarkers.envs.get("allmarker_plots")
    assert isinstance(plots, dict) and plots
    for options in plots.values():
        assert options.get("plot_type") == "heatmap_log2fc"
        select = options.get("select")
        assert isinstance(select, int) and select >= 1
        cutoff = options.get("cutoff")
        assert isinstance(cutoff, (int, float)) and 0 <= cutoff <= 1


def test_sampleinfo_exclude_cols_covers_all_data_path_columns():
    """SampleInfo hides all RNA/TCR/BCR data-path columns from statistics."""
    import immunopipe.processes as processes

    value = processes.SampleInfo.envs.get("exclude_cols")
    if isinstance(value, str):
        excluded = {col.strip() for col in value.split(",") if col.strip()}
    else:
        excluded = set(value or [])
    assert {"TCRData", "BCRData", "RNAData"} <= excluded


def test_screpcombiningexpression_requires_vdj_before_rna():
    """ScRepCombiningExpression consumes VDJ input as its first channel."""
    import immunopipe.processes as processes

    requires = processes.ScRepCombiningExpression.requires
    assert isinstance(requires, (list, tuple)) and len(requires) == 2
    assert requires[0] is processes.ScRepLoading
    assert requires[1] is not processes.ScRepLoading
    assert requires[1] is not None


def test_pipeline_desc_includes_version():
    """The pipeline description identifies the installed immunopipe version."""
    from immunopipe import version
    from immunopipe.pipeline import Immunopipe

    assert version.__version__ in Immunopipe.desc


def test_processes_module_imports_without_config():
    """Importing the process definitions works with no --config argument."""
    root = Path(__file__).resolve().parents[2]
    result = subprocess.run(
        [sys.executable, "-c", "import immunopipe.processes"],
        cwd=root,
        capture_output=True,
        text=True,
        timeout=20,
    )
    assert result.returncode == 0, result.stderr


def test_gbatch_daemon_logs_version_on_show_versions(monkeypatch):
    """The gbatch daemon's version reporting includes immunopipe's version."""
    import immunopipe.gbatch as gbatch
    import immunopipe.version as version

    class _Recorder:
        def __init__(self):
            self.infos = []

        def info(self, message, *args, **kwargs):
            self.infos.append(str(message))

    recorder = _Recorder()
    monkeypatch.setattr(gbatch, "logger", recorder)
    assert hasattr(gbatch.ImmunopipeGbatchDaemon, "_show_versions")

    base = gbatch.ImmunopipeGbatchDaemon.__mro__[1]
    monkeypatch.setattr(base, "_show_versions", lambda self: None)
    daemon = object.__new__(gbatch.ImmunopipeGbatchDaemon)
    gbatch.ImmunopipeGbatchDaemon._show_versions(daemon)

    assert any(f"v{version.__version__}" in msg for msg in recorder.infos)

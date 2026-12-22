"""General invariants for configuration validation logic."""

import asyncio

import pytest
from hypothesis import HealthCheck, given, settings, strategies as st

SETTINGS = settings(
    max_examples=50,
    deadline=None,
    database=None,
    suppress_health_check=[HealthCheck.function_scoped_fixture],
)

TRIGGER_KEYS = [
    "ScRepLoading",
    "TOrBCellSelection",
    "ScRepCombiningExpression",
    "CDR3Clustering",
    "TESSA",
    "ClonalStats",
    "CDR3AAPhyschem",
]
ALL_KEYS = ["SampleInfo", "Unrelated", *TRIGGER_KEYS]


class _FakeLogger:
    def __init__(self):
        self.warnings = []
        self.errors = []

    def warning(self, message, *args, **kwargs):
        self.warnings.append(str(message))

    def error(self, message, *args, **kwargs):
        self.errors.append(str(message))

    def info(self, message, *args, **kwargs):
        pass


def _install_config(monkeypatch, cfg):
    import pipen_args
    from diot import Diot

    monkeypatch.setattr(pipen_args, "config", Diot(cfg), raising=False)


@given(keys=st.sets(st.sampled_from(ALL_KEYS)))
@SETTINGS
def test_gbatch_has_vdj_aggregation(monkeypatch, keys):
    """In gbatch mode, has_vdj is the OR over all VDJ-enabling config sections."""
    import immunopipe.validate_config as vc

    monkeypatch.setattr(vc, "_check_host_version", lambda: None, raising=False)
    monkeypatch.setattr(vc, "logger", _FakeLogger())
    vc.WARNINGS[:] = []
    _install_config(monkeypatch, {key: {} for key in keys})

    config = vc.validate_config(["immunopipe", "gbatch"])

    expected = ("SampleInfo" in keys) or any(key in keys for key in TRIGGER_KEYS)
    assert config.has_vdj is expected


@given(
    host=st.one_of(
        st.none(),
        st.text(alphabet="abcXYZ0123._-", max_size=15),
    )
)
@SETTINGS
def test_host_version_plugin_warning(monkeypatch, host):
    """The host-version hook warns at pipeline start iff versions differ."""
    import immunopipe.validate_config as vc

    if host is None:
        monkeypatch.delenv("IMMUNOPIPE_HOST_VERSION", raising=False)
    else:
        monkeypatch.setenv("IMMUNOPIPE_HOST_VERSION", host)

    recorder = _FakeLogger()
    monkeypatch.setattr(vc, "logger", recorder)

    from pipen.pluginmgr import plugin

    plg = plugin.get_plugin("core", raw=True)
    sentinel = object()
    original = getattr(plg, "on_start", sentinel)
    try:
        vc._check_host_version()
        handler = plg.on_start
        asyncio.run(handler(None))
    finally:
        if original is sentinel:
            try:
                delattr(plg, "on_start")
            except Exception:
                pass
        else:
            plg.on_start = original

    expected_warning = bool(host) and host != vc.__version__
    if expected_warning:
        assert any("version mismatch" in msg for msg in recorder.warnings)
    else:
        assert recorder.warnings == []


@given(
    infiles=st.lists(
        st.text(alphabet="abcXYZ0123/._-", min_size=1, max_size=12),
        min_size=2,
        max_size=5,
    )
)
@SETTINGS
def test_multiple_sampleinfo_infiles_rejected(monkeypatch, infiles):
    """More than one SampleInfo infile is rejected instead of silently truncated."""
    import immunopipe.validate_config as vc

    monkeypatch.setattr(vc, "_check_host_version", lambda: None, raising=False)
    monkeypatch.setattr(vc, "logger", _FakeLogger())
    vc.WARNINGS[:] = []
    _install_config(monkeypatch, {"SampleInfo": {"in": {"infile": infiles}}})

    with pytest.raises(SystemExit) as exc:
        vc.validate_config(["immunopipe"])

    assert exc.value.code == 1


@given(
    has_selector=st.booleans(),
    extra=st.dictionaries(
        st.sampled_from(["foo", "bar-baz"]),
        st.booleans(),
        max_size=2,
    ),
)
@SETTINGS
def test_orphan_seuratclusteringofallcells_rejected(monkeypatch, has_selector, extra):
    """Using SeuratClusteringOfAllCells without TOrBCellSelection is an error."""
    import immunopipe.validate_config as vc

    monkeypatch.setattr(vc, "_check_host_version", lambda: None, raising=False)
    monkeypatch.setattr(vc, "logger", _FakeLogger())
    vc.WARNINGS[:] = []

    cfg = {"SeuratClusteringOfAllCells": {}, **extra}
    if has_selector:
        cfg["TOrBCellSelection"] = {}
    _install_config(monkeypatch, cfg)

    if not has_selector:
        with pytest.raises(SystemExit) as exc:
            vc.validate_config(["immunopipe"])
        assert exc.value.code == 1
    else:
        result = vc.validate_config(["immunopipe"])
        assert isinstance(result, dict)

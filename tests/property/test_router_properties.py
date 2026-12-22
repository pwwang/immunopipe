"""General invariants for immunopipe's CLI router."""

import sys

import pytest
from hypothesis import HealthCheck, given, settings, strategies as st

SETTINGS = settings(
    max_examples=50,
    deadline=None,
    database=None,
    suppress_health_check=[HealthCheck.function_scoped_fixture],
)
SAFE_TOKEN = "abcXYZ0123-_ é☃Ω."
SAFE_ARG = "abcXYZ0123-_ é☃Ω/=."


@given(
    token=st.builds(
        lambda suffix: "zz-" + suffix,
        st.text(alphabet=SAFE_TOKEN, max_size=12),
    )
)
@SETTINGS
def test_bare_unknown_token_prints_usage(monkeypatch, capsys, token):
    """A single unknown positional token must print usage, not start the pipeline."""
    import immunopipe.pipeline as pipeline
    import immunopipe.router as router

    calls = []
    monkeypatch.setattr(pipeline, "main", lambda *a, **k: calls.append(a))
    monkeypatch.setattr(sys, "argv", ["immunopipe", token])

    with pytest.raises(SystemExit) as exc:
        router.run()

    assert exc.value.code == 0
    assert calls == []
    assert "Usage" in capsys.readouterr().out


@given(
    name=st.text(
        alphabet="abcXYZ0123-_ é☃Ω/.",
        min_size=1,
        max_size=15,
    )
)
@SETTINGS
def test_at_config_argument_routes_to_pipeline(monkeypatch, name):
    """`immunopipe @<config>` must route to the pipeline, never print usage."""
    import immunopipe.pipeline as pipeline
    import immunopipe.router as router

    calls = []
    monkeypatch.setattr(pipeline, "main", lambda *a, **k: calls.append(a))
    monkeypatch.setattr(sys, "argv", ["immunopipe", "@" + name])

    try:
        router.run()
    except SystemExit as exc:
        pytest.fail(f"routing @config exited with {exc.code}")

    assert calls == [()]


@given(
    command=st.sampled_from(["gbatch", "mcp", "utils", "help"]),
    extra=st.lists(
        st.text(alphabet=SAFE_ARG, max_size=8),
        max_size=3,
    ),
)
@SETTINGS
def test_commands_dispatch_with_exact_args(monkeypatch, command, extra):
    """Every registered command dispatches to its handler with argv[2:] verbatim."""
    import asyncio  # noqa: F401

    import immunopipe.cli_help as cli_help
    import immunopipe.cli_utils as cli_utils
    import immunopipe.gbatch as gbatch
    import immunopipe.mcp as mcp
    import immunopipe.pipeline as pipeline
    import immunopipe.router as router

    calls = []

    async def fake_gbatch(argv):
        calls.append(("gbatch", list(argv)))

    monkeypatch.setattr(gbatch, "main", fake_gbatch)
    monkeypatch.setattr(mcp, "main", lambda argv: calls.append(("mcp", list(argv))))
    monkeypatch.setattr(
        cli_utils,
        "main",
        lambda argv: calls.append(("utils", list(argv))),
    )
    monkeypatch.setattr(
        cli_help,
        "main",
        lambda argv: calls.append(("help", list(argv))),
    )
    monkeypatch.setattr(
        pipeline,
        "main",
        lambda *a, **k: calls.append(("pipeline", list(a))),
    )
    monkeypatch.setattr(sys, "argv", ["immunopipe", command, *extra])

    router.run()

    assert calls == [(command, extra)]

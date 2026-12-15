"""General invariants for the immunopipe MCP configuration server."""

import asyncio
import json

from hypothesis import given, settings, strategies as st

SETTINGS = settings(max_examples=50, deadline=None, database=None)
SAFE_CHARS = "abcXYZ0123-_ é☃Ω/.=#"


def _toml_quote(value: str) -> str:
    return json.dumps(value, ensure_ascii=False)


def _toml_value(value) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return _toml_quote(value)
    return str(value)


@given(
    method=st.one_of(
        st.just("initialized"),
        st.builds(
            lambda suffix: "notifications/" + suffix,
            st.text(alphabet="abcXYZ0123-_/", min_size=0, max_size=15),
        ),
    ),
    request_id=st.one_of(st.none(), st.integers(), st.text(max_size=5)),
)
@SETTINGS
def test_jsonrpc_notifications_never_answered(method, request_id):
    """JSON-RPC/MCP notifications (including all `notifications/*`) get no reply."""
    from immunopipe.mcp.mcp_server import MCPServer

    server = MCPServer()
    response = asyncio.run(
        server._handle_request(
            {
                "jsonrpc": "2.0",
                "method": method,
                "id": request_id,
                "params": {},
            }
        )
    )
    assert response is None


@given(
    option_type=st.one_of(
        st.text(max_size=12),
        st.none(),
        st.sampled_from(["auto", str, int, bool, dict, list, str.upper, len, object]),
    ),
    default=st.one_of(
        st.none(),
        st.integers(),
        st.text(max_size=5),
        st.booleans(),
        st.floats(allow_nan=False),
    ),
)
@SETTINGS
def test_pipeline_option_type_inference_is_total(option_type, default):
    """Type inference never raises, even for string/callable/non-name types."""
    from immunopipe.mcp.options import PipelineOptionsDiscovery

    discovery = PipelineOptionsDiscovery()

    expected_type_name = getattr(option_type, "__name__", None) or str(option_type)
    assert discovery._infer_type({"type": option_type}) == expected_type_name

    expected_default_type = "str" if default is None else type(default).__name__
    assert discovery._infer_type({"default": default}) == expected_default_type


@given(
    proc=st.builds(
        lambda suffix: "NotAProcess_" + suffix,
        st.text(alphabet=SAFE_CHARS, min_size=0, max_size=10),
    ),
    env=st.builds(
        lambda suffix: "bogus_env_" + suffix,
        st.text(alphabet=SAFE_CHARS, min_size=0, max_size=10),
    ),
)
@SETTINGS
def test_validate_config_rejects_unknown_process_and_env(proc, env):
    """Invented process sections and env variables are rejected, whatever the key."""
    from immunopipe.mcp.toml_generator import TOMLGenerator

    generator = TOMLGenerator()

    unknown_process_config = (
        f"[{_toml_quote(proc)}]\n"
        f"envs = {{ {_toml_quote(env)} = \"v\" }}\n"
    )
    is_valid, errors = generator.validate_config(unknown_process_config)
    assert is_valid is False
    assert any(proc in error for error in errors), errors

    unknown_env_config = (
        "[TOrBCellSelection.envs]\n"
        f"{_toml_quote(env)} = \"v\"\n"
    )
    is_valid, errors = generator.validate_config(unknown_env_config)
    assert is_valid is False
    assert any(env in error for error in errors), errors


KNOWN_ENV_PLACEMENTS = [
    ("SeuratPreparing", "min_cells"),
    ("SampleInfo", "sep"),
    ("TOrBCellSelection", "selector"),
    ("ClusterMarkers", "sigmarkers"),
    ("SeuratClusterStats", "stats"),
]


@given(
    placement=st.sampled_from(KNOWN_ENV_PLACEMENTS),
    value=st.one_of(
        st.integers(),
        st.booleans(),
        st.text(alphabet=SAFE_CHARS, max_size=8),
    ),
)
@SETTINGS
def test_validate_config_warns_on_misplaced_known_env(placement, value):
    """A real env var placed outside `envs` is valid but warned about explicitly."""
    from immunopipe.mcp.toml_generator import TOMLGenerator

    process_name, env_name = placement
    config = f"[{process_name}]\n{env_name} = {_toml_value(value)}\n"

    is_valid, errors = TOMLGenerator().validate_config(config)
    assert is_valid is True, errors
    assert any(
        error.startswith("Warning:")
        and process_name in error
        and env_name in error
        for error in errors
    ), errors


@given(
    keyword=st.sampled_from(["tcr", "t cell", "bcr", "b cell", "TCR", "B cell"]),
    prefix=st.text(alphabet="abcXYZ0123 -_é", max_size=8),
    suffix=st.text(alphabet="abcXYZ0123 -_é", max_size=8),
    selector=st.text(alphabet="abcXYZ0123-_ >.<", min_size=1, max_size=10),
)
@SETTINGS
def test_torbcellselection_fallback_uses_real_envs(keyword, prefix, suffix, selector):
    """Fallback configs only use real env options and never invented `cell_type`."""
    from immunopipe.inhouse import TOrBCellSelection
    from immunopipe.mcp.tools import ImmunopipeConfigTools

    tools = ImmunopipeConfigTools()
    requirements = prefix + keyword + suffix
    config = tools._fallback_process_config(
        "TOrBCellSelection",
        requirements,
        {"TOrBCellSelection": {"selector": selector}},
    )

    envs = config.get("envs", {})
    assert set(envs) <= set(TOrBCellSelection.envs)
    assert "cell_type" not in envs
    assert envs.get("selector") == selector

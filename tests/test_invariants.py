from immunopipe.mcp.toml_generator import TOMLGenerator


def test_toml_deep_merge():
    tg = TOMLGenerator()
    out = tg._deep_merge({"a": {"b": 1}, "l": [1], "keep": "x"}, {"a": {"c": 2}, "l": [2]})
    assert out == {"a": {"b": 1, "c": 2}, "l": [2], "keep": "x"}
    # idempotent on the merged result when merging nothing new
    assert tg._deep_merge(out, {}) == out

# Property tests for immunopipe

Property tests (pytest + Hypothesis) encode general invariants restored by historical
immunopipe bug fixes; see `mapping.json` and `MAPPING.md` for the commit/test mapping.

Run from the worktree root:

```bash
/home/pwwang/github/immunopipe/.venv/bin/python -m pytest tests/property -p no:cacheprovider -o addopts="" -q
```

Each `@given` test uses `@settings(max_examples=50, deadline=None, database=None);`
function-scoped pytest fixtures (`tmp_path`/`monkeypatch`) are used with
`HealthCheck.function_scoped_fixture` suppressed. Tests are offline and deterministic.

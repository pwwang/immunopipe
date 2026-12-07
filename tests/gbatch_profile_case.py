"""Run immunopipe.gbatch.main in isolation with the daemon stubbed out.

Immunopipe's gbatch argument building mutates the shared daemon_args.toml
structures, so it is not re-entrant within one interpreter. Each case is run
in a fresh process by test_gbatch_profile_opts.py.
"""

from __future__ import annotations

import asyncio
import json
import sys
from unittest.mock import AsyncMock, MagicMock, patch

payload = json.loads(sys.argv[1])
argv = payload["argv"]
config_files = payload["config_files"]

import immunopipe.gbatch as gbatch_mod  # noqa: E402

captured = {}


class FakeDaemon:
    """Capture the config that main() would hand to the daemon."""

    def __init__(self, config, command):
        captured["config"] = vars(config)
        self.envs = {}

    async def run(self):
        pass


with (
    patch.object(gbatch_mod, "CONFIG_FILES", config_files),
    patch.object(gbatch_mod, "ImmunopipeGbatchDaemon", FakeDaemon),
    patch.object(gbatch_mod, "Immunopipe", MagicMock()),
    patch.object(gbatch_mod.ArgsPlugin.on_init, "impl", AsyncMock()),
):
    asyncio.run(gbatch_mod.main(argv))

keys = [
    "no_external_ip_address",
    "recheck_interval",
    "error_strategy",
    "mount_as_cwd",
    "machine_type",
]
print(json.dumps({key: captured["config"].get(key) for key in keys}))

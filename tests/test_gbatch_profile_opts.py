"""Regression tests for merging profile scheduler_opts in immunopipe.gbatch."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

CASE_SCRIPT = Path(__file__).parent / "gbatch_profile_case.py"


def run_case(tmp_path, scheduler_opts, extra_argv=()):
    """Run one gbatch config case in a fresh process and return the parsed opts."""
    conf_file = tmp_path / "conf.toml"
    conf_file.write_text(
        "[myprofile]\n"
        "[myprofile.scheduler_opts]\n"
        f"{scheduler_opts}"
    )
    argv = [
        "--gbatch.profile", "myprofile",
        "--gbatch.project", "proj",
        "--gbatch.location", "loc",
        *extra_argv,
    ]
    completed = subprocess.run(
        [
            sys.executable,
            str(CASE_SCRIPT),
            json.dumps({"argv": argv, "config_files": [str(conf_file)]}),
        ],
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr
    return json.loads(completed.stdout.strip().splitlines()[-1])


def test_profile_fills_bool_and_non_none_defaults(tmp_path):
    # regression: these used to be dropped because the argparse default was
    # False (store_true), 60 or "halt"
    result = run_case(
        tmp_path,
        (
            "no_external_ip_address = true\n"
            "recheck_interval = 30\n"
            'error_strategy = "retry"\n'
        ),
    )
    assert result == {
        "no_external_ip_address": True,
        "recheck_interval": 30,
        "error_strategy": "retry",
        "mount_as_cwd": None,
        "machine_type": None,
    }


def test_cli_overrides_profile(tmp_path):
    result = run_case(
        tmp_path,
        (
            "no_external_ip_address = false\n"
            "recheck_interval = 30\n"
            'error_strategy = "halt"\n'
        ),
        ["--gbatch.no-external-ip-address", "--gbatch.recheck-interval", "5"],
    )
    assert result["no_external_ip_address"] is True
    assert result["recheck_interval"] == 5


def test_cli_equals_form_overrides_profile(tmp_path):
    result = run_case(
        tmp_path,
        "recheck_interval = 30\n",
        ["--gbatch.recheck-interval=5"],
    )
    assert result["recheck_interval"] == 5


def test_config_file_gbatch_overrides_profile(tmp_path):
    run_toml = tmp_path / "run.toml"
    run_toml.write_text(
        "[gbatch]\n"
        'mount-as-cwd = "gs://from-toml/cwd"\n'
        'machine_type = "from-toml-machine"\n'
        "recheck_interval = 12\n"
        "no_external_ip_address = false\n"
    )
    result = run_case(
        tmp_path,
        (
            'mount_as_cwd = "gs://from-profile/cwd"\n'
            'machine_type = "from-profile-machine"\n'
            "recheck_interval = 30\n"
            "no_external_ip_address = true\n"
        ),
        [f"@{run_toml}"],
    )
    assert result["mount_as_cwd"] == "gs://from-toml/cwd"
    assert result["machine_type"] == "from-toml-machine"
    assert result["recheck_interval"] == 12
    assert result["no_external_ip_address"] is False


def test_cli_overrides_config_file_and_profile(tmp_path):
    run_toml = tmp_path / "run.toml"
    run_toml.write_text(
        "[gbatch]\n"
        'mount-as-cwd = "gs://from-toml/cwd"\n'
        'machine_type = "from-toml-machine"\n'
        "recheck_interval = 12\n"
        "no_external_ip_address = false\n"
    )
    result = run_case(
        tmp_path,
        (
            'mount_as_cwd = "gs://from-profile/cwd"\n'
            'machine_type = "from-profile-machine"\n'
            "recheck_interval = 30\n"
            "no_external_ip_address = true\n"
        ),
        [
            f"@{run_toml}",
            "--gbatch.no-external-ip-address",
            "--gbatch.recheck-interval",
            "5",
        ],
    )
    assert result["no_external_ip_address"] is True
    assert result["recheck_interval"] == 5
    assert result["mount_as_cwd"] == "gs://from-toml/cwd"
    assert result["machine_type"] == "from-toml-machine"

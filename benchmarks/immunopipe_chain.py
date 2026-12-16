#!/usr/bin/env python3
"""Representative immunopipe import/pipeline chain benchmark (optimization baseline, task t_322e8182).

Run inside immunopipe's environment:
    uv run --no-sync python benchmarks/immunopipe_chain.py --json -

It exercises every package immunopipe pulls in, the way immunopipe uses it:

  cold_import   fresh interpreter `python -c "import <module>"` per package (median of --runs),
                interleaved with `python -c "pass"` to subtract interpreter startup
  chain         one in-process pass, per step: first call vs median of --repeats repeated
                calls on the *same* input (the pure-call memoization pattern), teardown excluded
  pipeline      `Immunopipe()` construction (all processes defined/annotated, no run)
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import statistics
import subprocess
import sys
import tempfile
import time
import traceback

# module name -> package label for the cold-import sweep (immunopipe core deps)
COLD_MODULES = [
    ("immunopipe", "immunopipe"),
    ("immunopipe.pipeline", "immunopipe (pipeline entry)"),
    ("argx", "argx"),
    ("biopipen", "biopipen"),
    ("biopipen.core.config", "biopipen"),
    ("datar", "datar"),
    ("datar_numpy", "datar-numpy"),
    ("datar_pandas", "datar-pandas"),
    ("diot", "diot"),
    ("liquid", "liquidpy"),
    ("pdtypes", "pdtypes"),
    ("pipen", "pipen"),
    ("pipen_annotate", "pipen-annotate"),
    ("pipen_args", "pipen-args"),
    ("pipen_cli_gbatch", "pipen-cli-gbatch"),
    ("pipen_filters", "pipen-filters"),
    ("pipen_report", "pipen-report"),
    ("pipen_runinfo", "pipen-runinfo"),
    ("simplug", "simplug"),
    ("simpleconf", "python-simpleconf"),
    ("varname", "python-varname"),
    ("xqute", "xqute"),
    ("panpath", "panpath (skipped repo)"),
]

STEPS = []


def step(package, desc):
    def deco(fn):
        STEPS.append({"package": package, "desc": desc, "fn": fn})
        return fn
    return deco


@step("argx", "ArgumentParser: 3 args, parse fixed argv (immunopipe cli_utils pattern)")
def _argx():
    from argx import ArgumentParser
    parser = ArgumentParser(prog="chain")
    parser.add_argument("name")
    parser.add_argument("--count", type=int, default=2)
    parser.add_argument("--flag", action="store_true")
    return lambda: parser.parse_args(["alice", "--count", "3", "--flag"])


@step("python-simpleconf", "Config.load on a nested dict (immunopipe mcp/toml_generator pattern)")
def _simpleconf():
    from simpleconf import Config
    data = {"server": {"host": "127.0.0.1", "port": 8080}, "flags": ["a", "b", "c"]}
    return lambda: Config.load(data)


@step("diot", "Diot nested attribute access d.b.c[2].d (config items pattern)")
def _diot():
    from diot import Diot
    d = Diot(a=1, b={"c": [1, 2, {"d": "x"}]})
    return lambda: d.b.c[2].d


@step("pipen", "Pipen(name, procs=[Proc]) construction, no run")
def _pipen():
    from pipen import Pipen, Proc

    class ChainProc(Proc):
        """chain proc"""

        input = "in"
        output = "out:var:{{in.in}}"
        script = "echo {{in.in}}"

    return lambda: Pipen(name="chain_pipeline", procs=[ChainProc])


@step("pipen-annotate", "annotate(ProcClass) docstring annotation parse (immunopipe processes.py pattern)")
def _pipen_annotate():
    from pipen import Proc
    from pipen_annotate import annotate

    class ChainAnnotatedProc(Proc):
        """Chain summary

        Input:
            infile: Input file

        Output:
            outfile: Output file

        Envs:
            arg1: help1
        """

        input = "infile:file"
        output = "outfile:file:{{in.infile | basename}}"
        envs = {"arg1": 1}

    return lambda: annotate(ChainAnnotatedProc)


@step("pipen-args", "pipen_args.Parser.parse_args(_internal=True) on one parser with set_cli_args")
def _pipen_args():
    from pipen_args import Parser
    parser = Parser()
    parser.add_argument("-x", default=1)
    parser.set_cli_args(["-x", "5"])
    return lambda: parser.parse_args(_internal=True)


@step("pipen-filters", "FILTERS['slugify']('Hello World') (immunopipe processes.py FILTERS pattern)")
def _pipen_filters():
    from pipen_filters.filters import FILTERS
    f = FILTERS["slugify"]
    return lambda: f("Hello World")


@step("simplug", "Simplug hook call with one plugin impl (pipen plugin manager substrate)")
def _simplug():
    from simplug import Simplug, SimplugResult

    sm = Simplug("chain")

    @sm.spec(result=SimplugResult.ALL)
    def add(a, b):
        """Add two numbers"""

    class ChainPlugin:
        name = "chain_plugin"

        @sm.impl
        def add(self, a, b):
            return a + b

    sm.register(ChainPlugin)
    return lambda: sm.hooks.add(1, 2)


@step("liquidpy", "Liquid template render of a small for-loop (biopipen templated configs)")
def _liquidpy():
    from liquid import Liquid
    tpl = Liquid("{% for i in items %}{{ i }}:{{ i | upcase }},{% endfor %}", from_file=False)
    return lambda: tpl.render(items=["a", "b", "c"])


@step("python-varname", "nameof(x), nameof(y) on two fixed locals")
def _varname():
    from varname import nameof
    x = 123
    y = "abc"

    def call():
        return nameof(x), nameof(y)

    return call


@step("pdtypes", "patched pandas DataFrame str(df) repr")
def _pdtypes():
    import pandas as pd
    import pdtypes
    pdtypes.patch()
    df = pd.DataFrame({"x": [1, 1, 2, 2], "y": [1.0, 2.0, 3.0, 4.0]})
    return lambda: str(df)


@step("datar", "tibble + mutate(f.x + 1) on a 4-row frame")
def _datar():
    from datar import f
    from datar.tibble import tibble
    from datar.dplyr import mutate
    df = tibble(x=[1, 2, 3, 4], y=["a", "b", "c", "d"])
    return lambda: mutate(df, z=f.x + 1)


@step("datar-pandas", "pandas backend registered: tibble + mutate(f.x + 1)")
def _datar_pandas():
    import datar_pandas  # noqa: F401
    from datar import f
    from datar.tibble import tibble
    from datar.dplyr import mutate
    df = tibble(x=[1, 2, 3, 4], y=["a", "b", "c", "d"])
    return lambda: mutate(df, z=f.x + 1)


@step("datar-numpy", "numpy backend registered: datar.base.mean on 100k float array")
def _datar_numpy():
    import datar_numpy  # noqa: F401
    import numpy as np
    from datar.base import mean
    arr = np.arange(100000, dtype=float)
    return lambda: mean(arr)


@step("biopipen", "biopipen.core.config.config attribute access (ConfigItems/Diot + simpleconf load)")
def _biopipen():
    from biopipen.core.config import config
    return lambda: config.tmpdir


@step("xqute", "LocalScheduler(workdir=tmp) construction (pipen scheduler substrate)")
def _xqute():
    from xqute.schedulers.local_scheduler import LocalScheduler
    workdir = tempfile.mkdtemp(prefix="chain-xqute-")
    return lambda: LocalScheduler(workdir=workdir)


@step("immunopipe", "Immunopipe() construction: all processes annotated/registered, no run")
def _immunopipe():
    from immunopipe.pipeline import Immunopipe
    return lambda: Immunopipe()


def cold_imports(runs):
    exe = sys.executable
    out = []
    for module, label in COLD_MODULES:
        startup, imports = [], []
        for _ in range(runs):
            t0 = time.perf_counter()
            subprocess.run([exe, "-c", "pass"], check=True, stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL)
            startup.append(time.perf_counter() - t0)
            t0 = time.perf_counter()
            subprocess.run([exe, "-c", f"import {module}"], check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            imports.append(time.perf_counter() - t0)
        out.append({
            "module": module, "package": label, "runs": runs,
            "startup_median_seconds": round(statistics.median(startup), 6),
            "import_median_seconds": round(statistics.median(imports), 6),
            "import_min_seconds": round(min(imports), 6),
            "import_max_seconds": round(max(imports), 6),
            "import_delta_median_seconds": round(statistics.median(imports) - statistics.median(startup), 6),
            "import_runs": [round(x, 6) for x in imports],
        })
        print(f"  cold import {module}: {out[-1]['import_median_seconds']:.4f}s", file=sys.stderr, flush=True)
    return out


def run_chain(repeats):
    results = []
    for s in STEPS:
        rec = {"package": s["package"], "desc": s["desc"]}
        try:
            t0 = time.perf_counter()
            call = s["fn"]()
            rec["setup_seconds"] = round(time.perf_counter() - t0, 6)
            t0 = time.perf_counter()
            call()
            first = time.perf_counter() - t0
            times = []
            for _ in range(repeats):
                t0 = time.perf_counter()
                call()
                times.append(time.perf_counter() - t0)
            med = statistics.median(times)
            rec.update({
                "status": "ok",
                "first_call_seconds": round(first, 6),
                "repeat_call_seconds_median": round(med, 6),
                "repeat_call_seconds_min": round(min(times), 6),
                "repeat_call_seconds_max": round(max(times), 6),
                "repeats": repeats,
                "repeat_runs": [round(t, 6) for t in times],
                "first_over_repeat_ratio": round(first / med, 3) if med > 0 else None,
            })
        except Exception as e:  # noqa: BLE001
            rec.update({"status": "error", "error": f"{type(e).__name__}: {e}",
                        "traceback": traceback.format_exc()[-1200:]})
        results.append(rec)
        print(f"  chain {s['package']}: {rec.get('status')} "
              f"first={rec.get('first_call_seconds')} repeat={rec.get('repeat_call_seconds_median')}",
              file=sys.stderr, flush=True)
    return results


def env_info():
    cpu = ""
    try:
        with open("/proc/cpuinfo") as fh:
            for line in fh:
                if line.lower().startswith("model name"):
                    cpu = line.split(":", 1)[1].strip()
                    break
    except OSError:
        pass
    return {"python_version": sys.version.split()[0], "python_executable": sys.executable,
            "platform": platform.platform(), "cpu_model": cpu, "cpu_count": os.cpu_count(),
            "in_wsl": bool(os.environ.get("WSL_DISTRO_NAME")),
            "wsl_distro": os.environ.get("WSL_DISTRO_NAME"), "kernel": platform.release()}


def main():
    ap = argparse.ArgumentParser(description="immunopipe chain baseline probe")
    ap.add_argument("--runs", type=int, default=5, help="cold-import samples per module")
    ap.add_argument("--repeats", type=int, default=7, help="repeat calls per chain step")
    ap.add_argument("--skip-cold", action="store_true")
    ap.add_argument("--skip-chain", action="store_true")
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    out = {"kind": "immunopipe_chain", "environment": env_info()}
    if not args.skip_cold:
        print("cold imports...", file=sys.stderr, flush=True)
        out["cold_imports"] = cold_imports(args.runs)
    if not args.skip_chain:
        print("chain...", file=sys.stderr, flush=True)
        out["chain"] = run_chain(args.repeats)
    text = json.dumps(out, indent=2)
    if args.json and args.json != "-":
        with open(args.json, "w") as fh:
            fh.write(text + "\n")
    else:
        print(text)


if __name__ == "__main__":
    main()

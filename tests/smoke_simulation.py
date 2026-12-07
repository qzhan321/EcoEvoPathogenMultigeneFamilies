#!/usr/bin/env python3
"""Build and run a small, isolated simulation using the repository inputs."""

import argparse
import json
import runpy
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from pathlib import Path

CASES = {
    "1": (55001, "paramsNoTradeoff.csv", "standard"),
    "2-strong": (60101, "paramsFixedFitnessDiffAloneNoInnovationTimeSeries.csv", "standard"),
    "2-weak": (60201, "paramsFixedFitnessDiffAloneNoInnovationTimeSeries.csv", "time_series"),
    "3": (40101, "paramsRecombinationLoadAlone.csv", "standard"),
    "4": (10001, "paramsFixedFitnessVsFastRecombinationTimeSeries.csv", "time_series"),
}


def run_case(repository, workspace, name, case):
    number, table, variant = case
    directory = workspace / ("scenario_" + name)
    directory.mkdir()
    inputs = directory / "run_inputs"
    shutil.copytree(str(repository / "simulation" / "run_inputs"), str(inputs),
                    ignore=shutil.ignore_patterns("__pycache__", ".DS_Store"))
    actual = inputs / "actualRuns"
    subprocess.run(
        [sys.executable, str(actual / "writeParameters.py"), "-p", table,
         "-i", "parameters-template.py", "-n", str(number), "-r", "1",
         "-x", "smoke", "-s", "-o", "semi-open"],
        cwd=str(actual), check=True,
    )
    generated = actual / ("smoke_" + str(number) + "_r0_input.py")
    parameters = {k: v for k, v in runpy.run_path(str(generated)).items()
                  if not k.startswith("_")}
    # Smoke-test overrides only: this is not the published simulation design.
    parameters.update(
        N_HOSTS=[80, 80], N_INITIAL_INFECTIONS=[10, 10],
        T_END=360, T_BURNIN=0, HOST_SAMPLING_START_YEAR=0,
        HOST_SAMPLE_SIZE=80, HOST_SAMPLING_PERIOD=[180, 300],
        VERIFICATION_PERIOD=120, RANDOM_SEED=20261206,
        SAMPLE_DB_FILENAME='"smoke.sqlite"',
    )
    parameter_file = directory / "smoke_parameters.py"
    parameter_file.write_text("".join(
        key + " = " + repr(value) + "\n" for key, value in sorted(parameters.items())
    ))
    model = directory / "model"
    shutil.copytree(
        str(repository / "ABM" / variant), str(model),
        ignore=shutil.ignore_patterns("build", "__pycache__", "*.o", ".DS_Store"),
    )
    build = directory / "build"
    with (directory / "build.log").open("w") as log:
        subprocess.run(
            [sys.executable, str(model / "build.py"), "-p", str(parameter_file),
             "-d", str(build)], stdout=log, stderr=subprocess.STDOUT, check=True,
        )
    output = directory / "outputs"
    output.mkdir()
    with (directory / "run.log").open("w") as log:
        subprocess.run([str(build / "bin" / "varRdiv")], cwd=str(output),
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    connection = sqlite3.connect(str(output / "smoke.sqlite"))
    assert connection.execute("PRAGMA quick_check").fetchone()[0] == "ok"
    columns = [r[1] for r in connection.execute("PRAGMA table_info(summary)")]
    assert {"time", "pop_id", "n_infections", "n_infected"}.issubset(columns)
    if variant == "time_series":
        assert {"group1NumGenes", "group2NumGenes"}.issubset(columns)
    end_time, rows = connection.execute("SELECT MAX(time), COUNT(*) FROM summary").fetchone()
    assert end_time == 360 and rows > 0, (end_time, rows)
    sampled = connection.execute("SELECT COUNT(*) FROM sampled_infections").fetchone()[0]
    assert sampled > 0, "Smoke simulation did not record sampled infections."
    connection.close()
    return {"scenario": name, "summary_rows": rows, "sampled_infections": sampled,
            "database": str(output / "smoke.sqlite")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scenario", choices=list(CASES) + ["all"], default="1")
    parser.add_argument("--output-dir", type=Path,
                        help="New directory for test outputs; defaults to a temporary directory.")
    args = parser.parse_args()
    repository = Path(__file__).resolve().parents[1]
    if args.output_dir:
        workspace = args.output_dir.resolve()
        workspace.mkdir(parents=True, exist_ok=False)
    else:
        workspace = Path(tempfile.mkdtemp(prefix="ecoevo-smoke-"))
    print("Test workspace: " + str(workspace), flush=True)
    cases = CASES.items() if args.scenario == "all" else [(args.scenario, CASES[args.scenario])]
    results = []
    try:
        for name, case in cases:
            result = run_case(repository, workspace, name, case)
            results.append(result)
            print(json.dumps(result), flush=True)
    finally:
        (workspace / "results.json").write_text(json.dumps(results, indent=2))
    print("Simulation smoke checks passed.", flush=True)


if __name__ == "__main__":
    main()

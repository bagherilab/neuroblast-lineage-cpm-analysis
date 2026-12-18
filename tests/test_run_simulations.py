"""run_simulations.sh picks the right simulations and handles failures and restarts."""

import os
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

# Stands in for Java: reports a version, or records the call and writes 50 final snapshots.
FAKE_JAVA = """#!/bin/bash
if [ "$1" = "-version" ]; then echo "openjdk version \\"${FAKE_VERSION:-21.0.2}\\"" >&2; exit 0; fi
shift 3
echo "$1|$2|$4" >> "$CALLS"
name=$(basename "$1" .xml)
if [ "$name" = "$FAIL" ]; then echo "simulated failure"; exit 1; fi
for seed in $(seq -f %04g 1 50); do
  touch "$2/${name}_${seed}_002161.CELLS.json" "$2/${name}_${seed}_002161.LOCATIONS.json"
done
"""


@pytest.fixture
def run(tmp_path):
    repo = tmp_path / "a folder with spaces"
    repo.mkdir()
    shutil.copytree(ROOT / "simulation_setup_files", repo / "simulation_setup_files")
    shutil.copy(ROOT / "run_simulations.sh", repo)
    java = tmp_path / "java"
    java.write_text(FAKE_JAVA)
    java.chmod(java.stat().st_mode | stat.S_IEXEC)
    (tmp_path / "arcade.jar").touch()
    calls = tmp_path / "calls"

    def call(*args, jar=True, **env):
        calls.write_text("")
        full_env = {k: v for k, v in os.environ.items() if k not in ("ARCADE_JAR", "NEUROBLAST_DATA")}
        full_env |= {"JAVA_BIN": str(java), "CALLS": str(calls)} | env
        if jar:
            full_env["ARCADE_JAR"] = str(tmp_path / "arcade.jar")
        result = subprocess.run(["/bin/bash", str(repo / "run_simulations.sh"), *args],
                                capture_output=True, text=True, env=full_env, cwd=tmp_path)
        result.calls = calls.read_text().splitlines()
        result.output = repo / "data" / "simulations"
        return result

    return call


@pytest.mark.parametrize("args, count", [
    ([], 38), (["--include-extra"], 45), (["--only", "fig4"], 17), (["--only", "fig7"], 9),
    (["--only", "fig1,fig5"], 2),
])
def test_dry_run_lists_each_simulation_once(run, args, count):
    result = run("--dry-run", *args)
    listed = [line for line in result.stdout.splitlines() if line.startswith("  ")]
    assert result.returncode == 0
    assert len(listed) == len(set(listed)) == count
    assert result.calls == []


def test_runs_with_the_right_files(run):
    result = run("--only", "fig1", "--parallel", "2")
    assert result.returncode == 0, result.stderr
    setup, output, cells = result.calls[0].split("|")
    assert setup.endswith("simulation_setup_files/fig1/wt_divMean0Stdev8_vcv1_noreg.xml")
    assert Path(output) == result.output / "wt_divMean0Stdev8" / "vcv1_noreg"
    assert cells.endswith("simulation_setup_files/initial_cells/600x600_wt")
    assert (Path(output) / "run.log").is_file()


def test_finished_simulations_are_skipped_and_partial_ones_rerun(run):
    run("--only", "fig5")
    assert run("--only", "fig5").calls == []
    folder = run("--only", "fig5").output / "wt_divMean0Stdev8" / "vcv1_noreg"
    next(folder.glob("*_002161.CELLS.json")).unlink()
    assert len(run("--only", "fig5").calls) == 1


def test_interrupted_simulation_is_rerun_even_with_all_files(run):
    folder = run("--only", "fig1").output / "wt_divMean0Stdev8" / "vcv1_noreg"
    (folder / ".running").touch()
    assert len(run("--only", "fig1").calls) == 1


def test_failure_is_reported_and_the_rest_still_run(run):
    failed = "wt_divMean0Stdev24_vcv1_noreg"
    result = run("--only", "fig2", "--parallel", "3", FAIL=failed)
    assert result.returncode != 0
    assert failed in result.stderr
    assert len(result.calls) == 12
    assert len(run("--only", "fig2").calls) == 1


@pytest.mark.parametrize("env, message", [
    ({"FAKE_VERSION": "17.0.1"}, "Java 21"), ({"JAVA_BIN": "/no/such/java"}, "Java 21"),
    ({"jar": False}, "jar"),
])
def test_stops_before_running_without_java_or_arcade(run, env, message):
    result = run("--only", "fig1", **env)
    assert result.returncode != 0
    assert message in result.stderr
    assert result.calls == []


@pytest.mark.parametrize("args", [["--only", "fig9"], ["--parallel", "0"], ["--parallel", "x"], ["--nope"], ["--only"]])
def test_bad_options_are_rejected(run, args):
    result = run(*args)
    assert result.returncode != 0 and result.stderr
    assert result.calls == []


def test_finished_simulations_are_reported_as_not_run(run):
    run("--only", "fig1")
    listed = run("--only", "fig1", "--dry-run")
    assert "already finished" in listed.stdout
    again = run("--only", "fig1")
    assert again.calls == []
    assert "Nothing was run" in again.stdout and "NEUROBLAST_DATA" in again.stdout


def test_own_data_folder_keeps_results_apart(run, tmp_path):
    result = run("--only", "fig1", NEUROBLAST_DATA=str(tmp_path / "my data"))
    assert len(result.calls) == 1
    assert (tmp_path / "my data/simulations/wt_divMean0Stdev8/vcv1_noreg").is_dir()


def test_spaces_after_commas_are_allowed(run):
    assert "2 setup files" in run("--dry-run", "--only", "fig1, fig5").stdout
    assert run("--dry-run", "--only", ",").returncode != 0

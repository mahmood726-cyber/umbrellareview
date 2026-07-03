import importlib.util
import os

import pytest

# Load benchmark.py (repo-root script, not part of the package) by path.
_BENCH_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "benchmark.py")
_spec = importlib.util.spec_from_file_location("benchmark", _BENCH_PATH)
benchmark = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(benchmark)


def test_benchmark_runs_all_datasets():
    rows = benchmark.run_benchmark()
    assert len(rows) == 3
    files = {r["file"] for r in rows}
    assert files == {"statins.json", "sglt2i.json", "ivermectin.json"}


def test_benchmark_rows_have_expected_keys():
    row = benchmark.run_benchmark()[0]
    for key in ("dataset", "n_reviews", "cca", "groove", "meta_theta",
                "discordance", "certification", "input_hash"):
        assert key in row


def test_benchmark_is_deterministic():
    a = benchmark.run_benchmark()
    b = benchmark.run_benchmark()
    assert a == b


def test_benchmark_main_smoke(capsys):
    rc = benchmark.main([])
    out = capsys.readouterr().out
    assert rc == 0
    assert "Dataset" in out and "GROOVE" in out


def test_benchmark_csv_output(tmp_path, capsys):
    out_csv = tmp_path / "bench.csv"
    rc = benchmark.main(["--csv", str(out_csv)])
    capsys.readouterr()
    assert rc == 0
    assert out_csv.exists()
    content = out_csv.read_text(encoding="utf-8")
    assert "dataset" in content.splitlines()[0]
    assert len(content.strip().splitlines()) == 4  # header + 3 rows

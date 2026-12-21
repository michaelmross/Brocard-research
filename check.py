"""Run the finite checks from a checkout or unpacked archive, without downloads."""
import argparse
import csv
from collections import defaultdict
from math import sqrt
from pathlib import Path
import shutil
from statistics import correlation, fmean
import subprocess
import sys
import tempfile
from time import monotonic

ROOT = Path(__file__).resolve().parent
CODE = ROOT / "code"
CHECKS = (
    ("1", "prime_exceptional_sets.cjs"),
    ("3", "fixed_row_surplus.py"),
    ("3", "row_stage_comparison.py"),
    ("5", "distinct_row_hits.py"),
    ("6", "row_concentration.py"),
    ("7", "endpoint_obstruction.py"),
    ("8", "divisor_separation.py"),
    ("9", "endpoint_mass.py"),
    ("10", "position_matches.py"),
    ("11", "strong_rows_and_positions.py"),
    ("12", "adaptive_divisor_sums.py"),
    ("13", "joint_divisor_test.py"),
    ("14", "adaptive_windows_and_label_cost.py"),
    ("15", "divisor_blocks_and_parity.py"),
    ("16", "unblocked_divisor_tests.py"),
    ("17", "one_row_and_adaptive_blocks.py"),
    ("18", "one_row_and_short_blocks.py"),
    ("19", "rough_labels_and_divisor_tests.py"),
    ("20", "correcting_rough_labels.py"),
    ("21", "long_columns_and_unique_multiples.py"),
    ("22", "private_product_cancellation.py"),
)

# The default run visits every program with a smaller sample where available.
QUICK = {
    "row_stage_comparison.py": ["--example"],
    "distinct_row_hits.py": ["1019", "100151"],
    "position_matches.py": ["--through", "501", "29", "1019", "100151"],
    "rough_labels_and_divisor_tests.py": ["--short"],
    "long_columns_and_unique_multiples.py": ["--short"],
}
FULL = {
    "endpoint_obstruction.py": ["1000037", "10000139"],
    "position_matches.py": ["--through", "5001", "29", "1019", "100151", "1000037", "10000139"],
    "strong_rows_and_positions.py": ["1019", "100151", "1000037"],
}


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def check_summary(path, full):
    """Verify Appendix C at its printed precision, using the generated observations."""
    table = read_csv(ROOT / "data" / "appendix_c.csv")
    reference = {row["method"]: row for row in table}
    assert tuple(reference) == ("constant", "left", "midpoint", "product")
    cells = defaultdict(list)
    for row in read_csv(path):
        cells[int(row["P"])].append(row)
    example = 1_000_037
    roots = set(range(1_000_001, 1_000_200, 2))
    assert set(cells) == (roots if full else {example})
    others = []
    for root, rows in cells.items():
        assert len(rows) == len({r["q"] for r in rows}) == 94
        assert all(int(r["S"]) - int(r["G"]) == int(r["B"]) for r in rows)
        obs = [int(r["B"]) / int(r["S"]) for r in rows]
        assert all(value == float(r["share"]) for value, r in zip(obs, rows))
        rms = {}
        for method, saved in reference.items():
            values = [float(r[method]) for r in rows]
            rms[method] = sqrt(fmean((s - v) ** 2 for s, v in zip(obs, values)))
            if root == example:
                assert rows[obs.index(min(obs))]["q"] == "223"
                assert f"{rms[method]:.6f}" == saved["rmse"], (root, method, "RMSE")
                if method != "constant":
                    assert rows[values.index(min(values))]["q"] == saved["q_min_predicted"]
                    assert f"{correlation(obs, values):.4f}" == saved["correlation"], (root, method)
        if root != example:
            others.append(rms)
    if full:
        assert len(others) == 99
        for method, saved in reference.items():
            pooled = sqrt(fmean(row[method] ** 2 for row in others))
            assert f"{pooled:.6f}" == saved["pooled_rmse"], (method, "pooled RMSE")
            wins = sum(min(row, key=row.get) == method for row in others)
            assert wins == int(saved["wins"]), (method, "wins")
        assert sum(row["product"] < row["midpoint"] for row in others) == 63
    print(f"       Appendix C matched for {len(cells)} root(s).")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Include the larger root scans and the 100-cell comparison.")
    parser.add_argument("--verbose", "-v", action="store_true", help="Print the output of successful checks too.")
    opts = parser.parse_args()
    if sys.version_info < (3, 10) or not __debug__:
        parser.error("Use Python 3.10 or later with assertions enabled (no -O or PYTHONOPTIMIZE).")
    node = shutil.which("node")
    if not node:
        parser.error("Node.js is required for the prime exceptional-set checker.")
    programs = {p.name for p in CODE.iterdir() if p.suffix in {".py", ".cjs"}}
    assert programs == {name for _, name in CHECKS}, "Checker list and code/ differ"
    settings = FULL if opts.full else QUICK
    start = monotonic()
    with tempfile.TemporaryDirectory() as work:
        stages = Path(work) / "stages.csv"
        for number, name in CHECKS:
            before = monotonic()
            print(f"[{number:>2}] {name}", flush=True)
            runtime = [node] if name.endswith(".cjs") else [sys.executable, "-I", "-S", "-B", "-X", "utf8"]
            args = settings.get(name, [])
            if name == "row_stage_comparison.py":
                args = [*args, "--csv", str(stages)]
            result = subprocess.run([*runtime, str(CODE / name), *args], cwd=ROOT,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    encoding="utf-8", errors="replace")
            if opts.verbose or result.returncode:
                print(result.stdout, end="")
            if result.returncode:
                raise SystemExit(f"Failed at {name} (exit {result.returncode}).")
            if name == "row_stage_comparison.py":
                check_summary(stages, opts.full)
            print(f"       OK  {monotonic()-before:.2f} s", flush=True)
    print(f"Passed all {len(CHECKS)} programs in {monotonic()-start:.1f} s.")


if __name__ == "__main__":
    main()

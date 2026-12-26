#!/usr/bin/env python3
"""Paired synthetic checks with the local SMR fixtures and a release executable."""
import argparse
import json
import math
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--smr", type=Path, required=True)
parser.add_argument("--reference", type=Path, required=True)
parser.add_argument("--tests", type=Path, required=True, help="SMR source tests directory")
parser.add_argument("--work-dir", type=Path, required=True)
args = parser.parse_args()
sys.path.insert(0, str(args.tests.resolve()))
import run_regression as base
import run_analysis_regression as analysis
import run_import_regression as formats

args.work_dir.mkdir(parents=True, exist_ok=True)
root = Path(tempfile.mkdtemp(prefix="paired-", dir=args.work_dir.resolve()))
print("Results:", root, flush=True)
cohorts = [root / f"cohort{i}" for i in (1, 2)]
plain = root / "plain"
for i, folder in enumerate([plain, *cohorts]):
    command = [sys.executable, base.GENERATOR, "--output-dir", folder, "--seed", 20261222 + max(0, i-1)]
    if i:
        command.append("--include-trans")
    base.run_command(command, root / f"generate{i}.log")
manifests = [json.loads((folder / "manifest.json").read_text()) for folder in cohorts]
inputs = {}
for kind, spec in formats.FMAT_BASE.items():
    inputs[kind] = formats.write_fmat_case(root, kind, kind, spec["header"] + [spec["row"]])["args"]

def run(executable, output):
    binary = executable.resolve()
    suite = base.run_suite(binary, plain, output)
    base.validate_suite(plain, suite)
    files = set(suite["artifacts"])
    files.update("analysis/" + name for name in analysis.run_suite(binary, cohorts, manifests, output / "analysis"))
    for kind, options in inputs.items():
        target = output / kind
        base.run_command([binary, *options, "--out", target], output / "logs" / (kind + ".log"))
        for suffix in (".besd", ".esi", ".epi"):
            assert target.with_suffix(suffix).stat().st_size > 0
            files.add(kind + suffix)
    for ld in ("bfile", "bld"):
        source = plain / "reference" if ld == "bfile" else output / "bld_r"
        for mode, extra in (("default", []), ("multi", ["--ld-multi-snp","1"])):
            name = mode + "_" + ld
            target = output / name
            base.run_command([binary, "--" + ld, source, "--gwas-summary", plain / "gwas.ma",
                              "--beqtl-summary", output / "q_dense", "--smr-multi", *extra, "--out", target],
                             output / "logs" / (name + ".log"))
            _, rows = base.read_table(target.with_suffix(".msmr"))
            assert rows and all(0 <= float(row["p_SMR_multi"]) <= 1 for row in rows)
            if mode == "multi":
                assert any(row["p_SMR_multi"] != row["p_SMR"] for row in rows)
            files.update(name + suffix for suffix in (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"))
    print(output.name, "validated", len(files), "artifacts", flush=True)
    return files

ref = root / "official"
candidate = root / "candidate"
files = run(args.reference, ref)
assert files == run(args.smr, candidate)

def compare(a, b):
    if a.suffix == ".bld":
        ha, ca, va = base.read_bld(a)
        hb, cb, vb = base.read_bld(b)
        assert (ha, ca) == (hb, cb)
        delta = max(abs(x-y) for x, y in zip(va, vb))
        assert delta <= 3e-5, delta
        return f"maximum LD difference {delta:.3g}"
    if a.suffix == ".besd" or a.suffix == ".list" or a.suffix in (".esi", ".epi", ".summary"):
        raise AssertionError("binary data or identifiers differ")
    left, right = a.read_text().splitlines(), b.read_text().splitlines()
    assert len(left) == len(right)
    differences = 0
    delta = 0
    for index, (x,y) in enumerate(zip(left, right), 1):
        xa, ya = x.split(), y.split()
        assert len(xa) == len(ya)
        for col, (v,w) in enumerate(zip(xa, ya), 1):
            if v == w:
                continue
            assert not (v.isdigit() and w.isdigit()), (index,col,v,w)
            # Strict relative tolerance even for very small P values. LD and plot
            # files use the SMR test tolerance for text-rounded correlations.
            floor = 2e-6 if a.suffix in (".tsv", ".txt") else 0.
            assert math.isclose(float(v), float(w), rel_tol=2e-4, abs_tol=floor), (index,col,v,w)
            differences += 1
            delta = max(delta, abs(float(v) - float(w)))
    return f"{differences} numeric differences, maximum absolute difference {delta:.3g}"

exact = 0
failures = []
for name in sorted(files):
    a, b = ref / name, candidate / name
    if a.read_bytes() == b.read_bytes():
        exact += 1
    else:
        try:
            print(name, compare(a,b))
        except (AssertionError, ValueError) as error:
            failures.append((name, str(error)))
print(f"{exact}/{len(files)} byte-identical, {len(files)-exact-len(failures)} within tolerance, {len(failures)} failed")
if failures:
    sys.exit(str(failures))

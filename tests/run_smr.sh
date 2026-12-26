#!/usr/bin/env bash
# Run the SMR executable tests bundled with the sibling SMR source tree.
set -eu
binary=$(realpath "${1:-./opera_Linux}")
tests=$(realpath "${2:-../SMR/tests}")
out=$(realpath -m "${3:-build/smr-regression}")
mkdir -p "$out"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
ulimit -c 0
suites=('' mmap_ analysis_ stat_oracle_ multi_backend_ multi_v2_ format_ e2e_ filter_
    bfile_option_ import_ combine_ besd_ops_ bld_e2e_multi_ data_management_ import_transform_edge_
    optional_workflow_ plot_edge_ qfile_output_ reader_ remaining_ cli_contract_)
for suite in "${suites[@]}"; do
    test=run_${suite}regression
    if python3 -B "$tests/$test.py" --smr "$binary" --work-dir "$out/$test" > "$out/$test.log" 2>&1; then
        echo "PASS $test"
    else
        echo "FAIL $test, see $out/$test.log" >&2
        tail -20 "$out/$test.log" >&2
        exit 1
    fi
done

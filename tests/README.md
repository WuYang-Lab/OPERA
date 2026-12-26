# OPERA and SMR validation

Run these commands from the OPERA directory. The OPERA test needs only Python 3 and the compiled executable. It creates a temporary dataset in the working directory and removes it on exit. The remaining commands use the tests from the local SMR 1.4.3 source distribution. Run Python with assertions enabled.

```bash
python3 tests/test_opera.py ./opera_Linux
bash tests/run_smr.sh ./opera_Linux ../SMR/tests build/smr-regression
python3 tests/compare_smr.py --smr ./opera_Linux --reference /path/to/smr --tests ../SMR/tests --work-dir build/paired
```

In Windows PowerShell, run the standalone OPERA test and the independent numerical checks with the Windows binary.

```powershell
python tests/test_opera.py ./opera_Linux.exe
python -B ../SMR/tests/run_stat_oracle_regression.py --smr ./opera_Linux.exe --work-dir build/oracle
```

## Results for this build

All inputs were simulated. We ran the OPERA and numerical checks on Linux x86-64 and Windows UCRT64. We also ran the 22 Linux executable regression suites, including CLI behavior, summary formats, filtering, mapping, SMR, HEIDI, LD, multi-SMR, meta-analysis and plotting. All 22 passed. The external SMR MCP server and performance benchmarks are outside the executable tests.

| Check | Result |
| --- | --- |
| OPERA, 256 individuals, 192 SNPs, 8 loci, 2 exposures | Both stages passed with joint and marginal SMR. There were 16 single-probe tests, 12 single-exposure and 2 two-exposure associations. |
| Data layout | Single BED and split chromosome BED, type 3 sparse, type 5 dense and both mixed BESD orders gave identical stage 2 tables. The chromosome filter returned the expected subset. |
| Multiple outcomes, PPA summary and plot | Passed. Swapping allele coding with the corresponding effect and frequency changes left plot output identical. |
| Independent SMR numerical checks on each OS | Passed 37 scenarios covering 142 result rows and 882 LD values. |
| Paired Linux comparison to the Yang Lab SMR 1.4.3 release | 61 of 66 artifacts byte-identical, 5 within numerical tolerances, 0 outside tolerance. |

The comparison uses the official Linux executable. Its AppImage lacked an MKL VML library needed by `--r2` here, so that reference command used a complete local MKL 2023.1 runtime. OPERA uses Eigen. The largest absolute differences were 2.09e-7 in binary LD, 1e-6 in text LD and 1e-22 in the multi-SMR table using BLD input. The comparison script records the tolerances and retains both sets of outputs.

## Interpretation and limits

* Exact proportional effects can produce a zero HEIDI statistic. The release reports `NA` for the corresponding saddlepoint case. The integrated code explicitly avoids division by zero and preserves that result. A missing HEIDI value can also reflect too few shared instruments.
* The upstream tests document behaviors that remain in this version. With BLD input, `--heidi-mtd 0` still calls the newer HEIDI implementation. Extremely small `--peqtl-heidi` values and the HEIDI saddlepoint approximation can differ from direct evaluations of other formulas. This port preserves SMR's calculations.
* Use one LD mode per invocation. Using `--r` and `--r2` together can produce inconsistent header and payload modes. For some imported formats, native queries require chromosome and position information missing from the raw input.
* The import suite flags two input inconsistencies. `--geno-uni` accepts repeated SNP IDs with different positions, and GEMMA dense and sparse importers handle allele frequency zero differently. No new biological QC rules were introduced.
* The simulations do not establish behavior for every input or production dataset. Files larger than 2 GiB were not part of the tests. Some upstream C-style reads still produce compiler warnings about unchecked return values.

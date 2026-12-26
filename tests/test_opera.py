#!/usr/bin/env python3
"""Simulated two-exposure OPERA workflow. Usage: python3 tests/test_opera.py ./opera_Linux"""

import csv
import math
import random
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


def simulate(work):
    """Generate eight loci with shared and independent xQTL instruments."""
    rng = random.Random(61)
    n = 256
    fam = "".join(f"F{i} I{i} 0 0 1 -9\n" for i in range(n))
    gwas = ["SNP A1 A2 freq b se p N\n"]
    loci = ["Chr SNP bp\n"]
    genes = []
    head = "SNP Chr BP A1 A2 Freq Probe Probe_Chr Probe_bp Gene Orientation b SE p\n"
    qtl = {"expr": [head], "meth": [head]}
    bim = []
    bed = bytearray()
    truth = {}
    for chrom in (1, 2):
        start = len(bim)
        offset = len(bed)
        for j in range(4):
            k = (chrom-1) * 4 + j
            pos = 3000000 + k * 4000000
            loci.append(f"{chrom} rs{k}00 {pos}\n")
            genes.append(f"{chrom} {pos-500} {pos+500} G{k} +\n")
            for block in (0, 1):
                # Correlated SNPs tag each block's first SNP. Effects vary by locus.
                hap = [int(rng.random() < 0.35) for _ in range(n*2)]
                for s in range(12):
                    x = hap if s == 0 else [
                        a if rng.random() < 0.65 else int(rng.random() < 0.35) for a in hap
                    ]
                    dosage = [a+b for a, b in zip(x[::2], x[1::2])]
                    freq = sum(dosage) / (2*n)
                    snp = f"rs{k}{block}{s}"
                    bp = pos + block * 60000 + s * 2000
                    bim.append(f"{chrom} {snp} 0 {bp} A C\n")
                    for i in range(0, n, 4):
                        bed.append(sum((3, 2, 0)[d] << (2*b) for b, d in enumerate(dosage[i:i+4])))

                    z = 18 if s == 0 else 11 + rng.random()
                    effect = (0.3 if block == 0 else -0.25) if j < 3 else 0.005
                    by = effect * z * 0.02 + rng.uniform(-0.006, 0.006)
                    py = math.erfc(abs(by / 0.01) / math.sqrt(2))
                    gwas.append(f"{snp} A C {freq} {by} 0.01 {py} 100000\n")
                    for index, name in enumerate(qtl):
                        probe = f"{name}{k}"
                        instrument = 0 if j == 0 else index
                        bx = (z if instrument == block else rng.uniform(-1, 1)) * 0.02
                        if j == 0 and index == 1:
                            bx = -bx
                        px = math.erfc(abs(bx / 0.02) / math.sqrt(2))
                        qtl[name].append(f"{snp} {chrom} {bp} A C {freq} {probe} {chrom} "
                                         f"{pos+index*60000} G{k} + {bx} 0.02 {px}\n")
                        if s == 0 and instrument == block:
                            truth[probe] = (snp, by/bx)

        for prefix, i, b in [(f"chr{chrom}", start, offset), ("ref", 0, 0)]:
            (work/f"{prefix}.bed").write_bytes(b"\x6c\x1b\x01" + bed[b:])
            (work/f"{prefix}.bim").write_text("".join(bim[i:]))
            (work/f"{prefix}.fam").write_text(fam)
    for name, rows in qtl.items():
        (work/f"{name}.qfile").write_text("".join(rows))
    (work/"gwas.ma").write_text("".join(gwas))
    (work/"loci").write_text("".join(loci))
    (work/"genes").write_text("".join(genes))
    (work/"refs").write_text("chr1\nchr2\n")
    (work/"exposures").write_text("expr\nmeth\n")
    (work/"other").write_text("meth\n")
    return truth


def main(work, binary):
    def run(prefix, args):
        cmd = [binary, *args.split(), "--thread-num", "2", "--out", prefix]
        proc = subprocess.run(cmd, cwd=work, text=True, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, timeout=90)
        (work/f"{prefix}.log").write_text(proc.stdout)
        if proc.returncode:
            raise RuntimeError(f"{cmd} returned {proc.returncode}\n{proc.stdout[-2500:]}")

    def table(name):
        with (work / name).open() as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    truth = simulate(work)
    for name in ("expr", "meth"):
        run(name, f"--qfile {name}.qfile --make-besd")
    base = "--besd-flist exposures --gwas-summary gwas.ma"
    run("prior", base + " --mbfile refs --estimate-pi")
    run("pair", base + " --bfile ref --estimate-pi --opera-smr")
    for name in ("prior", "pair"):
        header, mean, sd = (work / f"{name}.pi").read_text().splitlines()
        assert header.split() == ["Posteriors", "Pi1(0:0)", "Pi2(0:1)", "Pi3(1:0)", "Pi4(1:1)"]
        pi = list(map(float, mean.split()[1:]))
        assert len(pi) == 4 and all(0 <= p <= 1 for p in pi)
        assert abs(sum(pi)-1) < 1e-5 and pi[3] > pi[0], pi
        assert len(sd.split()) == 5 and all(0 <= float(s) <= 1 for s in sd.split()[1:])
        var = (work / f"{name}.var").read_text().split()[1:]
        assert len(var) == 2 and all(0 < float(v) <= 1 for v in var)

    flags = base + " --bfile ref --extract-gwas-loci loci --print-smr-res --print-combo-ppa-res"
    priors = " --prior-pi-file prior.pi --prior-var-file prior.var"
    run("joint", flags + priors)
    run("marginal", flags + priors + " --opera-smr")
    for name in ("joint", "marginal"):
        rows = table(f"{name}.smr")
        assert len(rows) == len(truth) and {r["probeID"] for r in rows} == set(truth)
        for row in rows:
            snp, ratio = truth[row["probeID"]]
            assert row["topSNP"] == snp and abs(float(row["b_SMR"])-ratio) < 1e-6, row
            assert 0 <= float(row["p_SMR"]) <= 1 and 0 < float(row["se_SMR"]) < 1
            assert 0 <= float(row["p_HEIDI"]) <= 1 and int(row["nsnp_HEIDI"]) == 12, row

        # Two weak loci fail SMR. Four pass marginal HEIDI only, two have shared instruments.
        combos = table(f"{name}_combo.res")
        assert len(combos) == 6 and {r["GWAS_SNP"] for r in combos} == {
            f"rs{k}00" for k in (0, 1, 2, 4, 5, 6)
        }
        for row in combos:
            p0, p1, p2, both = (float(row[f"PPA({c})"]) for c in ("0", "1", "2", "1,2"))
            assert 0 <= p0 <= 1 and 0.9 < both <= min(p1, p2) <= max(p1, p2) <= 1, row
            assert abs(p0+p1+p2-both-1) < 1e-6, row
            for c in ("1", "2"):
                assert 0.01 <= float(row[f"p_HEIDI({c})"]) <= 1
            if row["GWAS_SNP"] in ("rs000", "rs400"):
                assert 0.01 <= float(row["p_HEIDI(1,2)"]) <= 1
            else:
                assert row["p_HEIDI(1,2)"] == "NA", row
        assert len(table(f"{name}_1_expos_assoc.ppa")) == 12
        assert len(table(f"{name}_2_expos_assoc.ppa")) == 2
        prop = table(f"{name}.prop")
        assert [float(r["Overall"]) for r in prop] == [0.75, 6]
        assert [float(r["Exposures(1,2)"]) for r in prop] == [0.25, 2]

    # Repeat the same analysis with split BED files and all BESD layouts.
    for name in ("expr", "meth"):
        # At 12.5% occupancy SMR automatically writes sparse format, even with
        # --make-besd-dense. Encode the same simulated effects as type 5.
        for ext in (".epi", ".esi"):
            (work/(name+"d"+ext)).write_bytes((work/(name+ext)).read_bytes())
        snps = [line.split()[1] for line in (work/(name+".esi")).read_text().splitlines()]
        probes = [line.split()[1] for line in (work/(name+".epi")).read_text().splitlines()]
        effects = {}
        for line in (work/(name+".qfile")).read_text().splitlines()[1:]:
            row = line.split()
            effects[row[6], row[0]] = float(row[11]), float(row[12])
        with (work/(name+"d.besd")).open("wb") as f:
            f.write(struct.pack("<16i", 5, -9, len(snps), len(probes), *([-9]*12)))
            for probe in probes:
                for col in (0, 1):
                    values = [effects.get((probe, snp), (-9, -9))[col] for snp in snps]
                    f.write(struct.pack(f"<{len(snps)}f", *values))
        assert struct.unpack("<i", (work/(name+".besd")).read_bytes()[:4])[0] == 3
    run("split", flags.replace("--bfile ref", "--mbfile refs") + priors)
    for name, datasets in (("dense", "exprd\nmethd"), ("mixed", "expr\nmethd"), ("mixed2", "exprd\nmeth")):
        (work / (name+".list")).write_text(datasets+"\n")
        run(name, flags.replace("exposures", name+".list") + priors)
    for name in ("dense", "mixed", "mixed2", "split"):
        for suffix in (".smr", "_combo.res", "_1_expos_assoc.ppa", "_2_expos_assoc.ppa", ".prop"):
            assert table(name+suffix) == table("joint"+suffix), (name, suffix)
    run("one", flags.replace("exposures", "mixed.list") + priors + " --chr 1")
    for suffix, col in ((".smr", "ProbeChr"), ("_combo.res", "Chr")):
        assert table("one"+suffix) == [r for r in table("joint"+suffix) if r[col] == "1"]

    # SMR with an xQTL outcome and a GWAS outcome. At two loci the two
    # xQTL effect vectors are exact negatives, so HEIDI has statistic zero.
    run("outcomes", "--besd-flist other --beqtl-summary expr --multi-outcome-smr "
        "--gwas-summary gwas.ma --bfile ref --prior-pi 0.1,0.1 --prior-var 0.02,0.02")
    assert len(table("outcomes.smr")) == len(table("outcomes.msmr")) == 8
    for r in table("outcomes.msmr"):
        assert r["Outco_ID"] == r["Expo_ID"].replace("expr", "meth")
        if r["Expo_ID"] in ("expr0", "expr4"):
            assert float(r["b_SMR"]) == -1 and r["p_HEIDI"] == "NA", r
    assert len(table("outcomes.multismr")) == 6
    for r in table("outcomes.multismr"):
        pp = [float(v) for k, v in r.items() if k.startswith("PP")]
        assert len(pp) == 4 and abs(sum(pp)-1) < 1e-5 and 0 <= float(r["p_HEIDI"]) <= 1

    # --summary-ppa accepts test counts separately from the stage 2 combination table.
    (work/"counts.num").write_text("expoNum 1 2\ntestNum 12 6\n")
    run("summary", "--summary-ppa --ppa-file joint_combo.res --num-file counts.num "
                   "--extract-gwas-loci loci --prior-pi-file prior.pi")
    for n in (1, 2):
        result = table(f"joint_{n}_expos_assoc.ppa")
        summary = table(f"summary_{n}_exposures_ppa.summary")
        assert sorted(r["Expo1_ID"] for r in result) == sorted(r["Expo1_ID"] for r in summary)

    plot_args = ("--besd-flist other --gwas-summary gwas.ma --bfile ref --beqtl-summary expr "
                 "--plot --probe expr0 --probe-wind 500 --gene-list genes")
    run("plot", plot_args)
    plot = (work / "plot/plot.expr0.txt").read_text()
    assert "$eprobe 1 expr0" in plot and "$mprobe 1" in plot and "meth0" in plot and "$SNP 24" in plot
    # A change of allele coding leaves all plot data in the same orientation.
    for source, target, cols in (("gwas.ma", "flipped.ma", (1, 2, 3, 4)),
                                 ("expr.qfile", "flipped.qfile", (3, 4, 5, 11))):
        lines = (work / source).read_text().splitlines()
        a, b, freq, beta = cols
        for i, line in enumerate(lines):
            fields = line.split()
            if fields[0] in ("rs000", "rs002"):
                fields[a], fields[b] = fields[b], fields[a]
                fields[freq] = str(1-float(fields[freq]))
                fields[beta] = str(-float(fields[beta]))
                lines[i] = " ".join(fields)
        (work / target).write_text("\n".join(lines)+"\n")
    run("flipped", "--qfile flipped.qfile --make-besd")
    for tag, args in (("rev1", plot_args.replace("gwas.ma", "flipped.ma")),
                      ("rev2", plot_args.replace("summary expr", "summary flipped"))):
        run(tag, args)
        assert (work / f"plot/{tag}.expr0.txt").read_text() == plot, tag
    run("skip", plot_args + " --heidi-skip-thresh 0")
    assert "$eQTL 0" in (work / "plot/skip.expr0.txt").read_text()
    print("PASS: OPERA simulated 256 samples, 192 SNPs, 8 loci, 16 SMR tests, "
          "12 single and 2 joint associations, mixed BESD, multi-outcome, summary and plot.")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="opera-test-", dir=".") as directory:
        main(Path(directory), str(Path(sys.argv[1]).resolve()))

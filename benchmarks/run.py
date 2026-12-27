"""Python >=3.10. Install vcf-filter first. Run python benchmarks/run.py.
Use --wide for a ~1 GB synthetic cohort, --trace for a separate tracemalloc run.
Each case uses a fresh process. No patient data. Output files are temporary.
"""

import argparse
import contextlib
import io
import json
import platform
import subprocess
import sys
import tempfile
import time
import tracemalloc
from pathlib import Path

from vcf_filter import __version__
from vcf_filter.cli import main


def peak_rss() -> float | None:
    if sys.platform == "linux":
        import resource

        return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 2)
    return None


def generate(path: Path, n: int, samples: int, extra: int, mixed: bool = False) -> None:
    with path.open("w", encoding="utf8", newline="") as f:
        f.write("##fileformat=VCFv4.3\n##contig=<ID=1>\n")
        for key, num, kind in [
            ("AF", "A", "Float"),
            ("DP", "1", "Integer"),
            ("GENE", "1", "String"),
            ("IMPACT", "1", "String"),
            ("CLNSIG", "1", "String"),
        ] + [(f"X{i}", "1", "String") for i in range(extra)]:
            f.write(f'##INFO=<ID={key},Number={num},Type={kind},Description="Synthetic">\n')
        if samples:
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            if mixed:
                f.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
        if samples:
            f.write("\tFORMAT" + "".join(f"\tS{i}" for i in range(samples)))
        f.write("\n")
        tail = ";DP=51;GENE=BRCA1;IMPACT=HIGH;CLNSIG=Pathogenic"
        tail += "".join(f";X{i}=abcdefghijklmnop" for i in range(extra))
        if samples:
            if mixed:
                tail += "\tGT:DP" + "\t0/0:25" * (samples - 1) + "\t0/1:30"
            else:
                tail += "\tGT" + "\t0/0" * (samples - 1) + "\t0/1"
        for i in range(1, n + 1):
            qual = 60 if samples or i % 10 == 0 else 10
            f.write(f"1\t{i}\t.\tG\tA\t{qual}\tPASS\tAF=0.0002{tail}\n")


def measure(folder: Path, k: int, samples: int, trace: bool, no_gt: bool, mixed: bool) -> None:
    source = folder / "input.vcf"
    args = [
        str(source),
        "--min-qual",
        "30",
        "--max-af",
        "0.01",
        "--pass-only",
        "--csv",
        str(folder / "output.csv"),
        "--html",
        str(folder / "output.html"),
        "--top-n",
        str(k),
    ]
    if samples and not no_gt:
        args.append("--exclude-hom-ref")
    out = io.StringIO()
    if trace:
        tracemalloc.start()
    t = time.perf_counter()
    with contextlib.redirect_stdout(out):
        result = main(args)
    seconds = time.perf_counter() - t
    peak = round(tracemalloc.get_traced_memory()[1] / 2**20, 3) if trace else None
    if result:
        raise RuntimeError(result)
    print(
        json.dumps(
            {
                "samples": samples,
                "K": k,
                "gt_filter": bool(samples and not no_gt),
                "bytes": source.stat().st_size,
                "summary": out.getvalue().splitlines()[0],
                "seconds": round(seconds, 3),
                "RSS_MiB": peak_rss(),
                "version": __version__,
                "python": platform.python_version(),
                "platform": platform.system(),
                "format": ("GT:DP" if mixed else "GT") if samples else None,
                "trace": trace,
                "traced_MiB": peak,
            }
        ),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wide", action="store_true")
    parser.add_argument("--mixed", action="store_true", help="Use GT:DP for --wide cases")
    parser.add_argument("--trace", action="store_true")
    parser.add_argument("--no-gt", action="store_true", help="Skip GT filtering on wide inputs")
    parser.add_argument("--child", nargs=3, help=argparse.SUPPRESS)
    opt = parser.parse_args()
    if opt.child:
        folder, k, s = opt.child
        measure(Path(folder), int(k), int(s), opt.trace, opt.no_gt, opt.mixed)
    else:
        cases = [(100000, 0, 0, [20]), (100000, 0, 25, [20]), (1000000, 0, 0, [20])]
        if opt.wide:
            cases += [(25000, 10000, 0, [0, 20, 200])]
        with tempfile.TemporaryDirectory() as d:
            for n, samples, extra, ks in cases:
                generate(Path(d) / "input.vcf", n, samples, extra, opt.mixed)
                for limit in ks:
                    subprocess.run(
                        [sys.executable, __file__, "--child", d, str(limit), str(samples)]
                        + (["--trace"] if opt.trace else [])
                        + (["--no-gt"] if opt.no_gt else [])
                        + (["--mixed"] if opt.mixed else []),
                        check=True,
                    )

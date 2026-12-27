"""Regression cases derived from the v0.2.0 audit."""

import csv
import gzip
import operator
import random
import struct
import subprocess
import sys
import zlib
from dataclasses import replace
from pathlib import Path
from typing import Any, cast

import pytest

from vcf_filter.annotation import annotate_variant, classify_variant_type
from vcf_filter.cli import main
from vcf_filter.filters import FilterConfig, evaluate_variant
from vcf_filter.models import VCFParseError
from vcf_filter.parser import iter_variants, parse_variant_line
from vcf_filter.reporting import write_reports
from vcf_filter.scoring import resolve_clnsig_weight, score_variant

META = (
    "##fileformat=VCFv4.3\n##contig=<ID=1>\n"
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
)
HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
ROW = "1\t1\t.\tA\tG\t50\tPASS\tAF=0.2"
VCF = META + HEADER + "\n" + ROW + "\n"


def source(tmp_path: Path, data: str = VCF) -> Path:
    p = tmp_path / "synthetic.vcf"
    p.write_text(data, encoding="utf8")
    return p


@pytest.mark.parametrize("mode", ["csv", "html", "hardlink", "same_outputs"])
def test_preserve_files(tmp_path: Path, mode: str) -> None:
    src = source(tmp_path)
    dst = tmp_path / "report"
    if mode == "hardlink":
        try:
            dst.hardlink_to(src)
        except PermissionError as exc:
            pytest.skip(f"Cannot create hard links: {exc.errno}")
    args = {
        "csv": ["--csv", src],
        "html": ["--html", src],
        "hardlink": ["--csv", dst],
        "same_outputs": ["--csv", dst, "--html", dst],
    }[mode]
    rc = main([str(src), *map(str, args)])
    assert src.read_text() == VCF
    assert rc != 0


def test_late_parse_error_keeps_previous_report(tmp_path: Path) -> None:
    src = source(tmp_path, VCF + "broken\n")
    out = tmp_path / "report.csv"
    out.write_text("old report")
    assert main([str(src), "--csv", str(out)]) != 0
    assert out.read_text() == "old report"


@pytest.mark.parametrize("value", ["nan", "inf", "-1"])
def test_min_qual_rejects_invalid_threshold(tmp_path: Path, value: str) -> None:
    assert main([str(source(tmp_path)), "--min-qual", value]) == 2


@pytest.mark.parametrize("kind", ["truncated", "deflate", "utf8"])
def test_corrupt_input_no_traceback(tmp_path: Path, kind: str) -> None:
    b = gzip.compress(VCF.encode())
    src = source(tmp_path)
    src.write_bytes(
        {"truncated": b[:-5], "deflate": b[:10] + bytes([255]) * 18, "utf8": b"\xff"}[kind]
    )
    proc = subprocess.run(
        [sys.executable, "-m", "vcf_filter.cli", str(src)],
        check=False,
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0 and proc.stderr and "Traceback" not in proc.stderr


@pytest.mark.parametrize(
    "doc",
    [
        HEADER + "\n" + ROW + "\n",
        META + HEADER + "\n" + HEADER + "\n" + ROW + "\n",
        META + HEADER + "\tFORMAT\tS\tS\n" + ROW + "\tGT\t0/1\t0/0\n",
        META + HEADER + "\tFORMAT\tS\n" + ROW + "\n",
        META + HEADER + "\n" + ROW + "\tGT\t0/1\n",
    ],
    ids=[
        "no_version",
        "two_headers",
        "duplicate_sample",
        "missing_sample",
        "extra_sample",
    ],
)
def test_strict_header(tmp_path: Path, doc: str) -> None:
    with pytest.raises(VCFParseError):
        list(iter_variants(source(tmp_path, doc)))


@pytest.mark.parametrize("gt", ["0/2", "x/y", "-1", "0//1"])
def test_malformed_gt_not_alt_evidence(gt: str) -> None:
    with pytest.raises(VCFParseError):
        parse_variant_line(ROW + "\tGT\t" + gt).has_non_ref_genotype()


@pytest.mark.parametrize(
    "gt,expected",
    [
        ("0", False),
        ("1", True),
        ("./.", False),
        ("0|0", False),
        ("./1", True),
        ("0|0|1", True),
    ],
)
def test_valid_gt(gt: str, expected: bool) -> None:
    assert parse_variant_line(ROW + "\tGT\t" + gt).has_non_ref_genotype() is expected


@pytest.mark.parametrize("info", ["AF=0.9;AF=0.0001", "AF=0.2,0.0001", "AF=", "AF", "AF=0.2,"])
def test_bad_standard_af_is_not_a_missing_measurement(info: str) -> None:
    with pytest.raises(VCFParseError):
        parse_variant_line(ROW.replace("AF=0.2", info)).get_min_af()


@pytest.mark.parametrize("ref,alt", [("G", "G."), ("A", ".A")])
def test_single_breakends(ref: str, alt: str) -> None:
    assert classify_variant_type(ref, (alt,)) == "BND"


def test_no_chimeric_gene_impact() -> None:
    v = parse_variant_line(
        ROW + ";GENE=BRCA1;ANN=G|synonymous_variant|LOW|BRCA1,G|stop_gained|HIGH|OTHER"
    )
    a = annotate_variant(v)
    assert (a.gene, a.impact) == ("BRCA1", "LOW")


def test_csv_af_roundtrip(tmp_path: Path) -> None:
    v = parse_variant_line(ROW.replace("0.2", "0.009999999"))
    target = tmp_path / "result.csv"
    write_reports([score_variant(annotate_variant(v))], csv_path=target)
    with target.open(newline="") as f:
        row = next(csv.DictReader(f))
    assert float(row["min_af"]) == v.min_af


def test_drop_missing_af_standalone(tmp_path: Path) -> None:
    p = source(tmp_path, VCF.replace("AF=0.2", "."))
    target = tmp_path / "result.csv"
    rc = main([str(p), "--drop-missing-af", "--csv", str(target)])
    assert rc == 0 and len(target.read_text().splitlines()) == 1


@pytest.mark.parametrize(
    "reason,change",
    [
        ("chrom", {"chrom": "2"}),
        ("pass", {"filter_status": ("LowQual",)}),
        ("qual", {"qual": 29}),
        ("genotype", {"format_str": "GT", "raw_samples": "0/0"}),
    ],
)
def test_early_rejection_preserves_lazy_info(reason: str, change: dict[str, Any]) -> None:
    v = replace(parse_variant_line(ROW.replace("0.2", "bad")), **change)
    cfg = FilterConfig(
        min_qual=30,
        max_af=0.01,
        pass_only=True,
        exclude_hom_ref=True,
        chroms=frozenset({"1"}),
    )
    assert evaluate_variant(v, cfg) == reason
    assert v._info_cache is None


def test_heap_matches_stable_sort() -> None:
    rng = random.Random(20261224)
    template = score_variant(annotate_variant(parse_variant_line(ROW)))
    for n in range(100):
        items = [
            replace(template, score=rng.randrange(6), reasons=(str(index),)) for index in range(n)
        ]
        expected = sorted(items, key=lambda x: x.score, reverse=True)
        for k in (0, 1, 2, 7, 20, 100):
            actual = write_reports(iter(items), top_n=k).top_variants
            assert [(r.score, r.reasons) for r in actual] == [
                (e.score, e.reasons[0]) for e in expected[:k]
            ]


def bgzf_block(data: bytes) -> bytes:
    compressor = zlib.compressobj(wbits=-15)
    zipped = compressor.compress(data) + compressor.flush()
    return (
        bytes.fromhex("1f8b08040000000000ff060042430200")
        + struct.pack("<H", len(zipped) + 25)
        + zipped
        + struct.pack("<II", zlib.crc32(data), len(data))
    )


def test_bgzf_split_record_no_extension(tmp_path: Path) -> None:
    b = VCF.encode()
    p = tmp_path / "no_suffix"
    p.write_bytes(bgzf_block(b[:-6]) + bgzf_block(b[-6:]) + bgzf_block(b""))
    assert list(iter_variants(p)) == [parse_variant_line(ROW)]


def test_quality_does_not_change_score() -> None:
    a = parse_variant_line(ROW + ";GENE=BRCA1;IMPACT=HIGH")
    assert {
        score_variant(annotate_variant(replace(a, qual=q))).score for q in (0.0, 99.0, None)
    } == {35.0}


def test_compound_does_not_gain_weight_from_unscored_tag() -> None:
    assert resolve_clnsig_weight("pathogenic/likely_pathogenic|drug_response") == 40.0


def test_no_mixing_rare_uncalled_alt_with_common_called_alt() -> None:
    row = (
        "1\t1\t.\tA\tG,T\t50\tPASS\tAF=0.7,0.0001;"
        "ANN=G|stop_gained|HIGH|BRCA1,T|synonymous_variant|LOW|OTHER\tGT\t0/1"
    )
    v = parse_variant_line(row)
    assert evaluate_variant(v, FilterConfig(max_af=0.01, exclude_hom_ref=True)) == "af"


def test_cached_info_is_readonly() -> None:
    v = parse_variant_line(ROW)
    with pytest.raises(TypeError):
        operator.setitem(cast(Any, v.info), "AF", "0.0001")


def test_absent_key_is_not_an_observed_frequency(tmp_path: Path) -> None:
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "vcf_filter.cli",
            str(source(tmp_path)),
            "--max-af",
            "0.01",
            "--af-field",
            "AF_typo",
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 2 and "AF_typo" in proc.stderr


@pytest.mark.parametrize("value", ["nan", "inf", "-0.1", "1.1"])
def test_custom_frequency_bounds(value: str) -> None:
    with pytest.raises(VCFParseError):
        parse_variant_line(ROW + ";P=" + value).get_min_af("P")


def test_no_read_ahead_on_first_record(tmp_path: Path) -> None:
    it = iter_variants(source(tmp_path, VCF + "bad\n"))
    assert next(it).pos == 1
    with pytest.raises(VCFParseError):
        next(it)


@pytest.mark.parametrize(
    "entry",
    [
        "##fileformat=VCFv4.2",
        "##INFO=bad",
        '##INFO=<ID=X,Number=1,Type=Flag,Description="x">',
        '##INFO=<ID=X,ID=X,Number=1,Type=String,Description="x">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="again">',
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="no schema">',
        '##FORMAT=<ID=GT,Number=A,Type=String,Description="x">',
    ],
)
def test_invalid_declaration(tmp_path: Path, entry: str) -> None:
    with pytest.raises(VCFParseError):
        list(iter_variants(source(tmp_path, META + entry + "\n" + HEADER + "\n")))


@pytest.mark.parametrize(
    "line",
    [
        ROW.replace("\t1\t", "\t1_000\t"),
        ROW.replace("\t.\t", "\t\t"),
        ROW.replace("\tG\t", "\t?,A\t"),
        ROW.replace("\tG\t", "\tT,T\t"),
        ROW + "\tDP:GT\t22:0/1",
        ROW + "\tGT:GT\t0/1:0/1",
    ],
)
def test_invalid_fields(line: str) -> None:
    with pytest.raises(VCFParseError):
        parse_variant_line(line)


def test_strict_validates_rejected_records(tmp_path: Path) -> None:
    src = source(tmp_path, VCF.replace("AF=0.2", "AF=0.2;AF=0.3"))
    args = [str(src), "--chroms", "2"]
    assert main(args) == 0
    assert main([str(src), "--strict", "--chroms", "2"]) == 2
    assert main([str(src), "--top-n", "-1"]) == 2
    with pytest.raises(ValueError):
        write_reports([], top_n=-1)
    with pytest.raises(ValueError):
        FilterConfig(af_field="  ")


def test_raw_and_decoded_escapes() -> None:
    v = parse_variant_line(ROW + ";GENE=G%3BA%3DB%252C;DB")
    assert v.gene == "G;A=B%2C" and v.info["GENE"] == "G%3BA%3DB%252C"
    assert evaluate_variant(v, FilterConfig()) is None


def test_checked_bgzf_eof(tmp_path: Path) -> None:
    p = tmp_path / "file.bgz"
    p.write_bytes(bgzf_block(VCF.encode()))
    with pytest.raises(VCFParseError, match="BGZF EOF"):
        list(iter_variants(p))
    with pytest.raises(VCFParseError, match="BGZF EOF"):
        list(iter_variants(p, strict=True))
    p.write_bytes(bgzf_block(VCF.encode()) + bgzf_block(b""))
    assert len(list(iter_variants(p, strict=True))) == 1


@pytest.mark.parametrize("part", ["AF", "AF=0.2,0.1", "AF=invalid", "AF=.", "AF=.,.", "AF=0.5"])
def test_validate_all_af(tmp_path: Path, part: str) -> None:
    p = source(tmp_path, VCF.replace("AF=0.2", part))
    if part in ("AF=.", "AF=0.5"):
        assert len(list(iter_variants(p, strict=True, af_field="other"))) == 1
    else:
        with pytest.raises(VCFParseError):
            list(iter_variants(p, strict=True))


def test_strict_format_cardinality(tmp_path: Path) -> None:
    head = (
        META
        + '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="ref,alt">\n'
        + HEADER
        + "\tFORMAT\tS\n"
    )
    for data in ("0/1:1", "0/1:1,2:3", "0/1:a,b", "0/2:1,2"):
        with pytest.raises(VCFParseError):
            list(
                iter_variants(source(tmp_path, head + ROW + "\tGT:AD\t" + data + "\n"), strict=True)
            )
    ok = source(tmp_path, head + ROW + "\tGT:AD\t0/1:1,2\n")
    assert len(list(iter_variants(ok, strict=True))) == 1


def test_incompatible_af_and_pre_header_data(tmp_path: Path) -> None:
    with pytest.raises(VCFParseError):
        list(iter_variants(source(tmp_path, ROW + "\n")))
    p = source(
        tmp_path, VCF.replace("ID=AF,Number=A", "ID=F,Number=R").replace("AF=0.2", "F=0.8,0.2")
    )
    with pytest.raises(VCFParseError):
        next(iter_variants(p)).get_af_values("F")


def test_symlink_and_panel_alias(tmp_path: Path) -> None:
    src = source(tmp_path)
    alias = tmp_path / "copy"
    try:
        alias.symlink_to(src)
    except OSError as exc:
        if getattr(exc, "winerror", None) not in (5, 1314):
            raise
        pytest.skip("No permission to create symlink")
    assert main([str(src), "--html", str(alias)]) == 2
    assert alias.is_symlink() and src.read_text() == VCF


def test_panel_alias(tmp_path: Path) -> None:
    src = source(tmp_path)
    genes = tmp_path / "panel"
    genes.write_text("# test\nabc\n")
    assert main([str(src), "--csv", str(genes), "--gene-panel", str(genes)]) == 2
    assert genes.read_text() == "# test\nabc\n"
    genes.write_text("")
    assert main([str(src), "--gene-panel", str(genes)]) == 2


def test_safe_csv_and_custom_panel(tmp_path: Path) -> None:
    src = source(tmp_path, VCF.replace("\t.\tA", "\t=1+1\tA").replace("AF=0.2", "AF=0.2;GENE=ABC"))
    panel = tmp_path / "genes"
    panel.write_text("abc\n")
    target = tmp_path / "out.csv"
    args = [str(src), "--csv", str(target), "--gene-panel", str(panel)]
    for flags, expected in [([], "=1+1"), (["--safe-csv"], "'=1+1")]:
        assert main(args + flags) == 0
        with target.open(newline="") as f:
            row = next(csv.DictReader(f))
        assert row["id"] == expected and row["score"] == "10.00"


def test_html_only_warnings(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    p = source(tmp_path, VCF.replace("AF=0.2", "AF=0.2;ANN=T|x|HIGH|ABC"))
    out = tmp_path / "a.html"
    assert main([str(p), "--html", str(out), "--exclude-hom-ref"]) == 0
    err = capsys.readouterr().err
    assert "GT unavailable" in err and "unresolved" in err
    assert "Run configuration" in out.read_text()
    assert main([str(p), "--gene-panel", str(tmp_path / "absent")]) == 1


def test_failure_preserves_both_reports(tmp_path: Path) -> None:
    p = source(tmp_path)
    p.write_bytes(gzip.compress(VCF.encode())[:-4])
    csv_path, html_path = tmp_path / "out.csv", tmp_path / "out.html"
    for dest in (csv_path, html_path):
        dest.write_text("previous")
    assert main([str(p), "--csv", str(csv_path), "--html", str(html_path)]) == 2
    assert all(dest.read_text() == "previous" for dest in (csv_path, html_path))
    assert set(tmp_path.iterdir()) == {p, csv_path, html_path}


@pytest.mark.parametrize("existing", [True, False])
def test_second_publish_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, existing: bool
) -> None:
    import os

    src = source(tmp_path)
    csv_path = tmp_path / "out.csv"
    html_path = tmp_path / "out.html"
    html_path.write_text("old html")
    if existing:
        csv_path.write_text("old csv")
    original = set(tmp_path.iterdir())
    calls: list[Path] = []
    replace_file = os.replace

    def fail_html(a: str | Path, b: Path) -> None:
        calls.append(b)
        if b == html_path:
            raise OSError("simulated second rename failure")
        replace_file(a, b)

    monkeypatch.setattr(os, "replace", fail_html)
    assert main([str(src), "--csv", str(csv_path), "--html", str(html_path)]) == 1
    assert calls == [csv_path, html_path] + ([csv_path] if existing else [])
    assert set(tmp_path.iterdir()) == original
    if existing:
        assert csv_path.read_text() == "old csv"
    assert html_path.read_text() == "old html"


def test_placeholder_gt_skips_info() -> None:
    v = parse_variant_line("1\t10\t.\tA\tG,<NON_REF>\t50\tPASS\tAF=bad\tGT\t0/2")
    assert evaluate_variant(v, FilterConfig(exclude_hom_ref=True)) == "genotype"
    assert v._info_cache is None


def test_invalid_bgzf_boundary(tmp_path: Path) -> None:
    data = bgzf_block(VCF.encode())
    p = tmp_path / "malformed.bgz"
    for size in (1, len(data), len(data) + 40):
        p.write_bytes(data[:16] + struct.pack("<H", size) + data[18:] + bgzf_block(b""))
        with pytest.raises(VCFParseError, match="BGZF"):
            list(iter_variants(p, strict=True))

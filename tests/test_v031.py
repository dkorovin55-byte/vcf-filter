"""Reproductions for the 0.3.1 review. No network or external annotations."""

import csv
import os
import stat
import weakref
from collections.abc import Iterator
from pathlib import Path
from typing import Any, cast

import pytest

from vcf_filter import cli, reporting
from vcf_filter.annotation import DEFAULT_ACTIONABLE_GENES, annotate_variants
from vcf_filter.filters import FilterConfig
from vcf_filter.models import FieldSpec, Variant, VCFHeader, VCFParseError
from vcf_filter.parser import iter_variants, parse_variant_line
from vcf_filter.reporting import write_reports
from vcf_filter.scoring import ScoredVariant, score_variants

HEAD = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
ROW = "1\t10\t.\tA\tG\t60\tPASS\tAF=.0001"


def scores(ref: str, alts: str, csq: str, numbered: bool = True) -> list[ScoredVariant]:
    cols = ("Allele", "IMPACT", "SYMBOL") + (("ALLELE_NUM",) if numbered else ())
    h = VCFHeader(schema={"CSQ": FieldSpec(".", "String", cols)})
    v = parse_variant_line(f"1\t10\t.\t{ref}\t{alts}\t60\tPASS\tCSQ={csq}", header=h)
    return list(score_variants(annotate_variants([v])))


@pytest.mark.parametrize(
    "ref,alt,token",
    [
        ("ATC", "AGTC", "GTC"),
        ("CT", "CTT", "TT"),
        ("CA", "CAA", "AA"),
        ("AT", "ATG", "TG"),
        ("CT", "CTT", "T"),
    ],
)
def test_vep_anchor_and_minimal(ref: str, alt: str, token: str) -> None:
    for numbered in [True, False]:
        hit = scores(ref, alt, f"{token}|HIGH|BRCA1" + ("|1" if numbered else ""), numbered)[0]
        assert hit.score == 35 and not hit.annotated.unresolved


def test_vep_repeat() -> None:
    hits = scores("CTT", "C,CT", "-|HIGH|BRCA2|1,T|HIGH|BRCA2|2")
    assert [(x.annotated.gene, x.score) for x in hits] == [("BRCA2", 35), ("BRCA2", 35)]
    assert scores("A", "T", "G|HIGH|OTHER|1,T|LOW|BRCA1|2")[0].score == 15


@pytest.mark.parametrize(
    "ref,alt,csq,numbered",
    [
        ("A", "AG", "G|HIGH|BRCA1,AG|LOW|OTHER", False),
        ("CA", "CAT", "AT|MODIFIER|G1,T|HIGH|G1", False),
        ("CA", "CT", "AT|MODIFIER|G1,T|HIGH|G1", False),
        ("A", "G", "G|HIGH", True),
        ("A", "G", "G|HIGH|A|1,G|LOW|B|", True),
        ("A", "G", "G|HIGH|A|1,T|LOW|B|1", True),
    ],
)
def test_fail_closed(ref: str, alt: str, csq: str, numbered: bool) -> None:
    hit = scores(ref, alt, csq, numbered)[0]
    assert hit.annotated.unresolved and not hit.annotated.impact and hit.score == 0


@pytest.mark.parametrize(
    "term,score",
    [
        ("Pathogenic%2CLikely_pathogenic", 40),
        ("Pathogenic, Benign", 10),
        ("Benign | Pathogenic", 10),
        ("Pathogenic,_low_penetrance", 0),
        ("Pathogenic%2C low penetrance", 0),
        ("drug_response", 0),
    ],
)
def test_clnsig(term: str, score: int) -> None:
    v = parse_variant_line(ROW.replace("AF=.0001", "CLNSIG=" + term))
    assert next(score_variants(annotate_variants([v]))).score == score


def test_allele_scope() -> None:
    h = VCFHeader(schema={"IMPACT": FieldSpec("A", "String")})
    v = parse_variant_line("1\t10\t.\tA\tG,T\t60\tPASS\tGENE=BRCA1;IMPACT=HIGH,LOW", header=h)
    assert all(x.gene is None and x.unresolved for x in annotate_variants([v]))
    mixed = parse_variant_line(
        ROW
        + ";GENEINFO=BRCA1:672|NBR2:10230;CLNSIG=Pathogenic;ANN=G|x|MODIFIER|BRCA1|,G|y|MODERATE|NBR2|"
    )
    hit = next(annotate_variants([mixed]))
    assert hit.unresolved and hit.clnsig is None and hit.gene == "NBR2"
    gvcf = parse_variant_line(ROW.replace("\tG\t", "\tG,<NON_REF>\t") + ",.;GENE=MSH6;IMPACT=HIGH")
    assert next(annotate_variants([gvcf])).gene == "MSH6"
    assert len(DEFAULT_ACTIONABLE_GENES) == 18 and "MSH6" in DEFAULT_ACTIONABLE_GENES


@pytest.mark.parametrize(
    "row",
    [ROW.replace("PASS", x) for x in ("0", "PASS;X", "x;;y", "X;X", "x y")]
    + [
        ROW.replace("\tG\t", "\tA\t"),
        ROW.replace("\tG\t", "\tG,g\t"),
        ROW.replace("\t.\t", "\tX;X\t"),
        ROW + ";TAG=x=y",
        ROW.replace(".0001", "-1e-999"),
    ],
)
def test_bad_row(row: str) -> None:
    with pytest.raises(VCFParseError):
        parse_variant_line(row).get_af_values()


@pytest.mark.parametrize(
    "typ,token",
    [("Float", "1e500"), ("Float", "1e50"), ("Integer", "2147483648"), ("Integer", "-2147483648")],
)
def test_numeric_profile(tmp_path: Path, typ: str, token: str) -> None:
    p = tmp_path / "n.vcf"
    p.write_bytes(
        (
            HEAD.replace("#CHROM", f'##INFO=<ID=X,Type={typ},Number=1,Description="n">\n#CHROM')
            + ROW
            + ";X="
            + token
            + "\n"
        ).encode()
    )
    with pytest.raises(VCFParseError):
        list(iter_variants(p, strict=True))


@pytest.mark.parametrize(
    "data",
    [
        HEAD + ROW,
        "\ufeff" + HEAD + ROW + "\n",
        HEAD.replace("#CHROM", '##INFO=<ID=T,Number=1,Type=String,Description="alt",>\n#CHROM'),
        HEAD.replace("#CHROM", "##INFO=<ID=T,Number=1,Type=String,Description=alt>\n#CHROM"),
    ],
)
def test_bad_document(tmp_path: Path, data: str) -> None:
    src = tmp_path / "test.vcf"
    src.write_bytes(data.encode())
    assert cli.main([str(src), "--strict"]) == 2


def test_config() -> None:
    with pytest.raises(TypeError):
        FilterConfig(chroms=cast(Any, "chr1"))


def test_rollback_typo_and_api(tmp_path: Path) -> None:
    p = tmp_path / "input.vcf"
    out = tmp_path / "out"
    out.write_text("old")
    for extra in ["", ";gnomad_af=."]:
        p.write_text(HEAD + ROW + ";gnomAD_AF=0.9" + extra + "\n")
        assert (
            cli.main([str(p), "--csv", str(out), "--af-field", "gnomad_af", "--max-af", "0.01"])
            == 2
        )
        assert out.read_text() == "old"
    original = p.read_bytes()
    with pytest.raises(ValueError, match="protected_paths"):
        write_reports(score_variants(annotate_variants(iter_variants(p))), p)
    assert p.read_bytes() == original


@pytest.mark.parametrize("prefix", ["%3D", "+", "-", "@", "%09", "%0D", "%0A"])
def test_csv_numeric(tmp_path: Path, prefix: str) -> None:
    v = parse_variant_line(
        ROW.replace("60", "-0.0").replace(".0001", "-0.0") + ";CLNREVSTAT=" + prefix + "TEXT"
    )
    out = tmp_path / "csv"
    write_reports(score_variants(annotate_variants([v])), out, safe_csv=True)
    with out.open(newline="", encoding="utf8") as f:
        row = next(csv.DictReader(f))
    assert row["clnrevstat"].startswith("'") and float(row["min_af"]) == float(row["qual"]) == 0


@pytest.mark.parametrize("exists", [False, True])
def test_interrupt(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, exists: bool) -> None:
    src = tmp_path / "in.vcf"
    src.write_text(HEAD + ROW + "\n")
    csvpath, html = tmp_path / "csv", tmp_path / "html"
    if exists:
        csvpath.write_text("old")
    html.write_text("old")
    original = set(tmp_path.iterdir())
    replace = os.replace

    def stop(a: Path, b: Path) -> None:
        if b == html:
            raise KeyboardInterrupt
        replace(a, b)

    monkeypatch.setattr(os, "replace", stop)
    assert cli.main([str(src), "--csv", str(csvpath), "--html", str(html)]) == 130
    assert set(tmp_path.iterdir()) == original and html.read_text() == "old"
    if exists:
        assert csvpath.read_text() == "old"


def test_no_materialization(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    writer = reporting._variant_to_csv_row
    calls = []

    class Trackable(Variant):
        pass

    refs: list[weakref.ReferenceType[Variant]] = []

    def observe(item: ScoredVariant, safe: bool) -> tuple[str, ...]:
        calls.append(item.score)
        return writer(item, safe)

    monkeypatch.setattr(reporting, "_variant_to_csv_row", observe)

    def feed() -> Iterator[Variant]:
        for i in range(75):
            assert len(calls) == i
            v = Trackable("1", i + 1, None, "A", ("G",), 60, ("PASS",), raw_samples="0/0\t" * 500)
            refs.append(weakref.ref(v))
            yield v

    summary = write_reports(score_variants(annotate_variants(feed())), tmp_path / "report", top_n=3)
    assert len(summary.top_variants) == 3 and not any(ref() for ref in refs)


@pytest.mark.skipif(os.name != "posix", reason="POSIX file modes")
def test_preserve_permissions(tmp_path: Path) -> None:
    p = tmp_path / "out"
    p.write_text("old")
    p.chmod(0o664)
    write_reports([], p, protected_paths=[])
    assert stat.S_IMODE(p.stat().st_mode) == 0o664

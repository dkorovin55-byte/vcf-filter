import gzip
from pathlib import Path

import pytest

from vcf_filter.cli import main

SAMPLE_VCF = Path(__file__).parent / "fixtures" / "sample.vcf"


def test_cli_full_pipeline(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    csv_out = tmp_path / "out.csv"
    html_out = tmp_path / "out.html"

    exit_code = main(
        [
            str(SAMPLE_VCF),
            "--min-qual",
            "30",
            "--max-af",
            "0.01",
            "--pass-only",
            "--top-n",
            "5",
            "--csv",
            str(csv_out),
            "--html",
            str(html_out),
        ]
    )

    assert exit_code == 0
    assert csv_out.is_file()
    assert html_out.is_file()

    captured = capsys.readouterr()
    assert "9 scanned, 4 passed, 5 filtered" in captured.out
    assert "Top variant: BRCA1" in captured.out


def test_cli_gzip_custom_af_field_and_exclude_hom_ref(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    vcf_gz = tmp_path / "cohort.vcf.gz"
    csv_out = tmp_path / "cohort.csv"
    content = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr17\t43094464\t.\tG\tA\t99\tPASS\tAF=0.5;gnomAD_AF=0.0001;GENE=BRCA1;IMPACT=HIGH;CLNSIG=Pathogenic\tGT\t0/0\n"
        "chr17\t7675088\t.\tC\tT\t95\tPASS\tAF=0.5;gnomAD_AF=0.0002;GENE=TP53;IMPACT=HIGH;CLNSIG=Likely_pathogenic\tGT\t0/1\n"
    )
    with gzip.open(vcf_gz, "wt", encoding="utf-8") as handle:
        handle.write(content)

    exit_code = main(
        [
            str(vcf_gz),
            "--max-af",
            "0.01",
            "--af-field",
            "gnomAD_AF",
            "--exclude-hom-ref",
            "--csv",
            str(csv_out),
        ]
    )

    assert exit_code == 0
    out = capsys.readouterr().out
    assert "2 scanned, 1 passed, 1 filtered" in out
    assert "Top variant: TP53" in out
    assert "0.0002" in csv_out.read_text(encoding="utf-8")


def test_cli_missing_file(capsys: pytest.CaptureFixture[str]) -> None:
    exit_code = main(["nonexistent_file.vcf"])
    assert exit_code == 1
    assert "input file not found" in capsys.readouterr().err


def test_cli_invalid_max_af(capsys: pytest.CaptureFixture[str]) -> None:
    exit_code = main([str(SAMPLE_VCF), "--max-af", "1.5"])
    assert exit_code == 2
    assert "--max-af must be between 0.0 and 1.0" in capsys.readouterr().err


def test_cli_malformed_vcf(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    bad_vcf = tmp_path / "bad.vcf"
    bad_vcf.write_text(
        "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\tbad_pos\t.\tA\tG\t50\tPASS\t.\n"
    )

    exit_code = main([str(bad_vcf)])
    assert exit_code == 2
    assert "invalid POS" in capsys.readouterr().err


def test_cli_binary_non_utf8_file(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    binary_file = tmp_path / "corrupt.vcf"
    binary_file.write_bytes(b"\x80\x81\x82\xff\xfe\xfd")

    exit_code = main([str(binary_file)])
    assert exit_code == 2
    assert "Encoding error" in capsys.readouterr().err

from pathlib import Path

from vcf_filter.cli import main

SAMPLE_VCF = Path(__file__).parent / "fixtures" / "sample.vcf"


def test_cli_full_pipeline(tmp_path: Path, capsys):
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


def test_cli_missing_file(capsys):
    exit_code = main(["nonexistent_file.vcf"])
    assert exit_code == 1
    assert "input file not found" in capsys.readouterr().err


def test_cli_invalid_max_af(capsys):
    exit_code = main([str(SAMPLE_VCF), "--max-af", "1.5"])
    assert exit_code == 2
    assert "--max-af must be between 0.0 and 1.0" in capsys.readouterr().err


def test_cli_malformed_vcf(tmp_path: Path, capsys):
    bad_vcf = tmp_path / "bad.vcf"
    bad_vcf.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\tbad_pos\t.\tA\tG\t50\tPASS\t.\n")

    exit_code = main([str(bad_vcf)])
    assert exit_code == 2
    assert "VCF format error" in capsys.readouterr().err
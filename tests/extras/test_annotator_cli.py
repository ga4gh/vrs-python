"""Test the `vrs-annotate` command-line interface"""

from pathlib import Path

import pysam
import pytest

from ga4gh.vrs.extras.annotator.cli import _cli

SEQREPO_URI = f"seqrepo+file://{Path('tests/data/seqrepo/latest').absolute()}"


@pytest.fixture
def input_vcf(tmp_path: Path):
    """Provide a VCF with a header and no records, so that no sequences are needed"""
    path = tmp_path / "input.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr19,length=58617616>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    return path


def test_vcf_written_to_stdout_is_valid(
    input_vcf: Path, tmp_path: Path, capfd: pytest.CaptureFixture
):
    """Status messages must not end up in a VCF that is written to stdout"""
    _cli.main(
        ["vcf", str(input_vcf), "--vcf-out", "-", "--dataproxy-uri", SEQREPO_URI],
        standalone_mode=False,
    )
    captured = capfd.readouterr()
    assert captured.out.splitlines()[-1].startswith("#CHROM")
    assert "VCF Annotator finished" in captured.err

    output_vcf = tmp_path / "output.vcf"
    output_vcf.write_text(captured.out)
    with pysam.VariantFile(str(output_vcf)) as vcf:
        assert list(vcf) == []


def test_silent(input_vcf: Path, capfd: pytest.CaptureFixture):
    """The `--silent` option turns off the status messages"""
    _cli.main(
        [
            "vcf",
            str(input_vcf),
            "--vcf-out",
            "-",
            "--dataproxy-uri",
            SEQREPO_URI,
            "--silent",
        ],
        standalone_mode=False,
    )
    assert "VCF Annotator" not in capfd.readouterr().err

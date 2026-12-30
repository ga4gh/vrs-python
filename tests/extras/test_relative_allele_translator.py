"""Exercise intronic HGVS import with the hgvs mapper and offline reference data."""

import json
from pathlib import Path
from unittest.mock import Mock

import pytest
from bioutils.assemblies import make_ac_name_map

from ga4gh.vrs import models
from ga4gh.vrs.dataproxy import DataProxyValidationError, _DataProxy
from ga4gh.vrs.extras.translator import AlleleTranslator, RelativeAlleleTranslator

CBL = "NM_005188.4(CBL):c.1096-1G>C"
SORBS1 = "NM_001034954.3:c.2865+1G>T"

# SeqRepo 2024-12-20. Keep the reference bases independent of the HGVS edits.
REFERENCES = {
    "NM_005188.4": ("SQ.sGOtbqhneKsAZHmQ47sgcLmcYPcVTRbd", 11168),
    "NM_001385641.1": ("SQ.cXRaN1IhgR6Mg9U-qafH2Be6IuQgB6Ox", 3465),
    "NM_001034954.3": ("SQ.SDt4gIJa8ChOmuI3te-3gpbJExmt1dHX", 7348),
    "NR_001564.2": ("SQ.8tF0wMS9dLST9dGtjxqDGkFDlR_wCJEW", 19296),
    "NC_000001.11": ("SQ.Ya6Rs7DHhDeg7YaOSg1EoNi3U_nQ9SvO", 248956422),
    "NC_000010.11": ("SQ.ss8r_wB0-b9r44TQTMmVTI92884QvBiB", 133797422),
    "NC_000011.10": ("SQ.2NkFm8HK88MqeNkCgj78KidCAXgnsfV1", 135086622),
    "NC_000011.9": ("SQ.XXi2_O1ly-CCOi3HP5TypAw7LtC6niFG", 135006516),
    "NC_000023.11": ("SQ.w0WZEvgJF0zf_P4yyTzjjv9oW1z61HHP", 156040895),
}
BASES = {
    ("NC_000011.10", 119278164): "G",
    ("NC_000011.9", 119148874): "G",
    ("NC_000001.11", 926025): "G",
    ("NC_000010.11", 95339131): "C",
    ("NC_000010.11", 95387120): "T",
    ("NC_000023.11", 73841380): "C",
}


class _SpliceProxy(_DataProxy):
    """Serve the SeqRepo slices used by validation and normalization."""

    def get_metadata(self, identifier: str) -> dict:
        """Resolve RefSeq and refget aliases."""
        for ac, (refget, length) in REFERENCES.items():
            aliases = [f"refseq:{ac}", f"ga4gh:{refget}"]
            if identifier in aliases:
                return {"aliases": aliases, "length": length}
        raise KeyError(identifier)

    def get_sequence(
        self, identifier: str, start: int | None = None, end: int | None = None
    ) -> str:
        """Return a single genomic reference base."""
        assert start is not None
        assert end == start + 1

        # Normalization looks up the same base by refget accession.
        if identifier.startswith("ga4gh:"):
            identifier = self.get_metadata(identifier)["aliases"][0]

        return BASES[identifier.removeprefix("refseq:"), start]


@pytest.fixture(autouse=True)
def uta(monkeypatch: pytest.MonkeyPatch) -> Mock:
    """Replay Splign exon rows from record_splice_alignments.py in UTA order."""
    # Load fresh rows for each test so simulated alignment errors stay local.
    alignments = json.loads(
        (Path(__file__).parent / "data/splice_alignments.json").read_text()
    )

    def options(tx: str) -> list[dict[str, str]]:
        """Return the recorded chromosome options for a transcript."""
        return [{"alt_ac": ac, "alt_aln_method": "splign"} for ac in alignments[tx]]

    def info(tx: str, ac: str, method: str) -> dict:
        """Supply the CDS bounds for the selected alignment."""
        assert method == "splign"
        return alignments[tx][ac]

    def exons(tx: str, ac: str, method: str) -> list[dict]:
        """Supply the exon rows to both the translator and hgvs."""
        return info(tx, ac, method)["exons"]

    connection = Mock()
    connection.get_assembly_map.side_effect = make_ac_name_map
    connection.get_tx_mapping_options.side_effect = options
    connection.get_tx_info.side_effect = info
    connection.get_tx_exons.side_effect = exons

    monkeypatch.setattr("hgvs.dataproviders.uta.connect", Mock(return_value=connection))
    return connection


@pytest.fixture
def translator() -> RelativeAlleleTranslator:
    """Use the offline UTA and SeqRepo data with default translator settings."""
    return RelativeAlleleTranslator(_SpliceProxy())


@pytest.mark.parametrize(
    ("expr", "genome", "start", "anchor", "side", "offsets", "base_alt", "mapped_alt"),
    [
        pytest.param(
            CBL,
            "NC_000011.10",
            119278164,
            1174,
            "right",
            (-1, 0),
            "C",
            "C",
            id="forward-acceptor",
        ),
        # ga4gh/vrs#738 documents the SAMD11 chromosome and SORBS1 offset errors.
        pytest.param(
            "NM_001385641.1:c.609+13G>A",
            "NC_000001.11",
            926025,
            1118,
            "left",
            (12, 13),
            "A",
            "A",
            id="forward-donor",
        ),
        pytest.param(
            SORBS1,
            "NC_000010.11",
            95339131,
            3048,
            "left",
            (0, 1),
            "A",
            "T",
            id="reverse-donor",
        ),
        pytest.param(
            "NM_001034954.3:c.1361-2836A>G",
            "NC_000010.11",
            95387120,
            1543,
            "right",
            (-2836, -2835),
            "C",
            "G",
            id="reverse-acceptor",
        ),
        pytest.param(
            "NR_001564.2:n.11372+1G>A",
            "NC_000023.11",
            73841380,
            11372,
            "left",
            (0, 1),
            "T",
            "A",
            id="noncoding",
        ),
    ],
)
def test_splice_substitution(
    translator: RelativeAlleleTranslator,
    expr: str,
    genome: str,
    start: int,
    anchor: int,
    side: str,
    offsets: tuple[int, int],
    base_alt: str,
    mapped_alt: str,
) -> None:
    """Resolve each VRS splice example and a noncoding transcript through format detection."""
    relative_allele = translator.to_vrs(expr)

    assert isinstance(relative_allele, models.RelativeAllele)
    relative_location = relative_allele.relativeLocation
    assert isinstance(relative_location, models.RelativeSequenceLocation)

    base_location = relative_location.baseSequenceLocation
    assert isinstance(base_location, models.SequenceLocation)
    assert base_location.sequenceReference == models.SequenceReference(
        refgetAccession=REFERENCES[genome][0]
    )
    assert (base_location.start, base_location.end) == (start, start + 1)

    mapped_location = relative_location.mappedSequenceLocation
    assert isinstance(mapped_location, models.SequenceOffsetLocation)
    tx = expr.split(":")[0].split("(")[0]
    assert mapped_location.sequenceReference == models.SequenceReference(
        refgetAccession=REFERENCES[tx][0]
    )
    assert (mapped_location.anchor, mapped_location.anchorOrientation) == (anchor, side)
    assert (mapped_location.offsetStart, mapped_location.offsetEnd) == offsets

    assert relative_allele.baseState == models.LiteralSequenceExpression(
        sequence=models.sequenceString(base_alt)
    )
    assert relative_allele.mappedState == models.LiteralSequenceExpression(
        sequence=models.sequenceString(mapped_alt)
    )


def test_opposite_anchors(translator: RelativeAlleleTranslator) -> None:
    """Both ends of the 321-base CBL intron identify the same normalized relative allele."""
    donor = "NM_005188.4:c.1095+321G>C"

    raw = translator.from_hgvs(donor, do_normalize=False)
    normalized = translator.from_hgvs(donor)
    acceptor = translator.to_vrs(CBL, fmt="hgvs")

    assert raw is not None
    assert isinstance(raw.relativeLocation, models.RelativeSequenceLocation)
    mapped_location = raw.relativeLocation.mappedSequenceLocation
    assert isinstance(mapped_location, models.SequenceOffsetLocation)
    assert (
        mapped_location.anchorOrientation,
        mapped_location.offsetStart,
        mapped_location.offsetEnd,
    ) == (
        "left",
        320,
        321,
    )

    # The last base of this intron is +321 from the donor and -1 from the acceptor.
    assert normalized is not None
    assert normalized == acceptor
    assert normalized.id == "ga4gh:RA.5FXlqyeRRP9gXZQWvbcn_Ui7QLQAbZnm"
    assert raw.id != normalized.id

    relative_location = normalized.relativeLocation
    assert isinstance(relative_location, models.RelativeSequenceLocation)
    assert relative_location.id == "ga4gh:RSL.Wg-R4R25SgaVwC9PduGrKSpVe03_Gtjc"
    assert isinstance(relative_location.baseSequenceLocation, models.SequenceLocation)
    assert (
        relative_location.baseSequenceLocation.id
        == "ga4gh:SL.6Gd2qtJcBaVkrf_P3yOWCDmW2E5C9Utp"
    )
    assert isinstance(
        relative_location.mappedSequenceLocation, models.SequenceOffsetLocation
    )
    assert relative_location.mappedSequenceLocation.id is None


def test_reverse_without_normalization() -> None:
    """Orient both states even when normalization and identification are disabled."""
    translator = RelativeAlleleTranslator(_SpliceProxy(), identify=False)

    relative_allele = translator.from_hgvs(SORBS1, do_normalize=False)

    assert relative_allele is not None
    assert isinstance(relative_allele.relativeLocation, models.RelativeSequenceLocation)
    assert isinstance(
        relative_allele.relativeLocation.baseSequenceLocation, models.SequenceLocation
    )

    assert relative_allele.baseState == models.LiteralSequenceExpression(
        sequence=models.sequenceString("A")
    )
    assert relative_allele.mappedState == models.LiteralSequenceExpression(
        sequence=models.sequenceString("T")
    )

    for obj in (
        relative_allele,
        relative_allele.relativeLocation,
        relative_allele.relativeLocation.baseSequenceLocation,
    ):
        assert obj.id is obj.digest is None


def test_assembly_override() -> None:
    """Use the configured assembly unless the caller overrides it."""
    translator = RelativeAlleleTranslator(
        _SpliceProxy(), default_assembly_name="GRCh37"
    )

    default = translator.from_hgvs(CBL)
    override = translator.to_vrs(CBL, assembly_name="GRCh38")

    assert default is not None
    assert isinstance(default.relativeLocation, models.RelativeSequenceLocation)
    base_location = default.relativeLocation.baseSequenceLocation
    assert isinstance(base_location, models.SequenceLocation)
    assert base_location.sequenceReference == models.SequenceReference(
        refgetAccession=REFERENCES["NC_000011.9"][0]
    )
    assert (base_location.start, base_location.end) == (119148874, 119148875)
    assert override.id == "ga4gh:RA.5FXlqyeRRP9gXZQWvbcn_Ui7QLQAbZnm"


def test_reference_mismatch(
    translator: RelativeAlleleTranslator, caplog: pytest.LogCaptureFixture
) -> None:
    """Validate the submitted reference before hgvs can silently correct it."""
    wrong_ref = "NM_005188.4:c.1096-1A>C"

    with pytest.raises(DataProxyValidationError, match="Reference mismatch"):
        translator.from_hgvs(wrong_ref, do_normalize=False)

    caplog.clear()
    assert translator.from_hgvs(
        wrong_ref, require_validation=False
    ) == translator.from_hgvs(CBL)
    assert "Reference mismatch" in caplog.text


def test_relative_allele_rle_sequence_limit() -> None:
    """Honor the sequence limit for both states when the alternate matches the genome."""
    translator = RelativeAlleleTranslator(_SpliceProxy(), rle_seq_limit=0)

    # The actual transcript-oriented base is G. Allowing the A mismatch makes
    # the alternate identical to the reference, so normalization produces an RLE.
    expr = "NM_001034954.3:c.2865+1A>G"

    omitted = translator.from_hgvs(expr, require_validation=False)
    retained = translator.from_hgvs(expr, require_validation=False, rle_seq_limit=None)

    assert omitted is not None
    assert retained is not None
    assert omitted.id == retained.id

    assert (
        omitted.baseState
        == omitted.mappedState
        == models.ReferenceLengthExpression(length=1, repeatSubunitLength=1)
    )
    assert retained.baseState == models.ReferenceLengthExpression(
        length=1, repeatSubunitLength=1, sequence=models.sequenceString("C")
    )
    assert retained.mappedState == models.ReferenceLengthExpression(
        length=1, repeatSubunitLength=1, sequence=models.sequenceString("G")
    )


@pytest.mark.parametrize(
    ("expr", "message"),
    [
        ("NM_005188.4:c.1096G>C", "precise intronic"),
        ("NM_005188.4:c.(1096-1)G>C", "precise intronic"),
        ("NM_005188.4:c.1095_1095+2del", "precise intronic"),
        ("NM_005188.4:r.1096-1g>c", "precise intronic"),
        ("NM_005188.4:c.0+1G>C", "base may not be 0"),
        ("NM_005188.4:c.1097-1G>C", "splice junction"),
        ("NM_005188.4:c.1095+322G>C", "outside the intron"),
    ],
)
def test_invalid_position(
    translator: RelativeAlleleTranslator, expr: str, message: str
) -> None:
    """Reject unsupported edits and offsets that do not identify an intronic residue."""
    with pytest.raises(ValueError, match=message):
        translator.from_hgvs(expr, do_normalize=False)


@pytest.mark.parametrize(
    ("candidates", "message"),
    [
        ([], "No chromosomal"),
        (["NC_000011.10", "NC_000001.11"], "Multiple chromosomal"),
    ],
)
def test_alignment_selection(
    translator: RelativeAlleleTranslator, uta: Mock, candidates: list[str], message: str
) -> None:
    """Reject missing and ambiguous alignments instead of guessing a chromosome."""
    uta.get_tx_mapping_options.side_effect = None
    uta.get_tx_mapping_options.return_value = [
        {"alt_ac": ac, "alt_aln_method": "splign"} for ac in candidates
    ]

    with pytest.raises(ValueError, match=message):
        translator.from_hgvs(CBL)


def test_inconsistent_strand(translator: RelativeAlleleTranslator, uta: Mock) -> None:
    """Reject a junction whose flanking exons disagree about strand."""
    rows = uta.get_tx_exons("NM_005188.4", "NC_000011.10", "splign")
    rows[7]["alt_strand"] = -1

    with pytest.raises(ValueError, match="splice junction"):
        translator.from_hgvs(CBL)


def test_alignment_gap(translator: RelativeAlleleTranslator, uta: Mock) -> None:
    """Reject a transcript boundary residue that has no genomic counterpart."""
    rows = uta.get_tx_exons("NM_005188.4", "NC_000011.10", "splign")

    # Keep all 132 transcript residues in exon 8 but align only the last 131.
    rows[7]["cigar"] = "1D131="
    rows[7]["alt_end_i"] -= 1

    with pytest.raises(ValueError, match="single residue"):
        translator.from_hgvs(CBL, do_normalize=False)


def test_allele_translator_rejects_intronic_offsets() -> None:
    """Keep intronic HGVS input exclusive to RelativeAlleleTranslator."""
    with pytest.raises(ValueError, match="Intronic"):
        AlleleTranslator(_SpliceProxy()).from_hgvs(CBL)

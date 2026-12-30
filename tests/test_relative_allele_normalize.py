"""Test Relative Allele normalization through the public normalize() API."""

import pytest

from ga4gh.core import ga4gh_identify, sha512t24u
from ga4gh.vrs import models, normalize
from ga4gh.vrs.dataproxy import DataProxyValidationError, _DataProxy

# Place ACGT at [10, 14) and five GT repeats at [20, 30).
REFERENCE = ("C" * 10 + "ACGT" + "C" * 6 + "GT" * 5).ljust(4560, "C")
BASE_ACCESSION = f"SQ.{sha512t24u(REFERENCE.encode())}"


class _ReferenceProxy(_DataProxy):
    """Serve a synthetic base sequence with the standard location bounds checks."""

    def get_sequence(
        self, identifier: str, start: int | None = None, end: int | None = None
    ) -> str:
        """Return the requested slice of the base sequence."""
        assert identifier == f"ga4gh:{BASE_ACCESSION}"
        return REFERENCE[start:end]

    def get_metadata(self, identifier: str) -> dict:
        """Return the base sequence length and alias for bounds validation."""
        assert identifier == f"ga4gh:{BASE_ACCESSION}"
        return {"length": len(REFERENCE), "aliases": [identifier]}


@pytest.fixture
def relative_proxy() -> _DataProxy:
    """Provide the base sequence without a local SeqRepo installation."""
    return _ReferenceProxy()


def _relative(
    start: int,
    end: int,
    sequence: str,
    offsets: tuple[int, int],
    *,
    mapped_sequence: str | None = None,
) -> models.RelativeAllele:
    """Build a left-anchored allele at a mapped splice junction."""
    if mapped_sequence is None:
        mapped_sequence = sequence

    base = models.SequenceLocation(
        sequenceReference=models.SequenceReference(refgetAccession=BASE_ACCESSION),
        start=start,
        end=end,
    )
    mapped = models.SequenceOffsetLocation(
        sequenceReference=models.SequenceReference(
            refgetAccession="SQ.0iKlIQk2oZLoeOG9P1riRU6hvL5Ux8TV"
        ),
        anchor=1118,
        anchorOrientation=models.AnchorOrientation.LEFT,
        offsetStart=offsets[0],
        offsetEnd=offsets[1],
    )

    return models.RelativeAllele(
        baseState=models.LiteralSequenceExpression(
            sequence=models.sequenceString(sequence)
        ),
        mappedState=models.LiteralSequenceExpression(
            sequence=models.sequenceString(mapped_sequence)
        ),
        relativeLocation=models.RelativeSequenceLocation(
            baseSequenceLocation=base,
            mappedSequenceLocation=mapped,
        ),
    )


def _locations(
    allele: models.RelativeAllele,
) -> tuple[models.SequenceLocation, models.SequenceOffsetLocation]:
    """Verify that both locations are inline and return them for comparison."""
    location = allele.relativeLocation
    assert isinstance(location, models.RelativeSequenceLocation)
    assert isinstance(location.baseSequenceLocation, models.SequenceLocation)
    assert isinstance(location.mappedSequenceLocation, models.SequenceOffsetLocation)

    return location.baseSequenceLocation, location.mappedSequenceLocation


def test_relative_anchor_equivalence(relative_proxy: _DataProxy) -> None:
    """Both anchors in the VRS example yield the same right-anchored identifier."""
    left = _relative(1250, 1270, "A", (1150, 1170))
    left.name = "splice variant"

    right = left.model_copy(deep=True)
    _, mapped = _locations(right)
    mapped.anchorOrientation = models.AnchorOrientation.RIGHT
    mapped.offsetStart, mapped.offsetEnd = -100, -80

    # Give only the left input a cached identifier to check that it is cleared.
    ga4gh_identify(left)
    before = left.model_dump()

    result = normalize(left, relative_proxy, anchor_positions=(100, 1350))
    equivalent = normalize(right, relative_proxy, anchor_positions=(100, 1350))

    assert left.model_dump() == before
    assert result.id is result.digest is None
    assert result.name == left.name

    _, normalized_mapped = _locations(result)
    assert normalized_mapped == mapped
    assert result == equivalent
    assert normalize(result, relative_proxy, anchor_positions=(100, 1350)) == result

    assert ga4gh_identify(result) == ga4gh_identify(equivalent)


@pytest.mark.parametrize(
    ("anchors", "offsets", "mapped_input", "mapped_output"),
    [
        pytest.param((8, 30), (2, 6), "ATGT", "T", id="closer-left"),
        # Trimming changes the candidates to (3, 4) and (-4, -3).
        pytest.param((8, 15), (2, 6), "ATGT", "T", id="tie-after-trimming"),
        pytest.param((15, 2), (1, 5), "ACAT", "A", id="reverse"),
    ],
)
def test_relative_trim(
    relative_proxy: _DataProxy,
    anchors: tuple[int, int],
    offsets: tuple[int, int],
    mapped_input: str,
    mapped_output: str,
) -> None:
    """Trim ACGT → ATGT to C → T before choosing the anchor."""
    allele = _relative(10, 14, "ATGT", offsets, mapped_sequence=mapped_input)

    result = normalize(allele, relative_proxy, anchor_positions=anchors)

    base, mapped = _locations(result)

    assert (base.start, base.end) == (11, 12)
    assert mapped.anchorOrientation == "left"
    assert (mapped.offsetStart, mapped.offsetEnd) == (3, 4)

    assert isinstance(result.baseState, models.LiteralSequenceExpression)
    assert result.baseState.sequence.root == "T"
    assert isinstance(result.mappedState, models.LiteralSequenceExpression)
    assert result.mappedState.sequence.root == mapped_output


@pytest.mark.parametrize("limit", [0, 13, 14, None])
def test_relative_repeat(relative_proxy: _DataProxy, limit: int | None) -> None:
    """Expand GTGT on the reverse strand and retain both sequences only when they fit."""
    allele = _relative(30, 30, "GTGT", (10, 10), mapped_sequence="ACAC")
    allele.baseState.name = "genomic insertion"
    allele.mappedState.name = "transcript insertion"

    result = normalize(
        allele, relative_proxy, anchor_positions=(40, 18), rle_seq_limit=limit
    )

    base, mapped = _locations(result)

    assert (base.start, base.end) == (20, 30)
    assert mapped.anchorOrientation == "right"
    assert (mapped.offsetStart, mapped.offsetEnd) == (-12, -2)

    # Both GT and GTGT recreate the expanded sequence. VRS 2.1 uses the shorter unit.
    for state, motif, name in (
        (result.baseState, "GT", "genomic insertion"),
        (result.mappedState, "AC", "transcript insertion"),
    ):
        assert state == models.ReferenceLengthExpression(
            name=name,
            length=14,
            repeatSubunitLength=2,
            sequence=models.sequenceString(motif * 7) if limit in (None, 14) else None,
        )

    assert normalize(result, relative_proxy, anchor_positions=(40, 18)) is result


def test_relative_incomplete(caplog: pytest.LogCaptureFixture) -> None:
    """Skip missing alignments, uncertain offsets and unresolved locations."""
    allele = _relative(10, 14, "ATGT", (2, 6))

    assert normalize(allele) is allele
    assert "anchor_positions" in caplog.text

    _, mapped = _locations(allele)
    mapped.offsetStart = None
    assert normalize(allele, anchor_positions=(8, 30)) is allele

    allele.relativeLocation = models.iriReference("example:location")
    assert normalize(allele, anchor_positions=(8, 30)) is allele


@pytest.mark.parametrize("anchors", [(8, 8), (8, -1), (9, 30)])
def test_relative_invalid_anchors(anchors: tuple[int, int]) -> None:
    """Reject coincident, negative and inconsistent anchors."""
    allele = _relative(10, 14, "ATGT", (2, 6))

    with pytest.raises(ValueError, match="anchor_positions"):
        normalize(allele, anchor_positions=anchors)


def test_relative_bounds(relative_proxy: _DataProxy) -> None:
    """Propagate base coordinate validation errors."""
    allele = _relative(4559, 4561, "A", (9, 11))

    with pytest.raises(DataProxyValidationError, match="out of bounds"):
        normalize(allele, relative_proxy, anchor_positions=(4550, 4560))

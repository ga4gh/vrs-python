"""Tests for ga4gh.vrs.utils.hgvs_tools."""

import logging

import hgvs.parser
import pytest
from hgvs.dataproviders.seqfetcher import SeqFetcher
from hgvs.exceptions import HGVSDataNotAvailableError

from ga4gh.vrs import models
from ga4gh.vrs.utils.hgvs_tools import HgvsTools


@pytest.fixture(scope="module")
def hgvs_tools():
    # is_intronic only parses expressions, so build HgvsTools without the
    # network-dependent __init__ (which opens a UTA connection).
    tools = HgvsTools.__new__(HgvsTools)
    tools.parser = hgvs.parser.Parser()
    return tools


@pytest.mark.parametrize(
    ("hgvs_expr", "expected"),
    [
        # coding (c.)
        ("NM_000000.1:c.76-1G>A", True),  # intronic (acceptor side)
        ("NM_000000.1:c.87+1A>T", True),  # intronic (donor side)
        ("NM_000000.1:c.100A>T", False),  # exonic
        # RNA (r.) - previously missed: the interval is a plain Interval, not a
        # BaseOffsetInterval, so the old isinstance check returned False
        ("NR_000000.1:r.76-1g>a", True),  # intronic (acceptor side)
        ("NR_000000.1:r.77+1g>a", True),  # intronic (donor side)
        ("NR_000000.1:r.100a>u", False),  # exonic
        # RNA (r.) exonic - real-world ClinVar pins from issue #628 (offset 0)
        ("NR_001566.1:r.398_399del", False),
        ("NR_001566.1:r.245del", False),
        ("NM_001374385.1:r.2843_2931del", False),
        ("NM_001323289.2:r.2632c>a", False),
        # genomic (g.) - no base-offset positions, never intronic
        ("NC_000001.11:g.100A>T", False),
    ],
)
def test_is_intronic(hgvs_tools, hgvs_expr, expected):
    sv = hgvs_tools.parse(hgvs_expr)
    assert sv is not None
    assert hgvs_tools.is_intronic(sv) is expected


# An insertion needs no data-proxy fetch before reaching HGVS normalization.
INSERTION = models.Allele(
    location=models.SequenceLocation(start=10, end=10),
    state=models.LiteralSequenceExpression(sequence="A"),
)


def test_hgvs_cache_miss_fails_through_fallback(request: pytest.FixtureRequest) -> None:
    if request.config.getoption("--record-hgvs-cache"):
        pytest.skip("HGVS recording uses live data")
    # This accession is deliberately absent from the recorded provider data.
    tools = HgvsTools()
    with pytest.raises(pytest.fail.Exception, match="Missing HGVS recording"):
        tools._to_sequence_variant(INSERTION, "c", "unused", "NM_000000.0")


def test_missing_accession_falls_back_unnormalized(
    caplog: pytest.LogCaptureFixture,
) -> None:
    # Neither SeqRepo nor UTA has this accession; the recording keeps its "no data"
    # results. It must differ from the accession the cache-miss test keeps unrecorded.
    accession = "NM_999999.1"
    tools = HgvsTools()
    with caplog.at_level(logging.WARNING, logger="ga4gh.vrs.utils.hgvs_tools"):
        var = tools._to_sequence_variant(INSERTION, "c", "unused", accession)
    assert f"No data found for accession {accession}" in caplog.text
    assert str(var) == f"{accession}:n.10_11insA"  # left as n., not normalized


@pytest.fixture
def default_seqfetcher(
    hgvs_cached_data_provider, monkeypatch: pytest.MonkeyPatch
) -> SeqFetcher:
    """Give the shared provider hgvs's default SeqFetcher (NCBI) for one test."""
    monkeypatch.delenv("HGVS_SEQREPO_DIR", raising=False)
    monkeypatch.delenv("HGVS_SEQREPO_URL", raising=False)
    seqfetcher = SeqFetcher()
    monkeypatch.setattr(hgvs_cached_data_provider, "seqfetcher", seqfetcher)
    return seqfetcher


@pytest.mark.usefixtures("default_seqfetcher")
def test_hgvs_without_data_proxy_fetches_from_network() -> None:
    tools = HgvsTools()
    # hgvs's default goes to NCBI; the blocked socket turns that into a failure.
    with pytest.raises(pytest.fail.Exception, match="Live connection to"):
        tools.uta_conn.seqfetcher.fetch_seq("NM_000551.3", 0, 12)


@pytest.mark.usefixtures("default_seqfetcher")
def test_hgvs_fetches_sequences_from_data_proxy(dataproxy) -> None:
    tools = HgvsTools(dataproxy)
    # Sockets are blocked, so this can only come from the local SeqRepo, not NCBI.
    assert tools.uta_conn.seqfetcher.fetch_seq("NM_000551.3", 0, 12) == "CCTCGCCTCCGT"
    with pytest.raises(HGVSDataNotAvailableError):
        tools.uta_conn.seqfetcher.fetch_seq("NM_999999.1")

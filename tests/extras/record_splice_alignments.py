"""Record the UTA inputs for test_relative_allele_translator.py.

From the repository root with the project virtual environment active::

    export UTA_DB_URL=postgresql://anonymous@localhost:5432/uta/uta_20241220
    python tests/extras/record_splice_alignments.py --check

Omit --check to regenerate the file. The expected variant coordinates and
reference bases in the tests are independent of the alignment recording.
"""

import argparse
import json
import os
from contextlib import closing
from pathlib import Path

from hgvs.dataproviders import uta

FIXTURE = Path(__file__).parent / "data" / "splice_alignments.json"
UTA_VERSION = "uta_20241220"

ALIGNMENTS = {
    "NM_005188.4": ("NC_000011.10", "NC_000011.9"),  # CBL, GRCh38 and GRCh37
    "NM_001385641.1": ("NC_000001.11",),  # SAMD11
    "NM_001034954.3": ("NC_000010.11",),  # SORBS1
    "NR_001564.2": ("NC_000023.11",),  # XIST
}

EXON_FIELDS = (
    "ord",
    "tx_start_i",
    "tx_end_i",
    "alt_start_i",
    "alt_end_i",
    "alt_strand",
    "cigar",
)


def _record_alignment(db: uta.UTABase, tx: str, ac: str) -> str:
    """Record one Splign alignment with one JSON line per exon in UTA order.

    :param db: Open UTA provider.
    :param tx: Transcript accession.
    :param ac: Chromosome accession.
    :return: JSON entry containing CDS bounds and the exon fields used by hgvs.
    :raises HGVSDataNotAvailableError: If the alignment is unavailable.
    """
    info = db.get_tx_info(tx, ac, "splign")
    rows = db.get_tx_exons(tx, ac, "splign")

    # Preserve genomic order so reverse-strand tests exercise the same exon
    # ordering as a live UTA query. One row per line keeps fixture diffs small.
    exons = ",\n".join(
        "        " + json.dumps({field: row[field] for field in EXON_FIELDS})
        for row in rows
    )

    return (
        f'    "{ac}": {{\n'
        f'      "cds_start_i": {json.dumps(info["cds_start_i"])},\n'
        f'      "cds_end_i": {json.dumps(info["cds_end_i"])},\n'
        f'      "exons": [\n{exons}\n      ]\n'
        "    }"
    )


def main() -> None:
    """Regenerate the fixture or compare it byte for byte with the pinned UTA data.

    :raises SystemExit: If UTA configuration is missing, the version differs,
        or the fixture is stale in check mode.
    :raises HGVSDataNotAvailableError: If a required alignment is unavailable.
    :raises OSError: If the fixture cannot be read or written.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare without writing.")
    args = parser.parse_args()

    # Without an explicit URL, hgvs falls back to its public UTA instance.
    url = os.environ.get("UTA_DB_URL")
    if not url:
        msg = f"Set UTA_DB_URL to a database with schema {UTA_VERSION}."
        raise SystemExit(msg)

    with closing(uta.connect(db_url=url)) as db:
        if db.data_version() != UTA_VERSION:
            msg = f"Expected {UTA_VERSION}, got {db.data_version()}."
            raise SystemExit(msg)

        transcripts = []
        for tx, chromosomes in ALIGNMENTS.items():
            entries = ",\n".join(_record_alignment(db, tx, ac) for ac in chromosomes)
            transcripts.append(f'  "{tx}": {{\n{entries}\n  }}')

    content = ("{\n" + ",\n".join(transcripts) + "\n}\n").encode()

    if args.check:
        if FIXTURE.read_bytes() != content:
            msg = f"{FIXTURE} differs from {UTA_VERSION}. Rerun without --check to update."
            raise SystemExit(msg)
    else:
        FIXTURE.write_bytes(content)


if __name__ == "__main__":
    main()

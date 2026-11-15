"""Download the CATH S40 domain PDB set and the CATH domain list, then extract.

Writes ``data/train/raw/README.md`` with URL, date, byte size and sha256 of each
download. The archive is untrusted: it is only unpacked, never executed.
"""

import hashlib
import logging
import subprocess
import tarfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

from common import RAW_DIR, atomic_path, configure_logging

logger = logging.getLogger(__name__)

RELEASE_URL = "https://download.cathdb.info/cath/releases/all-releases/v4_3_0"
S40_NAME = "cath-dataset-nonredundant-S40-v4_3_0.pdb.tgz"
DOMAIN_LIST_NAME = "cath-domain-list-v4_3_0.txt"
EXTRACT_DIR = RAW_DIR / "s40_pdb"


@dataclass(frozen=True)
class Download:
    """One remote file and where it lands."""

    url: str
    path: Path


@dataclass(frozen=True)
class DownloadRecord:
    """Provenance of a downloaded file."""

    url: str
    name: str
    date_utc: str
    size_bytes: int
    sha256: str


DOWNLOADS = (
    Download(f"{RELEASE_URL}/non-redundant-data-sets/{S40_NAME}", RAW_DIR / S40_NAME),
    Download(
        f"{RELEASE_URL}/cath-classification-data/{DOMAIN_LIST_NAME}",
        RAW_DIR / DOMAIN_LIST_NAME,
    ),
)


def main() -> int:
    """Download, checksum and extract the CATH files; rerunnable."""
    configure_logging()
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    records = [fetch(download) for download in DOWNLOADS]
    write_readme(records)
    extract_s40(RAW_DIR / S40_NAME)
    return 0


def fetch(download: Download) -> DownloadRecord:
    """Download a file unless present; record its provenance next to it."""
    record_path = download.path.with_name(download.path.name + ".provenance")
    if not download.path.exists():
        logger.info("downloading %s", download.url)
        with atomic_path(download.path) as tmp_path:
            subprocess.run(
                ["curl", "-sSfL", "-o", str(tmp_path), download.url],
                check=True,
            )
        date_utc = datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
        record_path.write_text(date_utc + "\n", encoding="utf-8")
    else:
        logger.info("skipping %s, exists", download.path.name)
    return DownloadRecord(
        url=download.url,
        name=download.path.name,
        date_utc=record_path.read_text(encoding="utf-8").strip(),
        size_bytes=download.path.stat().st_size,
        sha256=sha256_of(download.path),
    )


def sha256_of(path: Path) -> str:
    """Return the hex sha256 of a file, read in 16 MiB blocks."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(1 << 24):
            digest.update(block)
    return digest.hexdigest()


def write_readme(records: list[DownloadRecord]) -> None:
    """Write the provenance table for the raw directory."""
    lines = [
        "# Raw downloads",
        "",
        "Written by `train/download_cath.py`. CATH v4.3.0 (release 2019-09-11).",
        "",
        "| file | URL | date (UTC) | bytes | sha256 |",
        "| --- | --- | --- | --- | --- |",
    ]
    lines += [
        f"| {r.name} | {r.url} | {r.date_utc} | {r.size_bytes} | `{r.sha256}` |"
        for r in records
    ]
    lines += [
        "",
        f"`{EXTRACT_DIR.name}/dompdb/` holds the extracted S40 domain PDB files.",
    ]
    (RAW_DIR / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def extract_s40(archive: Path) -> None:
    """Extract regular files of the S40 archive into ``EXTRACT_DIR``, once."""
    done_marker = EXTRACT_DIR / ".extracted"
    if done_marker.exists():
        logger.info("skipping extraction, %s exists", done_marker)
        return
    EXTRACT_DIR.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive, "r:gz") as tar:
        tar.extractall(EXTRACT_DIR, filter="data")
    done_marker.write_text("ok\n", encoding="utf-8")
    logger.info("extracted %s", archive.name)


if __name__ == "__main__":
    raise SystemExit(main())

"""Parse CATH S40 domain PDB files into FASTA, a TSV, CA coordinates and CA PDBs.

Rules: one CA per residue, keyed by (chain, residue number, insertion code);
the first altloc wins. Domains with fewer than 30 or more than 900 residues,
or without a CATH classification, are skipped. Chain breaks (consecutive CA
atoms more than 4.5 A apart, or a chain change) are kept, because CATH domains
can be discontinuous, and counted in ``n_breaks``.
"""

import logging
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from common import (
    CA_COORDS_NPZ,
    CA_PDB_DIR,
    DOMAINS_FASTA,
    DOMAINS_TSV,
    RAW_DIR,
    atomic_path,
    configure_logging,
)

logger = logging.getLogger(__name__)

PDB_DIR = RAW_DIR / "s40_pdb" / "dompdb"
DOMAIN_LIST = RAW_DIR / "cath-domain-list-v4_3_0.txt"
MIN_RESIDUES = 30
MAX_RESIDUES = 900
BREAK_DISTANCE_A = 4.5

THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}
ONE_TO_THREE = {one: three for three, one in THREE_TO_ONE.items()} | {"X": "UNK"}
TSV_HEADER = (
    "domain_id\tcath_class\tcath_architecture\tcath_topology\t"
    "cath_superfamily\tlength\tn_breaks"
)


@dataclass(frozen=True)
class Classification:
    """CATH codes of one domain."""

    cath_class: str
    architecture: str
    topology: str
    superfamily: str


@dataclass(frozen=True)
class Domain:
    """A parsed domain: sequence, CA coordinates and classification."""

    domain_id: str
    sequence: str
    coords: np.ndarray
    n_breaks: int
    classification: Classification


def main() -> int:
    """Parse all S40 domains and write the four outputs; rerunnable."""
    configure_logging()
    if all(p.exists() for p in (DOMAINS_FASTA, DOMAINS_TSV, CA_COORDS_NPZ)):
        logger.info("skipping parse, outputs exist")
        return 0
    classifications = read_classifications(DOMAIN_LIST)
    domains = list(parse_all(sorted(PDB_DIR.iterdir()), classifications))
    CA_PDB_DIR.mkdir(parents=True, exist_ok=True)
    for domain in domains:
        write_ca_pdb(domain, CA_PDB_DIR / f"{domain.domain_id}.pdb")
    write_fasta(domains, DOMAINS_FASTA)
    write_tsv(domains, DOMAINS_TSV)
    write_coords(domains, CA_COORDS_NPZ)
    logger.info("wrote %d domains", len(domains))
    return 0


def read_classifications(path: Path) -> dict[str, Classification]:
    """Read C, A, T and H codes per domain from the CATH domain list."""
    classifications = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            domain_id, cls, arch, topo, homol = line.split()[:5]
            classifications[domain_id] = Classification(
                cath_class=cls,
                architecture=f"{cls}.{arch}",
                topology=f"{cls}.{arch}.{topo}",
                superfamily=f"{cls}.{arch}.{topo}.{homol}",
            )
    return classifications


def parse_all(
    paths: list[Path], classifications: dict[str, Classification]
) -> Iterator[Domain]:
    """Yield every domain that passes the length and classification rules."""
    skipped = {"unclassified": 0, "length": 0}
    for path in paths:
        classification = classifications.get(path.name)
        if classification is None:
            skipped["unclassified"] += 1
            continue
        sequence, coords, n_breaks = parse_pdb(path)
        if not MIN_RESIDUES <= len(sequence) <= MAX_RESIDUES:
            skipped["length"] += 1
            continue
        yield Domain(path.name, sequence, coords, n_breaks, classification)
    logger.info("skipped %s", skipped)


def parse_pdb(path: Path) -> tuple[str, np.ndarray, int]:
    """Return sequence, float32 CA coordinates and the number of chain breaks."""
    seen_keys = set()
    letters = []
    xyz = []
    chains = []
    with path.open(encoding="ascii") as handle:
        for line in handle:
            if not line.startswith("ATOM") or line[12:16] != " CA ":
                continue
            key = (line[21], line[22:26], line[26])
            if key in seen_keys:
                continue
            seen_keys.add(key)
            letters.append(THREE_TO_ONE.get(line[17:20], "X"))
            xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            chains.append(line[21])
    coords = np.asarray(xyz, dtype=np.float32).reshape(-1, 3)
    return "".join(letters), coords, count_breaks(coords, chains)


def count_breaks(coords: np.ndarray, chains: list[str]) -> int:
    """Count consecutive CA pairs that are far apart or on different chains."""
    if len(coords) < 2:
        return 0
    steps = np.linalg.norm(np.diff(coords, axis=0), axis=1)
    chain_changes = np.array(chains[1:]) != np.array(chains[:-1])
    return int(np.count_nonzero((steps > BREAK_DISTANCE_A) | chain_changes))


def write_ca_pdb(domain: Domain, path: Path) -> None:
    """Write a CA-only PDB with sequential numbering, one chain, for TMalign."""
    lines = [
        f"ATOM  {number:5d}  CA  {ONE_TO_THREE[letter]} A{number:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C"
        for number, (letter, (x, y, z)) in enumerate(
            zip(domain.sequence, domain.coords.tolist(), strict=True), start=1
        )
    ]
    with atomic_path(path) as tmp_path:
        tmp_path.write_text("\n".join(lines) + "\nEND\n", encoding="ascii")


def write_fasta(domains: list[Domain], path: Path) -> None:
    """Write one FASTA record per domain, sequence on a single line."""
    with atomic_path(path) as tmp_path, tmp_path.open("w", encoding="ascii") as handle:
        for domain in domains:
            handle.write(f">{domain.domain_id}\n{domain.sequence}\n")


def write_tsv(domains: list[Domain], path: Path) -> None:
    """Write the domain table."""
    with atomic_path(path) as tmp_path, tmp_path.open("w", encoding="ascii") as handle:
        handle.write(TSV_HEADER + "\n")
        for domain in domains:
            c = domain.classification
            handle.write(
                f"{domain.domain_id}\t{c.cath_class}\t{c.architecture}\t"
                f"{c.topology}\t{c.superfamily}\t{len(domain.sequence)}\t"
                f"{domain.n_breaks}\n"
            )


def write_coords(domains: list[Domain], path: Path) -> None:
    """Write ids, row offsets and concatenated float32 CA coordinates.

    Domain ``k`` owns ``coords[offsets[k]:offsets[k + 1]]``.
    """
    lengths = np.array([len(d.sequence) for d in domains], dtype=np.int64)
    offsets = np.concatenate([[0], np.cumsum(lengths)])
    with atomic_path(path) as tmp_path, tmp_path.open("wb") as handle:
        np.savez(
            handle,
            ids=np.array([d.domain_id for d in domains]),
            offsets=offsets,
            coords=np.concatenate([d.coords for d in domains]),
        )


if __name__ == "__main__":
    raise SystemExit(main())

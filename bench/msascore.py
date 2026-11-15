"""Score a test alignment against a structural reference alignment.

Three metrics, matching the ARIES comparison in nelli-bio-bench so that numbers
are comparable with its saved per-family table:

* ``sp``: fraction of reference residue pairs in core columns that share one
  column of the test alignment (qscore Q, the ARIES paper SP).
* ``tc_arena``: fraction of reference core columns whose residues all share one
  test column (qscore TC, the arena primary metric).
* ``tc_strict``: as ``tc_arena``, and the test column must hold no other core
  residue of a reference sequence (the ARIES paper TC).

Only reference sequences and core columns count. A core column needs two or
more residues to enter either TC denominator.
"""

from collections import Counter
from dataclasses import dataclass
from pathlib import Path

GAPS = frozenset("-~.+#")


class AlignmentError(ValueError):
    """A FASTA alignment is malformed or disagrees with its input."""


@dataclass(frozen=True)
class FamilyScore:
    """Scores of one family; counts are the raw numerators and denominators."""

    sp: float
    tc_arena: float
    tc_strict: float
    ref_pairs: int
    ref_columns: int


def read_fasta(path: Path) -> dict[str, str]:
    """Read a FASTA file as name -> sequence; names end at whitespace or comma."""
    rows: dict[str, list[str]] = {}
    parts: list[str] | None = None
    for line_no, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            fields = line[1:].replace(",", " ").split()
            if not fields:
                raise AlignmentError(f"{path}: empty sequence name at line {line_no}")
            if fields[0] in rows:
                raise AlignmentError(f"{path}: duplicate sequence {fields[0]!r}")
            parts = rows.setdefault(fields[0], [])
        elif parts is None:
            raise AlignmentError(f"{path}: sequence data before the first header")
        else:
            parts.append(line)
    if not rows:
        raise AlignmentError(f"{path}: no sequences")
    return {name: "".join(chunks) for name, chunks in rows.items()}


def ungap(row: str) -> str:
    """Return the residues of an aligned row, uppercased."""
    return "".join(char for char in row if char not in GAPS).upper()


def validate_alignment(test: dict[str, str], inputs: dict[str, str]) -> None:
    """Raise AlignmentError unless ``test`` is a valid alignment of ``inputs``."""
    if set(test) != set(inputs):
        missing = sorted(set(inputs) - set(test))[:3]
        extra = sorted(set(test) - set(inputs))[:3]
        raise AlignmentError(f"sequence set differs: missing {missing}, extra {extra}")
    if len({len(row) for row in test.values()}) != 1:
        raise AlignmentError("rows differ in length")
    for name, row in test.items():
        if ungap(row) != ungap(inputs[name]):
            raise AlignmentError(f"residues of {name!r} differ from the input")


def residue_columns(row: str) -> list[int]:
    """Return the column index of each residue of an aligned row."""
    return [column for column, char in enumerate(row) if char not in GAPS]


def score_family(
    reference: dict[str, str], test: dict[str, str], core: list[bool]
) -> FamilyScore:
    """Score ``test`` against ``reference`` on the columns flagged in ``core``.

    Args:
        reference: Reference alignment rows; may cover a subset of the test rows.
        test: Test alignment rows, already validated against the input.
        core: One flag per reference column; only flagged columns are scored.
    """
    names = list(reference)
    test_columns = [residue_columns(test[name]) for name in names]
    residue_index = [0] * len(names)
    core_columns: list[list[int]] = []
    for column, is_core in enumerate(core):
        members = []
        for seq_index, name in enumerate(names):
            if reference[name][column] in GAPS:
                continue
            if is_core:
                members.append(test_columns[seq_index][residue_index[seq_index]])
            residue_index[seq_index] += 1
        if is_core:
            core_columns.append(members)

    core_residues_per_test_column = Counter(
        column for members in core_columns for column in members
    )
    ref_pairs = correct_pairs = ref_columns = arena_hits = strict_hits = 0
    for members in core_columns:
        size = len(members)
        ref_pairs += size * (size - 1) // 2
        counts = Counter(members)
        correct_pairs += sum(k * (k - 1) // 2 for k in counts.values())
        if size < 2:
            continue
        ref_columns += 1
        if len(counts) == 1:
            arena_hits += 1
            if core_residues_per_test_column[members[0]] == size:
                strict_hits += 1
    return FamilyScore(
        sp=correct_pairs / ref_pairs if ref_pairs else 0.0,
        tc_arena=arena_hits / ref_columns if ref_columns else 0.0,
        tc_strict=strict_hits / ref_columns if ref_columns else 0.0,
        ref_pairs=ref_pairs,
        ref_columns=ref_columns,
    )

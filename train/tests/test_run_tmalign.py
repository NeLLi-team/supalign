"""Tests for TMalign output parsing."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from run_tmalign import (  # needs the path tweak above
    TmAlignParseError,
    parse_tmalign,
)

STDOUT = """Aligned length= 3, RMSD=   1.50, Seq_ID=n_identical/n_aligned= 0.667
TM-score= 0.61000 (normalized by length of Structure_1: L=4, d0=1.00)
TM-score= 0.42000 (normalized by length of Structure_2: L=5, d0=1.20)
(You should use TM-score normalized by length of the reference structure)

(":" denotes residue pairs of d < 5.0 Angstrom, "." denotes other aligned residues)
AC-DE
 : :.
-CWDF

#Total CPU time is  0.01 seconds
"""


def test_parse_reads_scores_indices_and_close_flags() -> None:
    alignment = parse_tmalign(STDOUT, "ACDE", "CWDF")
    assert (alignment.tm1, alignment.tm2) == (0.61, 0.42)
    assert alignment.aligned_len == 3
    assert alignment.index1 == [1, 2, 3]
    assert alignment.index2 == [0, 2, 3]
    assert alignment.close == [1, 1, 0]


def test_parse_rejects_residue_mismatch() -> None:
    with pytest.raises(TmAlignParseError):
        parse_tmalign(STDOUT, "ACDE", "CWDG")

"""Tests of the Q and TC scores on upper-case reference columns."""

import pytest

import extbench

REFERENCE = {"s1": "MKvL.", "s2": "MK.LA", "s3": ".KgLA"}


def test_identical_alignment_scores_one() -> None:
    """The reference itself, with any gap layout, has Q = TC = 1."""
    test = {"s1": "MKVL-", "s2": "MK-LA", "s3": "-KGLA"}
    assert extbench.score_set(REFERENCE, test) == (1.0, 1.0)


def test_shifted_residue_loses_its_pairs_and_its_column() -> None:
    """Moving K of s3 out of its column loses 2 of 8 pairs and 1 of 4 columns."""
    test = {"s1": "MKVL-", "s2": "MK-LA", "s3": "K-GLA"}
    q, tc = extbench.score_set(REFERENCE, test)
    assert q == pytest.approx(6 / 8)
    assert tc == pytest.approx(3 / 4)


def test_lower_case_reference_columns_are_not_scored() -> None:
    """Residues in lower-case reference columns may go anywhere."""
    test = {"s1": "MK-VL-", "s2": "MK--LA", "s3": "-KG-LA"}
    assert extbench.score_set(REFERENCE, test) == (1.0, 1.0)

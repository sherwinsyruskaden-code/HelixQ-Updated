"""Sequence input: what is accepted, what is normalised (and reported), and what is refused."""

from __future__ import annotations

import pytest

from affinitylens.discovery import seqinput

SEQ = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ"


def test_plain_and_fasta_give_the_same_sequence() -> None:
    plain = seqinput.parse(SEQ)
    fasta = seqinput.parse(f">sp|P1|X test protein\n{SEQ[:30]}\n{SEQ[30:]}\n")
    assert plain.sequence == fasta.sequence == SEQ
    assert fasta.header.startswith("sp|P1|X")
    assert any("header" in n for n in fasta.notes) and plain.sha256 == fasta.sha256


def test_every_normalisation_is_reported() -> None:
    p = seqinput.parse(f" {SEQ[:20].lower()}  \r\n{SEQ[20:]}*\n")
    assert p.sequence == SEQ
    joined = " ".join(p.notes)
    assert "Spaces" in joined and "Lower-case" in joined and "stop symbol" in joined


@pytest.mark.parametrize(("bad", "word"), [
    ("", "Enter"),
    ("   \n  ", "Enter"),
    (">only a header\n", "no sequence"),
    (SEQ[:10], "short"),
    (SEQ + "1", "Unsupported"),
    (SEQ[:30] + "X" + SEQ[31:], "unknown residue"),
    (SEQ[:30] + "B" + SEQ[31:], "ambiguous"),
    (SEQ[:30] + "U" + SEQ[31:], "selenocysteine"),
])  # fmt: skip
def test_bad_input_is_refused_with_a_reason(bad: str, word: str) -> None:
    with pytest.raises(seqinput.SequenceError, match=word):
        seqinput.parse(bad)


def test_invalid_residue_message_gives_the_position() -> None:
    with pytest.raises(seqinput.SequenceError, match="position 31"):
        seqinput.parse(SEQ[:30] + "X" + SEQ[31:])


def test_nucleotide_sequence_is_not_taken_for_protein() -> None:
    with pytest.raises(seqinput.SequenceError, match="DNA or RNA"):
        seqinput.parse("ATGGCGTACGATCGATCGGGCTAGCTAGCTAGGATCGATCGATTAGC")
    with pytest.raises(seqinput.SequenceError, match="DNA or RNA"):
        seqinput.parse("ACGUACGUACGUACGUACGUACGUACGU")


def test_two_fasta_records_are_refused_and_length_is_capped() -> None:
    with pytest.raises(seqinput.SequenceError, match="2 FASTA records"):
        seqinput.parse(f">a\n{SEQ}\n>b\n{SEQ}\n")
    with pytest.raises(seqinput.SequenceError, match="Too long"):
        seqinput.parse("M" + "ACDEFGHIK" * 700)


def test_text_before_a_header_is_not_silently_accepted() -> None:
    with pytest.raises(seqinput.SequenceError, match="before the FASTA header"):
        seqinput.parse(f"{SEQ}\n>late header\n{SEQ}")

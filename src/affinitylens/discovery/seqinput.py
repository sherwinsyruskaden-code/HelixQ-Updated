"""Read a pasted protein sequence (plain or FASTA) and say exactly what is wrong with it.

Supported: the 20 standard amino-acid letters, one protein per submission, 20 to 5000 residues.

Nothing is silently repaired. Whitespace, line breaks, case, one FASTA header line and one
terminal ``*`` (a stop symbol) are the only things normalised, and each is reported. Every other
character is an error that names the character and where it is:

* ``B Z J`` (ambiguous pairs), ``X`` (unknown), ``U`` (selenocysteine) and ``O`` (pyrrolysine) are
  real symbols, but a database search with an unknown residue is not an exact match, and the
  measured data in ChEMBL belong to a specific sequence. They are refused rather than guessed.
* A sequence made only of ``ACGTUN`` letters is refused as probably DNA or RNA, because every one
  of those letters is also an amino-acid letter and would otherwise be accepted.
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import asdict, dataclass, field

STANDARD = frozenset("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS = {
    "B": "B (Asx, Asp or Asn)", "Z": "Z (Glx, Glu or Gln)", "J": "J (Xle, Leu or Ile)",
    "X": "X (unknown residue)", "U": "U (selenocysteine)", "O": "O (pyrrolysine)",
}  # fmt: skip
MIN_LEN, MAX_LEN = 20, 5000
NUCLEOTIDE = frozenset("ACGTUN")


class SequenceError(ValueError):
    """The input cannot be used; the message is written for the person who pasted it."""


@dataclass
class ParsedSequence:
    sequence: str
    header: str = ""
    original_length: int = 0  # characters submitted, before normalising
    notes: list[str] = field(default_factory=list)  # what was normalised, never hidden
    sha256: str = ""

    def public(self) -> dict:
        d = asdict(self)
        d["length"] = len(self.sequence)
        return d


def parse(text: str) -> ParsedSequence:
    """Validate and normalise one protein sequence; raise :class:`SequenceError` otherwise."""
    if text is None or not text.strip():
        raise SequenceError("Enter an amino-acid sequence (plain text or FASTA).")
    raw_lines = text.replace("\r", "\n").split("\n")
    headers = [ln.strip() for ln in raw_lines if ln.strip().startswith(">")]
    if len(headers) > 1:
        raise SequenceError(
            f"The input contains {len(headers)} FASTA records. Submit one protein at a time."
        )
    body = [ln for ln in raw_lines if not ln.strip().startswith(">")]
    if (
        headers
        and raw_lines
        and not raw_lines[0].strip().startswith(">")
        and any(ln.strip() for ln in raw_lines[: raw_lines.index(headers[0])])
    ):
        raise SequenceError("Sequence text appears before the FASTA header line.")
    joined = "".join(body)
    notes: list[str] = []
    seq = re.sub(r"\s+", "", joined)
    if seq != joined:
        notes.append("Spaces and line breaks were removed.")
    if headers:
        notes.append("The FASTA header line was read as a label and is not part of the sequence.")
    if seq != seq.upper():
        notes.append("Lower-case letters were converted to upper case.")
        seq = seq.upper()
    if seq.endswith("*"):
        seq = seq[:-1]
        notes.append("A terminal stop symbol (*) was removed.")
    if not seq:
        raise SequenceError("The input has a header but no sequence.")
    if set(seq) <= NUCLEOTIDE and len(seq) >= 20:
        raise SequenceError(
            "This looks like a DNA or RNA sequence (it uses only the letters A, C, G, T, U, N). "
            "AffinityLens needs the protein's amino-acid sequence. Translate it first."
        )
    bad = [(i + 1, c) for i, c in enumerate(seq) if c not in STANDARD]
    if bad:
        kinds = sorted({c for _, c in bad})
        parts = []
        for c in kinds:
            pos = [i for i, k in bad if k == c][:3]
            label = AMBIGUOUS.get(c, f"'{c}' (not an amino-acid letter)")
            parts.append(
                f"{label} at position {', '.join(map(str, pos))}"
                + (", ..." if sum(k == c for _, k in bad) > 3 else "")
            )
        raise SequenceError(
            "Unsupported characters: " + "; ".join(parts) + ". Only the 20 standard amino acids "
            "(ACDEFGHIKLMNPQRSTVWY) are accepted: a sequence with unknown or ambiguous residues "
            "cannot be matched exactly to a database entry and is not guessed."
        )
    if len(seq) < MIN_LEN:
        raise SequenceError(f"Too short: {len(seq)} residues. At least {MIN_LEN} are needed.")
    if len(seq) > MAX_LEN:
        raise SequenceError(f"Too long: {len(seq)} residues. The limit is {MAX_LEN}.")
    return ParsedSequence(
        seq,
        headers[0][1:].strip() if headers else "",
        len(text),
        notes,
        hashlib.sha256(seq.encode()).hexdigest(),
    )

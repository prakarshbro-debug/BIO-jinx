"""Small DNA/RNA analysis helpers built on Biopython.

The module supports FASTA and FASTQ parsing, nucleotide composition,
overlapping motif searches, and optional remote searches through NCBI BLAST.
NCBI BLAST requires an internet connection and should be used in accordance
with NCBI's usage policies.

Examples:
    records = parse_sequences("sequences.fasta")
    print(gc_content(records[0].seq))
    print(find_motifs(records[0].seq, "ATG"))
    hits = blast_search(records[0].seq, email="you@example.org")

Run ``python biopython_toolkit.py --help`` for the command-line interface.
"""

from __future__ import annotations

import argparse
import io
import json
import re
import sys
from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from typing import TYPE_CHECKING, TextIO

if TYPE_CHECKING:
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

_DNA_ALPHABET = frozenset("ACGTRYSWKMBDHVN")
_RNA_ALPHABET = frozenset("ACGURYSWKMBDHVN")
_CANONICAL = frozenset("ACGTU")


def _clean_sequence(sequence: str | Seq) -> str:
    """Return a whitespace-free uppercase sequence, rejecting empty input."""
    text = re.sub(r"\s+", "", str(sequence)).upper()
    if not text:
        raise ValueError("Sequence must contain at least one nucleotide.")
    if not text.isascii():
        raise ValueError("Sequence must contain ASCII nucleotide characters.")
    return text


def validate_sequence(sequence: str | Seq, molecule: str = "auto") -> str:
    """Validate an IUPAC DNA or RNA sequence and return it in uppercase.

    ``molecule`` may be ``"DNA"``, ``"RNA"``, or ``"auto"``. Ambiguous
    IUPAC nucleotide symbols are accepted. Auto-detection rejects sequences
    containing both T and U; sequences with neither are treated as DNA.
    """
    text = _clean_sequence(sequence)
    molecule = molecule.upper()
    if molecule not in {"AUTO", "DNA", "RNA"}:
        raise ValueError("molecule must be 'auto', 'DNA', or 'RNA'.")

    if molecule == "AUTO":
        if "T" in text and "U" in text:
            raise ValueError("A sequence cannot contain both T and U.")
        molecule = "RNA" if "U" in text else "DNA"

    alphabet = _RNA_ALPHABET if molecule == "RNA" else _DNA_ALPHABET
    invalid = sorted(set(text) - alphabet)
    if invalid:
        raise ValueError(
            f"Invalid {molecule} nucleotide character(s): {', '.join(invalid)}"
        )
    return text


def parse_sequences(
    source: str | PathLike[str] | TextIO,
    file_format: str | None = None,
) -> list[SeqRecord]:
    """Parse FASTA or FASTQ records from a path, text, or open text handle.

    If ``file_format`` is omitted, FASTA/FASTQ is inferred from the first
    non-whitespace character. Path-like values are read as files; a string
    naming an existing file is also treated as a path, otherwise as content.
    """
    from Bio import SeqIO

    handle: TextIO
    close_handle = False

    if hasattr(source, "read"):
        handle = source  # type: ignore[assignment]
    else:
        text_or_path = str(source)
        path = Path(text_or_path)
        is_path = isinstance(source, PathLike)
        if not is_path and text_or_path.lstrip().startswith((">", "@")):
            is_path = False
        elif not is_path:
            try:
                is_path = path.is_file()
            except OSError:
                is_path = False
        if is_path:
            handle = path.open("r", encoding="utf-8")
            close_handle = True
        else:
            handle = io.StringIO(text_or_path)
            close_handle = True

    try:
        if file_format is None:
            try:
                start = handle.tell()
            except (OSError, io.UnsupportedOperation):
                start = None
            content = handle.read()
            first = next((char for char in content if not char.isspace()), "")
            if start is None:
                handle = io.StringIO(content)
                close_handle = True
            else:
                handle.seek(start)
            if first == ">":
                file_format = "fasta"
            elif first == "@":
                file_format = "fastq"
            else:
                raise ValueError("Could not infer format; specify 'fasta' or 'fastq'.")

        normalized_format = file_format.lower()
        if normalized_format not in {"fasta", "fastq"}:
            raise ValueError("file_format must be 'fasta' or 'fastq'.")

        records = list(SeqIO.parse(handle, normalized_format))
        if not records:
            raise ValueError(f"No {normalized_format.upper()} records were found.")
        return records
    finally:
        if close_handle:
            handle.close()


def gc_content(sequence: str | Seq) -> float:
    """Return GC percentage among canonical bases (A, C, G, T, and U).

    Ambiguous IUPAC bases are excluded from the denominator. Returns 0.0
    when the sequence contains no canonical bases.
    """
    text = validate_sequence(sequence)
    canonical_count = sum(base in _CANONICAL for base in text)
    if canonical_count == 0:
        return 0.0
    gc_count = text.count("G") + text.count("C")
    return 100.0 * gc_count / canonical_count


def find_motifs(sequence: str | Seq, motif: str | Seq) -> list[int]:
    """Find all overlapping, zero-based occurrences of a canonical motif.

    DNA and RNA inputs are compared equivalently by treating U as T. Motifs
    may contain A, C, G, T, or U only; ambiguous motif symbols are not
    expanded.
    """
    text = validate_sequence(sequence).replace("U", "T")
    pattern = _clean_sequence(motif).replace("U", "T")
    invalid = sorted(set(pattern) - set("ACGT"))
    if invalid:
        raise ValueError("Motif must contain only A, C, G, T, or U.")
    return [
        match.start()
        for match in re.finditer(f"(?={re.escape(pattern)})", text)
    ]


@dataclass(frozen=True)
class BlastHit:
    """A concise summary of one NCBI BLAST alignment."""

    accession: str
    title: str
    identity_percent: float
    alignment_length: int
    query_start: int
    query_end: int
    subject_start: int
    subject_end: int
    e_value: float
    bit_score: float


def blast_search(
    sequence: str | Seq,
    *,
    program: str = "blastn",
    database: str = "nt",
    expect: float = 10.0,
    hitlist_size: int = 10,
    email: str | None = None,
) -> list[BlastHit]:
    """Submit a nucleotide query to NCBI BLAST and return summarized hits.

    This function performs a network request to NCBI's public QBlast service.
    It is intentionally not called automatically by the command-line
    analysis command. Provide a contact email when appropriate and respect
    NCBI rate limits and service policies.
    """
    from Bio.Blast import NCBIWWW, NCBIXML

    query = validate_sequence(sequence).replace("U", "T")
    if program.lower() not in {"blastn", "megablast"}:
        raise ValueError("program must be 'blastn' or 'megablast'.")
    if not database.strip():
        raise ValueError("database must not be empty.")
    if expect <= 0:
        raise ValueError("expect must be greater than zero.")
    if hitlist_size < 1:
        raise ValueError("hitlist_size must be at least one.")

    options: dict[str, object] = {
        "program": program.lower(),
        "database": database,
        "sequence": query,
        "expect": expect,
        "hitlist_size": hitlist_size,
        "format_type": "XML",
    }
    if email:
        options["email"] = email

    result_handle = NCBIWWW.qblast(**options)
    try:
        result = NCBIXML.read(result_handle)
    finally:
        result_handle.close()

    hits: list[BlastHit] = []
    for alignment in result.alignments:
        for hsp in alignment.hsps:
            hits.append(
                BlastHit(
                    accession=alignment.accession,
                    title=alignment.title,
                    identity_percent=(
                        100.0 * hsp.identities / hsp.align_length
                        if hsp.align_length
                        else 0.0
                    ),
                    alignment_length=hsp.align_length,
                    query_start=hsp.query_start,
                    query_end=hsp.query_end,
                    subject_start=hsp.sbjct_start,
                    subject_end=hsp.sbjct_end,
                    e_value=hsp.expect,
                    bit_score=hsp.bits,
                )
            )
    return hits


def _cli() -> int:
    parser = argparse.ArgumentParser(
        description="Parse and analyze DNA/RNA sequences with Biopython."
    )
    parser.add_argument("input", help="FASTA/FASTQ file, or '-' for stdin")
    parser.add_argument("--format", choices=("fasta", "fastq"))
    parser.add_argument("--motif", help="Find overlapping occurrences of this motif")
    args = parser.parse_args()

    source: str | PathLike[str] | TextIO
    source = sys.stdin if args.input == "-" else args.input
    records = parse_sequences(source, args.format)
    output = []
    for record in records:
        sequence = validate_sequence(record.seq)
        item: dict[str, object] = {
            "id": record.id,
            "length": len(sequence),
            "molecule": "RNA" if "U" in sequence else "DNA",
            "gc_percent": gc_content(sequence),
        }
        if args.motif:
            item["motif"] = args.motif.upper()
            item["motif_positions"] = find_motifs(sequence, args.motif)
        output.append(item)
    print(json.dumps(output, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(_cli())

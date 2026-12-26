"""Small DNA/RNA analysis helpers built on Biopython.

The module supports FASTA and FASTQ parsing, nucleotide composition and QC,
overlapping motif searches, six-frame ORF screening, and optional remote
searches through NCBI BLAST.
NCBI BLAST requires an internet connection and should be used in accordance
with NCBI's usage policies.

Examples:
    records = parse_sequences("sequences.fasta")
    print(gc_content(records[0].seq))
    print(find_motifs(records[0].seq, "ATG"))
    hits = blast_search(records[0].seq, email="you@example.org")

Run ``python biojinx.py --help`` for the command-line interface.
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


def sequence_qc(sequence: str | Seq) -> dict[str, object]:
    """Return reproducible nucleotide QC metrics for a DNA/RNA sequence.

    GC percentage uses canonical A/C/G/T/U bases only. Ambiguity fraction
    counts every non-canonical IUPAC symbol. Shannon entropy is calculated
    from canonical-base frequencies and is reported in bits per base.
    """
    text = validate_sequence(sequence)
    canonical = [base for base in text if base in _CANONICAL]
    counts = {base: text.count(base) for base in "ACGTURYSWKMBDHVN" if base in text}
    frequencies = [canonical.count(base) / len(canonical) for base in set(canonical)] if canonical else []
    import math

    entropy = -sum(freq * math.log2(freq) for freq in frequencies)
    return {
        "length": len(text),
        "canonical_bases": len(canonical),
        "ambiguous_bases": len(text) - len(canonical),
        "ambiguity_percent": 100.0 * (len(text) - len(canonical)) / len(text),
        "gc_percent": gc_content(text),
        "shannon_entropy_bits": entropy,
        "base_counts": counts,
    }


def find_orfs(
    sequence: str | Seq,
    min_aa: int = 30,
    start_codons: tuple[str, ...] = ("ATG",),
    genetic_code: int = 1,
) -> list[dict[str, object]]:
    """Find complete ORFs on both strands and all three frames.

    Coordinates are 1-based and inclusive on the supplied forward sequence.
    Only complete start-to-stop ORFs are returned. Ambiguous nucleotides are
    rejected rather than silently interpreted. This is a screening utility,
    not a gene annotation method.
    """
    from Bio.Seq import Seq

    text = validate_sequence(sequence).replace("U", "T")
    if set(text) - set("ACGT"):
        raise ValueError("ORF screening requires an unambiguous A/C/G/T sequence.")
    if min_aa < 1:
        raise ValueError("min_aa must be at least 1.")
    starts = tuple(codon.upper().replace("U", "T") for codon in start_codons)
    if not starts or any(len(codon) != 3 or set(codon) - set("ACGT") for codon in starts):
        raise ValueError("start_codons must contain valid three-base DNA codons.")

    table = __import__("Bio.Data.CodonTable", fromlist=["unambiguous_dna_by_id"]).unambiguous_dna_by_id[genetic_code]
    stops = set(table.stop_codons)
    strands = ((text, "+"), (str(Seq(text).reverse_complement()), "-"))
    results: list[dict[str, object]] = []
    for strand_sequence, strand in strands:
        for frame in range(3):
            active_start: int | None = None
            for pos in range(frame, len(strand_sequence) - 2, 3):
                codon = strand_sequence[pos:pos + 3]
                if active_start is None and codon in starts:
                    active_start = pos
                if active_start is not None and codon in stops:
                    aa_length = (pos - active_start) // 3
                    if aa_length >= min_aa:
                        oriented_start, oriented_end = active_start + 1, pos + 3
                        if strand == "+":
                            genomic_start, genomic_end = oriented_start, oriented_end
                        else:
                            genomic_start = len(text) - oriented_end + 1
                            genomic_end = len(text) - oriented_start + 1
                        coding = Seq(strand_sequence[active_start:pos + 3])
                        protein = str(coding.translate(table=genetic_code, to_stop=True))
                        results.append({
                            "strand": strand,
                            "frame": (1 if strand == "+" else -1) * (frame + 1),
                            "start": min(genomic_start, genomic_end),
                            "end": max(genomic_start, genomic_end),
                            "length_aa": aa_length,
                            "protein": protein,
                        })
                    active_start = None
    return sorted(results, key=lambda item: (-int(item["length_aa"]), int(item["start"])))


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



def pairwise_alignment(
    reference: str,
    query: str,
    *,
    mode: str = "global",
    match_score: float = 2.0,
    mismatch_score: float = -1.0,
    open_gap_score: float = -5.0,
    extend_gap_score: float = -0.5,
) -> dict[str, object]:
    """Return a configurable Biopython pairwise alignment summary.

    Uses affine gap penalties and returns one optimal alignment. Sequences
    must use the same alphabet (e.g. both nucleotide or both protein).
    """
    from Bio.Align import PairwiseAligner

    ref, qry = str(reference).upper(), str(query).upper()
    if not ref or not qry:
        raise ValueError("Reference and query must both be non-empty.")
    if mode not in {"global", "local"}:
        raise ValueError("mode must be 'global' or 'local'.")
    if not all(ch.isalpha() for ch in ref + qry):
        raise ValueError("Sequences may contain letters only.")
    aligner = PairwiseAligner()
    aligner.mode = mode
    aligner.match_score = match_score
    aligner.mismatch_score = mismatch_score
    aligner.open_gap_score = open_gap_score
    aligner.extend_gap_score = extend_gap_score
    alignment = aligner.align(ref, qry)[0]
    alignment_lines = str(alignment).splitlines()
    aligned_ref = alignment_lines[0].split()[-2]
    aligned_qry = alignment_lines[2].split()[-2]
    comparable = [(a, b) for a, b in zip(aligned_ref, aligned_qry) if a != "-" and b != "-"]
    identities = sum(a == b for a, b in comparable)
    return {
        "mode": mode,
        "score": float(alignment.score),
        "reference_aligned": aligned_ref,
        "query_aligned": aligned_qry,
        "alignment_length": len(aligned_ref),
        "identities": identities,
        "identity_percent": 100.0 * identities / len(comparable) if comparable else 0.0,
        "coordinates": alignment.coordinates.tolist(),
        "parameters": {
            "match_score": match_score,
            "mismatch_score": mismatch_score,
            "open_gap_score": open_gap_score,
            "extend_gap_score": extend_gap_score,
        },
    }


def protein_properties(sequence: str | Seq) -> dict[str, object]:
    """Calculate standard Biopython protein descriptors for a canonical sequence."""
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    text = str(sequence).replace(" ", "").replace("\n", "").upper()
    if not text or set(text) - set("ACDEFGHIKLMNPQRSTVWY"):
        raise ValueError("Protein sequence must contain the 20 standard amino acids only.")
    analysis = ProteinAnalysis(text)
    return {
        "length_aa": len(text),
        "molecular_weight_da": analysis.molecular_weight(),
        "isoelectric_point": analysis.isoelectric_point(),
        "gravy": analysis.gravy(),
        "instability_index": analysis.instability_index(),
        "aromaticity": analysis.aromaticity(),
        "amino_acid_percent": analysis.amino_acids_percent,
    }


def restriction_sites(sequence: str | Seq) -> list[dict[str, object]]:
    """Map selected common palindromic restriction sites on a DNA sequence.

    Coordinates are 1-based inclusive recognition intervals; ``cut_after``
    is the inter-base coordinate measured from the beginning of the supplied
    sequence. The curated list is not exhaustive and omits methylation effects.
    """
    text = validate_sequence(sequence, "DNA")
    if set(text) - set("ACGT"):
        raise ValueError("Restriction mapping requires unambiguous A/C/G/T DNA.")
    enzymes = {
        "EcoRI": ("GAATTC", 1), "BamHI": ("GGATCC", 1),
        "HindIII": ("AAGCTT", 1), "PstI": ("CTGCAG", 5),
        "HaeIII": ("GGCC", 2), "SmaI": ("CCCGGG", 3),
        "XhoI": ("CTCGAG", 1), "NotI": ("GCGGCCGC", 2),
        "SpeI": ("ACTAGT", 1), "NcoI": ("CCATGG", 1),
        "KpnI": ("GGTACC", 5), "BglII": ("AGATCT", 1),
    }
    hits: list[dict[str, object]] = []
    for name, (site, cut_offset) in enzymes.items():
        for match in re.finditer(f"(?={re.escape(site)})", text):
            start = match.start()
            hits.append({
                "enzyme": name, "recognition_site": site,
                "start_1based": start + 1,
                "end_1based": start + len(site),
                "cut_after": start + cut_offset,
            })
    return sorted(hits, key=lambda hit: (int(hit["start_1based"]), str(hit["enzyme"])))


def parse_blast_xml(source: str | PathLike[str] | TextIO) -> list[dict[str, object]]:
    """Parse NCBI BLAST XML into per-HSP identity, coverage, E-value and score."""
    from Bio.Blast import NCBIXML

    close_handle = False
    if hasattr(source, "read"):
        handle = source
    else:
        value = str(source)
        path = Path(value)
        if isinstance(source, PathLike) or (not value.lstrip().startswith("<") and path.is_file()):
            handle = path.open("r", encoding="utf-8")
        else:
            handle = io.StringIO(value)
        close_handle = True
    try:
        records = list(NCBIXML.parse(handle))
    finally:
        if close_handle:
            handle.close()
    summaries: list[dict[str, object]] = []
    for record in records:
        query_length = int(record.query_length or 0)
        for alignment in record.alignments:
            for hsp in alignment.hsps:
                summaries.append({
                    "query_id": record.query,
                    "accession": alignment.accession,
                    "title": alignment.title,
                    "identity_percent": 100.0 * hsp.identities / hsp.align_length if hsp.align_length else 0.0,
                    "alignment_length": hsp.align_length,
                    "query_coverage_percent": 100.0 * abs(hsp.query_end - hsp.query_start + 1) / query_length if query_length else None,
                    "query_start": hsp.query_start,
                    "query_end": hsp.query_end,
                    "subject_start": hsp.sbjct_start,
                    "subject_end": hsp.sbjct_end,
                    "e_value": hsp.expect,
                    "bit_score": hsp.bits,
                })
    return sorted(summaries, key=lambda hit: (float(hit["e_value"]), -float(hit["bit_score"])))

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

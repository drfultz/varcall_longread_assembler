#!/usr/bin/env python3
"""Column-wise majority-vote consensus calling for aligned DNA FASTA (MSA).

Overview
--------
This script implements the ``Consensus_method: "majority"`` rule for
``varcall_longread_assembler`` using only the Python standard library.
Because ``split_reads_into_units_sm.py`` retains repeat units down to depth
N = 2 (and disables quality filtering when fewer than 5 reads pass the Q
cutoff), this module provides explicit, configurable column-wise consensus
calling with a minimum non-gap base occupancy threshold
(``min_base_fraction``) and explicit tie-breaking (``tie_break``). The
workflow also retains ``Consensus_method: "emboss"`` in ``config.yaml`` for
comparison or fallback to the original EMBOSS ``cons`` rule.

Algorithm & Boundary Behavior
-----------------------------
For each MSA column of length ``n_seqs``:
- Valid DNA bases are ``{A, C, G, T}`` (normalized to uppercase).
- Gap characters are ``{'-', '.'}``.
- Any other symbol (e.g., ``N`` or other IUPAC ambiguity codes) is neither
  counted as a valid base vote nor treated as a gap, though it still counts
  in the denominator ``n_seqs`` so ambiguous calls cannot inflate support for a
  single read (e.g., ``(A, N, N)`` has support ``1/3 < 0.5`` and is omitted).
- When ``n_seqs == 1``: emit the single base if it is in ``{A, C, G, T}``,
  otherwise omit.
- When ``n_seqs >= 2``: emit a base only if ``n_bases > 0`` and
  ``n_bases / n_seqs >= min_base_fraction`` (default ``0.5``).
  Key cases at default ``min_base_fraction = 0.5``:
  - ``N = 2``: ``(A, -)`` has ``1/2 = 0.5`` -> kept (set
    ``min_base_fraction > 0.5``, e.g. ``0.51``, to omit 50/50 indels);
    ``(A, G)`` has ``2/2 = 1.0`` -> base tie resolved by ``tie_break``.
  - ``N = 3``: ``(A, -, -)`` has ``1/3 < 0.5`` -> omitted (single-read
    insertion filtered); ``(A, A, -)`` has ``2/3 >= 0.5`` -> ``A``
    (single-read deletion recovered); ``(A, C, -)`` has ``2/3 >= 0.5`` ->
    base tie resolved by ``tie_break``.
  - ``N = 4``: ``(A, -, -, -)`` has ``1/4 < 0.5`` -> omitted; ``(A, A, -, -)``
    has ``2/4 = 0.5`` -> ``A``; ``(A, C, -, -)`` has ``2/4 = 0.5`` (50%
    non-gap occupancy with a 1:1 base tie) -> resolved by ``tie_break``;
    ``(A, A, C, -)`` has ``3/4 >= 0.5`` -> ``A``.
  - For all ``N >= 3``: a single-read insertion ``1 base + (N - 1) gaps`` has
    ``n_bases / n_seqs = 1 / N <= 1/3 < 0.5`` and is therefore omitted.
- Base tie-breaking (``tie_break``):
  - ``"first"`` (default): choose the tied highest-count base appearing first
    in the MSA column so the site stays in-frame. Note that
    ``split_reads_into_units_sm.py`` sorts reads descending by mean Phred only
    when ``len(passing) > Max_depth`` (and ``kalign2`` may reorder sequences);
    otherwise ``"first"`` acts as a deterministic fallback.
  - ``"n"``: emit uppercase ``"N"`` to preserve coordinates while flagging
    ambiguity.
  - ``"drop"``: omit the tied column.

Output format
-------------
Strictly single-line FASTA:
    >{name}
    {consensus_seq}
This matches the single-line FASTA contract required by downstream
``scripts/merge_cons_sm.py``, ``scripts/merge_mods_sm.py`` (which reads exactly
one sequence line per consensus FASTA), and ``samtools faidx``.
If all alignment columns are filtered or dropped so ``consensus_seq`` is empty,
``call_consensus()`` returns ``""`` while ``write_consensus_fasta()`` raises
``ValueError`` without writing an empty FASTA file that would fail downstream
``samtools faidx`` indexing.
"""

import argparse
from collections import Counter
import math
from pathlib import Path
from typing import Any, Iterable, List, Optional, Sequence, Tuple, Union

VALID_BASES = frozenset("ACGT")
GAP_CHARS = frozenset("-.")
TIE_BREAK_MODES = frozenset(("first", "drop", "n"))


def parse_fasta_lines(lines: Iterable[str], source: str = "<input>") -> List[Tuple[str, str]]:
    """Parse an aligned FASTA stream into `(header, uppercase_seq)` tuples.

    Raises ValueError on empty input, sequence lines before a header, empty
    sequence records, or unequal sequence lengths.
    """
    records: List[Tuple[str, str]] = []
    current_header: Optional[str] = None
    seq_chunks: List[str] = []

    def finalize_record() -> None:
        assert current_header is not None
        seq = "".join(seq_chunks).upper()
        if not seq:
            raise ValueError(f"{source}: FASTA record {current_header!r} has an empty sequence.")
        records.append((current_header, seq))

    for line_no, raw_line in enumerate(lines, start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_header is not None:
                finalize_record()
            current_header = line[1:].strip() or f"record_{len(records) + 1}"
            seq_chunks = []
        else:
            if current_header is None:
                raise ValueError(
                    f"{source}: line {line_no} contains sequence data before the first '>' header."
                )
            seq_chunks.append(line)

    if current_header is not None:
        finalize_record()

    if not records:
        raise ValueError(f"{source}: aligned FASTA input contains no sequences.")

    expected_len = len(records[0][1])
    for header, seq in records[1:]:
        if len(seq) != expected_len:
            raise ValueError(
                f"{source}: aligned sequences must have equal length; "
                f"{records[0][0]!r} has length {expected_len}, "
                f"but {header!r} has length {len(seq)}."
            )

    return records


def read_fasta(path: Union[str, Path]) -> List[Tuple[str, str]]:
    """Read and validate an aligned multi-FASTA file."""
    fasta_path = Path(path)
    with fasta_path.open("r", encoding="utf-8") as handle:
        return parse_fasta_lines(handle, source=str(fasta_path))


def _validate_options(min_base_fraction: float, tie_break: str) -> float:
    if isinstance(min_base_fraction, bool):
        raise ValueError(f"min_base_fraction must be a float in [0.0, 1.0], got {min_base_fraction!r}.")
    try:
        threshold = float(min_base_fraction)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"min_base_fraction must be a float in [0.0, 1.0], got {min_base_fraction!r}."
        ) from exc
    if math.isnan(threshold) or not (0.0 <= threshold <= 1.0):
        raise ValueError(f"min_base_fraction must be in [0.0, 1.0], got {min_base_fraction!r}.")
    if tie_break not in TIE_BREAK_MODES:
        raise ValueError(
            f"Invalid tie_break {tie_break!r}. Expected one of: {sorted(TIE_BREAK_MODES)}."
        )
    return threshold


def call_column_consensus(
    column: Sequence[str],
    min_base_fraction: float = 0.5,
    tie_break: str = "first",
) -> str:
    """Return the consensus symbol (or empty string if omitted) for one MSA column."""
    threshold = _validate_options(min_base_fraction, tie_break)
    n_seqs = len(column)
    if n_seqs == 0:
        raise ValueError("Alignment column must not be empty.")

    normalized = [ch.upper() for ch in column]

    if n_seqs == 1:
        ch = normalized[0]
        return ch if ch in VALID_BASES else ""

    valid_bases = [ch for ch in normalized if ch in VALID_BASES]
    n_bases = len(valid_bases)
    if n_bases == 0:
        return ""

    if n_bases / n_seqs < threshold:
        return ""

    counts = Counter(valid_bases)
    max_count = max(counts.values())
    tied_bases = {base for base, count in counts.items() if count == max_count}

    if len(tied_bases) == 1:
        return next(iter(tied_bases))

    if tie_break == "first":
        for ch in valid_bases:
            if ch in tied_bases:
                return ch
    if tie_break == "n":
        return "N"
    return ""


def call_consensus(
    sequences: Sequence[str],
    min_base_fraction: float = 0.5,
    tie_break: str = "first",
) -> str:
    """Call a consensus DNA sequence from equal-length aligned sequences."""
    threshold = _validate_options(min_base_fraction, tie_break)
    if not sequences:
        raise ValueError("Aligned sequences must not be empty.")

    aln_len = len(sequences[0])
    if aln_len == 0:
        raise ValueError("Aligned sequences must have non-zero length.")

    for idx, seq in enumerate(sequences[1:], start=1):
        if len(seq) != aln_len:
            raise ValueError(
                f"Aligned sequences must have equal length; sequence 0 has length {aln_len}, "
                f"but sequence {idx} has length {len(seq)}."
            )

    consensus_chars: List[str] = []
    for pos in range(aln_len):
        column = [seq[pos] for seq in sequences]
        base = call_column_consensus(
            column,
            min_base_fraction=threshold,
            tie_break=tie_break,
        )
        if base:
            consensus_chars.append(base)
    return "".join(consensus_chars)


def write_consensus_fasta(output_path: Union[str, Path], name: str, consensus_seq: str) -> None:
    """Write a strictly single-line FASTA record (`>{name}\\n{consensus_seq}\\n`).

    Raises ValueError without creating the output file if `consensus_seq` is
    empty, preventing empty FASTA records that break downstream `samtools faidx`.
    """
    if not consensus_seq or not consensus_seq.strip():
        raise ValueError(
            f"Empty consensus sequence for unit {name!r}; refusing to write empty FASTA "
            f"to {output_path!s}. All alignment columns were filtered or dropped."
        )
    out_path = Path(output_path)
    if out_path.parent != Path("."):
        out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as handle:
        handle.write(f">{name}\n{consensus_seq}\n")


def _run_snakemake(sm: Any) -> None:
    input_path = sm.input[0]
    output_path = sm.output[0]
    name = f"{sm.wildcards.contig}_{sm.wildcards.seg_num}_cons"
    min_base_fraction = sm.params.get("min_base_fraction", 0.5)
    tie_break = sm.params.get("tie_break", "first")

    records = read_fasta(input_path)
    consensus_seq = call_consensus(
        [seq for _, seq in records],
        min_base_fraction=min_base_fraction,
        tie_break=tie_break,
    )
    write_consensus_fasta(output_path, name, consensus_seq)


def _run_cli(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Generate a column-wise majority-vote consensus FASTA from an aligned multi-FASTA."
    )
    parser.add_argument("-i", "--input", required=True, help="Input aligned multi-FASTA (.aln).")
    parser.add_argument("-o", "--output", required=True, help="Output single-line consensus FASTA.")
    parser.add_argument("-n", "--name", required=True, help="Output FASTA record name.")
    parser.add_argument(
        "--min-base-fraction",
        type=float,
        default=0.5,
        help="Minimum fraction of aligned sequences with a valid A/C/G/T base (default: 0.5).",
    )
    parser.add_argument(
        "--tie-break",
        choices=sorted(TIE_BREAK_MODES),
        default="first",
        help="How to resolve tied highest-count bases: 'first' (default), 'n', or 'drop'.",
    )
    args = parser.parse_args(argv)

    records = read_fasta(args.input)
    consensus_seq = call_consensus(
        [seq for _, seq in records],
        min_base_fraction=args.min_base_fraction,
        tie_break=args.tie_break,
    )
    write_consensus_fasta(args.output, args.name, consensus_seq)
    return 0


if __name__ == "__main__":
    if "snakemake" in globals():
        _run_snakemake(globals()["snakemake"])
    else:
        raise SystemExit(_run_cli())

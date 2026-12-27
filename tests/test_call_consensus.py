"""Unit tests for scripts/call_consensus_sm.py."""

from pathlib import Path
import subprocess
import sys
import tempfile
from typing import Dict, List
import unittest

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPT_PATH = REPO_ROOT / "scripts" / "call_consensus_sm.py"
if str(REPO_ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "scripts"))

import call_consensus_sm as consensus_mod  # noqa: E402


def _build_snakemake_7_32_script(
    input_path: Path,
    output_path: Path,
    contig: str,
    seg_num: str,
    params: Dict[str, object],
) -> str:
    """Build a script matching Snakemake 7.32.4 PythonScript.write_script() layout.

    Snakemake 7.32.4 prepends imports and a `snakemake` initialization header
    before the user script body. Any `from __future__ import ...` statement in
    the user script therefore fails compilation with SyntaxError.
    """
    preamble = (
        "######## Snakemake header ########\n"
        "import sys; sys.path.insert(0, '')\n"
        "import os\n"
        "import types\n"
        "snakemake = types.SimpleNamespace(\n"
        f"    input=[{str(input_path)!r}],\n"
        f"    output=[{str(output_path)!r}],\n"
        f"    wildcards=types.SimpleNamespace(contig={contig!r}, seg_num={seg_num!r}),\n"
        f"    params={params!r},\n"
        ")\n"
        "######## Original script #########\n"
    )
    return preamble + SCRIPT_PATH.read_text(encoding="utf-8")


class TestCallConsensus(unittest.TestCase):
    def test_depth_1_single_sequence_alignment(self) -> None:
        self.assertEqual(consensus_mod.call_column_consensus(["a"]), "A")
        self.assertEqual(consensus_mod.call_column_consensus(["-"]), "")
        self.assertEqual(consensus_mod.call_column_consensus(["."]), "")
        self.assertEqual(consensus_mod.call_column_consensus(["N"]), "")
        self.assertEqual(consensus_mod.call_column_consensus(["R"]), "")
        self.assertEqual(consensus_mod.call_consensus(["ac-g.nRT"]), "ACGT")
        self.assertEqual(consensus_mod.call_consensus(["---"]), "")

    def test_depth_2_columns(self) -> None:
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A"]), "A")
        self.assertEqual(consensus_mod.call_column_consensus(["-", "-"]), "")
        # 50/50 indel: retained at default 0.5, omitted when threshold > 0.5.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "-"]), "A")
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "-"], min_base_fraction=0.51),
            "",
        )
        # Ambiguous N counts in denominator: 1/2 = 0.5.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "N"]), "A")
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "N"], min_base_fraction=0.51),
            "",
        )
        # 1:1 base tie governed by tie_break.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "G"], tie_break="first"), "A")
        self.assertEqual(consensus_mod.call_column_consensus(["G", "A"], tie_break="first"), "G")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "G"], tie_break="n"), "N")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "G"], tie_break="drop"), "")

    def test_depth_3_columns(self) -> None:
        # Single-read insertion (1/3 < 0.5) is omitted.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "-", "-"]), "")
        # Single-read deletion (2/3 >= 0.5) recovers the true base.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "-"]), "A")
        self.assertEqual(consensus_mod.call_column_consensus(["G", "-", "G"]), "G")
        # Clear 2:1 base majority.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "C"]), "A")
        # Ambiguous N does not vote and stays in denominator.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "N", "N"]), "")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "N"]), "A")
        # 2/3 occupancy with 1:1 base tie.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "C", "-"], tie_break="first"), "A")
        self.assertEqual(consensus_mod.call_column_consensus(["-", "C", "A"], tie_break="first"), "C")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "C", "-"], tie_break="n"), "N")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "C", "-"], tie_break="drop"), "")
        # Three-way tie.
        self.assertEqual(consensus_mod.call_column_consensus(["T", "G", "C"], tie_break="first"), "T")
        self.assertEqual(consensus_mod.call_column_consensus(["T", "G", "C"], tie_break="n"), "N")
        self.assertEqual(consensus_mod.call_column_consensus(["T", "G", "C"], tie_break="drop"), "")

    def test_depth_4_columns(self) -> None:
        # Single-read insertion (1/4 < 0.5) is omitted.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "-", "-", "-"]), "")
        # 2/4 identical bases vs 2 gaps: retained at 0.5, omitted at 0.51.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "-", "-"]), "A")
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "A", "-", "-"], min_base_fraction=0.51),
            "",
        )
        # 3/4 occupancy with clear majority and single-read deletion.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "C", "-"]), "A")
        self.assertEqual(consensus_mod.call_column_consensus(["C", "C", "-", "C"]), "C")
        # 2/4 occupancy with 1:1 base tie and 2 gaps.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "C", "-", "-"], tie_break="first"), "A")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "C", "-", "-"], tie_break="n"), "N")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "C", "-", "-"], tie_break="drop"), "")
        # 2:2 base ties preserve order of first appearance under tie_break="first".
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "G", "G"], tie_break="first"), "A")
        self.assertEqual(consensus_mod.call_column_consensus(["G", "A", "A", "G"], tie_break="first"), "G")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "G", "G"], tie_break="n"), "N")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "G", "G"], tie_break="drop"), "")
        # Four-way tie.
        self.assertEqual(consensus_mod.call_column_consensus(["C", "A", "T", "G"], tie_break="first"), "C")
        self.assertEqual(consensus_mod.call_column_consensus(["C", "A", "T", "G"], tie_break="n"), "N")
        self.assertEqual(consensus_mod.call_column_consensus(["C", "A", "T", "G"], tie_break="drop"), "")

    def test_depth_5_and_higher_coverage(self) -> None:
        # N = 5 occupancy boundary: 1/5 and 2/5 omitted, 3/5 and above kept.
        self.assertEqual(consensus_mod.call_column_consensus(["A", "-", "-", "-", "-"]), "")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "-", "-", "-"]), "")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "A", "-", "-"]), "A")
        self.assertEqual(consensus_mod.call_column_consensus(["A", "A", "C", "G", "T"]), "A")
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "A", "C", "C", "-"], tie_break="first"),
            "A",
        )
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "A", "C", "C", "-"], tie_break="n"),
            "N",
        )
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "A", "C", "C", "-"], tie_break="drop"),
            "",
        )
        # Single-read insertion omitted for all N >= 3.
        for depth in (3, 4, 5, 8, 20):
            with self.subTest(depth=depth):
                col = ["A"] + ["-"] * (depth - 1)
                self.assertEqual(consensus_mod.call_column_consensus(col), "")
        # N = 20 with occasional sequencing errors and lowercase input.
        seqs = ["acgtacgt"] * 17 + ["acgtacg-", "acgt-cgt", "tcgtacgt"]
        self.assertEqual(consensus_mod.call_consensus(seqs), "ACGTACGT")

    def test_min_base_fraction_thresholds(self) -> None:
        # 1/4 non-gap occupancy: kept only when threshold <= 0.25.
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "-", "-", "-"], min_base_fraction=0.0),
            "A",
        )
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "-", "-", "-"], min_base_fraction=0.25),
            "A",
        )
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "-", "-", "-"], min_base_fraction=0.26),
            "",
        )
        # All-gap column is still omitted even at min_base_fraction = 0.0.
        self.assertEqual(
            consensus_mod.call_column_consensus(["-", "-", "-"], min_base_fraction=0.0),
            "",
        )
        # Strict 1.0 threshold requires every sequence to carry a valid A/C/G/T base.
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "A", "A", "-"], min_base_fraction=0.75),
            "A",
        )
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "A", "A", "-"], min_base_fraction=1.0),
            "",
        )
        self.assertEqual(
            consensus_mod.call_column_consensus(["A", "A", "A", "C"], min_base_fraction=1.0),
            "A",
        )

    def test_gaps_and_ambiguous_iupac_symbols(self) -> None:
        self.assertEqual(consensus_mod.call_column_consensus(["-", "-", "-"]), "")
        self.assertEqual(consensus_mod.call_column_consensus([".", ".", "-"]), "")
        # Ambiguous IUPAC codes do not vote as A/C/G/T and still count in denominator.
        for code in ("N", "R", "Y", "S", "W", "K", "M"):
            with self.subTest(code=code):
                self.assertEqual(consensus_mod.call_column_consensus(["A", code, code]), "")
                self.assertEqual(consensus_mod.call_column_consensus(["A", "A", code]), "A")
        self.assertEqual(
            consensus_mod.call_consensus(["a-c.g-t", "A-C-G-T", "A-C-G-T"]),
            "ACGT",
        )

    def test_multiline_fasta_parsing_and_crlf(self) -> None:
        lines = [
            "\r\n",
            ">read1 description\r\n",
            "ac\r\n",
            "-g\r\n",
            ">read2\r\n",
            "AC\r\n",
            "TG\r\n",
            ">read3\r\n",
            "AC\r\n",
            "-G\r\n",
        ]
        records = consensus_mod.parse_fasta_lines(lines, source="mock.aln")
        self.assertEqual(
            records,
            [("read1 description", "AC-G"), ("read2", "ACTG"), ("read3", "AC-G")],
        )
        self.assertEqual(consensus_mod.call_consensus([seq for _, seq in records]), "ACG")

    def test_validation_errors(self) -> None:
        with self.assertRaises(ValueError):
            consensus_mod.parse_fasta_lines([], source="empty.aln")
        with self.assertRaises(ValueError):
            consensus_mod.parse_fasta_lines(["ACGT\n", ">r1\n", "ACGT\n"], source="bad.aln")
        with self.assertRaises(ValueError):
            consensus_mod.parse_fasta_lines([">r1\n", ">r2\n", "ACGT\n"], source="empty_rec.aln")
        with self.assertRaises(ValueError):
            consensus_mod.parse_fasta_lines([">r1\n", "ACGT\n", ">r2\n", "ACG\n"], source="uneq.aln")
        with self.assertRaises(ValueError):
            consensus_mod.call_column_consensus([])
        with self.assertRaises(ValueError):
            consensus_mod.call_consensus([])
        with self.assertRaises(ValueError):
            consensus_mod.call_consensus(["", ""])
        with self.assertRaises(ValueError):
            consensus_mod.call_consensus(["ACGT", "ACG"])
        with self.assertRaises(ValueError):
            consensus_mod.call_consensus(["ACGT"], min_base_fraction=-0.1)
        with self.assertRaises(ValueError):
            consensus_mod.call_consensus(["ACGT"], min_base_fraction=1.1)
        with self.assertRaises(ValueError):
            consensus_mod.call_consensus(["ACGT"], min_base_fraction=float("nan"))
        with self.assertRaises(ValueError):
            consensus_mod.call_consensus(["ACGT"], min_base_fraction=True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            consensus_mod.call_consensus(["ACGT"], tie_break="invalid")

    def test_empty_consensus_returns_empty_string_and_blocks_fasta_write(self) -> None:
        # Pure function call_consensus() preserves mathematical empty-string return,
        # while write_consensus_fasta(), CLI, and Snakemake mode all reject empty
        # consensus output without creating a broken FASTA file.
        empty_cases = [
            ("all_gap", [">r1\n---\n", ">r2\n---\n", ">r3\n...\n"], "first", "c_01_cons"),
            ("all_n", [">r1\nNNN\n", ">r2\nNNN\n", ">r3\nNNN\n"], "first", "c_02_cons"),
            ("all_tie_drop", [">r1\nACGT\n", ">r2\nTGCA\n"], "drop", "c_03_cons"),
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            for label, fasta_lines, tie_mode, unit_name in empty_cases:
                with self.subTest(case=label):
                    aln_path = tmp / f"{label}.aln"
                    aln_path.write_text("".join(fasta_lines), encoding="utf-8")
                    records = consensus_mod.read_fasta(aln_path)
                    consensus_seq = consensus_mod.call_consensus(
                        [seq for _, seq in records],
                        tie_break=tie_mode,
                    )
                    self.assertEqual(consensus_seq, "")

                    # Direct write_consensus_fasta guard.
                    direct_out = tmp / f"{label}_direct.fa"
                    with self.assertRaises(ValueError) as ctx:
                        consensus_mod.write_consensus_fasta(direct_out, unit_name, consensus_seq)
                    self.assertIn(unit_name, str(ctx.exception))
                    self.assertFalse(direct_out.exists())

                    # CLI path guard.
                    cli_out = tmp / f"{label}_cli.fa"
                    proc = subprocess.run(
                        [
                            sys.executable,
                            "-B",
                            str(SCRIPT_PATH),
                            "-i",
                            str(aln_path),
                            "-o",
                            str(cli_out),
                            "-n",
                            unit_name,
                            "--tie-break",
                            tie_mode,
                        ],
                        capture_output=True,
                        text=True,
                    )
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertIn("ValueError", proc.stderr)
                    self.assertIn(unit_name, proc.stderr)
                    self.assertFalse(cli_out.exists())

                    # Snakemake script path guard.
                    sm_out = tmp / f"{label}_sm.fa"
                    seg_num = unit_name.split("_")[1]
                    combined = _build_snakemake_7_32_script(
                        input_path=aln_path,
                        output_path=sm_out,
                        contig="c",
                        seg_num=seg_num,
                        params={"min_base_fraction": 0.5, "tie_break": tie_mode},
                    )
                    code = compile(combined, str(SCRIPT_PATH), "exec", dont_inherit=True)
                    with self.assertRaises(ValueError) as sm_ctx:
                        exec(code, {"__name__": "__main__", "__file__": str(SCRIPT_PATH)})
                    self.assertIn(unit_name, str(sm_ctx.exception))
                    self.assertFalse(sm_out.exists())

    def test_output_format_compatible_with_merge_cons_and_merge_mods(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            segs = [
                ("1", [">r1\n", "AC-GT\n", ">r2\n", "ACGGT\n", ">r3\n", "ACGGT\n"]),
                ("2", [">r1\n", "TTAA\n", ">r2\n", "TTAA\n", ">r3\n", "TT-A\n"]),
            ]
            cons_paths: List[Path] = []
            for seg_num, fasta_lines in segs:
                aln_path = tmp / f"test_seg_{seg_num}.aln"
                out_path = tmp / f"test_seg_{seg_num}_cons.fa"
                aln_path.write_text("".join(fasta_lines), encoding="utf-8")
                records = consensus_mod.read_fasta(aln_path)
                seq = consensus_mod.call_consensus([s for _, s in records])
                consensus_mod.write_consensus_fasta(out_path, f"test_{seg_num}_cons", seq)
                cons_paths.append(out_path)

            # Verify strictly single-line FASTA (required by merge_mods_sm.py lines 37-39).
            seg_nums = ("1", "2")
            self.assertEqual(len(seg_nums), len(cons_paths))
            merged_seqs: List[str] = []
            offset = 0
            for seg_num, path in zip(seg_nums, cons_paths):
                raw_lines = path.read_text(encoding="utf-8").splitlines()
                self.assertEqual(len(raw_lines), 2)
                self.assertEqual(raw_lines[0], f">test_{seg_num}_cons")
                merged_seqs.append(raw_lines[1])
                offset += len(raw_lines[1].strip())

            self.assertEqual("".join(merged_seqs), "ACGGTTTAA")
            self.assertEqual(offset, 9)

    def test_cli_end_to_end(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            aln_path = tmp / "unit.aln"
            out_first = tmp / "out_first.fa"
            out_n = tmp / "out_n.fa"
            out_drop = tmp / "out_drop.fa"
            aln_path.write_text(
                ">r1\nAGC\n>r2\nG-C\n>r3\n-GC\n",
                encoding="utf-8",
            )
            for out_path, tie_mode, expected_seq in (
                (out_first, "first", "AGC"),
                (out_n, "n", "NGC"),
                (out_drop, "drop", "GC"),
            ):
                with self.subTest(tie_mode=tie_mode):
                    proc = subprocess.run(
                        [
                            sys.executable,
                            "-B",
                            str(SCRIPT_PATH),
                            "-i",
                            str(aln_path),
                            "-o",
                            str(out_path),
                            "-n",
                            "contigA_01_cons",
                            "--tie-break",
                            tie_mode,
                        ],
                        check=True,
                        capture_output=True,
                        text=True,
                    )
                    self.assertEqual(proc.returncode, 0)
                    self.assertEqual(
                        out_path.read_text(encoding="utf-8"),
                        f">contigA_01_cons\n{expected_seq}\n",
                    )

    def test_snakemake_7_32_preamble_compile_and_exec(self) -> None:
        # Verify our regression harness catches `from __future__ import` after preamble.
        broken_script = (
            "import sys\n"
            "from __future__ import annotations\n"
            "x = 1\n"
        )
        with self.assertRaises(SyntaxError):
            compile(broken_script, "<snakemake_future_check>", "exec", dont_inherit=True)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            aln_path = tmp / "test_seg_03.aln"
            out_path = tmp / "consensus" / "test_seg_03_cons.fa"
            aln_path.write_text(
                ">r1\nac-gT\n>r2\nAC--T\n>r3\nAC-gT\n",
                encoding="utf-8",
            )
            combined_source = _build_snakemake_7_32_script(
                input_path=aln_path,
                output_path=out_path,
                contig="test-tel",
                seg_num="03",
                params={"min_base_fraction": 0.5, "tie_break": "first"},
            )
            code = compile(combined_source, str(SCRIPT_PATH), "exec", dont_inherit=True)
            namespace = {"__name__": "__main__", "__file__": str(SCRIPT_PATH)}
            exec(code, namespace)
            self.assertEqual(
                out_path.read_text(encoding="utf-8"),
                ">test-tel_03_cons\nACGT\n",
            )


if __name__ == "__main__":
    unittest.main()

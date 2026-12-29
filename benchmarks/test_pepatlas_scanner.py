#!/usr/bin/env python3
"""Comprehensive unit and CLI tests for the Four-Gate biophysical secretome scanner (ISMB/ECCB 2027)."""
from __future__ import annotations

import json
import os
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from pepatlas_scanner import evaluate_sequence, parse_fasta

BENCH_DIR = Path(__file__).resolve().parent


def resolve_repo_dir() -> Path | None:
    """Resolve EvoCardioGI-PepAtlas repository root without hardcoded developer paths."""
    env_p = os.environ.get("PEPATLAS_REPO_DIR")
    candidates = [
        Path(env_p) if env_p else None,
        BENCH_DIR.parent,
        BENCH_DIR,
        BENCH_DIR.parent.parent / "EvoCardioGI_PepAtlas_v2_0_Deploy" / "github_pages_repo",
    ]
    for cand in candidates:
        if cand is not None and (cand / "pepatlas.sqlite").exists():
            return cand
    return None


class TestPepAtlasScanner(unittest.TestCase):
    def test_mitochondrial_leader_rejected_gate1(self):
        seq = "MRALRRLLRRLLRRAARRLLASVGKKGLPKVSGSAATQPLKAGV"
        res = evaluate_sequence("MTP_TEST", seq)
        self.assertTrue(res.valid)
        self.assertGreaterEqual(res.n_arg, 5)
        self.assertEqual(res.n_acid, 0)
        self.assertFalse(res.g1)
        self.assertFalse(res.pass_all)

    def test_soluble_classical_signal_passes(self):
        seq = "MKLLLLLLLLVLLLVLLAASAQEKDPSTGSDSEEQKRNLKPEDG"
        res = evaluate_sequence("SP_TEST", seq)
        self.assertTrue(res.valid)
        self.assertTrue(res.g1 and res.g2 and res.g3 and res.len_ok and res.pass_all)
        self.assertTrue(len(res.fam20c) >= 1)

    def test_mature_tm_helix_rejected_gate3(self):
        seq = "MKLLLLLLLLVLLLVLLAASAQEKDPSTGQEKDPSTGQEKDPLILVFILIVLAIVLLIVLFKRNLKPEDG"
        res = evaluate_sequence("TM_TEST", seq)
        self.assertTrue(res.valid)
        self.assertTrue(res.g2)
        self.assertFalse(res.g3)
        self.assertGreaterEqual(res.tm_count, 1)
        self.assertFalse(res.pass_all)

    def test_short_mature_chain_rejected_gate3(self):
        seq = "MKLLLLLLLLVLLLVLLAASAQEKDP"
        res = evaluate_sequence("SHORT_TEST", seq)
        self.assertTrue(res.valid)
        self.assertFalse(res.g3)
        self.assertFalse(res.pass_all)

    def test_length_boundaries_and_invalid_input(self):
        self.assertFalse(evaluate_sequence("EMPTY", "").valid)
        self.assertFalse(evaluate_sequence("BADCH", "MKLLLLLLLLVLLLVLLAASAQ123$").valid)
        self.assertFalse(evaluate_sequence("TOO_SHORT", "MKLLLLLLLLVLLLV").valid)
        self.assertFalse(evaluate_sequence("TOO_LONG", "M" + "Q" * 204).valid)
        res_150 = evaluate_sequence("LONG_150", "MKLLLLLLLLVLLLVLLAASA" + "QEKDP" * 26)
        self.assertTrue(res_150.valid)
        self.assertFalse(res_150.len_ok)
        self.assertFalse(res_150.pass_all)

    def test_dna_and_rna_translation_and_nearcognate(self):
        # ATG-initiated DNA encoding MKLLLLLLLLVLLLVLLAASAQEKDPSTGSDSEEQKRNLKPEDG (44 aa)
        dna = (
            "ATGAAGCTGCTGCTGCTGCTGCTGCTGGTGCTGCTGCTGGTGCTGCTGGCCGCCAGCGCC"
            "CAGGAGAAGGACCCCAGCACCGGCAGCGACAGCGAGGAGCAGAAGAGGAACCTGAAGCCCGAGGACGGCTGA"
        )
        r_dna = evaluate_sequence("DNA_WT", dna)
        self.assertTrue(r_dna.valid)
        self.assertEqual(r_dna.input_mode, "DNA->AA")
        self.assertEqual(r_dna.start_codon, "ATG")
        self.assertTrue(r_dna.pass_all)

        rna = dna.replace("T", "U")
        r_rna = evaluate_sequence("RNA_WT", rna)
        self.assertEqual(r_rna.input_mode, "RNA->AA")
        self.assertEqual(r_rna.seq, r_dna.seq)

        # Near-cognate CTG start fallback when no ATG ORF exists
        dna_ctg = "CTG" + dna[3:]
        r_ctg = evaluate_sequence("CTG_NEAR", dna_ctg)
        self.assertEqual(r_ctg.start_codon, "CTG")
        self.assertTrue(r_ctg.seq.startswith("M"))

    def test_parse_fasta_multirecord_and_bare_header(self):
        fa = ">\nMKLLLLLLLLVLLLVLLAASAQEKDPSTGSDSEEQKRNLKPEDG\n>PEP_2 extra desc\nMKLLLLLLLLVLLLVLLAASAQEKDPSTGSDSEEQKRNLKPEDG\n"
        recs = parse_fasta(fa)
        self.assertEqual(len(recs), 2)
        self.assertEqual(recs[0][0], "Query_1")
        self.assertEqual(recs[1][0], "PEP_2")

    def test_cli_positional_and_flagged_modes(self):
        fa_body = ">CLI_SP\nMKLLLLLLLLVLLLVLLAASAQEKDPSTGSDSEEQKRNLKPEDG\n"
        with tempfile.TemporaryDirectory() as td:
            fa_p = Path(td) / "in.fa"
            j1 = Path(td) / "out1.json"
            j2 = Path(td) / "out2.json"
            c2 = Path(td) / "out2.csv"
            fa_p.write_text(fa_body, encoding="utf-8")

            p1 = subprocess.run(
                [sys.executable, str(BENCH_DIR / "pepatlas_scanner.py"), str(fa_p), "--out-json", str(j1)],
                capture_output=True, text=True, check=True,
            )
            self.assertIn("1 passed", p1.stdout)
            d1 = json.loads(j1.read_text())
            self.assertEqual(len(d1), 1)
            self.assertTrue(d1[0]["pass_all"])

            p2 = subprocess.run(
                [sys.executable, str(BENCH_DIR / "pepatlas_scanner.py"), "--fasta", str(fa_p),
                 "--json-out", str(j2), "--csv-out", str(c2), "--kd8", "1.48", "--kd19", "1.60"],
                capture_output=True, text=True, check=True,
            )
            self.assertEqual(json.loads(j2.read_text()), d1)
            self.assertTrue(c2.exists() and "CLI_SP" in c2.read_text())

    def test_catalog_db_and_js_parity_when_repo_present(self):
        repo = resolve_repo_dir()
        if repo is None:
            self.fail(
                "pepatlas.sqlite not found. Set PEPATLAS_REPO_DIR or place benchmarks inside the repository root."
            )
        con = sqlite3.connect(repo / "pepatlas.sqlite")
        n = con.execute("SELECT COUNT(*) FROM peptide").fetchone()[0]
        con.close()
        self.assertEqual(n, 1258)

        b3_path = BENCH_DIR / "bench3_scanner_eval.json"
        if b3_path.exists():
            b3 = json.loads(b3_path.read_text())
            self.assertEqual(b3["cross_language_parity"]["exact_parity_count"], 1258)
            self.assertEqual(b3["cross_language_parity"]["n_peptides"], 1258)
            self.assertEqual(b3["cross_language_parity"]["exact_parity_pct"], 100.0)


if __name__ == "__main__":
    unittest.main()

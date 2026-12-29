#!/usr/bin/env python3
"""
Standalone, zero-dependency Python mirror of the EvoCardioGI-PepAtlas Four-Gate
Biophysical Secretome & AlphaFold Kinome SLiM Scanner + Auto-"5+1" Construct Designer.

Implements exact algorithmic parity with `analysis.js::evaluateOneSequence` (v2.3.0):
  - Gate 1 (Anti-mTP): Rejects arginine-rich mitochondrial transit peptides
    (N-terminal 24 aa with >=5 Arg and 0 Asp/Glu).
  - Gate 2 (SP h-core + cleavage): Sliding 8-aa Kyte-Doolittle hydrophobic core
    max_KD8 >= 1.48 across residues [2, min(33, L-8)), plus heuristic (-3, -1)
    von Heijne cleavage-site scan across [max(13, best_h+8), min(38, L-12)].
  - Gate 3 (Soluble Mature Chain, TM = 0): Max 19-aa Kyte-Doolittle hydropathy
    < 1.60 across the cleaved mature peptide and mature_len >= 12 aa.
  - Length Gate: Precursor length in [24, 140] aa (scan window [20, 200] aa).
  - Gate 4 (Kinome SLiMs): Overlapping lookahead detection of FAM20C (S-x-[E/D]),
    MAPK D-motif, CDK RxL, AGC/CAMK, and CMGC ([S/T]P) short linear motifs.
  - Auto-"5+1" Designer: Human codon-optimized Kozak-WT, Delta-ATG, Delta-SP
    3xFlag-HiBiT CDSs and canonical tryptic PRM-MS target peptide selection.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import List, Optional, Tuple

KD_MAP = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

CODON_STD = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA_TO_OPT_CODON = {
    "A": "GCC", "R": "CGG", "N": "AAC", "D": "GAC", "C": "TGC", "Q": "CAG", "E": "GAG",
    "G": "GGC", "H": "CAC", "I": "ATC", "L": "CTG", "K": "AAG", "M": "ATG", "F": "TTC",
    "P": "CCC", "S": "AGC", "T": "ACC", "W": "TGG", "Y": "TAC", "V": "GTG",
}

FLAG3_HIBIT_NT = (
    "GGCAGCAGCGGCGACTACAAGGACCACGACGGCGACTACAAGGACCACGACATCGACTACAAGGACGACGACGACAAG"
    "GGCAGCAGCGGCGTGAGCGGCTGGCGGCTGTTCAAGAAGATCAGCTGA"
)

SLIM_PATTERNS = {
    "fam20c": re.compile(r"(?=(S.[ED]))"),
    "dmotif": re.compile(r"(?=([KR]{2,4}.{1,6}[LIVM].[LIVMF]))"),
    "rxl": re.compile(r"(?=([RK].L.{0,1}[FYLIVMP]))"),
    "agc": re.compile(r"(?=((?:[RK].[RK]..[ST]|[RK].{2}[ST])))"),
    "cmgc": re.compile(r"(?=([ST]P))"),
}

TRYPTIC_SPLIT_RE = re.compile(r"(?<=[KR])(?!P)")


def translate_longest_orf(dna: str) -> Tuple[str, str]:
    starts = ("ATG", "CTG", "GTG", "TTG")
    best_atg: Optional[Tuple[str, str]] = None
    best_near: Optional[Tuple[str, str]] = None
    n = len(dna)
    for frame in range(3):
        for i in range(frame, n - 2, 3):
            cod = dna[i : i + 3]
            if cod not in starts:
                continue
            pep_chars = []
            for j in range(i, n - 2, 3):
                c = dna[j : j + 3]
                aa = CODON_STD.get(c, "X")
                if aa == "*":
                    break
                pep_chars.append("M" if (j == i and cod != "ATG") else aa)
            pep = "".join(pep_chars)
            if cod == "ATG":
                if best_atg is None or len(pep) > len(best_atg[0]):
                    best_atg = (pep, cod)
            else:
                if best_near is None or len(pep) > len(best_near[0]):
                    best_near = (pep, cod)
    if best_atg and len(best_atg[0]) >= 20:
        return best_atg
    if best_near and len(best_near[0]) >= 20:
        return best_near
    if best_atg:
        return best_atg
    if best_near:
        return best_near
    pep_chars = []
    for i in range(0, n - 2, 3):
        aa = CODON_STD.get(dna[i : i + 3], "X")
        if aa == "*":
            break
        pep_chars.append(aa)
    return "".join(pep_chars), dna[:3]


def compute_mature_tm_stats(seq: str, cpos: int, kd19_thresh: float = 1.60) -> Tuple[float, int, int]:
    mat = seq[max(0, cpos) :]
    mlen = len(mat)
    if mlen == 0:
        return 0.0, 0, 0
    max_kd19 = -9.0
    tm_count = 0
    in_tm = False
    if mlen >= 19:
        for i in range(0, mlen - 18):
            s = 0.0
            for k in range(19):
                s += KD_MAP.get(mat[i + k], 0.0)
            avg = s / 19.0
            if avg > max_kd19:
                max_kd19 = avg
            if avg >= kd19_thresh:
                if not in_tm:
                    tm_count += 1
                    in_tm = True
            else:
                in_tm = False
    else:
        s = 0.0
        for ch in mat:
            s += KD_MAP.get(ch, 0.0)
        max_kd19 = s / float(mlen)
        if max_kd19 >= kd19_thresh:
            tm_count = 1
    return max_kd19, tm_count, mlen


def match_overlapping(seq: str, pat: re.Pattern) -> List[str]:
    return [f"{m.group(1)}@{m.start() + 1}" for m in pat.finditer(seq) if m.group(1)]


@dataclass
class ScanResult:
    id: str
    valid: bool
    msg: str = ""
    input_mode: str = "AA"
    start_codon: str = "ATG"
    seq: str = ""
    length: int = 0
    cpos: int = 0
    mat: str = ""
    mat_len: int = 0
    g1: bool = False
    n_arg: int = 0
    n_acid: int = 0
    g2: bool = False
    max_kd8: float = -9.0
    g3: bool = False
    max_mat_kd19: float = -9.0
    tm_count: int = 0
    len_ok: bool = False
    pass_all: bool = False
    fam20c: List[str] = field(default_factory=list)
    dmotif: List[str] = field(default_factory=list)
    rxl: List[str] = field(default_factory=list)
    agc: List[str] = field(default_factory=list)
    cmgc: List[str] = field(default_factory=list)
    opt_cds: str = ""
    datg_cds: str = ""
    dsp_cds: str = ""
    tryptic: str = ""


def evaluate_sequence(
    seq_id: str,
    raw: str,
    kd8_thresh: float = 1.48,
    kd19_thresh: float = 1.60,
) -> ScanResult:
    cleaned = re.sub(r"[\s\d-]+", "", str(raw or "").upper()).rstrip("*")
    if not cleaned:
        return ScanResult(id=seq_id, valid=False, msg="Empty sequence body")
    if re.search(r"[^A-Z]", cleaned):
        return ScanResult(id=seq_id, valid=False, msg="Non-alphabetic characters detected")

    input_mode = "AA"
    start_codon = "ATG"
    seq = cleaned
    if re.fullmatch(r"[ATCGUN]+", cleaned) and len(cleaned) >= 30:
        input_mode = "RNA->AA" if "U" in cleaned else "DNA->AA"
        dna = cleaned.replace("U", "T")
        seq, start_codon = translate_longest_orf(dna)
    else:
        if re.search(r"[^ACDEFGHIKLMNPQRSTVWY]", seq):
            return ScanResult(id=seq_id, valid=False, msg="Invalid amino-acid letters detected")

    L = len(seq)
    if L < 20 or L > 200:
        return ScanResult(id=seq_id, valid=False, msg=f"Length {L} aa outside [20, 200] window")

    n24 = seq[:24]
    n_arg = n24.count("R")
    n_acid = n24.count("D") + n24.count("E")
    g1 = not (n_arg >= 5 and n_acid == 0)

    max_kd = -9.0
    best_h = 3
    for i in range(2, min(33, L - 8)):
        s = 0.0
        for k in range(8):
            s += KD_MAP.get(seq[i + k], 0.0)
        avg = s / 8.0
        if avg > max_kd:
            max_kd = avg
            best_h = i

    best_pos = min(L - 10, best_h + 11)
    for c in range(max(13, best_h + 8), min(38, L - 12) + 1):
        if seq[c - 1] in "AGSTCV" and seq[c - 3] in "AGSTCVL":
            best_pos = c
            break
    g2 = max_kd >= kd8_thresh

    mat = seq[best_pos:]
    max_kd19, tm_count, mat_len = compute_mature_tm_stats(seq, best_pos, kd19_thresh=kd19_thresh)
    g3 = (max_kd19 < kd19_thresh) and (mat_len >= 12)
    len_ok = 24 <= L <= 140
    pass_all = g1 and g2 and g3 and len_ok

    fam20c = match_overlapping(mat, SLIM_PATTERNS["fam20c"])
    dmotif = match_overlapping(mat, SLIM_PATTERNS["dmotif"])
    rxl = match_overlapping(mat, SLIM_PATTERNS["rxl"])
    agc = match_overlapping(mat, SLIM_PATTERNS["agc"])
    cmgc = match_overlapping(mat, SLIM_PATTERNS["cmgc"])

    opt_cds = "GCCACC" + "".join(AA_TO_OPT_CODON.get(a, "GCC") for a in seq) + FLAG3_HIBIT_NT
    datg_cds = re.sub(r"^GCCACCATG", "GCCACCATT", opt_cds)
    dsp_cds = "GCCACCATG" + "".join(AA_TO_OPT_CODON.get(a, "GCC") for a in mat) + FLAG3_HIBIT_NT
    tryptic_list = [f for f in TRYPTIC_SPLIT_RE.split(mat) if 7 <= len(f) <= 22]
    tryptic = tryptic_list[0] if tryptic_list else ""

    return ScanResult(
        id=seq_id, valid=True, input_mode=input_mode, start_codon=start_codon,
        seq=seq, length=L, cpos=best_pos, mat=mat, mat_len=mat_len,
        g1=g1, n_arg=n_arg, n_acid=n_acid, g2=g2, max_kd8=max_kd,
        g3=g3, max_mat_kd19=max_kd19, tm_count=tm_count, len_ok=len_ok,
        pass_all=pass_all, fam20c=fam20c, dmotif=dmotif, rxl=rxl, agc=agc, cmgc=cmgc,
        opt_cds=opt_cds, datg_cds=datg_cds, dsp_cds=dsp_cds, tryptic=tryptic,
    )


def parse_fasta(text: str) -> List[Tuple[str, str]]:
    entries: List[Tuple[str, str]] = []
    cur_id = "Query_1"
    cur_seq: List[str] = []
    for ln in text.splitlines():
        t = ln.strip()
        if not t:
            continue
        if t.startswith(">"):
            if cur_seq:
                entries.append((cur_id, "".join(cur_seq)))
            parts = t[1:].strip().split()
            cur_id = parts[0] if parts else f"Query_{len(entries) + 1}"
            cur_seq = []
        else:
            cur_seq.append(t)
    if cur_seq:
        entries.append((cur_id, "".join(cur_seq)))
    return entries


def main() -> None:
    ap = argparse.ArgumentParser(description="EvoCardioGI-PepAtlas Four-Gate Biophysical Secretome & Kinome SLiM CLI")
    ap.add_argument("fasta_pos", nargs="?", type=Path, default=None, help="Input FASTA file (DNA, RNA, or AA)")
    ap.add_argument("--fasta", dest="fasta_opt", type=Path, default=None, help="Input FASTA file (alias for positional argument)")
    ap.add_argument("--out-csv", "--csv-out", dest="out_csv", type=Path, default=None, help="Optional CSV output path")
    ap.add_argument("--out-json", "--json-out", dest="out_json", type=Path, default=None, help="Optional JSON output path")
    ap.add_argument("--kd8", type=float, default=1.48, help="Gate 2 min 8-aa Kyte-Doolittle h-core threshold (default: 1.48)")
    ap.add_argument("--kd19", type=float, default=1.60, help="Gate 3 max 19-aa mature TM threshold (default: 1.60)")
    args = ap.parse_args()

    fasta_path = args.fasta_opt or args.fasta_pos
    if fasta_path is None:
        ap.error("An input FASTA path is required (positional or via --fasta).")

    entries = parse_fasta(fasta_path.read_text(encoding="utf-8"))
    results = [evaluate_sequence(eid, raw, kd8_thresh=args.kd8, kd19_thresh=args.kd19) for eid, raw in entries]
    if args.out_json:
        args.out_json.write_text(json.dumps([asdict(r) for r in results], indent=2), encoding="utf-8")
    if args.out_csv:
        fields = [
            "id", "valid", "input_mode", "length", "g1", "g2", "max_kd8", "cpos",
            "mat_len", "g3", "max_mat_kd19", "tm_count", "pass_all", "tryptic",
        ]
        with args.out_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            for r in results:
                d = asdict(r)
                w.writerow({k: d[k] for k in fields})
    n_pass = sum(1 for r in results if r.pass_all)
    print(f"Scanned {len(results)} sequences: {n_pass} passed all 4 soluble SEP gates.")


if __name__ == "__main__":
    main()

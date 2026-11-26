#!/usr/bin/env python3
"""
ONT amplicon demultiplexer with sample-signature logic.

Logic:
  sample map row defines one valid signature:
    sample = f_index + r_index + primer_f_name + primer_r_name

This script intentionally processes ONE already prepared FASTQ chunk.
It does not collect FASTQ directories and does not split FASTQs; the parent pipeline does that.

For each read in the current QualityEngine:
  1. reuse monitor exact primer hits and exact index calls when supplied
  2. search for missing primers using bounded Edlib alignments
  3. require compatible primer pairs before searching nearby indices
  4. score unique physical index candidates with Hamming-only evidence
  5. join expected sample signatures and compare sample-level evidence
  6. optionally remove primers and normalize orientation during export

No individual-index exclusion or index Levenshtein correction.
Legacy helper functions remain for compatibility; QualityEngine is primer-first.
Relative confidence is conditional on discovered candidates, not calibrated
biological accuracy. Chimera detection is outside the scope of this module.
"""
#smth
import math
import re
import argparse
import csv
import gzip
import json
import sys
from pathlib import Path
from collections import defaultdict, Counter, OrderedDict
from itertools import combinations, product
import edlib

IUPAC = {
    "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"},
    "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"G", "C"}, "W": {"A", "T"},
    "K": {"G", "T"}, "M": {"A", "C"}, "B": {"C", "G", "T"},
    "D": {"A", "G", "T"}, "H": {"A", "C", "T"}, "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
}

COMP = str.maketrans(
    "ACGTNRYWSKMBDHVacgtnrywskmbdhv",
    "TGCANYRWSMKVHDBtgcanyrwsmkvhdb",
)


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1].upper()


def expand_iupac(seq: str, max_variants: int = 4096):
    seq = seq.strip().upper()
    variants = [""]
    for ch in seq:
        if ch not in IUPAC:
            raise ValueError(f"Unsupported IUPAC symbol: {ch} in sequence {seq}")
        new_variants = []
        for prefix in variants:
            for base in sorted(IUPAC[ch]):
                new_variants.append(prefix + base)
                if len(new_variants) > max_variants:
                    raise ValueError(f"Too many variants generated from degenerate sequence: {seq}")
        variants = new_variants
    return variants


def safe_half_distance(x):
    if x is None:
        return 0
    return max(0, (x - 1) // 2)


def hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        raise ValueError("Hamming distance requires equal lengths")
    return sum(x != y for x, y in zip(a, b))


def levenshtein(a: str, b: str) -> int:
    return edlib.align(a, b, mode="NW", task="distance")["editDistance"]


def iupac_overlap(ch1: str, ch2: str) -> bool:
    s1 = IUPAC.get(ch1.upper())
    s2 = IUPAC.get(ch2.upper())
    if s1 is None or s2 is None:
        raise ValueError(f"Unsupported IUPAC symbol in comparison: {ch1} vs {ch2}")
    return bool(s1 & s2)


def iupac_hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        raise ValueError("IUPAC-aware Hamming distance requires equal lengths")
    return sum(0 if iupac_overlap(x, y) else 1 for x, y in zip(a.upper(), b.upper()))


def iupac_levenshtein(a: str, b: str) -> int:
    a = a.upper()
    b = b.upper()
    n = len(a)
    m = len(b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        dp[i][0] = i
    for j in range(m + 1):
        dp[0][j] = j
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            sub_cost = 0 if iupac_overlap(a[i - 1], b[j - 1]) else 1
            dp[i][j] = min(
                dp[i - 1][j] + 1,
                dp[i][j - 1] + 1,
                dp[i - 1][j - 1] + sub_cost,
            )
    return dp[n][m]


def compute_competition_thresholds_plain(expected_sequences):
    expected_sequences = sorted(set(x.upper() for x in expected_sequences if x))
    model = {}
    for seq in expected_sequences:
        nearest_h = None
        nearest_l = None
        seq_variants = [seq, revcomp(seq)]
        for other in expected_sequences:
            if other == seq:
                continue
            other_variants = [other, revcomp(other)]
            for a in seq_variants:
                for b in other_variants:
                    l = levenshtein(a, b)
                    nearest_l = l if nearest_l is None or l < nearest_l else nearest_l
                    if len(a) == len(b):
                        h = hamming(a, b)
                        nearest_h = h if nearest_h is None or h < nearest_h else nearest_h
        model[seq] = {
            "nearest_competing_hamming": nearest_h,
            "nearest_competing_levenshtein": nearest_l,
            "allowed_hamming": safe_half_distance(nearest_h),
            "allowed_levenshtein": safe_half_distance(nearest_l),
        }
    return model


def compute_competition_thresholds_iupac(expected_sequences):
    expected_sequences = sorted(set(x.upper() for x in expected_sequences if x))
    model = {}
    for seq in expected_sequences:
        nearest_h = None
        nearest_l = None
        seq_variants = [seq, revcomp(seq)]
        for other in expected_sequences:
            if other == seq:
                continue
            other_variants = [other, revcomp(other)]
            for a in seq_variants:
                for b in other_variants:
                    l = iupac_levenshtein(a, b)
                    nearest_l = l if nearest_l is None or l < nearest_l else nearest_l
                    if len(a) == len(b):
                        h = iupac_hamming(a, b)
                        nearest_h = h if nearest_h is None or h < nearest_h else nearest_h
        model[seq] = {
            "nearest_competing_hamming": nearest_h,
            "nearest_competing_levenshtein": nearest_l,
            "allowed_hamming": safe_half_distance(nearest_h),
            "allowed_levenshtein": safe_half_distance(nearest_l),
        }
    return model


def load_primers_tsv(path: str):
    """Load primer-pair TSV with or without a header.

    Headered files must provide:
        gene_f_primer, f_seq, gene_r_primer, r_seq

    Headerless files are interpreted in this fixed 4-column order:
        gene_f_primer, f_seq, gene_r_primer, r_seq
    """
    rows = []

    with open(path, newline="") as fh:
        raw_rows = [
            row for row in csv.reader(fh, delimiter="	")
            if row and any(cell.strip() for cell in row)
        ]

    if not raw_rows:
        raise ValueError(f"Primer TSV is empty: {path}")

    first = [x.strip() for x in raw_rows[0]]
    first_lower = [x.lower() for x in first]

    required_names = {"gene_f_primer", "f_seq", "gene_r_primer", "r_seq"}
    has_header = required_names.issubset(set(first_lower))

    if has_header:
        fieldnames = first
        lower_to_original = {x.lower(): x for x in fieldnames}

        cols = {
            "gene_f_primer": lower_to_original["gene_f_primer"],
            "f_seq": lower_to_original["f_seq"],
            "gene_r_primer": lower_to_original["gene_r_primer"],
            "r_seq": lower_to_original["r_seq"],
        }

        data_rows = raw_rows[1:]
        for i, values in enumerate(data_rows, start=2):
            if len(values) != len(fieldnames):
                raise ValueError(
                    f"Primer TSV line {i} has {len(values)} columns, "
                    f"but header has {len(fieldnames)}."
                )
            row = dict(zip(fieldnames, values))

            f_name = row[cols["gene_f_primer"]].strip()
            f_seq = row[cols["f_seq"]].strip().upper()
            r_name = row[cols["gene_r_primer"]].strip()
            r_seq = row[cols["r_seq"]].strip().upper()

            f_variants = expand_iupac(f_seq)
            r_variants = expand_iupac(r_seq)

            rows.append({
                "pair_id": f"pair_{len(rows) + 1}",
                "pair_label": f"{f_name}__{r_name}",
                "primer_f_name": f_name,
                "f_seq": f_seq,
                "primer_r_name": r_name,
                "r_seq": r_seq,
                "f_variants": f_variants,
                "f_variants_rc": [revcomp(x) for x in f_variants],
                "r_variants": r_variants,
                "r_variants_rc": [revcomp(x) for x in r_variants],
            })

    else:
        for i, values in enumerate(raw_rows, start=1):
            values = [x.strip() for x in values]
            if len(values) != 4:
                raise ValueError(
                    f"Headerless primer TSV must contain exactly 4 tab-separated "
                    f"columns in order: gene_f_primer, f_seq, gene_r_primer, r_seq. "
                    f"Line {i} has {len(values)} columns: {values}"
                )

            f_name, f_seq, r_name, r_seq = values
            f_seq = f_seq.upper()
            r_seq = r_seq.upper()

            f_variants = expand_iupac(f_seq)
            r_variants = expand_iupac(r_seq)

            rows.append({
                "pair_id": f"pair_{len(rows) + 1}",
                "pair_label": f"{f_name}__{r_name}",
                "primer_f_name": f_name,
                "f_seq": f_seq,
                "primer_r_name": r_name,
                "r_seq": r_seq,
                "f_variants": f_variants,
                "f_variants_rc": [revcomp(x) for x in f_variants],
                "r_variants": r_variants,
                "r_variants_rc": [revcomp(x) for x in r_variants],
            })

    if not rows:
        raise ValueError("No primer pairs loaded from primer TSV")

    f_model = compute_competition_thresholds_iupac([x["f_seq"] for x in rows])
    r_model = compute_competition_thresholds_iupac([x["r_seq"] for x in rows])

    for row in rows:
        row["f_threshold"] = f_model[row["f_seq"]]
        row["r_threshold"] = r_model[row["r_seq"]]
        row["f_threshold"]["effective_allowed_levenshtein"] = min(
            len(row["f_seq"]) // 10,
            row["f_threshold"]["allowed_levenshtein"],
        )
        row["r_threshold"]["effective_allowed_levenshtein"] = min(
            len(row["r_seq"]) // 10,
            row["r_threshold"]["allowed_levenshtein"],
        )

    return rows


def load_sample_map_tsv(path: str):
    """Load sample map with or without a header.

    Headered files may use aliases for sample/primer/index column names.

    Headerless files are interpreted in this fixed 5-column order:
        sample, primer_f_name, primer_r_name, f_index, r_index

    This preserves compatibility with legacy files such as:
        S1517_054_15_4_4_NN  NEX_NC1_F  NEX_NC2_R  ATACATCACA  TCTCCATTGA
    """
    rows = []

    with open(path, newline="") as fh:
        raw_rows = [
            row for row in csv.reader(fh, delimiter="	")
            if row and any(cell.strip() for cell in row)
        ]

    if not raw_rows:
        raise ValueError(f"Sample map TSV is empty: {path}")

    first = [x.strip() for x in raw_rows[0]]
    first_lower = [x.lower() for x in first]

    sample_aliases = {"sample", "sample_name", "sampleid", "sample_id"}
    pf_aliases = {
        "primer_f_name", "forward_primer_name", "gene_f_primer",
        "f_primer", "forward_primer",
    }
    pr_aliases = {
        "primer_r_name", "reverse_primer_name", "gene_r_primer",
        "r_primer", "reverse_primer",
    }

    # Treat the first row as a header only when it looks like the expected
    # schema. Otherwise treat it as the first data row.
    has_header = (
        any(x in sample_aliases for x in first_lower)
        and any(x in pf_aliases for x in first_lower)
        and any(x in pr_aliases for x in first_lower)
    )

    if not has_header:
        for line_no, values in enumerate(raw_rows, start=1):
            values = [x.strip() for x in values]
            if len(values) != 5:
                raise ValueError(
                    f"Headerless sample map must contain exactly 5 tab-separated "
                    f"columns in order: sample, primer_f_name, primer_r_name, "
                    f"f_index, r_index. Line {line_no} has {len(values)} columns: "
                    f"{values}"
                )

            sample, primer_f_name, primer_r_name, f_index, r_index = values
            if not sample:
                continue

            rows.append({
                "sample": sample,
                "primer_f_name": primer_f_name,
                "primer_r_name": primer_r_name,
                "f_index": f_index.upper(),
                "r_index": r_index.upper(),
            })

    else:
        fieldnames = first
        lower_to_original = {x.lower(): x for x in fieldnames}

        def pick(*names):
            for name in names:
                if name.lower() in lower_to_original:
                    return lower_to_original[name.lower()]
            return None

        sample_col = pick("sample", "sample_name", "sampleid", "sample_id")
        pf_col = pick(
            "primer_f_name", "forward_primer_name", "gene_f_primer",
            "f_primer", "forward_primer",
        )
        pr_col = pick(
            "primer_r_name", "reverse_primer_name", "gene_r_primer",
            "r_primer", "reverse_primer",
        )
        fidx_col = pick("f_index", "forward_index", "f_idx", "forward_idx")
        ridx_col = pick("r_index", "reverse_index", "r_idx", "reverse_idx")

        missing = []
        if sample_col is None:
            missing.append("sample")
        if pf_col is None:
            missing.append("primer_f_name")
        if pr_col is None:
            missing.append("primer_r_name")
        if missing:
            raise ValueError(
                f"Sample map missing required columns {missing}. Found: {fieldnames}"
            )

        if fidx_col is None or ridx_col is None:
            if len(fieldnames) < 5:
                raise ValueError(
                    "Sample map has no f_index/r_index headers and fewer than "
                    "5 columns; cannot infer last-two index columns."
                )
            fidx_col = fieldnames[-2]
            ridx_col = fieldnames[-1]

        for line_no, values in enumerate(raw_rows[1:], start=2):
            if len(values) != len(fieldnames):
                raise ValueError(
                    f"Sample map line {line_no} has {len(values)} columns, "
                    f"but header has {len(fieldnames)}."
                )
            row = dict(zip(fieldnames, values))
            sample = row[sample_col].strip()
            if not sample:
                continue
            rows.append({
                "sample": sample,
                "primer_f_name": row[pf_col].strip(),
                "primer_r_name": row[pr_col].strip(),
                "f_index": row[fidx_col].strip().upper(),
                "r_index": row[ridx_col].strip().upper(),
            })

    if not rows:
        raise ValueError("No rows loaded from sample map TSV")
    return rows


def build_index_rows_from_sample_map(sample_rows):
    """Derive index model from the indices actually used in SAMPLE_MAP.

    This version intentionally uses only SAMPLE_MAP f_index and r_index values,
    so the allowed Hamming mismatch is based on the current run design.
    """
    pair_seen = set()
    rows = []
    for row in sample_rows:
        f_idx = row["f_index"].strip().upper()
        r_idx = row["r_index"].strip().upper()
        if not f_idx or not r_idx:
            continue
        key = (f_idx, r_idx)
        if key in pair_seen:
            continue
        pair_seen.add(key)
        rows.append({
            "index_name": f"idx_{len(rows) + 1}",
            "f_index": f_idx,
            "r_index": r_idx,
        })

    if not rows:
        raise ValueError("No index pairs could be derived from SAMPLE_MAP")

    # No individual-index exclusion or quadratic index comparisons.
    for row in rows:
        for side in ('f', 'r'):
            seq = row[side + '_index']
            if not seq or set(seq) - set('ACGT'):
                raise ValueError('Indices must be nonempty ACGT sequences')
            row[side + '_threshold'] = {"nearest_competing_hamming": None,
                "nearest_competing_levenshtein": None, "allowed_hamming": 1}

    return rows


def build_sample_signatures(sample_rows):
    return [{
        "sample": row["sample"],
        "primer_f_name": row["primer_f_name"],
        "primer_r_name": row["primer_r_name"],
        "f_index": row["f_index"],
        "r_index": row["r_index"],
    } for row in sample_rows]


def write_json(obj, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2)


def read_fastq(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        while True:
            h = fh.readline().rstrip("\n")
            if not h:
                break
            seq = fh.readline().rstrip("\n")
            plus = fh.readline()
            qual = fh.readline().rstrip("\n")
            if not qual:
                break
            yield h, seq, qual


class FastqWriter:
    def __init__(self, path, append=False, compresslevel=1):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        if str(self.path).endswith(".gz"):
            self.handle = gzip.open(
                self.path,
                "at" if append else "wt",
                compresslevel=compresslevel,
            )
        else:
            self.handle = open(self.path, "a" if append else "w")

    def write(self, h, seq, qual):
        self.handle.write(f"{h}\n{seq}\n+\n{qual}\n")

    def close(self):
        self.handle.close()


def write_dynamic_tsv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        with open(path, "w") as fh:
            fh.write("")
        return
    fieldnames = []
    seen = set()
    for row in rows:
        for k in row:
            if k not in seen:
                seen.add(k)
                fieldnames.append(k)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def dbg(args, msg):
    if not getattr(args, "debug", False):
        return
    line = f"[DEBUG] {msg}"
    print(line, file=sys.stderr)
    if getattr(args, "debug_log", ""):
        with open(args.debug_log, "a") as fh:
            fh.write(line + "\n")


def dbg_progress(args, i, msg):
    every = getattr(args, "debug_every", 0)
    if getattr(args, "debug", False) and every > 0 and i % every == 0:
        dbg(args, msg)


def generate_hamming_variants(seq, max_mismatches):
    """Generate all A/C/G/T strings within Hamming <= max_mismatches.

    Returns (variant, distance). Intended for short index sequences. For the
    normal demux setting max_mismatches=1, a 10-mer produces only 31 strings.
    """
    seq = seq.upper()
    yield seq, 0
    if max_mismatches <= 0:
        return

    bases = "ACGT"
    n = len(seq)
    for d in range(1, max_mismatches + 1):
        for positions in combinations(range(n), d):
            choices = []
            for pos in positions:
                choices.append([b for b in bases if b != seq[pos]])
            for replacements in product(*choices):
                chars = list(seq)
                for pos, base in zip(positions, replacements):
                    chars[pos] = base
                yield "".join(chars), d


def build_index_lookup(index_rows, side, index_max_mismatches):
    """Build observed-index -> expected-index lookup for one index side.

    Index detection is performed once per UNIQUE index sequence, even when the
    same index occurs in many plate wells with different partner indexes.
    """
    unique = {}
    threshold_key = "f_threshold" if side == "f_index" else "r_threshold"

    for row in index_rows:
        seq = row[side].upper()
        if seq not in unique:
            meta = row[threshold_key]
            unique[seq] = {
                "meta": meta,
                "effective_allowed": index_max_mismatches,
            }

    lookup = defaultdict(list)
    lengths = set()
    for expected_seq, info in unique.items():
        lengths.add(len(expected_seq))
        meta = info["meta"]
        allowed = info["effective_allowed"]

        for orientation, query in (
            ("direct", expected_seq),
            ("rc", revcomp(expected_seq)),
        ):
            for observed, distance in generate_hamming_variants(query, allowed):
                lookup[(len(query), observed)].append({
                    "expected_seq": expected_seq,
                    "expected_orientation": orientation,
                    "expected_sequence_used": query,
                    "distance": distance,
                    "allowed_hamming": allowed,
                    "nearest_competing_hamming": meta["nearest_competing_hamming"],
                    "nearest_competing_levenshtein": meta["nearest_competing_levenshtein"],
                })

    return dict(lookup), sorted(lengths)


def detect_index_hits_end_windows_fast(read_seq, lookup, lengths, side, index_window):
    """Detect index hits by dictionary lookup instead of repeated Hamming scans.

    Retain every distinct physical occurrence of each expected index per end.
    For duplicate decodings at the same coordinates retain the best distance
    and deterministic orientation.
    """
    read_len = len(read_seq)
    right_start = max(0, read_len - index_window)
    windows = [
        ("left", 0, read_seq[:index_window]),
        ("right", right_start, read_seq[right_start:]),
    ]

    best_hits = {}
    for end_label, window_start, window_seq in windows:
        for qlen in lengths:
            if len(window_seq) < qlen:
                continue
            for local_s in range(0, len(window_seq) - qlen + 1):
                observed = window_seq[local_s:local_s + qlen]
                matches = lookup.get((qlen, observed))
                if not matches:
                    continue

                global_s = window_start + local_s
                global_e = global_s + qlen - 1
                for match in matches:
                    key = (match["expected_seq"], end_label, global_s, global_e, match["expected_orientation"])
                    cand_sort = (
                        match["distance"],
                        global_s if end_label == "left" else -global_s,
                        match["expected_orientation"],
                    )
                    previous = best_hits.get(key)
                    if previous is not None and cand_sort >= previous[0]:
                        continue

                    hit = {
                        "index_name": f"{side}:{match['expected_seq']}",
                        "expected_seq": match["expected_seq"],
                        "best_expected_orientation": match["expected_orientation"],
                        "best_expected_sequence_used": match["expected_sequence_used"],
                        "best_hamming": match["distance"],
                        "best_levenshtein": match["distance"],
                        "start": global_s,
                        "end": global_e,
                        "read_end": end_label,
                        "allowed_hamming": match["allowed_hamming"],
                        "allowed_levenshtein": "disabled_for_index",
                        "nearest_competing_hamming": match["nearest_competing_hamming"],
                        "nearest_competing_levenshtein": match["nearest_competing_levenshtein"],
                        "decoded_method": "hamming_lookup",
                        "decoded_distance": match["distance"],
                    }
                    best_hits[key] = (cand_sort, hit)

    scored = [x[1] for x in best_hits.values()]
    scored.sort(key=lambda d: (
        d["decoded_distance"], d["read_end"], d["start"],
        d["expected_seq"], d["best_expected_orientation"],
    ))
    return scored


def build_signature_index(sample_signatures):
    """Map exact SAMPLE_MAP F/R index pairs to valid sample signatures."""
    by_indices = defaultdict(list)
    for sig in sample_signatures:
        by_indices[(sig["f_index"], sig["r_index"])].append(sig)
    return dict(by_indices)


def candidate_signatures_from_index_hits(f_hits, r_hits, signatures_by_indices):
    """Return only SAMPLE_MAP signatures compatible with detected F/R indexes."""
    # Physical occurrences of the same index do not create new signatures.
    f_by_end, r_by_end = defaultdict(set), defaultdict(set)
    for hit in f_hits: f_by_end[hit['read_end']].add(hit['expected_seq'])
    for hit in r_hits: r_by_end[hit['read_end']].add(hit['expected_seq'])
    candidate_keys = {(f,r) for e,fs in f_by_end.items() for other,rs in r_by_end.items()
                      if e!=other for f in fs for r in rs}

    out = []
    seen = set()
    for key in sorted(candidate_keys):
        for sig in signatures_by_indices.get(key, []):
            sig_key = (
                sig["sample"], sig["primer_f_name"], sig["primer_r_name"],
                sig["f_index"], sig["r_index"],
            )
            if sig_key not in seen:
                seen.add(sig_key)
                out.append(sig)
    return out


def candidate_primer_pairs(candidate_signatures, primer_pairs_by_names):
    """Collect only primer-pair models required by the index-compatible samples."""
    out = []
    seen_pair_ids = set()
    for sig in candidate_signatures:
        key = (sig["primer_f_name"], sig["primer_r_name"])
        for pair in primer_pairs_by_names.get(key, []):
            pair_id = pair.get("pair_id", id(pair))
            if pair_id not in seen_pair_ids:
                seen_pair_ids.add(pair_id)
                out.append(pair)
    return out


def primer_window_near_index(read_seq, index_hit, primer_window):
    if index_hit["read_end"] == "left":
        s = index_hit["end"] + 1
        e = min(len(read_seq), s + primer_window)
    else:
        e = index_hit["start"]
        s = max(0, e - primer_window)
    return s, e, read_seq[s:e]


def _recover_hw_start(query, window_seq, local_e, edit_distance, max_edits):
    """Recover an integer HW start when edlib reports (None, end).

    For an exact match, the span is unambiguous. For an inexact match, inspect
    the small set of target spans compatible with the edit threshold and retain
    one whose global NW distance equals the reported HW distance.
    """
    if local_e is None or local_e < 0:
        return None
    if edit_distance == 0:
        local_s = local_e - len(query) + 1
        return local_s if local_s >= 0 else None

    min_span = max(1, len(query) - max_edits)
    max_span = len(query) + max_edits
    candidates = []
    for span in range(min_span, max_span + 1):
        local_s = local_e - span + 1
        if local_s < 0:
            continue
        target = window_seq[local_s:local_e + 1]
        distance = edlib.align(query, target, mode="NW", task="distance")["editDistance"]
        if distance == edit_distance:
            candidates.append(local_s)
    return min(candidates) if candidates else None


def primer_match_best_in_window(direct_variants, reverse_variants, window_seq, global_window_start, max_edits):
    """Return the best valid primer hit using exact search first, then edlib."""
    if not window_seq:
        return None

    # Cheap path: exact string matching before edit-distance alignment.
    for orientation, variants in (("direct", direct_variants), ("rc", reverse_variants)):
        for query in variants:
            if not query:
                continue
            local_s = window_seq.find(query)
            if local_s != -1:
                local_e = local_s + len(query) - 1
                return (
                    0,
                    global_window_start + local_s,
                    global_window_start + local_e,
                    query,
                    orientation,
                )

    if max_edits <= 0:
        return None

    best = None
    for orientation, variants in (("direct", direct_variants), ("rc", reverse_variants)):
        for query in variants:
            if not query:
                continue
            res = edlib.align(query, window_seq, mode="HW", task="locations", k=max_edits)
            edit_distance = res.get("editDistance", -1)
            locations = res.get("locations") or []
            if edit_distance == -1 or not locations:
                continue

            for location in locations:
                if not location or len(location) != 2:
                    continue
                local_s, local_e = location
                if local_e is None:
                    continue
                if local_s is None:
                    local_s = _recover_hw_start(
                        query, window_seq, local_e, edit_distance, max_edits
                    )
                if local_s is None or local_s < 0 or local_e < local_s:
                    continue

                global_s = global_window_start + int(local_s)
                global_e = global_window_start + int(local_e)
                cand = (edit_distance, global_s, global_e, query, orientation)
                if best is None or cand[:3] < best[:3]:
                    best = cand

    return best
def detect_primer_hits_near_indices(read_seq, primer_pairs, f_hits, r_hits, primer_window, window_for=None):
    """Find both primer directions near any detected index hit.

    Duplicate primer sequences reuse one alignment result per physical window,
    while every original forward/reverse pair row is emitted independently so
    sample-signature combinations remain unchanged.
    """
    out = []
    all_hits = []
    seen_hits = set()
    for ih in list(f_hits) + list(r_hits):
        key = (ih["expected_seq"], ih["read_end"], ih["start"], ih["end"])
        if key in seen_hits:
            continue
        seen_hits.add(key)
        all_hits.append(ih)

    match_cache = {}
    for pair in primer_pairs:
        f_max_edits = max(1, min(2, len(pair["f_seq"]) // 10))
        r_max_edits = max(1, min(2, len(pair["r_seq"]) // 10))

        for ih in all_hits:
            ws, we, wseq = (window_for(pair, ih, 'f', f_max_edits) if window_for else
                             primer_window_near_index(read_seq, ih, primer_window))

            f_key = (pair["f_seq"], f_max_edits, ws, we, wseq)
            if f_key not in match_cache:
                match_cache[f_key] = primer_match_best_in_window(
                    pair["f_variants"], pair["f_variants_rc"],
                    wseq, ws, f_max_edits,
                )
            best_f = match_cache[f_key]
            if best_f is not None:
                out.append({
                    "primer_f_name": pair["primer_f_name"],
                    "primer_r_name": pair["primer_r_name"],
                    "primer_name": pair["primer_f_name"],
                    "primer_side": "f",
                    "index_expected_seq": ih["expected_seq"],
                    "index_read_end": ih["read_end"],
                    "index_start": ih["start"],
                    "index_end": ih["end"],
                    "distance": best_f[0],
                    "start": best_f[1],
                    "end": best_f[2],
                    "matched_query": best_f[3],
                    "query_orientation": best_f[4],
                })

            ws, we, wseq = (window_for(pair, ih, 'r', r_max_edits) if window_for else
                             primer_window_near_index(read_seq, ih, primer_window))
            r_key = (pair["r_seq"], r_max_edits, ws, we, wseq)
            if r_key not in match_cache:
                match_cache[r_key] = primer_match_best_in_window(
                    pair["r_variants"], pair["r_variants_rc"],
                    wseq, ws, r_max_edits,
                )
            best_r = match_cache[r_key]
            if best_r is not None:
                out.append({
                    "primer_f_name": pair["primer_f_name"],
                    "primer_r_name": pair["primer_r_name"],
                    "primer_name": pair["primer_r_name"],
                    "primer_side": "r",
                    "index_expected_seq": ih["expected_seq"],
                    "index_read_end": ih["read_end"],
                    "index_start": ih["start"],
                    "index_end": ih["end"],
                    "distance": best_r[0],
                    "start": best_r[1],
                    "end": best_r[2],
                    "matched_query": best_r[3],
                    "query_orientation": best_r[4],
                })
    return out


def score_sample_signatures(f_hits, r_hits, primer_hits, sample_signatures, allow_primer_swapped=True):
    valid = []
    primer_lookup = defaultdict(list)
    for ph in primer_hits:
        key = (ph["primer_f_name"], ph["primer_r_name"], ph["primer_side"], ph["index_expected_seq"], ph["index_read_end"], ph["index_start"], ph["index_end"])
        primer_lookup[key].append(ph)

    f_by_seq, r_by_seq = defaultdict(list), defaultdict(list)
    for hit in f_hits: f_by_seq[hit['expected_seq']].append(hit)
    for hit in r_hits: r_by_seq[hit['expected_seq']].append(hit)
    for sig in sample_signatures:
        sample = sig["sample"]
        pf = sig["primer_f_name"]
        pr = sig["primer_r_name"]
        expected_f_idx = sig["f_index"]
        expected_r_idx = sig["r_index"]
        matching_f_hits = f_by_seq.get(expected_f_idx, ())
        matching_r_hits = r_by_seq.get(expected_r_idx, ())

        for fh in matching_f_hits:
            for rh in matching_r_hits:
                if fh["read_end"] == rh["read_end"]:
                    continue
                if not (fh["end"] < rh["start"] or rh["end"] < fh["start"]):
                    continue

                primer_pair_options = []
                fidx_fprimer = primer_lookup.get((pf, pr, "f", expected_f_idx, fh["read_end"], fh["start"], fh["end"]), [])
                ridx_rprimer = primer_lookup.get((pf, pr, "r", expected_r_idx, rh["read_end"], rh["start"], rh["end"]), [])
                for a in fidx_fprimer:
                    for b in ridx_rprimer:
                        primer_pair_options.append(("canonical", a, b))

                if allow_primer_swapped:
                    fidx_rprimer = primer_lookup.get((pf, pr, "r", expected_f_idx, fh["read_end"], fh["start"], fh["end"]), [])
                    ridx_fprimer = primer_lookup.get((pf, pr, "f", expected_r_idx, rh["read_end"], rh["start"], rh["end"]), [])
                    for a in fidx_rprimer:
                        for b in ridx_fprimer:
                            primer_pair_options.append(("primer_swapped_between_ends", a, b))

                for primer_layout, p1, p2 in primer_pair_options:
                    if not (p1["end"] < p2["start"] or p2["end"] < p1["start"]):
                        continue
                    intervals = sorted((h["start"], h["end"]) for h in (fh, rh, p1, p2))
                    if any(a[1] >= b[0] for a,b in zip(intervals, intervals[1:])):
                        continue
                    index_score = fh["decoded_distance"] + rh["decoded_distance"]
                    primer_score = p1["distance"] + p2["distance"]
                    total_score = index_score + primer_score
                    valid.append({
                        "sample": sample,
                        "primer_f_name": pf,
                        "primer_r_name": pr,
                        "f_index": expected_f_idx,
                        "r_index": expected_r_idx,
                        "f_index_name": fh["index_name"],
                        "r_index_name": rh["index_name"],
                        "f_index_start": fh["start"],
                        "r_index_start": rh["start"],
                        "f_index_end_of_read": fh["read_end"],
                        "r_index_end_of_read": rh["read_end"],
                        "primer_layout": primer_layout,
                        "primer_1_side": p1["primer_side"],
                        "primer_1_name": p1["primer_name"],
                        "primer_1_start": p1["start"],
                        "primer_1_end": p1["end"],
                        "primer_2_side": p2["primer_side"],
                        "primer_2_name": p2["primer_name"],
                        "primer_2_start": p2["start"],
                        "primer_2_end": p2["end"],
                        "index_score": index_score,
                        "primer_score": primer_score,
                        "total_score": total_score,
                        "pair_label": f"{pf}__{pr}",
                        "_features": (fh, rh, p1, p2),
                    })
    valid.sort(key=lambda d: (d["total_score"], d["index_score"], d["primer_score"], d["sample"]))
    # Equivalent index placements must not compete with themselves. Preserve
    # alternatives with different sample identities or trimming coordinates.
    unique = {}
    for combo in valid:
        key = (combo["sample"], combo["primer_f_name"], combo["primer_r_name"],
               combo["primer_layout"], combo["primer_1_side"],
               combo["primer_1_start"], combo["primer_1_end"],
               combo["primer_2_side"], combo["primer_2_start"], combo["primer_2_end"],
               combo["f_index_start"], combo["r_index_start"],
               combo["_features"][0]["best_expected_orientation"], combo["_features"][1]["best_expected_orientation"])
        unique.setdefault(key, combo)  # already sorted by score
    return list(unique.values())


def trim_assigned_read_to_primers(seq, qual, combo):
    """Keep both matched primers and everything between them; normalize F primer left."""
    p1s, p1e = int(combo["primer_1_start"]), int(combo["primer_1_end"])
    p2s, p2e = int(combo["primer_2_start"]), int(combo["primer_2_end"])
    start = min(p1s, p2s)
    end = max(p1e, p2e) + 1
    if start < 0 or end > len(seq) or start >= end:
        raise ValueError(f"invalid primer coordinates {start}:{end} for read length {len(seq)}")
    out_seq, out_qual = seq[start:end], qual[start:end]
    f_start = p1s if combo["primer_1_side"] == "f" else p2s
    r_start = p1s if combo["primer_1_side"] == "r" else p2s
    orientation = "forward_primer_left"
    if f_start > r_start:
        out_seq, out_qual = revcomp(out_seq), out_qual[::-1]
        orientation = "reverse_complemented_to_forward_primer_left"
    return out_seq, out_qual, start, end, orientation

def trim_assigned_read_remove_primers(seq, qual, combo):
    """Return the nonempty insert; engine primer ends are inclusive."""
    p1 = (int(combo['primer_1_start']), int(combo['primer_1_end']), combo['primer_1_side'])
    p2 = (int(combo['primer_2_start']), int(combo['primer_2_end']), combo['primer_2_side'])
    left, right = sorted((p1, p2))
    if (len(seq) != len(qual) or {left[2], right[2]} != {'f', 'r'}
            or not 0 <= left[0] <= left[1] < right[0] <= right[1] < len(seq)):
        raise ValueError('Invalid primer boundaries or orientation')
    start, end = left[1] + 1, right[0]
    if start >= end:
        raise ValueError('No insert between primers')
    out_seq, out_qual = seq[start:end], qual[start:end]
    orientation = 'forward_primer_left'
    if left[2] == 'r':
        out_seq, out_qual = revcomp(out_seq), out_qual[::-1]
        orientation = 'reverse_complemented_to_forward_primer_left'
    return out_seq, out_qual, start, end, orientation


def evaluate_read_fast(
    read_seq,
    f_index_lookup,
    f_index_lengths,
    r_index_lookup,
    r_index_lengths,
    signatures_by_indices,
    primer_pairs_by_names,
    index_window,
    primer_window,
    allow_primer_swapped=True,
):
    """Evaluate one read orientation using index-first candidate reduction."""
    f_hits = detect_index_hits_end_windows_fast(
        read_seq, f_index_lookup, f_index_lengths, "f_index", index_window
    )
    r_hits = detect_index_hits_end_windows_fast(
        read_seq, r_index_lookup, r_index_lengths, "r_index", index_window
    )

    candidate_signatures = candidate_signatures_from_index_hits(
        f_hits, r_hits, signatures_by_indices
    )

    if candidate_signatures:
        candidate_pairs = candidate_primer_pairs(
            candidate_signatures, primer_pairs_by_names
        )
        primer_hits = detect_primer_hits_near_indices(
            read_seq, candidate_pairs, f_hits, r_hits, primer_window
        )
        valid_combos = score_sample_signatures(
            f_hits,
            r_hits,
            primer_hits,
            candidate_signatures,
            allow_primer_swapped=allow_primer_swapped,
        )
    else:
        candidate_pairs = []
        primer_hits = []
        valid_combos = []

    best_sample = valid_combos[0]["sample"] if valid_combos else ""
    best_total_score = valid_combos[0]["total_score"] if valid_combos else None
    return {
        "f_hits": f_hits,
        "r_hits": r_hits,
        "primer_pair_hits": primer_hits,
        "valid_combos": valid_combos,
        "candidate_signatures": candidate_signatures,
        "candidate_primer_pairs": candidate_pairs,
        "n_f_hits": len(f_hits),
        "n_r_hits": len(r_hits),
        "n_primer_pair_hits": len(primer_hits),
        "n_candidate_signatures": len(candidate_signatures),
        "n_candidate_primer_pairs": len(candidate_pairs),
        "n_valid_combos": len(valid_combos),
        "best_sample": best_sample,
        "best_total_score": best_total_score,
    }


def decide_status_from_valid_combos(valid_combos, min_score_gap):
    if len(valid_combos) == 0:
        return ("no_valid_combo", "indices_and_or_primers_found_but_no_samplemap_valid_combination", "", "", "", "", "")
    best = valid_combos[0]
    if len(valid_combos) == 1:
        return ("assigned", "single_samplemap_valid_combination", best["sample"], best["total_score"], "", "", "")
    second = valid_combos[1]
    gap = second["total_score"] - best["total_score"]
    if gap >= min_score_gap:
        return ("assigned", f"best_combo_beats_second_by_score_gap>={min_score_gap}", best["sample"], best["total_score"], second["sample"], second["total_score"], gap)
    return ("ambiguous", f"multiple_samplemap_valid_combinations_score_gap_lt_{min_score_gap}", best["sample"], best["total_score"], second["sample"], second["total_score"], gap)


def precompute(args):
    sample_rows = load_sample_map_tsv(args.sample_map)
    index_rows = build_index_rows_from_sample_map(sample_rows)
    primer_pairs = load_primers_tsv(args.all_gene_primers)
    sample_signatures = build_sample_signatures(sample_rows)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    write_json(index_rows, outdir / "index_rows_model.json")
    write_json(primer_pairs, outdir / "primer_pairs_model.json")
    write_json(sample_rows, outdir / "sample_rows.json")
    write_json(sample_signatures, outdir / "sample_signatures.json")
    summary = {
        "index_source": "sample_map",
        "n_unique_index_pairs_from_sample_map": len(index_rows),
        "n_unique_forward_indices": len({x["f_index"] for x in index_rows}),
        "n_unique_reverse_indices": len({x["r_index"] for x in index_rows}),
        "n_primer_pairs": len(primer_pairs),
        "n_sample_rows": len(sample_rows),
        "n_sample_signatures": len(sample_signatures),
    }
    write_json(summary, outdir / "model_summary.json")
    print(json.dumps(summary, indent=2))


def load_models(model_dir):
    model_dir = Path(model_dir)
    with open(model_dir / "index_rows_model.json") as fh:
        index_rows = json.load(fh)
    with open(model_dir / "primer_pairs_model.json") as fh:
        primer_pairs = json.load(fh)
    with open(model_dir / "sample_signatures.json") as fh:
        sample_signatures = json.load(fh)

    # Backward compatibility with models produced by the original script.
    for pair in primer_pairs:
        if "f_variants" not in pair:
            pair["f_variants"] = expand_iupac(pair["f_seq"])
        if "f_variants_rc" not in pair:
            pair["f_variants_rc"] = [revcomp(x) for x in pair["f_variants"]]
        if "r_variants" not in pair:
            pair["r_variants"] = expand_iupac(pair["r_seq"])
        if "r_variants_rc" not in pair:
            pair["r_variants_rc"] = [revcomp(x) for x in pair["r_variants"]]
    return index_rows, primer_pairs, sample_signatures


def build_runtime_models(index_rows, primer_pairs, sample_signatures, index_max_mismatches):
    if not 0 <= index_max_mismatches <= 1:
        raise ValueError("Initial lookup supports 0 or 1 substitution; targeted rescue handles additional substitutions")
    f_lookup, f_lengths = build_index_lookup(
        index_rows, "f_index", index_max_mismatches
    )
    r_lookup, r_lengths = build_index_lookup(
        index_rows, "r_index", index_max_mismatches
    )
    signatures_by_indices = build_signature_index(sample_signatures)
    primer_pairs_by_names = defaultdict(list)
    for pair in primer_pairs:
        primer_pairs_by_names[(pair["primer_f_name"], pair["primer_r_name"])].append(pair)

    return {
        "f_lookup": f_lookup,
        "f_lengths": f_lengths,
        "r_lookup": r_lookup,
        "r_lengths": r_lengths,
        "signatures_by_indices": signatures_by_indices,
        "primer_pairs_by_names": dict(primer_pairs_by_names),
    }


def demux_chunk(args):
    index_rows, primer_pairs, sample_signatures = load_models(args.model_dir)
    runtime = build_runtime_models(
        index_rows, primer_pairs, sample_signatures, args.index_max_mismatches
    )
    engine = QualityEngine(runtime, args.index_window, args.primer_window, args.allow_primer_swapped)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    report_dir = outdir / "reports"
    report_dir.mkdir(parents=True, exist_ok=True)
    chunk_name = Path(args.fastq).name
    stats = Counter()
    summary_rows = [] if args.write_read_summary else None
    writers = OrderedDict()
    created_writer_paths = set()

    def get_writer(name):
        if not name or name in {".", ".."} or re.search(r'[<>:"/\\|?*\x00-\x1f]', name):
            raise ValueError("Unsafe sample directory name")
        path = outdir / name / "reads.fastq.gz"
        if path.parent.is_symlink() or path.is_symlink():
            raise ValueError("Unsafe output symlink")
        key = str(path)
        if key in writers:
            writer = writers.pop(key)
            writers[key] = writer
            return writer

        if len(writers) >= args.max_open_writers:
            _, old_writer = writers.popitem(last=False)
            old_writer.close()

        append = key in created_writer_paths
        writer = FastqWriter(path, append=append, compresslevel=1)
        created_writer_paths.add(key)
        writers[key] = writer
        return writer

    for i, (header, seq, qual) in enumerate(read_fastq(args.fastq), start=1):
        if args.debug_max_reads and i > args.debug_max_reads:
            dbg(args, f"Stopping early at debug_max_reads={args.debug_max_reads}")
            break
        stats["total"] += 1
        read_id = header.split()[0].lstrip("@")
        seq_u = seq.upper()
        dbg_progress(args, i, f"chunk={chunk_name} read={i} read_id={read_id} len={len(seq_u)}")

        # Process the read only once. Index and primer models already contain
        # direct and reverse-complement query sequences.
        chosen_orientation = "raw"
        status, best_combo, method = engine.classify(seq_u, qual)
        chosen = engine.last_result
        reason = method
        best_sample = best_combo['sample'] if best_combo else ''
        best_total_score = best_combo['total_score'] if best_combo else ''
        second_best_sample = second_best_total_score = score_gap_to_second = ''
        if status == 'unassigned':
            status = 'no_valid_combo'
        chosen_seq = seq
        chosen_qual = qual
        trimmed_start = ""
        trimmed_end_exclusive = ""
        trimmed_length = ""
        output_orientation = chosen_orientation
        if status == "assigned":
            if args.trim_to_primers:
                best_combo = best_combo
                try:
                    chosen_seq, chosen_qual, trimmed_start, trimmed_end_exclusive, output_orientation = trim_assigned_read_to_primers(
                        chosen_seq, chosen_qual, best_combo
                    )
                except ValueError as exc:
                    stats["primer_trim_error"] += 1
                    stats["no_valid_combo"] += 1
                    dbg(args, f"read_id={read_id} primer trimming failed: {exc}")
                    get_writer("no_valid_combo").write(header, chosen_seq, chosen_qual)
                    status = "no_valid_combo"
                    reason = f"primer_trim_error:{exc}"
                else:
                    trimmed_length = len(chosen_seq)
                    stats["assigned"] += 1
                    stats["assigned_trimmed_to_primers"] += 1
                    stats["bases_removed_outside_primers"] += len(seq_u) - trimmed_length
                    get_writer(best_sample).write(header, chosen_seq, chosen_qual)
            else:
                trimmed_length = len(chosen_seq)
                stats["assigned"] += 1
                get_writer(best_sample).write(header, chosen_seq, chosen_qual)
        elif status == "ambiguous":
            stats["ambiguous"] += 1
            get_writer("ambiguous").write(header, chosen_seq, chosen_qual)
        elif status == "no_valid_combo":
            stats["no_valid_combo"] += 1
            get_writer("no_valid_combo").write(header, chosen_seq, chosen_qual)
        else:
            stats["unclassified"] += 1
            get_writer("unclassified").write(header, chosen_seq, chosen_qual)

        if args.write_read_summary:
            summary_rows.append({
                "read_id": read_id,
                "chunk": chunk_name,
                "read_len": len(seq_u),
                "chosen_orientation": chosen_orientation,
                "output_orientation": output_orientation,
                "trim_to_primers": int(args.trim_to_primers),
                "trim_start": trimmed_start,
                "trim_end_exclusive": trimmed_end_exclusive,
                "trimmed_length": trimmed_length,
                "f_index_hit_count": chosen["n_f_hits"],
                "r_index_hit_count": chosen["n_r_hits"],
                "primer_pair_hit_count": chosen["n_primer_pair_hits"],
                "candidate_signature_count": chosen["n_candidate_signatures"],
                "candidate_primer_pair_count": chosen["n_candidate_primer_pairs"],
                "samplemap_valid_combination_count": chosen["n_valid_combos"],
                "best_sample": best_sample,
                "best_total_score": best_total_score,
                "second_best_sample": second_best_sample,
                "second_best_total_score": second_best_total_score,
                "score_gap_to_second": score_gap_to_second,
                "status": status,
                "reason": reason,
            })

    for w in writers.values():
        w.close()
    if args.write_read_summary:
        write_dynamic_tsv(report_dir / "read_summary.tsv", summary_rows)
    write_json(dict(stats), report_dir / "summary.json")
    print(json.dumps(dict(stats), indent=2))


def main():
    ap = argparse.ArgumentParser(description="Modular ONT signature demultiplexer for one prepared FASTQ chunk")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p1 = sub.add_parser("precompute", help="Build demux models from SAMPLE_MAP and primer TSV")
    p1.add_argument("--all-gene-primers", required=True)
    p1.add_argument("--sample-map", required=True)
    p1.add_argument("--outdir", required=True)

    p3 = sub.add_parser("demux-chunk")
    p3.add_argument("--fastq", required=True)
    p3.add_argument("--model-dir", required=True)
    p3.add_argument("--outdir", required=True)
    p3.add_argument("--min-score-gap", type=int, default=2, help="Deprecated: quality-aware assignment uses relative probability >= 0.8")
    p3.add_argument("--debug", action="store_true")
    p3.add_argument("--debug-every", type=int, default=10000)
    p3.add_argument("--debug-max-reads", type=int, default=0)
    p3.add_argument("--debug-log", default="")
    p3.add_argument("--gzip-output", action="store_true")
    p3.add_argument("--write-read-summary", action="store_true")
    p3.add_argument("--index-max-mismatches", type=int, default=1)
    p3.add_argument("--index-window", type=int, default=250)
    p3.add_argument("--primer-window", type=int, default=80)
    p3.add_argument("--max-open-writers", type=int, default=64,
                    help="Maximum simultaneously open output FASTQ writers per worker")
    p3.add_argument("--allow-primer-swapped", action="store_true", default=True)
    p3.add_argument("--no-allow-primer-swapped", dest="allow_primer_swapped", action="store_false")
    p3.add_argument("--trim-to-primers", dest="trim_to_primers", action="store_true", default=True,
                    help="Retain only the inclusive primer-to-primer region for assigned reads (default).")
    p3.add_argument("--no-trim-to-primers", dest="trim_to_primers", action="store_false",
                    help="Write complete oriented reads instead of primer-bounded reads.")

    args = ap.parse_args()
    if args.cmd == "precompute":
        precompute(args)
    elif args.cmd == "demux-chunk":
        demux_chunk(args)


class HybridClassifier:
    """Reuse the original model and fallback; exact calls use half-open coordinates."""
    def __init__(self, sample_map, primers, index_window=250, primer_window=80, monitor_primer_sequences=None, trim_reads=False):
        self.trim_reads = bool(trim_reads)
        self.last_trim_failed = False
        rows = load_sample_map_tsv(sample_map)
        signatures = build_sample_signatures(rows)
        pairs = load_primers_tsv(primers)
        self.runtime = build_runtime_models(build_index_rows_from_sample_map(rows), pairs, signatures, 1)
        self.engine = QualityEngine(self.runtime, index_window, primer_window)
        if monitor_primer_sequences is not None:
            self.engine.monitor_covers_catalogue = all(v.issubset(monitor_primer_sequences) for v in self.engine.primer_variants.values())
        self.last_method = None
        self.last_decision_reason = None
        self.signatures = defaultdict(list)
        for sig in signatures:
            self.signatures[sig['sample']].append(sig)
            if (sig['primer_f_name'], sig['primer_r_name']) not in self.runtime['primer_pairs_by_names']:
                raise ValueError(f"Missing primer pair for {sig['sample']}")

    def exact_combo(self, seq, sample, left, right, offset):
        # Conservative shortcut: competing calls or duplicated coordinates fall back.
        if len(left) != 1 or len(right) != 1:
            return None
        l, r = left[0], right[0]
        if l['primer_end'] > offset + r['primer_start']:
            return None
        if l['index_end'] > l['primer_start'] or r['primer_end'] > r['index_start']:
            return None
        if l['primer_end'] - l['index_end'] > self.engine.primer_window or r['index_start'] - r['primer_start'] > self.engine.primer_window:
            return None
        if l['index_end'] > self.engine.index_window or offset + r['index_start'] < len(seq)-self.engine.index_window:
            return None
        options = set()
        for sig in self.signatures[sample]:
            pf, pr = sig['primer_f_name'], sig['primer_r_name']
            if pf == pr:
                continue
            if (l['primer'], r['primer']) not in ((pf,pr),(pr,pf)):
                continue
            if (l['index'], r['index']) not in ((sig['f_index'],sig['r_index']),(sig['r_index'],sig['f_index'])):
                continue
            # Verify actual primer sequences against the pair-specific model.
            sides = ('f','r') if l['primer'] == pf else ('r','f')
            for pair in self.runtime['primer_pairs_by_names'][(pf,pr)]:
                ls = seq[l['primer_start']:l['primer_end']]
                rs = seq[offset+r['primer_start']:offset+r['primer_end']]
                if ls not in pair[sides[0]+'_variants'] and ls not in pair[sides[0]+'_variants_rc']:
                    continue
                if rs not in pair[sides[1]+'_variants'] and rs not in pair[sides[1]+'_variants_rc']:
                    continue
                options.add(sides)
        if len(options) != 1:
            return None
        a,b = options.pop()
        return dict(primer_1_start=l['primer_start'], primer_1_end=l['primer_end']-1, primer_1_side=a,
                    primer_2_start=offset+r['primer_start'], primer_2_end=offset+r['primer_end']-1, primer_2_side=b)

    def classify(self, record, hits, left, right, offset, primer_hits=None, monitor_window=None):
        header, raw, plus, qual = record
        self.last_trim_failed = False
        seq = raw.upper()
        combo = self.exact_combo(seq, hits[0], left, right, offset) if len(hits)==1 else None
        self.last_method = None
        self.last_decision_reason = None
        if self.engine.trace is not None:
            self.engine.trace_signatures = self.signatures.get(self.engine.trace_expected, [])
        if combo is not None:
            sample = hits[0]
            self.last_method = 'exact'
            self.last_decision_reason = 'unique_exact_signature'
            self.engine._trace_event('exact_shortcut', sample=sample, combo=combo)
            matching = [sig for sig in self.signatures[sample] if {sig['f_index'],sig['r_index']} == {left[0]['index'],right[0]['index']} and {sig['primer_f_name'],sig['primer_r_name']} == {left[0]['primer'],right[0]['primer']}]
            if len(matching) == 1:
                self.engine.observe_exact(left[0], right[0], offset, len(seq), matching[0])
        else:
            status, combo, method = self.engine.classify(
                seq, qual, primer_hits=primer_hits, monitor_window=monitor_window,
                exact_calls=(left, right), right_offset=offset)
            self.last_decision_reason = method
            if status != 'assigned':
                return status, None, record
            sample = combo['sample']
            self.last_method = method
        if not self.trim_reads:
            self.engine._trace_event('output', mode='raw', output_length=len(raw))
            return 'assigned', sample, record
        try:
            trimmed, quality, start, end, orientation = trim_assigned_read_remove_primers(raw, qual, combo)
        except (ValueError, TypeError, KeyError) as exc:
            self.last_trim_failed = True
            self.engine._trace_event('trim_failed', reason=str(exc), output_length=len(raw))
            return 'assigned', sample, record
        self.engine._trace_event('trim', start=start, end_exclusive=end,
                                 reverse=orientation.startswith('reverse'), output_length=len(trimmed))
        return 'assigned', sample, (header, trimmed, plus, quality)

# Quality-aware fallback. All coordinates below are inclusive.
# Scores are log likelihood ratios against uniform random DNA, not calibrated
# posterior probabilities of biological sample origin.
def base_log_evidence(expected, observed, quality):
    if observed not in 'ACGT':
        return 0.0
    e = min(0.75, max(1e-6, 10 ** (-(ord(quality)-33)/10)))
    return math.log(4 * (1-e if expected == observed else e/3))


def feature_evidence(query, observed, quality, primer=False):
    if not primer:
        if len(query) != len(observed):
            return -math.inf
        return sum(base_log_evidence(a,b,q) for a,b,q in zip(query,observed,quality))
    if query == observed:
        return sum(base_log_evidence(a,b,q) for a,b,q in zip(query,observed,quality))
    alignment = edlib.align(query, observed, mode='NW', task='path')
    cigar = alignment.get('cigar') or ''
    i = j = 0
    score = 0.0
    # Fixed indel penalty: Phred substitution scores cannot estimate deletions.
    for count, op in re.findall(r'(\d+)([=XID])', cigar):
        for _ in range(int(count)):
            if op in '=X':
                score += base_log_evidence(query[i], observed[j], quality[j]); i += 1; j += 1
            elif op == 'I':
                score += math.log(0.01); i += 1
            else:
                score += math.log(0.01); j += 1
    return score if i == len(query) and j == len(observed) else -math.inf


class QualityEngine:
    """Single-pass, bounded candidate search; no final replay or index indels."""
    def __init__(self, runtime, index_window=250, primer_window=80, allow_swapped=True):
        self.m = runtime
        self.index_window = max(1, index_window)
        self.primer_window = max(1, primer_window)
        self.allow_swapped = allow_swapped
        self.by_anchor = defaultdict(list)
        self.profiles = {}
        self._window_cache = {}
        self._calls = 0
        self.pairs_by_anchor = defaultdict(set)
        self.last_result = {}
        self.trace = None
        self.trace_expected = None
        self.trace_signatures = []
        for (f,r), signatures in runtime['signatures_by_indices'].items():
            self.by_anchor['f',f].append((r, signatures))
            self.by_anchor['r',r].append((f, signatures))
            pairs={(x['primer_f_name'],x['primer_r_name']) for x in signatures}
            self.pairs_by_anchor['f',f].update(pairs)
            self.pairs_by_anchor['r',r].update(pairs)
        # One catalogue of unique indices per primer pair and biological role.
        self.pair_indices = defaultdict(lambda: {'f': set(), 'r': set()})
        for (f,r), signatures in runtime['signatures_by_indices'].items():
            for sig in signatures:
                pair = (sig['primer_f_name'], sig['primer_r_name'])
                self.pair_indices[pair]['f'].add(f)
                self.pair_indices[pair]['r'].add(r)
        self.index_queries = {}
        self.primer_variants = defaultdict(set)
        self.monitor_covers_catalogue = True
        for pair, roles in self.pair_indices.items():
            for role, indices in roles.items():
                by_length = defaultdict(list)
                for expected in sorted(indices):
                    for orientation, query in (('direct', expected), ('rc', revcomp(expected))):
                        by_length[len(query)].append((expected, orientation, query, self._encode(query)))
                self.index_queries[pair,role] = dict(by_length)
            for model in runtime['primer_pairs_by_names'][pair]:
                for ps in ('f','r'):
                    for key in (ps+'_variants', ps+'_variants_rc'):
                        for query in model[key]:
                            self.primer_variants[len(query)].add(query)

    def _trace_event(self, event, **data):
        if self.trace is not None:
            self.trace.append(dict(event=event, **data))

    def _trace_hit(self, h, primer=False):
        query=h['matched_query'] if primer else h['best_expected_sequence_used']
        a,b=h['start'],h['end']+1
        return dict(expected=h.get('primer_name') if primer else h['expected_seq'], primer_side=h.get('primer_side') if primer else None, query=query,
                    observed=self._seq[a:b], phred=[ord(x)-33 for x in self._qual[a:b]],
                    start=a, end_exclusive=b, edits=h['distance'] if primer else h['decoded_distance'],
                    orientation=h.get('query_orientation') if primer else h.get('best_expected_orientation'),
                    log_lr=self._evidence(query,a,b,primer))

    def _trace_ranking(self, ranked, broad, decision, method):
        if self.trace is None: return
        candidates=[]
        denominator=sum(math.exp(c['log_evidence']-ranked[0]['log_evidence']) for c in ranked) if ranked else 1
        for c in ranked:
            features=[self._trace_hit(h,i>=2) for i,h in enumerate(c['_features'])]
            values=[h['log_lr'] for h in features]
            candidates.append(dict(sample=c['sample'], pair=c['pair_label'], features=features,
                sequence_log_lr=sum(values), structural_log_weight=c['log_evidence']-sum(values),
                total_log_score=c['log_evidence'], relative_probability=math.exp(c['log_evidence']-ranked[0]['log_evidence'])/denominator,
                absolute_evidence_ok=c['absolute_evidence_ok'],
                failed_absolute_tests=[name for name,fail in [('individual_feature',min(values)<math.log(4)),('total_signature',sum(values)<math.log(1e8)),('strong_index',max(values[:2])<math.log(100))] if fail]))
        self._trace_event('ranking', broad=broad, decision=decision, reason=method,
            distinct_samples=len(ranked), expected_sample_rank=next((i+1 for i,c in enumerate(ranked) if c['sample']==self.trace_expected),None), candidates=candidates,
            counts={k:v for k,v in self.last_result.items() if k.startswith('n_')})

    # Calibration is session-local and learns only unambiguous exact calls.
    MIN_PROFILE = 64
    DISCOVERY_EVERY = 32
    BIN = 5
    MAX_BIN = 4096

    @staticmethod
    def _orientation(value):
        return 'direct' if value in ('raw', 'direct') else value

    def _record(self, pair, ends):
        profile = self.profiles.setdefault(pair, {'count': 0, 'ends': defaultdict(Counter),
                                                 'configurations': Counter()})
        profile['count'] += 1
        config = tuple((role, end, ps, io, po) for role,end,ps,io,po,extent,gap,span in ends)
        profile['configurations'][config] += 1
        for role,end,ps,io,po,extent,gap,span in ends:
            # Bounded histograms: overflow bin, no individual read retention.
            for metric,value in (('extent',extent),('gap',gap),('span',span)):
                bucket = min(self.MAX_BIN, max(0,value)//self.BIN)
                profile['ends'][role,end,ps,metric][bucket] += 1
        self._window_cache.pop(pair, None)

    def observe_exact(self, left, right, offset, length, signature):
        pair = (signature['primer_f_name'], signature['primer_r_name'])
        ends = []
        for end,h in (('left',left),('right',right)):
            role = 'f' if h['index'] == signature['f_index'] else 'r'
            ps = 'f' if h['primer'] == pair[0] else 'r'
            if end == 'left':
                extent = h['index_end']; gap = h['primer_start']-h['index_end']
                span = h['primer_end']-h['index_end']
            else:
                extent = length-offset-h['index_start']; gap = h['index_start']-h['primer_end']
                span = h['index_start']-h['primer_start']
            ends.append((role,end,ps,self._orientation(h['index_orientation']),
                         self._orientation(h['primer_orientation']),extent,gap,span))
        if ends[0][0] != ends[1][0]:
            self._record(pair, sorted(ends))

    def _combo_structure(self, c, length):
        f,r,p1,p2 = c['_features']
        ends = []
        for role,h,p in (('f',f,p1),('r',r,p2)):
            end = h['read_end']
            if end == 'left':
                extent = h['end']+1; gap = p['start']-h['end']-1; span = p['end']-h['end']
            else:
                extent = length-h['start']; gap = h['start']-p['end']-1; span = h['start']-p['start']
            ends.append((role,end,p['primer_side'],h['best_expected_orientation'],p['query_orientation'],extent,gap,span))
        return (c['primer_f_name'],c['primer_r_name']), ends

    def _range(self, hist, margin):
        if sum(hist.values()) < self.MIN_PROFILE:
            return None
        total = sum(hist.values()); cumulative = 0; low = high = None
        for bucket,count in sorted(hist.items()):
            cumulative += count
            if low is None and cumulative >= total*0.005: low = bucket
            if cumulative >= total*0.995:
                high = bucket; break
        if high == self.MAX_BIN: return None
        return max(0,low*self.BIN-margin), (high+1)*self.BIN-1+margin

    def _ranges(self, pair):
        if pair not in self._window_cache:
            profile = self.profiles.get(pair)
            self._window_cache[pair] = {key:self._range(hist, 15 if key[-1]=='extent' else 10)
                                       for key,hist in profile['ends'].items()} if profile else {}
        return self._window_cache[pair]

    def _bounds(self, pair, role, end, metric, broad):
        if broad: return None
        ranges = self._ranges(pair)
        values = [ranges.get((role,end,ps,metric)) for ps in ('f','r')]
        # Unobserved layouts remain available through the discovery pass.
        values = [v for v in values if v is not None]
        return (min(v[0] for v in values), max(v[1] for v in values)) if values else None

    def _structure_score(self, c, length):
        pair,ends = self._combo_structure(c,length)
        profile = self.profiles.get(pair)
        if not profile or profile['count'] < self.MIN_PROFILE: return 0.0
        config = tuple(x[:5] for x in ends)
        # Smoothed, bounded relative-to-modal weights, not abundance priors.
        counts = profile['configurations']; score = math.log((counts[config]+1)/(max(counts.values())+1))
        for role,end,ps,io,po,extent,gap,span in ends:
            hist = profile['ends'].get((role,end,ps,'gap'))
            if hist and sum(hist.values()) >= self.MIN_PROFILE:
                bucket = min(self.MAX_BIN,max(0,gap)//self.BIN)
                neighborhood = lambda b: sum(hist[j] for j in range(max(0,b-1),b+2))
                modal = max(neighborhood(b) for b in hist)
                score += math.log((neighborhood(bucket)+1)/(modal+1))
        # Cap the structural preference at 10:1; sequence evidence remains primary.
        return max(-math.log(10),min(0.0,score))

    def _score(self, combos, seq, qual):
        best = {}
        for c in combos:
            scores = []
            for i,h in enumerate(c['_features']):
                q = h['best_expected_sequence_used'] if i < 2 else h['matched_query']
                a,b = h['start'],h['end']+1
                scores.append(self._evidence(q,a,b,i>=2))
            # Each feature must support its expected sequence over random DNA.
            # Strong total evidence and at least one strongly supported index.
            if not all(math.isfinite(v) for v in scores):
                continue
            c["absolute_evidence_ok"] = min(scores) >= math.log(4) and sum(scores) >= math.log(1e8) and max(scores[:2]) >= math.log(100)
            structure_key=(c['primer_f_name'],c['primer_r_name'],tuple(self._combo_structure(c,len(seq))[1]))
            if structure_key not in self._structure_cache:
                self._structure_cache[structure_key]=self._structure_score(c,len(seq))
            c['log_evidence'] = sum(scores) + self._structure_cache[structure_key]
            old = best.get(c['sample'])
            if old is None or c['log_evidence'] > old['log_evidence']:
                best[c['sample']] = c
        return sorted(best.values(), key=lambda c:(-c['log_evidence'],c['sample']))

    def _primer_window(self, seq, pair_model, ih, ps, edits, pw, broad):
        pair=(pair_model['primer_f_name'],pair_model['primer_r_name'])
        if broad:
            return primer_window_near_index(seq,ih,pw)
        ranges=self._ranges(pair)
        roles=[role for role in ('f','r') if pair in self.pairs_by_anchor.get((role,ih['expected_seq']),())]
        bounds=[ranges.get((role,ih['read_end'],ps,'gap')) for role in roles]
        if not bounds or any(b is None for b in bounds):
            return primer_window_near_index(seq,ih,pw)
        low=max(0,min(b[0] for b in bounds)-edits)
        high=max(b[1] for b in bounds)+len(pair_model[ps+'_seq'])+edits
        if ih['read_end']=='left':
            start=min(len(seq),ih['end']+1+low)
            stop=min(len(seq),ih['end']+1+high)
        else:
            start=max(0,ih['start']-high)
            stop=max(0,ih['start']-low)
        return start,stop,seq[start:stop]

    # Approximate primer candidate generation, not an acceptance threshold.
    PRIMER_EDIT_FRACTION = 0.15  # None restores the legacy 1–2 edit search
    MIN_FEATURE_LOG_LR = math.log(4)
    _DNA_BITS = {'A':0, 'C':1, 'G':2, 'T':3}

    @classmethod
    def _encode(cls, seq):
        value = 0
        for i, base in enumerate(seq):
            value |= cls._DNA_BITS.get(base, 0) << (2*i)
        return value

    def _evidence(self, query, start, stop, primer=False):
        key = (query,start,stop,primer)
        if key not in self._evidence_cache:
            self._evidence_cache[key] = feature_evidence(query,self._seq[start:stop],self._qual[start:stop],primer)
        return self._evidence_cache[key]

    def _prepare_read(self, seq, qual, primer_hits, monitor_window, exact_calls, right_offset):
        self._seq,self._qual = seq,qual
        self._evidence_cache = {}
        self._alignment_cache = {}
        self._index_cache = {}
        self._index_position_cache = {}
        self._structure_cache = {}
        self._window_data = {}
        self._exact_regions = {'left':0,'right':0}
        self._exact_primers = {'left':defaultdict(set),'right':defaultdict(set)}
        self._ordinary_exact = set()
        self._base_scores = {}
        if primer_hits is not None:
            covered = min(len(seq),int(monitor_window or 0)) if self.monitor_covers_catalogue else 0
            self._exact_regions = {'left':covered,'right':covered}
            for end,hits,offset in zip(('left','right'),primer_hits,(0,right_offset)):
                for hit in hits:
                    a,b=offset+hit['start'],offset+hit['end']
                    if 0<=a<b<=len(seq):
                        self._exact_primers[end][seq[a:b]].add((a,b))
        # Older monitor versions may supply paired calls only. They are useful
        # seeds but cannot prove that all exact primer hits have been seen.
        if exact_calls is not None:
            for end,calls,offset in zip(('left','right'),exact_calls,(0,right_offset)):
                for hit in calls:
                    a,b=offset+hit['primer_start'],offset+hit['primer_end']
                    x,y=offset+hit['index_start'],offset+hit['index_end']
                    if 0<=a<b<=len(seq): self._exact_primers[end][seq[a:b]].add((a,b))
                    if 0<=x<y<=len(seq):
                        expected=hit['index']; orientation=self._orientation(hit['index_orientation'])
                        query=expected if orientation=='direct' else revcomp(expected)
                        if seq[x:y]==query:
                            self._ordinary_exact.add((query,x,y))

    def _extend_exact_primers(self, end, extent):
        # The monitor already scanned its end window. Only scan newly exposed
        # coordinates (including boundary-crossing matches), not that window again.
        n=len(self._seq); extent=min(n,extent); old=self._exact_regions[end]
        if extent<=old: return
        for k,queries in self.primer_variants.items():
            if end=='left':
                start,stop=max(0,old-k+1),extent-k+1
            else:
                start,stop=n-extent,min(n-k+1,n-old)
            for a in range(start,stop):
                query=self._seq[a:a+k]
                if query in queries: self._exact_primers[end][query].add((a,a+k))
        self._exact_regions[end]=extent

    def _primer_candidates(self, model, ps, end, extent, broad):
        n=len(self._seq); extent=min(n,extent)
        a,b=(0,extent) if end=='left' else (n-extent,n)
        hits=[]
        k=None
        for orientation,key in (('direct',ps+'_variants'),('rc',ps+'_variants_rc')):
            for query in model[key]:
                for x,y in sorted(self._exact_primers[end].get(query,())):
                    if a<=x<y<=b:
                        hits.append((0,x,y-1,query,orientation))
        # Exact hits are authoritative candidates for this primer model/end;
        # retain all physical locations and orientations, including RC aliases.
        if not hits:
            length=len(model[ps+'_seq'])
            k=(max(1,min(2,length//10)) if self.PRIMER_EDIT_FRACTION is None else
               max(2,math.ceil(length*self.PRIMER_EDIT_FRACTION)))
            if not broad:
                pair=(model['primer_f_name'],model['primer_r_name'])
                ranges=self._ranges(pair); windows=[]
                for role in ('f','r') if self.allow_swapped else (ps,):
                    ext=ranges.get((role,end,ps,'extent'))
                    gap=ranges.get((role,end,ps,'gap'))
                    span=ranges.get((role,end,ps,'span'))
                    if ext and gap and span:
                        windows.append((max(0,ext[0]+gap[0]-k),min(extent,ext[1]+span[1]+k)))
                if windows:
                    lo,hi=min(x[0] for x in windows),max(x[1] for x in windows)
                    if lo<hi:
                        a,b=(lo,hi) if end=='left' else (n-hi,n-lo)
            for orientation,key in (('direct',ps+'_variants'),('rc',ps+'_variants_rc')):
                for query in model[key]:
                    cache_key=(query,a,b,k)
                    if cache_key not in self._alignment_cache:
                        res=edlib.align(query,self._seq[a:b],mode='HW',task='locations',k=k)
                        d=res.get('editDistance',-1); found=[]
                        if d>=0:
                            for x,y in res.get('locations') or ():
                                if y is None: continue
                                if x is None: x=_recover_hw_start(query,self._seq[a:b],y,d,k)
                                if x is not None and 0<=x<=y<b-a:
                                    found.append((d,a+x,a+y))
                        self._alignment_cache[cache_key]=found
                    for d,x,y in self._alignment_cache[cache_key]:
                        hits.append((d,x,y,query,orientation))
        result={}
        rejected=0
        rejected_details=[] if self.trace is not None else None
        for d,x,y,query,orientation in hits:
            score=self._evidence(query,x,y+1,True)
            if score<self.MIN_FEATURE_LOG_LR:
                rejected+=1
                if rejected_details is not None:
                    rejected_details.append(dict(query=query,start=x,end_exclusive=y+1,edits=d,orientation=orientation,log_lr=score if math.isfinite(score) else None))
                continue
            key=(x,y,orientation)
            old=result.get(key)
            if old is None or score>old[0]:
                result[key]=(score,dict(primer_f_name=model['primer_f_name'],primer_r_name=model['primer_r_name'],
                    primer_name=model['primer_'+ps+'_name'],primer_side=ps,distance=d,start=x,end=y,
                    matched_query=query,query_orientation=orientation))
        if self.trace is not None:
            self._trace_event("primer_search", pair=[model["primer_f_name"],model["primer_r_name"]], role=ps, end=end, broad=broad, window=[a,b], search_mode="exact" if k is None else "edlib_HW", max_edits=k, raw_hits=len(hits), rejected_evidence=rejected, rejected_hits=rejected_details, hits=[self._trace_hit(h,True) for _,h in result.values()])
        return [hit for _,hit in result.values()]

    def _index_window_data(self, pos, length):
        key=(pos,length)
        if key not in self._window_data:
            obs=self._seq[pos:pos+length]
            mask=sum(1<<(2*i) for i,b in enumerate(obs) if b in self._DNA_BITS)
            scores=[]
            for i in range(pos,pos+length):
                if i not in self._base_scores:
                    b,q=self._seq[i],self._qual[i]
                    if b not in self._DNA_BITS: self._base_scores[i]=(0.0,0.0)
                    else:
                        match=base_log_evidence(b,b,q)
                        mismatch=base_log_evidence('C' if b=='A' else 'A',b,q)
                        self._base_scores[i]=(match,max(0.0,match-mismatch))
                scores.append(self._base_scores[i])
            self._window_data[key]=(self._encode(obs),mask,(1<<(2*length))-1,
                sum(x[0] for x in scores),tuple(x[1] for x in scores),
                min((x[1] for x in scores if x[1]>0),default=0.0),
                all(x[1]>0 for x in scores))
        return self._window_data[key]

    def _score_index_position(self,pair,role,pos,length,queries):
        encoded,mask,_,ceiling,penalties,min_penalty,all_positive=self._index_window_data(pos,length)
        if ceiling+1e-9<self.MIN_FEATURE_LOG_LR: return []
        ordinary={(h['expected_seq'],h['expected_orientation']):h['distance']
                  for h in self.m[role+'_lookup'].get((length,self._seq[pos:pos+length]),())}
        out=[]
        for expected,orientation,query,packed in queries:
            key=(query,pos,pos+length,False)
            known_d=ordinary.get((expected,orientation))
            if (query,pos,pos+length) in self._ordinary_exact: known_d=0
            if known_d==0:
                # Reuse the monitor's exact physical index calls or ordinary
                # hash lookup: no Hamming comparison needed for these hits.
                score=ceiling; d=0
            else:
                delta=encoded^packed
                mismatch_bits=(delta|(delta>>1))&mask
                count=mismatch_bits.bit_count()
                if all_positive and ceiling-count*min_penalty+1e-9<self.MIN_FEATURE_LOG_LR: continue
                if key in self._evidence_cache: score=self._evidence_cache[key]
                else:
                    score=ceiling; bits=mismatch_bits
                    while bits:
                        bit=bits&-bits; bits-=bit
                        score-=penalties[(bit.bit_length()-1)//2]
                d=known_d if known_d is not None else count+length-mask.bit_count()
            if score+1e-9<self.MIN_FEATURE_LOG_LR: continue
            self._evidence_cache[key]=score
            out.append(dict(expected_seq=expected,index_name=expected,start=pos,end=pos+length-1,
                decoded_distance=d,best_expected_orientation=orientation,best_expected_sequence_used=query))
        return out

    def _indices_near_primer(self,pair,role,end,primer,iw,pw,broad):
        n=len(self._seq); ps=primer['primer_side']; plen=primer['end']-primer['start']+1
        ranges={} if broad else self._ranges(pair)
        gap=ranges.get((role,end,ps,'gap'))
        extent=ranges.get((role,end,ps,'extent'))
        low_gap,high_gap=gap if gap else (0,max(0,pw-plen))
        cache_key=(pair,role,end,ps,primer['start'],primer['end'],iw,pw,broad)
        if cache_key in self._index_cache: return self._index_cache[cache_key]
        out=[]
        trace_windows=[] if self.trace is not None else None
        expected_probes=[] if self.trace is not None else None
        for length,queries in self.index_queries[pair,role].items():
            lo,hi=extent if extent else (length,iw)
            lo=max(length,lo); hi=min(n,hi)
            if end=='left':
                start=max(0,lo-length,primer['start']-high_gap-length)
                stop=min(n-length,hi-length,primer['start']-low_gap-length)
            else:
                start=max(0,n-hi,primer['end']+1+low_gap)
                stop=min(n-length,n-lo,primer['end']+1+high_gap)
            if trace_windows is not None:
                trace_windows.append(dict(index_length=length,start=start,stop_inclusive=stop,catalogue_size=len(queries)))
                # Independent observation only: score the known true index across
                # the actual searched window without touching any classifier cache.
                expected_here={sig[role+'_index'] for sig in self.trace_signatures
                               if (sig['primer_f_name'],sig['primer_r_name'])==pair}
                for expected,orientation,query,_ in queries:
                    if expected not in expected_here or start>stop: continue
                    best_probe=None
                    for pos in range(start,stop+1):
                        observed=self._seq[pos:pos+length]; quality=self._qual[pos:pos+length]
                        score=feature_evidence(query,observed,quality)
                        if best_probe is None or score>best_probe['log_lr']:
                            best_probe=dict(expected=expected,orientation=orientation,query=query,observed=observed,
                                            phred=[ord(x)-33 for x in quality],start=pos,end_exclusive=pos+length,
                                            edits=hamming(query,observed),log_lr=score)
                    if best_probe is not None: expected_probes.append(best_probe)
            for pos in range(start,stop+1):
                position_key=(pair,role,pos,length)
                if position_key not in self._index_position_cache:
                    self._index_position_cache[position_key]=self._score_index_position(pair,role,pos,length,queries)
                for hit in self._index_position_cache[position_key]:
                    out.append(dict(hit,read_end=end))
        # A lower-evidence placement of the same expected index cannot win
        # against a placement > log(10) better: both are outside the same
        # primer, and structural preference is bounded at 10:1. Preserve
        # all exact placements for the conservative calibration check.
        best={}
        for hit in out:
            score=self._evidence(hit['best_expected_sequence_used'],hit['start'],hit['end']+1)
            expected=hit['expected_seq']; best[expected]=max(best.get(expected,-math.inf),score)
        out=[h for h in out if h['decoded_distance']==0 or
             self._evidence(h['best_expected_sequence_used'],h['start'],h['end']+1)+math.log(10)+1e-9>=best[h['expected_seq']]]
        self._index_cache[cache_key]=out
        if self.trace is not None:
            for probe in expected_probes:
                probe['retained_at_this_position']=any(h['expected_seq']==probe['expected'] and h['start']==probe['start'] and h['best_expected_orientation']==probe['orientation'] for h in out)
                probe['passes_feature_threshold_reference']=probe['log_lr']>=self.MIN_FEATURE_LOG_LR
            self._trace_event("index_search", pair=pair, role=role, end=end, broad=broad, primer_start=primer["start"], primer_end_exclusive=primer["end"]+1, gap_bounds=[low_gap,high_gap], extent_bounds=extent, searched_windows=trace_windows, expected_index_reference_probes=expected_probes, hits=[self._trace_hit(h) for h in out])
        return out

    def _evaluate(self, seq, qual, iw, pw, broad=False):
        m=self.m; combos=[]; all_ph=[]; all_sigs=[]; all_pairs=[]; all_f=[]; all_r=[]
        extent=min(len(seq),iw+pw)
        stage_counts=Counter() if self.trace is not None else None
        for end in ('left','right'): self._extend_exact_primers(end,extent)
        for pair in sorted(self.pair_indices):
            for model in m['primer_pairs_by_names'][pair]:
                ph={(ps,end):self._primer_candidates(model,ps,end,extent,broad) for ps in ('f','r') for end in ('left','right')}
                for left_ps,right_ps in (('f','r'),('r','f')):
                    for left in ph[left_ps,'left']:
                        for right in ph[right_ps,'right']:
                            if left['end']>=right['start']:
                                if stage_counts is not None: stage_counts['overlapping_primers']+=1
                                continue
                            if stage_counts is not None: stage_counts['compatible_primer_placements']+=1
                            layouts=[('f','r')] if left_ps=='f' else [('r','f')]
                            if self.allow_swapped: layouts.append(tuple(reversed(layouts[0])))
                            for left_role,right_role in layouts:
                                lh=self._indices_near_primer(pair,left_role,'left',left,iw,pw,broad)
                                rh=self._indices_near_primer(pair,right_role,'right',right,iw,pw,broad)
                                if stage_counts is not None:
                                    stage_counts['layouts_tested']+=1
                                    if not lh: stage_counts['no_left_index']+=1
                                    if not rh: stage_counts['no_right_index']+=1
                                if not lh or not rh: continue
                                fs,rs=(lh,rh) if left_role=='f' else (rh,lh)
                                sigs=[x for x in candidate_signatures_from_index_hits(fs,rs,m['signatures_by_indices'])
                                      if (x['primer_f_name'],x['primer_r_name'])==pair]
                                if not sigs:
                                    if stage_counts is not None: stage_counts['no_expected_signature']+=1
                                    continue
                                if stage_counts is not None: stage_counts['layouts_with_expected_signature']+=1
                                linked=[]
                                for primer,indices in ((left,lh),(right,rh)):
                                    for h in indices:
                                        linked.append(dict(primer,index_expected_seq=h['expected_seq'],index_read_end=h['read_end'],
                                                           index_start=h['start'],index_end=h['end']))
                                combos.extend(score_sample_signatures(fs,rs,linked,sigs,self.allow_swapped))
                                all_f.extend(fs); all_r.extend(rs); all_ph.extend(linked); all_sigs.extend(sigs); all_pairs.append(model)
        self.last_result=dict(f_hits=all_f,r_hits=all_r,primer_pair_hits=all_ph,valid_combos=combos,candidate_signatures=all_sigs,candidate_primer_pairs=all_pairs,
            n_f_hits=len(all_f),n_r_hits=len(all_r),n_primer_pair_hits=len(all_ph),n_candidate_signatures=len(all_sigs),n_candidate_primer_pairs=len(all_pairs),n_valid_combos=len(combos))
        if stage_counts is not None:
            self._trace_event('candidate_generation', broad=broad, counts=dict(stage_counts), candidate_samples=sorted({x['sample'] for x in all_sigs}), complete_combo_samples=sorted({x['sample'] for x in combos}))
        ranked=self._score(combos,seq,qual)
        if not ranked:
            self._trace_ranking(ranked,broad,'unassigned','insufficient_evidence')
            return 'unassigned',None,'insufficient_evidence'
        best=ranked[0]; confidence=1/sum(math.exp(c['log_evidence']-best['log_evidence']) for c in ranked)
        best['relative_probability']=confidence
        if not best['absolute_evidence_ok']:
            self._trace_ranking(ranked,broad,'unassigned','insufficient_evidence')
            return 'unassigned',best,'insufficient_evidence'
        if confidence<0.8:
            self._trace_ranking(ranked,broad,'ambiguous','quality_ambiguous')
            return 'ambiguous',best,'quality_ambiguous'
        method='targeted_rescue' if any(h['decoded_distance']>1 for h in best['_features'][:2]) else 'quality_resolved' if len(ranked)>1 else 'approximate'
        self._trace_ranking(ranked,broad,'assigned',method)
        return 'assigned',best,method

    def classify(self, seq, qual, primer_hits=None, monitor_window=None, exact_calls=None, right_offset=None):
        if len(seq)!=len(qual) or any(not 33<=ord(q)<=126 for q in qual):
            raise ValueError('Invalid FASTQ quality string')
        self._prepare_read(seq,qual,primer_hits,monitor_window,exact_calls,len(seq)-min(len(seq),monitor_window or self.index_window) if right_offset is None else right_offset)
        self._calls += 1
        # Include learned extents in the primer discovery envelope; index
        # search and approximate primer windows use independent profiles.
        ranges=[self._ranges(pair) for pair in self.profiles]
        iw=max([self.index_window]+[v[1] for d in ranges for k,v in d.items() if k[-1]=='extent' and v])
        pw=max([self.primer_window]+[v[1] for d in ranges for k,v in d.items() if k[-1]=='span' and v])
        discovery=self._calls % self.DISCOVERY_EVERY == 0
        if self.trace is not None:
            self._trace_event("search_context", fallback_call=self._calls, periodic_discovery=discovery, index_window=iw, primer_window=pw, profile_counts={"__".join(k):v["count"] for k,v in self.profiles.items()}, thresholds=dict(min_feature_lr=4,min_strong_index_lr=100,min_signature_lr=1e8,min_relative_probability=0.8,primer_edit_fraction=self.PRIMER_EDIT_FRACTION))
        status,combo,method=self._evaluate(seq,qual,iw,pw)
        if status!='assigned' or discovery or (combo is not None and combo['total_score']==0):
            status,combo,method=self._evaluate(seq,qual,max(500,iw),max(160,pw),broad=True)
        # Learn only if all four features are exact and no competing sample or
        # alternative physical placement exists in the candidate set.
        if status=='assigned' and combo['total_score']==0:
            exact=[c for c in self.last_result['valid_combos'] if c['total_score']==0]
            structures={(c['sample'],repr(self._combo_structure(c,len(seq)))) for c in exact}
            if len(structures)==1 and combo['f_index'] != combo['r_index'] and combo['primer_f_name'] != combo['primer_r_name']:
                self._record(*self._combo_structure(combo,len(seq)))
        return status,combo,method


if __name__ == '__main__':
    main()

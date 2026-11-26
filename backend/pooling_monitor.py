#!/usr/bin/env python3
from trial_check import check_trial
from licensing import (
    CAP_ADVANCED_SETTINGS,
    CAP_DEMUX_EXPORT,
    CAP_CSV_EXPORT,
    CAP_ETA_REGEX,
    CAP_FULL_INDEX_DETECTION,
    CAP_UNEXPECTED_INDEX_DETECTION,
    get_license_context,
)
import argparse
import csv
import io
import gzip
import glob
import math
import os
import re
import sys
import time
import json
from collections import defaultdict, Counter, OrderedDict
from pathlib import Path
from contextlib import ExitStack
import signal
import threading
from state_lock import interprocess_lock, atomic_write_text
from itertools import product

try:
    import ahocorasick
except ImportError:
    raise SystemExit(
        "Missing dependency: pyahocorasick\n"
        "Install with: pip install pyahocorasick"
    )

# Force immediate stdout/stderr flushing so GUI wrappers can display live backend output.
# This keeps all existing print(...) calls working but makes them behave like print(..., flush=True).
try:
    sys.stdout.reconfigure(line_buffering=True)
    sys.stderr.reconfigure(line_buffering=True)
except Exception:
    pass

import builtins as _builtins


def print(*args, **kwargs):
    kwargs.setdefault("flush", True)
    return _builtins.print(*args, **kwargs)

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT",
    "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG",
    "N": "ACGT",
}

COMP = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn"
)

# Demo-version hard limit: the script will only build the index
# detector from the first 20 unique index sequences seen in the pairing TSV.
# Users may still provide many primer+index combinations, but combinations
# using indices outside this limit will not be detectable and will stay at 0 reads.
DEMO_MAX_DETECTED_INDICES = 20


STOP_REQUESTED = threading.Event()


def request_stop(signum=None, frame=None):
    STOP_REQUESTED.set()


def check_stop():
    if STOP_REQUESTED.is_set():
        raise KeyboardInterrupt


def listen_for_stop():
    # Only enabled for a GUI-owned stdin pipe. EOF also means the GUI left.
    try:
        for line in sys.stdin:
            if line.strip() == "STOP":
                break
    finally:
        request_stop()


def revcomp(seq):
    return seq.translate(COMP)[::-1].upper()


def open_maybe_gz(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


#def looks_like_header(fields, expected):
#    lower = [x.lower() for x in fields]
#    return any(x in lower for x in expected)


def list_fastq_files(directory):
    patterns = ["*.fastq", "*.fastq.gz", "*.fq", "*.fq.gz"]
    files = []

    for pattern in patterns:
        files.extend(glob.glob(os.path.join(directory, pattern)))

    return sorted(files)

def get_file_signature(path):
    try:
        stat = os.stat(path)
        return stat.st_size, stat.st_mtime_ns

    except OSError:
        return None

def discover_ready_fastq_files(directory, processed_files):
    candidates = {}

    for path in list_fastq_files(directory):

        path = os.path.realpath(path)

        if path in processed_files:
            continue

        signature = get_file_signature(path)

        if signature is not None and signature[0] > 0:
            candidates[path] = signature

    if not candidates:
        return []

    # Check that files are not actively being written.
    STOP_REQUESTED.wait(2)
    check_stop()

    ready_files = []

    for path, previous_signature in candidates.items():

        current_signature = get_file_signature(path)

        if current_signature == previous_signature:
            ready_files.append(path)

    return sorted(ready_files)
    
def read_pairing_file(path):
    """
    Index TSV, NO HEADER accepted.

    Required column order:
    1. sample
    2. primer_f_name
    3. primer_r_name
    4. f_index
    5. r_index
    """
    rows = []
    header = ["sample", "primer_f_name", "primer_r_name", "f_index", "r_index"]

    with open(path) as f:
        for line_number, line in enumerate(f, start=1):
            if not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 5:
                raise ValueError(
                    f"Index TSV line {line_number} must have exactly 5 columns "
                    f"but has {len(fields)} columns. "
                    "Expected order: sample, forward primer name, reverse primer name, "
                    "forward index sequence, reverse index sequence."
                )

            row = dict(zip(header, fields))

            # Catch accidental header line clearly.
            if line_number == 1 and row["sample"].strip().lower() in {"sample", "sample_name"}:
                raise ValueError(
                    "Index TSV must NOT contain a header in the demo version. "
                    "Remove the header line and keep this column order: "
                    "sample, forward primer name, reverse primer name, "
                    "forward index sequence, reverse index sequence."
                )

            rows.append(row)

    if not rows:
        raise ValueError("Index TSV is empty.")

    return rows


def read_gene_primers(path):
    """
    Primer TSV, NO HEADER accepted.

    Required column order:
    1. gene_f_primer
    2. f_seq
    3. gene_r_primer
    4. r_seq
    """
    primer_map = {}

    with open(path) as f:
        for line_number, line in enumerate(f, start=1):
            if not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 4:
                raise ValueError(
                    f"Primer TSV line {line_number} must have exactly 4 columns "
                    f"but has {len(fields)} columns. "
                    "Expected order: forward primer name, forward primer sequence, "
                    "reverse primer name, reverse primer sequence."
                )

            gene_f_primer, f_seq, gene_r_primer, r_seq = fields

            # Catch accidental header line clearly.
            if line_number == 1 and gene_f_primer.strip().lower() in {
                "gene_f_primer",
                "forward_primer_name",
            }:
                raise ValueError(
                    "Primer TSV must NOT contain a header in the demo version. "
                    "Remove the header line and keep this column order: "
                    "forward primer name, forward primer sequence, "
                    "reverse primer name, reverse primer sequence."
                )

            primer_map[gene_f_primer] = f_seq.upper()
            primer_map[gene_r_primer] = r_seq.upper()

    if not primer_map:
        raise ValueError("Primer TSV is empty.")

    return primer_map


def read_index_catalog(path):
    """
    Read the catalogue of all possible index/barcode sequences.

    Required format:
      - TAB-separated TSV
      - NO HEADER
      - exactly 2 columns

    Column order:
      1. index name / identifier
      2. index sequence

    The index name may contain arbitrary text.
    The sequence must contain only A, C, G and T.

    Example:
        UDP0001    GAACTGAGCG
        UDP0002    AGGTCAGATA
        UDP0003    CGTCTCATAT
    """
    entries = {}

    with open(path, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue

            fields = line.rstrip("\r\n").split("\t")

            if len(fields) != 2:
                raise ValueError(
                    f"Index catalogue line {line_number} must have exactly "
                    f"2 tab-separated columns but has {len(fields)}. "
                    "Expected: index name<TAB>index sequence."
                )

            label = fields[0].strip()
            seq = fields[1].strip().upper()

            if not label:
                raise ValueError(
                    f"Index catalogue line {line_number} has an empty index name."
                )

            if not seq:
                raise ValueError(
                    f"Index catalogue line {line_number} has an empty index sequence."
                )

            # Explicitly catch a likely header.
            if (
                line_number == 1
                and label.lower() in {
                    "index",
                    "index_name",
                    "name",
                    "id",
                    "barcode",
                    "barcode_name",
                }
                and seq.lower() in {
                    "sequence",
                    "seq",
                    "index_seq",
                    "index_sequence",
                    "barcode_seq",
                    "barcode_sequence",
                }
            ):
                raise ValueError(
                    "Index catalogue must NOT contain a header. "
                    "Remove the header line. Expected format: "
                    "index name<TAB>index sequence."
                )

            # Catalogue indices must be exact DNA sequences.
            if any(base not in {"A", "C", "G", "T"} for base in seq):
                raise ValueError(
                    f"Index catalogue line {line_number} contains a non-ACGT "
                    f"sequence: {seq}. Only A, C, G and T are allowed."
                )

            if label in entries:
                if entries[label] != seq:
                    raise ValueError(
                        f"Duplicate index name {label!r} has different sequences "
                        f"in the index catalogue."
                    )
                else:
                    raise ValueError(
                        f"Duplicate index name {label!r} in the index catalogue."
                    )

            entries[label] = seq

    if not entries:
        raise ValueError("Index catalogue is empty.")

    return entries
    
def expand_iupac(seq, max_variants):
    seq = seq.upper()
    pools = []

    for base in seq:
        if base not in IUPAC:
            raise ValueError(f"Unsupported IUPAC base {base!r} in primer {seq}")
        pools.append(IUPAC[base])

    n = 1
    for p in pools:
        n *= len(p)

    if n > max_variants:
        raise ValueError(
            f"Primer {seq} expands to {n} variants. "
            f"Increase --max-primer-variants if intentional."
        )

    return ["".join(x) for x in product(*pools)]


def build_primer_automaton(primer_map, used_primers, max_variants):
    automaton = ahocorasick.Automaton()

    for primer_name in sorted(used_primers):
        if primer_name not in primer_map:
            raise ValueError(f"Primer {primer_name!r} not found in gene primer file")

        seq = primer_map[primer_name].upper()

        for variant in expand_iupac(seq, max_variants):
            for observed_seq, observed_orientation in (
                (variant, "raw"),
                (revcomp(variant), "rc"),
            ):
                automaton.add_word(observed_seq, {
                    "primer_name": primer_name,
                    "variant": observed_seq,
                    "length": len(observed_seq),
                    "orientation": observed_orientation,
                })

    automaton.make_automaton()
    return automaton


def limit_demo_indices(indices_in_order, max_indices=DEMO_MAX_DETECTED_INDICES):
    """Return the first N unique indices, preserving the pairing TSV order."""
    allowed = []
    seen = set()

    for idx in indices_in_order:
        idx = idx.upper()
        if idx in seen:
            continue
        seen.add(idx)
        allowed.append(idx)

    return set(allowed[:max_indices]), allowed[max_indices:]


def build_index_hash(indices):
    by_len = defaultdict(lambda: defaultdict(list))

    for idx in sorted(indices):
        idx = idx.upper()

        for observed_seq, observed_orientation in (
            (idx, "raw"),
            (revcomp(idx), "rc"),
        ):
            by_len[len(observed_seq)][observed_seq].append({
                "index_original": idx,
                "observed_seq": observed_seq,
                "orientation": observed_orientation,
            })

    return {k: dict(v) for k, v in by_len.items()}


def find_primer_hits(window, automaton):
    hits = []

    for end_pos, data in automaton.iter(window):
        start = end_pos - data["length"] + 1

        hits.append({
            "primer": data["primer_name"],
            "start": start,
            "end": end_pos + 1,
            "orientation": data["orientation"],
            "variant": data["variant"],
        })

    return hits


def find_indices(zone, index_by_len):
    hits = []

    for k, table in index_by_len.items():
        if len(zone) < k:
            continue

        for i in range(0, len(zone) - k + 1):
            kmer = zone[i:i + k]

            if kmer in table:
                for data in table[kmer]:
                    hits.append({
                        "index": data["index_original"],
                        "observed_seq": data["observed_seq"],
                        "orientation": data["orientation"],
                        "start": i,
                        "end": i + k,
                    })

    return hits


def make_left_calls(window, automaton, index_by_len, max_index_distance, primer_hits=None):
    calls = []

    for ph in (find_primer_hits(window, automaton) if primer_hits is None else primer_hits):
        zone_start = max(0, ph["start"] - max_index_distance)
        zone_end = ph["start"]
        zone = window[zone_start:zone_end]

        for ih in find_indices(zone, index_by_len):
            calls.append({
                "side": "left",
                "primer": ph["primer"],
                "primer_orientation": ph["orientation"],
                "index": ih["index"],
                "index_orientation": ih["orientation"],
                "primer_start": ph["start"],
                "primer_end": ph["end"],
                "index_start": zone_start + ih["start"],
                "index_end": zone_start + ih["end"],
            })

    return calls


def make_right_calls(window, automaton, index_by_len, max_index_distance, primer_hits=None):
    calls = []

    for ph in (find_primer_hits(window, automaton) if primer_hits is None else primer_hits):
        zone_start = ph["end"]
        zone_end = min(len(window), ph["end"] + max_index_distance)
        zone = window[zone_start:zone_end]

        for ih in find_indices(zone, index_by_len):
            calls.append({
                "side": "right",
                "primer": ph["primer"],
                "primer_orientation": ph["orientation"],
                "index": ih["index"],
                "index_orientation": ih["orientation"],
                "primer_start": ph["start"],
                "primer_end": ph["end"],
                "index_start": zone_start + ih["start"],
                "index_end": zone_start + ih["end"],
            })

    return calls


class DemuxWriter:
    """Own only explicitly recorded output files; never recursively delete."""
    def __init__(self, stack, directory, input_directory, samples, trim_reads=False):
        self.root = Path(directory).expanduser().resolve()
        source = Path(input_directory).resolve()
        if self.root == source or source in self.root.parents or self.root in source.parents:
            raise ValueError("Demux and input directories must not overlap.")
        self.names = {sample: self.safe_name(sample) for sample in samples}
        names = list(self.names.values())
        if len({n.casefold() for n in names}) != len(names):
            raise ValueError("Sample directory names collide.")
        if any(n.casefold() in {"ambiguous", "unassigned"} for n in names):
            raise ValueError("Reserved sample directory name.")
        self.trim_reads = bool(trim_reads)
        names += ["ambiguous", "unassigned"]
        self.root.mkdir(parents=True, exist_ok=True)
        lock = self.root / ".pooling_monitor_demux.lock"
        if lock.is_symlink():
            raise ValueError("Unsafe demux lock path.")
        stack.enter_context(interprocess_lock(lock, timeout=0.1))
        check_stop()
        manifest = self.root / ".pooling_monitor_demux.json"
        if manifest.is_symlink():
            raise ValueError("Unsafe demux manifest.")
        old = []
        stats_owned = False
        failures_owned = False
        if manifest.exists():
            state = json.loads(manifest.read_text(encoding="utf-8"))
            if state.get("version") != 1 or not isinstance(state.get("directories"), list):
                raise ValueError("Invalid demux ownership manifest.")
            old = state["directories"]
            stats_owned = state.get("statistics") is True
            failures_owned = state.get("trim_failure_files") is True
        for name in set(old + names):
            if not isinstance(name, str) or self.safe_name(name) != name:
                raise ValueError("Unsafe manifest directory name.")
            folder = self.root / name
            target = folder / "reads.fastq.gz"
            if folder.is_symlink() or target.is_symlink():
                raise ValueError(f"Unsafe demux output: {target}")
            if target.exists() and (not target.is_file() or name not in old):
                raise ValueError(f"Refusing to overwrite unmanaged output: {target}")
            failure = folder / "trim_failed.fastq.gz"
            if failure.is_symlink() or (failure.exists() and (not failure.is_file() or not failures_owned or name not in old)):
                raise ValueError(f"Refusing to overwrite unmanaged output: {failure}")
            if folder.exists() and not folder.is_dir():
                raise ValueError(f"Not a directory: {folder}")
        stats_path = self.root / "demux_statistics.csv"
        if stats_path.is_symlink() or (stats_path.exists() and (not stats_owned or not stats_path.is_file())):
            raise ValueError("Refusing to overwrite unmanaged demux statistics.")
        # Record the union first so interrupted cleanup remains recoverable.
        atomic_write_text(manifest, json.dumps({"version": 1, "statistics": True, "trim_reads": self.trim_reads, "trim_failure_files": True, "directories": sorted(set(old + names))}))
        for name in old:
            (self.root / name / "reads.fastq.gz").unlink(missing_ok=True)
            if failures_owned:
                (self.root / name / "trim_failed.fastq.gz").unlink(missing_ok=True)
        for name in names:
            (self.root / name).mkdir(exist_ok=True)
        atomic_write_text(manifest, json.dumps({"version": 1, "statistics": True, "trim_reads": self.trim_reads, "trim_failure_files": True, "directories": names}))
        self.writers = OrderedDict()
        self.stats = Counter()
        self.sample_stats = Counter()
        self.method_stats = Counter()
        self.stats_path = self.root / "demux_statistics.csv"
        stack.callback(self.finish)
        self.save_stats()

    @staticmethod
    def safe_name(name):
        name = re.sub(r'[<>:"/\\|?*\x00-\x1f]', '_', str(name).strip()).rstrip(' .')
        if name in {'', '.', '..'}:
            raise ValueError("Invalid sample name.")
        if re.fullmatch(r'CON|PRN|AUX|NUL|COM[1-9¹²³]|LPT[1-9¹²³]', name.split('.')[0], re.I):
            name = '_' + name
        return name

    def write(self, category, record, sample=None, method=None, trim_failed=False):
        name = self.names[sample] if category == "assigned" else category
        filename = "trim_failed.fastq.gz" if trim_failed and category == "assigned" else "reads.fastq.gz"
        key = (name, filename)
        if key in self.writers:
            handle = self.writers.pop(key)
        else:
            if len(self.writers) >= 64:
                self.writers.popitem(last=False)[1].close()
            handle = gzip.open(self.root / name / filename, "at", compresslevel=1, encoding="utf-8", newline="\n")
        self.writers[key] = handle
        handle.write("\n".join(record) + "\n")
        if trim_failed and category == "assigned":
            self.stats["trim_failed"] += 1
        self.stats[category] += 1
        if category == "assigned":
            self.sample_stats[sample] += 1
            self.method_stats[method or "unknown"] += 1

    def save_stats(self):
        total = sum(self.stats[k] for k in ("assigned", "ambiguous", "unassigned"))
        buf = io.StringIO(newline="")
        writer = csv.writer(buf)
        writer.writerow(["category", "sample", "reads", "percent_of_total"])
        def row(category, name, count):
            writer.writerow([category, name, count, f"{100*count/total if total else 0:.6f}"])
        for sample in self.names:
            row("sample", sample, self.sample_stats[sample])
        for category in ("assigned", "unassigned", "ambiguous"):
            row("summary", "TOTAL_"+category.upper(), self.stats[category])
        row("summary", "TOTAL_READS", total)
        row("output_processing", "TRIM_FAILED_ASSIGNED", self.stats["trim_failed"])
        for method in ("exact", "approximate", "quality_resolved", "targeted_rescue"):
            row("assignment_method", method, self.method_stats[method])
        atomic_write_text(self.stats_path, buf.getvalue())

    def finish(self):
        self.close()
        self.save_stats()

    def close(self):
        error = None
        while self.writers:
            try:
                self.writers.popitem()[1].close()
            except OSError as exc:
                error = exc
        if error:
            raise error


def fastq_iter(path):
    with open_maybe_gz(path) as f:
        while True:
            h = f.readline()

            if not h:
                break

            seq = f.readline()
            plus = f.readline()
            qual = f.readline()

            if not seq or not plus or not qual:
                raise ValueError(
                    f"Incomplete FASTQ record in {path}"
                )

            seq = seq.rstrip("\r\n")
            qual = qual.rstrip("\r\n")

            if not h.startswith("@"):
                raise ValueError(
                    f"Invalid FASTQ header in {path}"
                )

            if not plus.startswith("+"):
                raise ValueError(
                    f"Invalid FASTQ separator in {path}"
                )

            if len(seq) != len(qual):
                raise ValueError(
                    f"Sequence and quality length mismatch in {path}"
                )

            yield h.rstrip("\r\n"), seq, plus.rstrip("\r\n"), qual


def format_time(minutes):
    if math.isinf(minutes):
        return "NA"
    if minutes <= 0:
        return "0 min"
    if minutes < 1:
        return "<1 min"
    if minutes < 60:
        return f"{minutes:.1f} min"
    return f"{minutes / 60:.2f} h"


def main(licence_context, stack):
    ap = argparse.ArgumentParser(
        description="Fast ONT sample counter using primer-pair + index-pair logic"
    )

    ap.add_argument("--fastq-dir", required=True)
    ap.add_argument("--minutes-per-file", type=float, required=True)
    ap.add_argument("--pairing", required=True)
    ap.add_argument("--gene-primers", required=True)
    ap.add_argument("--target", type=int, required=True)

    ap.add_argument("--window", type=int, default=250)
    ap.add_argument("--max-index-distance", type=int, default=80)
    ap.add_argument("--max-primer-variants", type=int, default=4096)
    ap.add_argument("--report-every", type=int, default=10000)
    ap.add_argument("--ignore-sample-regex", default=None)
    ap.add_argument(
        "--index-catalog",
        default=None,
        help=(
            "Licensed mode only. TSV/list containing all possible index/barcode "
            "sequences. Indices absent from the run pairing file are reported as unexpected."
        ),
    )
    ap.add_argument(
        "--top-unexpected",
        type=int,
        default=10,
        help="Licensed mode only. Number of most abundant unexpected indices to show.",
    )
    ap.add_argument(
        "--csv-output",
        default=None,
        help="Licensed mode only. CSV file updated after every report and at the end of the run",
    )
    ap.add_argument(
        "--json-report",
        action="store_true",
        help="Emit structured JSON reports for graphical frontend"
    )
    
    ap.add_argument("--demux-dir", help="Paid: regenerate sample FASTQ files in this directory")
    ap.add_argument("--demux-unassigned", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--demux-trim", action="store_true", help="Remove primers and external flanks; normalize assigned inserts to forward orientation")
    ap.add_argument("--gui-stop-pipe", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--diagnostic-ids", help=argparse.SUPPRESS)
    ap.add_argument("--diagnostic-output", help=argparse.SUPPRESS)
    args = ap.parse_args()
    if bool(args.diagnostic_ids) != bool(args.diagnostic_output) or (args.diagnostic_ids and not args.demux_dir):
        ap.error("Diagnostics require --diagnostic-ids, --diagnostic-output and --demux-dir")
    if args.gui_stop_pipe:
        threading.Thread(target=listen_for_stop, daemon=True).start()
    check_stop()
    if (args.demux_unassigned or args.demux_trim) and not args.demux_dir:
        ap.error("Demux output options require --demux-dir")

    # Paid features are capability-gated independently. A valid commercial
    # licence is re-verified when each requested capability is enabled, rather
    # than trusting one global startup boolean for every paid function.
    advanced_changed = any([
        args.window != 250,
        args.max_index_distance != 80,
        args.max_primer_variants != 4096,
        args.report_every != 10000,
    ])

    try:
        if args.demux_dir:
            licence_context.require(CAP_DEMUX_EXPORT, "Demultiplexed FASTQ export")
            licence_context.require(CAP_FULL_INDEX_DETECTION, "Full index detection")
        if advanced_changed:
            licence_context.require(CAP_ADVANCED_SETTINGS, "Advanced detection settings")
        if args.ignore_sample_regex not in (None, ""):
            licence_context.require(CAP_ETA_REGEX, "Ignore-samples-for-ETA regex")
        if args.index_catalog not in (None, "") or args.top_unexpected != 10:
            licence_context.require(
                CAP_UNEXPECTED_INDEX_DETECTION,
                "Unexpected-index detection",
            )
        if args.csv_output not in (None, ""):
            licence_context.require(CAP_CSV_EXPORT, "CSV export")
    except PermissionError as exc:
        raise SystemExit(str(exc))

    # Validate regex explicitly so a malformed licensed setting fails with a clear
    # message before processing starts.
    if args.ignore_sample_regex:
        try:
            re.compile(args.ignore_sample_regex)
        except re.error as exc:
            raise SystemExit(f"Invalid --ignore-sample-regex: {exc}")

    if not os.path.isdir(args.fastq_dir):
        raise SystemExit(
            f"FASTQ directory does not exist: {args.fastq_dir}"
        )

    if args.minutes_per_file <= 0:
        raise SystemExit("Minutes per file must be greater than zero.")

    fastq_files = []
    processed_files = set()

    sequencing_minutes = 0.0
    monitoring_interval = args.minutes_per_file * 60

    pairing = read_pairing_file(args.pairing)
    primer_map = read_gene_primers(args.gene_primers)

    used_primers = set()
    indices_in_order = []
    valid = defaultdict(list)
    sample_names = []

    for row in pairing:
        sample = row["sample"]
        fp = row["primer_f_name"]
        rp = row["primer_r_name"]
        fi = row["f_index"].upper()
        ri = row["r_index"].upper()

        sample_names.append(sample)

        used_primers.add(fp)
        used_primers.add(rp)

        indices_in_order.append(fi)
        indices_in_order.append(ri)

        key = (
            frozenset([fp, rp]),
            frozenset([fi, ri]),
        )

        valid[key].append(sample)

    expected_indices = {idx.upper() for idx in indices_in_order}
    index_labels_by_seq = defaultdict(list)
    unexpected_indices = set()
    
    if licence_context.allows(CAP_FULL_INDEX_DETECTION):
        try:
            licence_context.require(CAP_FULL_INDEX_DETECTION, "Full index detection")
        except PermissionError as exc:
            raise SystemExit(str(exc))
        ignored_demo_indices = []
        if args.index_catalog:
            try:
                index_catalog = read_index_catalog(args.index_catalog)
            except (OSError, ValueError) as exc:
                raise SystemExit(f"Cannot read index catalogue: {exc}")

            for label, seq in index_catalog.items():
                index_labels_by_seq[seq].append(label)

            catalog_sequences = set(index_catalog.values())
            
            active_indices = (expected_indices | catalog_sequences)

            # Catalogue sequences already expected in this run are not unexpected.
            unexpected_indices = (catalog_sequences - expected_indices)
        else:
            active_indices = set(expected_indices)
    else:
        active_indices, ignored_demo_indices = (limit_demo_indices(indices_in_order))

    if not active_indices:
        raise SystemExit("No index sequences found in pairing file")

    primer_automaton = build_primer_automaton(
        primer_map,
        used_primers,
        max_variants=args.max_primer_variants,
    )

    index_by_len = build_index_hash(active_indices)

    counts = defaultdict(int)
    total_bases_by_sample = defaultdict(int)
    read_length_counts = defaultdict(Counter)

    unexpected_counts = defaultdict(int)
    unexpected_context_counts = defaultdict(int)
    unexpected_reads = 0

    # Primer-pair contexts that are valid for at least one expected sample.
    expected_primer_sets = {key[0] for key in valid}

    total_reads = 0
    assigned_reads = 0
    ambiguous_reads = 0
    unassigned_reads = 0

    reads_with_left_call = 0
    reads_with_right_call = 0
    reads_with_both_side_calls = 0

    start_time = time.time()

    ignore_re = re.compile(args.ignore_sample_regex) if args.ignore_sample_regex else None

    def is_ignored(sample):
        return bool(
            ignore_re is not None
            and ignore_re.search(sample)
        )
    def print_report(final=False):
        script_runtime_min = max((time.time() - start_time) / 60, 1e-9)

        print()
        print("FINAL REPORT" if final else "LIVE REPORT")
        print("=" * 40)
        print(f"FASTQ chunks:             {len(fastq_files)}")
        print(f"Minutes per chunk:        {args.minutes_per_file:.2f}")
        print(f"Sequencing minutes used:  {sequencing_minutes:.2f}")
        print(f"Script runtime minutes:   {script_runtime_min:.2f}")
        print(f"Total reads:              {total_reads}")
        print(f"Assigned reads:           {assigned_reads}")
        print(f"Ambiguous reads:          {ambiguous_reads}")
        print(f"Unassigned reads:         {unassigned_reads}")
        if licence_context.allows(CAP_FULL_INDEX_DETECTION):
            print(f"Licensed indices:         {len(active_indices)}")
            if args.index_catalog:
                print(f"Expected run indices:     {len(expected_indices)}")
                print(f"Unexpected catalogue indices: {len(unexpected_indices)}")
                print(f"Reads with unexpected index:  {unexpected_reads}")
        else:
            print(f"Demo detected indices:    {len(active_indices)} / {DEMO_MAX_DETECTED_INDICES}")
            if ignored_demo_indices:
                print(f"Demo ignored indices:     {len(set(ignored_demo_indices))}")

        if total_reads:
            print(f"Assigned percent:         {assigned_reads / total_reads * 100:.2f}%")
            print(f"Reads with left call:     {reads_with_left_call} ({reads_with_left_call / total_reads * 100:.2f}%)")
            print(f"Reads with right call:    {reads_with_right_call} ({reads_with_right_call / total_reads * 100:.2f}%)")
            print(f"Reads with both sides:    {reads_with_both_side_calls} ({reads_with_both_side_calls / total_reads * 100:.2f}%)")

        print()

        headers = [
            "sample",
            "reads",
            "status",
            "ignored_for_ETA",
            "avg_rate_per_min",
            "ETA_avg",
        ]

        rows = []
        eta_values = []
        eta_samples = []
        json_samples = []
        completed_samples = 0
        
        for sample in sample_names:

            c = counts[sample]

            status = "OK" if c >= args.target else "LOW"

            avg_rate = (
                c / sequencing_minutes
                if sequencing_minutes > 0 else 0.0
            )
            # Average raw read length in bp.
            avg_read_length = (
                total_bases_by_sample[sample] / c
                if c > 0 else None
            )

            # Existing ETA calculation.
            if c >= args.target:
                eta = 0.0
                completed_samples += 1

            elif avg_rate > 0:
                eta = (args.target - c) / avg_rate

            else:
                eta = math.inf

            ignored = is_ignored(sample)

            # Existing text and CSV output.
            rows.append([
                sample,
                str(c),
                status,
                str(ignored),
                f"{avg_rate:.2f}",
                format_time(eta),
            ])

            # Structured data for graphical frontend.
            if args.json_report:

                json_samples.append({
                    "sample": sample,
                    "reads": c,
                    "status": status,
                    "target_reads": args.target,
                    "ignored_for_ETA": ignored,

                    "total_bases": total_bases_by_sample[sample],

                    "avg_read_length": avg_read_length,

                    "read_length_counts": dict(
                        read_length_counts[sample]
                    ),

                    "avg_rate_per_min": avg_rate,

                    "eta_minutes": (
                        eta if math.isfinite(eta) else None
                    ),

                    "eta_display": format_time(eta),

                    "target_reached": c >= args.target,

                    "target_progress_percent": (
                        c / args.target * 100
                        if args.target > 0 else None
                    ),
                })

            if not ignored:
                eta_values.append(eta)
                eta_samples.append(sample)

        if args.csv_output and licence_context.allows(CAP_CSV_EXPORT):
            csv_path = os.path.abspath(os.path.expanduser(args.csv_output))
            csv_dir = os.path.dirname(csv_path)
            if csv_dir:
                os.makedirs(csv_dir, exist_ok=True)

            temp_csv = csv_path + ".tmp"
            with open(temp_csv, "w", newline="", encoding="utf-8") as csv_handle:
                writer = csv.writer(csv_handle)
                writer.writerow(headers)
                writer.writerows(rows)
            os.replace(temp_csv, csv_path)

        # Dynamically size each column from its header and displayed values.
        widths = [
            max(len(headers[i]), max((len(row[i]) for row in rows), default=0))
            for i in range(len(headers))
        ]

        # Text columns are left-aligned; numeric and ETA columns are right-aligned.
        alignments = ["<", ">", "<", "<", ">", ">"]

        def format_table_row(values):
            return "  ".join(
                f"{value:{alignment}{width}}"
                for value, alignment, width in zip(values, alignments, widths)
            )

        print(format_table_row(headers))
        print("  ".join("-" * width for width in widths))

        for row in rows:
            print(format_table_row(row))

        if eta_samples:
            weakest = min(eta_samples, key=lambda s: counts[s])
            overall_eta = max(eta_values)
        else:
            weakest = "NA"
            overall_eta = math.inf

        print()
        if weakest != "NA":
            print(f"Weakest non-ignored sample: {weakest} ({counts[weakest]} reads)")
        else:
            print("Weakest non-ignored sample: NA")

        print(f"Estimated time until all non-ignored samples reach target: {format_time(overall_eta)}")

        if args.index_catalog and licence_context.allows(CAP_UNEXPECTED_INDEX_DETECTION):
            print()
            print(f"Top {args.top_unexpected} unexpected indices")
            print("index_label  index_seq  reads  percent_of_total_reads")
            top_rows = sorted(
                unexpected_counts.items(),
                key=lambda x: (-x[1], x[0]),
            )[:args.top_unexpected]
            if top_rows:
                for seq_key, c in top_rows:
                    labels = ",".join(sorted(index_labels_by_seq.get(seq_key, [seq_key])))
                    pct = (c / total_reads * 100.0) if total_reads else 0.0
                    print(f"{labels}  {seq_key}  {c}  {pct:.4f}%")
            else:
                print("None detected")

            if unexpected_context_counts:
                print()
                print("Unexpected-index contexts")
                print("unexpected_index  paired_index  primer_pair  reads")
                for (unexpected_seq, paired_seq, primer_pair), c in sorted(
                    unexpected_context_counts.items(),
                    key=lambda x: (-x[1], x[0]),
                )[:args.top_unexpected]:
                    unexpected_labels = ",".join(
                        sorted(index_labels_by_seq.get(unexpected_seq, [unexpected_seq]))
                    )
                    paired_labels = ",".join(
                        sorted(index_labels_by_seq.get(paired_seq, [paired_seq]))
                    )
                    print(
                        f"{unexpected_labels}({unexpected_seq})  "
                        f"{paired_labels}({paired_seq})  "
                        f"{'/'.join(primer_pair)}  {c}"
                    )

            if args.csv_output:
                base, _ = os.path.splitext(os.path.abspath(os.path.expanduser(args.csv_output)))
                unexpected_csv = base + "_unexpected_indices.csv"
                temp_unexpected_csv = unexpected_csv + ".tmp"
                with open(temp_unexpected_csv, "w", newline="", encoding="utf-8") as handle:
                    writer = csv.writer(handle)
                    writer.writerow([
                        "unexpected_index_label",
                        "unexpected_index_seq",
                        "paired_index_label",
                        "paired_index_seq",
                        "primer_pair",
                        "reads",
                        "percent_of_total_reads",
                    ])
                    for (unexpected_seq, paired_seq, primer_pair), c in sorted(
                        unexpected_context_counts.items(),
                        key=lambda x: (-x[1], x[0]),
                    ):
                        unexpected_labels = ",".join(
                            sorted(index_labels_by_seq.get(unexpected_seq, [unexpected_seq]))
                        )
                        paired_labels = ",".join(
                            sorted(index_labels_by_seq.get(paired_seq, [paired_seq]))
                        )
                        pct = (c / total_reads * 100.0) if total_reads else 0.0
                        writer.writerow([
                            unexpected_labels,
                            unexpected_seq,
                            paired_labels,
                            paired_seq,
                            "/".join(primer_pair),
                            c,
                            f"{pct:.6f}",
                        ])
                os.replace(temp_unexpected_csv, unexpected_csv)

        print("=" * 40)

        # Structured report for graphical frontend.
        if args.json_report:

            report = {
                "event": "monitoring_update",
                "schema_version": 1,

                "final": final,

                "timestamp": time.time(),

                "total_reads": total_reads,
                "assigned_reads": assigned_reads,
                "ambiguous_reads": ambiguous_reads,
                "unassigned_reads": unassigned_reads,

                "assigned_percent": (
                    assigned_reads / total_reads * 100
                    if total_reads else 0.0
                ),

                "total_samples": len(sample_names),
                "completed_samples": completed_samples,

                "target_reads": args.target,

                "overall_eta_minutes": (
                    overall_eta
                    if math.isfinite(overall_eta)
                    else None
                ),

                "overall_eta_display": format_time(overall_eta),

                "weakest_sample": weakest,

                "fastq_chunks": len(fastq_files),

                "minutes_per_chunk": args.minutes_per_file,

                "sequencing_minutes": sequencing_minutes,

                "script_runtime_minutes": script_runtime_min,

                "reads_with_left_call": reads_with_left_call,
                "reads_with_right_call": reads_with_right_call,
                "reads_with_both_side_calls": reads_with_both_side_calls,

                "unexpected_reads": unexpected_reads,

                "samples": json_samples,
            }

            print(
                "JSON_REPORT\t" +
                json.dumps(
                    report,
                    separators=(",", ":"),
                    allow_nan=False
                ),
                flush=True
            )
            
    print()
    demux = None
    diagnostic_ids = {}
    diagnostic_file = None
    if args.diagnostic_ids:
        with open(args.diagnostic_ids, encoding="utf-8") as fh:
            for line in fh:
                fields = line.rstrip("\r\n").split("\t")
                if fields[0] and fields[0] != "read_id":
                    diagnostic_ids[fields[0]] = fields[1] if len(fields)>1 else None
        if not diagnostic_ids:
            raise ValueError("Diagnostic ID list is empty")
        destination = Path(args.diagnostic_output).expanduser().resolve()
        source = Path(args.fastq_dir).resolve()
        demux_root = Path(args.demux_dir).resolve()
        if any(destination == base or base in destination.parents for base in (source, demux_root)):
            raise ValueError("Diagnostic output must be outside FASTQ and demux directories")
        diagnostic_file = stack.enter_context(destination.open("x", encoding="utf-8"))
    if args.demux_dir:
        from demultiplexer import HybridClassifier
        classifier = HybridClassifier(args.pairing, args.gene_primers, args.window, args.max_index_distance + max(map(len, primer_map.values())),
                                      monitor_primer_sequences=set(primer_automaton.keys()), trim_reads=args.demux_trim)
        check_stop()
        demux = DemuxWriter(stack, args.demux_dir, args.fastq_dir, sample_names, trim_reads=args.demux_trim)
        print(f"Demultiplexing output: {demux.root}")
        print(f"Demux trimming: {'insert only, normalized' if args.demux_trim else 'raw reads'}")
    print(f"Monitoring directory:  {args.fastq_dir}")
    print(f"Monitoring interval:   {args.minutes_per_file:.2f} min")
    print(f"Minutes per chunk:     {args.minutes_per_file:.2f}")
    print(f"Available FASTQ files: {len(list_fastq_files(args.fastq_dir))}")
    if licence_context.is_licensed:
        print(f"Licence mode:          FULL")
        print(f"Detected indices:      {len(active_indices)}")
        if args.index_catalog:
            print(f"Index catalogue:       {args.index_catalog}")
            print(f"Unexpected candidates: {len(unexpected_indices)}")
    else:
        print(f"Licence mode:          TRIAL")
        print(f"Demo detected indices: {len(active_indices)} / {DEMO_MAX_DETECTED_INDICES}")
        if ignored_demo_indices:
            print(
                "DEMO LIMIT: only the first "
                f"{DEMO_MAX_DETECTED_INDICES} unique indices from the pairing file "
                "will be detected. Samples using later indices will remain at 0 reads."
            )
    print()
        
    try:
        while True:

            check_stop()
            cycle_start = time.monotonic()
            if demux:
                licence_context.require(CAP_DEMUX_EXPORT, "Demultiplexed FASTQ export")
                licence_context.require(CAP_FULL_INDEX_DETECTION, "Full index detection")

            new_files = discover_ready_fastq_files(
                args.fastq_dir,
                processed_files
            )

            if new_files:
                print(
                    f"New FASTQ chunks: {len(new_files)}",
                    flush=True
                )
            else:
                print(
                    "No new FASTQ files detected.",
                    flush=True
                )

            for fq in new_files:
                check_stop()

                print(f"Processing: {fq}", flush=True)

                try:
                    for record in fastq_iter(fq):
                        check_stop()
                        seq = record[1].upper()

                        total_reads += 1

                        left = seq[:args.window]
                        right = seq[-args.window:]

                        left_primer_hits = find_primer_hits(left, primer_automaton)
                        right_primer_hits = find_primer_hits(right, primer_automaton)

                        left_calls = make_left_calls(
                            left,
                            primer_automaton,
                            index_by_len,
                            args.max_index_distance,
                            primer_hits=left_primer_hits,
                        )

                        right_calls = make_right_calls(
                            right,
                            primer_automaton,
                            index_by_len,
                            args.max_index_distance,
                            primer_hits=right_primer_hits,
                        )

                        if left_calls:
                            reads_with_left_call += 1

                        if right_calls:
                            reads_with_right_call += 1

                        if left_calls and right_calls:
                            reads_with_both_side_calls += 1

                        sample_hits = []

                        for lc in left_calls:
                            for rc in right_calls:

                                primer_set = frozenset([
                                    lc["primer"],
                                    rc["primer"]
                                ])

                                index_set = frozenset([
                                    lc["index"],
                                    rc["index"]
                                ])

                                key = (primer_set, index_set)

                                if key in valid:
                                    sample_hits.extend(valid[key])

                        # Unexpected-index detection.
                        if (
                            args.index_catalog
                            and licence_context.allows(
                                CAP_UNEXPECTED_INDEX_DETECTION
                            )
                            and left_calls
                            and right_calls
                        ):

                            unexpected_on_read = set()
                            unexpected_contexts_on_read = set()

                            for lc in left_calls:
                                for rc in right_calls:

                                    primer_set = frozenset([
                                        lc["primer"],
                                        rc["primer"]
                                    ])

                                    if primer_set not in expected_primer_sets:
                                        continue

                                    primer_pair = tuple(
                                        sorted(primer_set)
                                    )

                                    left_index = lc["index"]
                                    right_index = rc["index"]

                                    if left_index in unexpected_indices:

                                        unexpected_on_read.add(
                                            left_index
                                        )

                                        unexpected_contexts_on_read.add(
                                            (
                                                left_index,
                                                right_index,
                                                primer_pair
                                            )
                                        )

                                    if right_index in unexpected_indices:

                                        unexpected_on_read.add(
                                            right_index
                                        )

                                        unexpected_contexts_on_read.add(
                                            (
                                                right_index,
                                                left_index,
                                                primer_pair
                                            )
                                        )

                            if unexpected_on_read:

                                unexpected_reads += 1

                                for detected_index in unexpected_on_read:
                                    unexpected_counts[detected_index] += 1

                                for context_key in unexpected_contexts_on_read:
                                    unexpected_context_counts[context_key] += 1

                        # Sample assignment.
                        unique_hits = sorted(set(sample_hits))

                        if len(unique_hits) == 1:

                            sample = unique_hits[0]

                            counts[sample] += 1

                            read_length = len(seq)

                            total_bases_by_sample[sample] += read_length

                            if args.json_report:
                                read_length_counts[sample][read_length] += 1

                            assigned_reads += 1

                        elif len(unique_hits) > 1:

                            ambiguous_reads += 1

                        else:

                            unassigned_reads += 1

                        if demux:
                            rid = record[0].split()[0][1:] if diagnostic_file is not None else None
                            selected = rid in diagnostic_ids
                            if selected:
                                classifier.engine.trace = []
                                classifier.engine.trace_expected = diagnostic_ids[rid]
                            category, demux_sample, output_record = classifier.classify(
                                record, unique_hits, left_calls, right_calls, len(seq)-len(right),
                                primer_hits=(left_primer_hits, right_primer_hits), monitor_window=args.window
                            )
                            demux.write(category, output_record, demux_sample, classifier.last_method, classifier.last_trim_failed)
                            if selected:
                                entry = dict(schema_version=1, read_id=rid, expected_sample=diagnostic_ids[rid],
                                    status=category, observed_sample=demux_sample, assignment_method=classifier.last_method,
                                    trim_reads=args.demux_trim, trim_failed=classifier.last_trim_failed,
                                    expected_signatures=classifier.signatures.get(diagnostic_ids[rid], []), raw_sequence=record[1], raw_quality=record[3],
                                    decision_reason=classifier.last_decision_reason, read_length=len(seq),
                                    monitor_exact_samples=list(unique_hits), monitor_left_primers=left_primer_hits,
                                    monitor_right_primers=right_primer_hits, monitor_left_calls=left_calls,
                                    monitor_right_calls=right_calls, right_offset=len(seq)-len(right),
                                    events=classifier.engine.trace)
                                diagnostic_file.write(json.dumps(entry, allow_nan=False, default=list)+"\n")
                                diagnostic_file.flush()
                                classifier.engine.trace = None
                                classifier.engine.trace_expected = None
                                classifier.engine.trace_signatures = []

                except (OSError, EOFError, ValueError) as exc:

                    raise SystemExit(
                        f"FASTQ processing failed: {fq}\n"
                        f"Reason: {exc}\n"
                        "Restart monitoring to rebuild statistics."
                    ) from exc

                if demux:
                    demux.finish()

                # Mark file as processed only after successful reading.
                processed_files.add(fq)
                fastq_files.append(fq)

                sequencing_minutes = (
                    len(processed_files) *
                    args.minutes_per_file
                )

            # Generate cumulative report once per monitoring cycle.
            print_report(final=False)

            # Maintain the user-selected monitoring interval.
            elapsed = time.monotonic() - cycle_start

            waiting_time = max(
                0.0,
                monitoring_interval - elapsed
            )

            print(
                f"Waiting {waiting_time / 60:.2f} minutes "
                "until next monitoring cycle.",
                flush=True
            )

            STOP_REQUESTED.wait(waiting_time)
            check_stop()

    except KeyboardInterrupt:

        print("\nStop requested; finalizing output files.", flush=True)

if __name__ == "__main__":
    licence_context = get_license_context()

    if licence_context.is_licensed:
        payload = licence_context.payload or {}
        print(f"Licensed to: {payload.get('customer', 'Unknown')}")
        print(f"Licence ID: {payload.get('license_id', 'Unknown')}")
    else:
        check_trial()

    signal.signal(signal.SIGTERM, request_stop)
    signal.signal(signal.SIGINT, request_stop)
    try:
        with ExitStack() as stack:
            main(licence_context, stack)
        if STOP_REQUESTED.is_set():
            print("Monitoring stopped safely.")
    except (OSError, ValueError, PermissionError, TimeoutError) as exc:
        raise SystemExit(f"Monitoring failed: {exc}")
    except KeyboardInterrupt:
        print("Monitoring stopped.")

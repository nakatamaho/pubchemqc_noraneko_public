#!/usr/bin/env python3
"""
Extract optimized geometries from PubChemQC .tar files into per-molecule XYZ files.

For every .gas.json.xz inside each Compound_*.tar:
  geometry source : data[cid]["wB97X-D_def2-SVP"]["atomcoords"][-1]
                    data[cid]["wB97X-D_def2-SVP"]["atomnos"]
  output file     : <output_root>/<tar_key>/<cid>.xyz
                    where tar_key = leading 'Compound_NNNNNNNNNN_NNNNNNNNNN'
                    segment of the tar filename (robust to the optional
                    embedded hash component).
  XYZ format      : line 1  : N
                    line 2  : wB97X-D/def2-SVP opt +CREST conformer search
                    line 3+ : <symbol>  x  y  z          (Angstrom)

Pipeline (mirrors the CSV extractor):
  prefetch thread -> reader (main proc) -> worker procs -> writer thread
The worker processes write XYZ files directly; the writer thread only
updates progress counters and records per-tar checkpoint entries.
e.g.
python3 extract_opt_xyz.py /work3/pubchemqc_noraneko/json_tars output     --workers 16 --queue-size 8 --sort-tars
"""

import argparse
import io
import json
import lzma
import multiprocessing as mp
import os
import queue as _queue
import sys
import tarfile
import threading
import time

# ── Constants ──────────────────────────────────────────────────────────────────
METHOD_KEY      = "wB97X-D_def2-SVP"
NEUTRAL_KEY     = "neutral"
ATOMCOORDS_KEY  = "atomcoords"
ATOMNOS_KEY     = "atomnos"
COMMENT_LINE    = "CREST GFN2-xTB conformer search + wB97X-D/def2-SVP opt"
PREFETCH_AHEAD  = 3

_WORKER_SENTINEL = None
_TAG_DONE        = "D"   # (tag, tar_path, n_written, n_skipped, n_errors)

# IUPAC element symbols indexed by atomic number Z. Index 0 is a placeholder
# so ELEMENTS[Z] returns the symbol directly. Covers Z=1..118.
ELEMENTS = (
    "X",
    "H",  "He",
    "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne",
    "Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar",
    "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni",
    "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd",
    "Ag", "Cd", "In", "Sn", "Sb", "Te", "I",  "Xe",
    "Cs", "Ba",
    "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy",
    "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn",
    "Fr", "Ra",
    "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf",
    "Es", "Fm", "Md", "No", "Lr",
    "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn",
    "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
)


# ── Filename canonicalization ──────────────────────────────────────────────────
def tar_key(path: str) -> str:
    """
    Canonical identifier for a Compound_*.tar file.
    Robust to absolute/relative paths and to the optional embedded hash:
        Compound_000000000001_000000025000.tar
        Compound_000000000001_000000025000.<hash>.tar
    Returns the leading 'Compound_NNNNNNNNNN_NNNNNNNNNN' segment.
    """
    name = os.path.basename(path)
    if name.endswith(".tar"):
        name = name[:-4]
    return name.split(".", 1)[0]


# ── XYZ formatting ─────────────────────────────────────────────────────────────
def build_xyz(atomnos, coords_frame) -> str:
    """
    Build the XYZ text body for one molecule. Caller must guarantee
    len(atomnos) == len(coords_frame). Coordinates are Angstrom.
    """
    n = len(atomnos)
    lines = [str(n), COMMENT_LINE]
    for z, xyz in zip(atomnos, coords_frame):
        sym = ELEMENTS[z] if 0 <= z < len(ELEMENTS) else f"Z{z}"
        x, y, zc = xyz
        lines.append(f"{sym:<3s} {x:>16.10f} {y:>16.10f} {zc:>16.10f}")
    lines.append("")            # trailing newline
    return "\n".join(lines)


# ── Prefetch thread ────────────────────────────────────────────────────────────
def prefetcher_fn(prefetch_q: _queue.Queue, done_event: threading.Event) -> None:
    """Warm OS page cache by reading each .tar as raw bytes and discarding."""
    while not done_event.is_set():
        try:
            tar_path = prefetch_q.get(timeout=1.0)
        except _queue.Empty:
            continue
        if tar_path is None:
            return
        try:
            with open(tar_path, "rb") as fh:
                fh.read()
        except OSError:
            pass


# ── Worker process ─────────────────────────────────────────────────────────────
def worker_fn(work_q: mp.Queue, result_q: mp.Queue, output_root: str) -> None:
    """
    Receive (tar_path, tar_bytes | Exception), open the tar in memory,
    iterate .gas.json.xz members, write one XYZ file per molecule directly
    to disk, and report per-tar (n_written, n_skipped, n_errors) via result_q.
    """

    def _process_tar(tar_path: str, payload: bytes):
        n_written = n_skipped = n_errors = 0
        out_dir = os.path.join(output_root, tar_key(tar_path))
        try:
            os.makedirs(out_dir, exist_ok=True)
        except OSError as exc:
            print(f"[worker] {tar_path}: mkdir error: {exc}",
                  file=sys.stderr, flush=True)
            return 0, 0, 1

        try:
            tf = tarfile.open(fileobj=io.BytesIO(payload), mode="r:")
        except tarfile.TarError as exc:
            print(f"[worker] {tar_path}: tar open error: {exc}",
                  file=sys.stderr, flush=True)
            return 0, 0, 1

        try:
            for member in tf.getmembers():
                if not member.name.endswith(".gas.json.xz"):
                    continue
                cid = os.path.basename(member.name).split(".", 1)[0]

                try:
                    raw_xz = tf.extractfile(member).read()
                    data   = json.loads(lzma.decompress(raw_xz))
                except (lzma.LZMAError, json.JSONDecodeError, OSError) as exc:
                    n_errors += 1
                    print(f"[worker] {tar_key(tar_path)}/{cid}: decode error: {exc}",
                          file=sys.stderr, flush=True)
                    continue

                svp_neutral = (data.get(cid, {})
                                   .get(METHOD_KEY, {})
                                   .get(NEUTRAL_KEY, {}))
                atomcoords  = svp_neutral.get(ATOMCOORDS_KEY)
                atomnos     = svp_neutral.get(ATOMNOS_KEY)

                if not atomcoords or not atomnos:
                    n_skipped += 1
                    continue

                last_frame = atomcoords[-1]
                if len(last_frame) != len(atomnos):
                    n_errors += 1
                    print(
                        f"[worker] {tar_key(tar_path)}/{cid}: "
                        f"length mismatch ({len(last_frame)} coords vs "
                        f"{len(atomnos)} atomnos)",
                        file=sys.stderr, flush=True,
                    )
                    continue

                try:
                    xyz_text = build_xyz(atomnos, last_frame)
                except (IndexError, TypeError, ValueError) as exc:
                    n_errors += 1
                    print(f"[worker] {tar_key(tar_path)}/{cid}: build error: {exc}",
                          file=sys.stderr, flush=True)
                    continue

                out_path = os.path.join(out_dir, f"{cid}.xyz")
                try:
                    with open(out_path, "w", encoding="utf-8") as fh:
                        fh.write(xyz_text)
                    n_written += 1
                except OSError as exc:
                    n_errors += 1
                    print(f"[worker] {cid}: write error: {exc}",
                          file=sys.stderr, flush=True)
        finally:
            tf.close()

        return n_written, n_skipped, n_errors

    while True:
        item = work_q.get()
        if item is _WORKER_SENTINEL:
            result_q.put(_WORKER_SENTINEL)
            return

        tar_path, payload = item
        if isinstance(payload, BaseException):
            print(f"[worker] {tar_path}: read error: {payload}",
                  file=sys.stderr, flush=True)
            result_q.put((_TAG_DONE, tar_path, 0, 0, 1))
            continue

        nw, ns, ne = _process_tar(tar_path, payload)
        result_q.put((_TAG_DONE, tar_path, nw, ns, ne))


# ── Shared progress state ──────────────────────────────────────────────────────
class ProgressState:
    def __init__(self) -> None:
        self._lock   = threading.Lock()
        self.written = 0
        self.skipped = 0
        self.errors  = 0
        self.tars    = 0

    def add_tar(self, w: int, s: int, e: int) -> None:
        with self._lock:
            self.written += w
            self.skipped += s
            self.errors  += e
            self.tars    += 1

    def snapshot(self) -> tuple[int, int, int, int]:
        with self._lock:
            return self.written, self.skipped, self.errors, self.tars


# ── Checkpoint helpers ─────────────────────────────────────────────────────────
def load_checkpoint(ckpt_path: str) -> set[str]:
    """
    Load completed-tar identifiers, normalizing each line through tar_key()
    so legacy entries (full paths, with or without hash) and new entries
    (bare canonical keys) all collapse to the same identifier set.
    """
    completed: set[str] = set()
    if not os.path.exists(ckpt_path):
        return completed
    try:
        with open(ckpt_path, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if line:
                    completed.add(tar_key(line))
        print(
            f"[checkpoint] Loaded {len(completed):,} completed tars from {ckpt_path}",
            file=sys.stderr,
        )
    except OSError as exc:
        print(f"[checkpoint] WARNING: could not read {ckpt_path}: {exc}",
              file=sys.stderr)
    return completed


# ── Writer thread ──────────────────────────────────────────────────────────────
def writer_fn(
    result_q:   mp.Queue,
    ckpt_path:  str,
    n_workers:  int,
    progress:   ProgressState,
    done_event: threading.Event,
) -> None:
    sentinels = 0
    try:
        ckpt_fh = open(ckpt_path, "a", encoding="utf-8")
    except OSError as exc:
        print(f"[writer] FATAL: cannot open {ckpt_path}: {exc}", file=sys.stderr)
        done_event.set()
        return

    try:
        while sentinels < n_workers:
            item = result_q.get()
            if item is _WORKER_SENTINEL:
                sentinels += 1
                continue

            _, tar_path, nw, ns, ne = item
            progress.add_tar(nw, ns, ne)

            key = tar_key(tar_path)
            ckpt_fh.write(key + "\n")
            ckpt_fh.flush()
            os.fsync(ckpt_fh.fileno())
            print(
                f"[checkpoint] Recorded: {key}  "
                f"written={nw:,}  skipped={ns:,}  errors={ne:,}",
                file=sys.stderr, flush=True,
            )
    finally:
        ckpt_fh.close()

    done_event.set()


# ── Progress printer thread ────────────────────────────────────────────────────
def progress_printer_fn(
    progress:     ProgressState,
    reader_state: dict,
    reader_lock:  threading.Lock,
    start_time:   float,
    interval_sec: float,
    done_event:   threading.Event,
) -> None:
    prev_written = 0
    prev_bytes   = 0
    prev_time    = start_time

    while not done_event.wait(timeout=interval_sec):
        now     = time.monotonic()
        elapsed = now - start_time

        written, skipped, errors, tars_done = progress.snapshot()

        with reader_lock:
            current_tar  = reader_state.get("current_tar", "—")
            queued       = reader_state.get("queued", 0)
            bytes_read   = reader_state.get("bytes_read", 0)
            skipped_tars = reader_state.get("skipped_tars", 0)
            prefetch_tar = reader_state.get("prefetch_tar", "")

        delta_written = written    - prev_written
        delta_bytes   = bytes_read - prev_bytes
        delta_time    = now        - prev_time

        mol_per_min = (delta_written / delta_time * 60.0
                       if delta_time > 0 else 0.0)
        mb_per_sec  = (delta_bytes / delta_time / 1_048_576
                       if delta_time > 0 else 0.0)

        prev_written = written
        prev_bytes   = bytes_read
        prev_time    = now

        skip_info     = (f"  ckpt_skipped={skipped_tars:,}"
                         if skipped_tars > 0 else "")
        prefetch_info = (f"  prefetch: {tar_key(prefetch_tar)}"
                         if prefetch_tar else "")

        print(
            f"[{_fmt_elapsed(elapsed)}] "
            f"READING: {tar_key(current_tar):<36s} | "
            f"queued={queued:>5,d}  done={tars_done:>5,d} | "
            f"written={written:>9,d}  skipped={skipped:>6,d}  errors={errors:>5,d} | "
            f"{mol_per_min:>9,.0f} mol/min  {mb_per_sec:>6.1f} MB/s"
            f"{skip_info}{prefetch_info}",
            file=sys.stderr, flush=True,
        )


def _fmt_elapsed(sec: float) -> str:
    h = int(sec) // 3600
    m = (int(sec) % 3600) // 60
    s = int(sec) % 60
    return f"{h:02d}:{m:02d}:{s:02d}"


# ── Reader (main process, sequential I/O) ─────────────────────────────────────
def run_reader(
    input_root:    str,
    sort_tars:     bool,
    work_q:        mp.Queue,
    n_workers:     int,
    reader_state:  dict,
    reader_lock:   threading.Lock,
    completed_set: set[str],
    prefetch_q:    _queue.Queue,
) -> int:
    n_queued = 0

    with os.scandir(input_root) as it:
        tar_paths = [
            e.path for e in it
            if e.is_file()
            and e.name.startswith("Compound_")
            and e.name.endswith(".tar")
        ]
    if sort_tars:
        tar_paths.sort()

    pending   = [p for p in tar_paths if tar_key(p) not in completed_set]
    n_skipped = len(tar_paths) - len(pending)
    with reader_lock:
        reader_state["skipped_tars"] = n_skipped

    for p in pending[:PREFETCH_AHEAD]:
        prefetch_q.put(p)
        with reader_lock:
            reader_state["prefetch_tar"] = p

    for i, tar_path in enumerate(pending):
        next_idx = i + PREFETCH_AHEAD
        if next_idx < len(pending):
            next_tar = pending[next_idx]
            prefetch_q.put(next_tar)
            with reader_lock:
                reader_state["prefetch_tar"] = next_tar

        with reader_lock:
            reader_state["current_tar"] = tar_path

        try:
            with open(tar_path, "rb") as fh:
                tar_bytes = fh.read()
            work_q.put((tar_path, tar_bytes))
            n_queued += 1
            with reader_lock:
                reader_state["queued"]      = n_queued
                reader_state["bytes_read"] += len(tar_bytes)
        except OSError as exc:
            work_q.put((tar_path, exc))
            n_queued += 1
            with reader_lock:
                reader_state["queued"] = n_queued

    for _ in range(n_workers):
        work_q.put(_WORKER_SENTINEL)

    with reader_lock:
        reader_state["current_tar"]  = "(reader finished)"
        reader_state["prefetch_tar"] = ""
        reader_state["queued"]       = n_queued

    print(
        f"[reader] Done. queued={n_queued:,}  ckpt_skipped={n_skipped:,}",
        file=sys.stderr, flush=True,
    )
    return n_queued


# ── CLI ────────────────────────────────────────────────────────────────────────
def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=(
            "Extract per-molecule XYZ files (wB97X-D/def2-SVP optimized "
            "geometries) from PubChemQC Compound_*.tar files."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("input_root",
                   help="Dir containing Compound_*.tar files")
    p.add_argument("output_root",
                   help="Dir under which <tar_key>/<cid>.xyz files are written")
    p.add_argument("--workers", type=int,
                   default=max(1, (os.cpu_count() or 4) - 1),
                   help="Worker processes")
    p.add_argument("--queue-size", type=int, default=8,
                   help="Max tar files buffered in work_queue (~1GB each)")
    p.add_argument("--progress-interval", type=float, default=10.0,
                   help="Progress print interval (s)")
    p.add_argument("--sort-tars", action="store_true",
                   help="Process Compound_*.tar in lexicographic order")
    p.add_argument("--prefetch-ahead", type=int, default=PREFETCH_AHEAD,
                   help="Number of .tar files to prefetch into page cache")
    p.add_argument("--checkpoint", type=str, default=None,
                   help="Checkpoint file path (default: <output_root>/.xyz.ckpt)")
    p.add_argument("--ignore-checkpoint", action="store_true",
                   help="Ignore existing checkpoint; reprocess everything")
    return p


# ── Main ───────────────────────────────────────────────────────────────────────
def main() -> None:
    args        = build_parser().parse_args()
    input_root  = os.path.abspath(args.input_root)
    output_root = os.path.abspath(args.output_root)
    ckpt_path   = os.path.abspath(
        args.checkpoint if args.checkpoint
        else os.path.join(output_root, ".xyz.ckpt")
    )

    if not os.path.isdir(input_root):
        print(f"ERROR: not a directory: {input_root}", file=sys.stderr)
        sys.exit(1)
    try:
        os.makedirs(output_root, exist_ok=True)
    except OSError as exc:
        print(f"ERROR: cannot create output_root {output_root}: {exc}",
              file=sys.stderr)
        sys.exit(1)

    if args.ignore_checkpoint:
        completed_set: set[str] = set()
        print("[checkpoint] --ignore-checkpoint: starting from scratch.",
              file=sys.stderr)
    else:
        completed_set = load_checkpoint(ckpt_path)

    n_workers = args.workers
    print(
        f"[main] input_root        : {input_root}\n"
        f"[main] output_root       : {output_root}\n"
        f"[main] checkpoint        : {ckpt_path}\n"
        f"[main] already_completed : {len(completed_set):,} tars\n"
        f"[main] workers           : {n_workers}\n"
        f"[main] queue_size        : {args.queue_size}\n"
        f"[main] prefetch_ahead    : {args.prefetch_ahead}\n"
        f"[main] progress_interval : {args.progress_interval}s\n"
        f"[main] sort_tars         : {args.sort_tars}\n"
        f"[main] comment line      : {COMMENT_LINE}",
        file=sys.stderr,
    )

    ctx      = mp.get_context("fork")
    work_q   = ctx.Queue(maxsize=args.queue_size)
    result_q = ctx.Queue(maxsize=args.queue_size * 4)

    progress     = ProgressState()
    done_event   = threading.Event()
    reader_lock  = threading.Lock()
    reader_state: dict = {
        "current_tar":  "(not started)",
        "prefetch_tar": "",
        "queued":       0,
        "bytes_read":   0,
        "skipped_tars": len(completed_set),
    }

    # ── Prefetch thread ────────────────────────────────────────────────────────
    prefetch_q    = _queue.Queue(maxsize=args.prefetch_ahead + 2)
    prefetch_done = threading.Event()
    prefetch_thread = threading.Thread(
        target=prefetcher_fn, args=(prefetch_q, prefetch_done), daemon=True,
    )
    prefetch_thread.start()

    # ── Worker processes ───────────────────────────────────────────────────────
    workers: list[mp.Process] = []
    for _ in range(n_workers):
        proc = ctx.Process(
            target=worker_fn,
            args=(work_q, result_q, output_root),
            daemon=True,
        )
        proc.start()
        workers.append(proc)

    # ── Writer thread ──────────────────────────────────────────────────────────
    writer_thread = threading.Thread(
        target=writer_fn,
        args=(result_q, ckpt_path, n_workers, progress, done_event),
        daemon=True,
    )
    writer_thread.start()

    # ── Progress printer thread ────────────────────────────────────────────────
    start_time = time.monotonic()
    printer_thread = threading.Thread(
        target=progress_printer_fn,
        args=(progress, reader_state, reader_lock,
              start_time, args.progress_interval, done_event),
        daemon=True,
    )
    printer_thread.start()

    # ── Reader (main process) ──────────────────────────────────────────────────
    n_queued = run_reader(
        input_root, args.sort_tars, work_q, n_workers,
        reader_state, reader_lock, completed_set, prefetch_q,
    )

    # ── Stop prefetch thread ───────────────────────────────────────────────────
    prefetch_q.put(None)
    prefetch_done.set()
    prefetch_thread.join()

    # ── Drain pipeline ─────────────────────────────────────────────────────────
    for proc in workers:
        proc.join()
    writer_thread.join()
    printer_thread.join()

    # ── Final summary ──────────────────────────────────────────────────────────
    elapsed = time.monotonic() - start_time
    written, skipped, errors, tars_done = progress.snapshot()
    with reader_lock:
        total_bytes  = reader_state.get("bytes_read", 0)
        skipped_tars = reader_state.get("skipped_tars", 0)

    mol_per_min  = written / elapsed * 60.0          if elapsed > 0 else 0.0
    avg_mb_per_s = total_bytes / elapsed / 1_048_576 if elapsed > 0 else 0.0

    print(
        f"\n[main] ── Final Summary ────────────────────────\n"
        f"[main] elapsed       : {_fmt_elapsed(elapsed)} ({elapsed:.1f}s)\n"
        f"[main] ckpt_skipped  : {skipped_tars:>12,}  (from checkpoint)\n"
        f"[main] tars_queued   : {n_queued:>12,}\n"
        f"[main] tars_done     : {tars_done:>12,}\n"
        f"[main] xyz_written   : {written:>12,}\n"
        f"[main] mols_skipped  : {skipped:>12,}  (missing atomcoords/atomnos)\n"
        f"[main] errors        : {errors:>12,}\n"
        f"[main] bytes_read    : {total_bytes:>12,}  "
        f"({total_bytes/1_073_741_824:.2f} GB)\n"
        f"[main] avg speed     : {mol_per_min:>12,.0f} mol/min  "
        f"{avg_mb_per_s:.1f} MB/s\n"
        f"[main] checkpoint    : {ckpt_path}\n"
        f"[main] output_root   : {output_root}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()

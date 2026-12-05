#!/usr/bin/env python3
"""
Koina-backed stand-in for the Carafe inference stage (tools/run_carafe_chunked.py).

Reads the same tools/idx_to_carafe.py peptide TSV the Carafe driver reads
(sequence / mods / mod_sites / charge, one row per peptide-mod variant and predicted
precursor charge), asks a Koina fragment-intensity model (https://koina.wilhelmlab.org) for
the predictions, and writes the Carafe driver's chunk layout so everything downstream
(tools/carafe.py cps -> .cps -> .fi_mask / .carafe_inten) runs unchanged:

  <out>/chunks/chunk_NNNNN.tsv                       the input slice (header + rows)
  <out>/chunk_preds/chunk_NNNNN/chunk_NNNNN_ms2_df.tsv
        sequence mods mod_sites charge instrument nce nAA frag_start_idx frag_stop_idx
  <out>/chunk_preds/chunk_NNNNN/chunk_NNNNN_ms2_pred.tsv
        b_z1 b_z2 y_z1 y_z2 [b_z3 y_z3]              one row per ladder position
  <out>/chunk_preds/chunk_NNNNN/.done                 resume marker, written last

The adapter is ANNOTATION-DRIVEN: it asks the model for `intensities` plus its annotation
output and maps every annotation of the form b<i>, y<i> with an optional fragment charge
(Prosit / ms2pip / AlphaPeptDeep write "b3+2"; UniSpec and Altimeter write "b3^2", charge 1
implicit) onto the ladder; everything else the model may return (a ions, precursor "p",
immonium "IKF", internal "Int/..", neutral losses "y1-H2O", isotopes "b2+i", masked "" / -1
entries) is ignored. So the same code path serves Prosit_2019/2020_*, ms2pip_*,
AlphaPeptDeep_ms2_generic, UniSpec and Altimeter_2024_intensities; what differs per model is
only its input set (collision_energies, instrument_types, fragmentation_types are sent when
the model declares them: --nce / --instrument / --fragmentation) and its sequence alphabet.

Ladder convention (carafe_cps_to_inten.py's docstring): ladder row r (0-based, nAA-1 rows)
holds b-ion length r+1 and y-ion length nAA-1-r. Charge-3 fragments are kept only with
--z3 (extra b_z3/y_z3 columns -> `carafe.py cps --channels 12`); the default drops them.
Intensity scale does not matter (each model normalizes differently: Prosit/Altimeter to the
base peak, ms2pip to the sum); the store rescales every row by its own maximum.

Modifications: alphabase names in the TSV are rewritten to UNIMOD bracket notation
("[UNIMOD:2016]-PEPTIDEK[UNIMOD:2016]"). Supported names: TMTpro (2016), TMT 6/10/11-plex
(737), iTRAQ4 (214) / iTRAQ8 (730) on K and the N-term, Carbamidomethyl@C (4), Oxidation@M
(35), Phospho (21). Anything else fails loudly. Which of those a given model accepts is the
model's business (e.g. the Prosit TMT model REQUIRES an N-terminal label; UniSpec and
Altimeter reject TMT; Altimeter wants 6-40 aa): a batch the server rejects raises after the
retries, naming the offending sequence in the server message.

Usage:
  koina_predict.py --in <peptides.tsv> --out <dir> --model Prosit_2020_intensity_TMT \\
      --fragmentation CID --nce 34 [--instrument LUMOS] [--chunk-size 50000] \\
      [--limit-chunks N] [--z3] [--server koina.wilhelmlab.org:443] [--max-length 30] \\
      [--workers 8]

Run it with a Python that has koinapy installed (this machine: ~/.koina/.venv/bin/python).
Resumable: chunks with a .done marker are skipped. Each chunk goes out as independent
requests of the model's own batch size (1000 rows for the intensity models) from --workers
threads, each request with its own retries. Rows the model cannot encode (selenocysteine U
and other non-standard residues; sequences outside --min-length/--max-length) are not sent
and are written as all-zero records, counted in the log.
"""

import argparse
import csv
import os
import re
import sys
import time

import numpy as np

UNIMOD = {
    "TMTpro": 2016,
    "TMT6plex": 737, "TMT10plex": 737, "TMT11plex": 737, "TMT": 737,
    "iTRAQ4plex": 214, "iTRAQ8plex": 730,
    "Carbamidomethyl": 4,
    "Oxidation": 35,
    "Phospho": 21,
}
NTERM_SITES = ("Any N-term", "Protein N-term", "Any_N-term", "Protein_N-term")
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

# "b3+2" (Prosit, ms2pip, AlphaPeptDeep) or "y7^2" / "y7" (UniSpec, Altimeter: charge 1 implicit)
ANN_RE = re.compile(r"^([by])(\d+)(?:\+(\d)|\^(\d))?$")
_ann_cache = {}


def parse_annotation(a):
    """-> (series 'b'|'y', fragment length, fragment charge) or None for anything that is
    not a plain b/y ion (a ions, precursor, immonium, internal, neutral loss, isotope,
    masked '')."""
    if isinstance(a, bytes):
        a = a.decode()
    if a in _ann_cache:
        return _ann_cache[a]
    m = ANN_RE.match(a)
    hit = (m.group(1), int(m.group(2)), int(m.group(3) or m.group(4) or 1)) if m else None
    _ann_cache[a] = hit
    return hit


def to_proforma(sequence, mods, mod_sites):
    """alphabase (mods ';'-joined 'Name@Site', mod_sites ';'-joined 1-based positions, 0 =
    N-term) -> Koina/ProForma string. Raises on an unsupported modification."""
    if not mods:
        return sequence
    per_pos = {}
    nterm = None
    for name_site, pos in zip(mods.split(";"), mod_sites.split(";")):
        name, _, site = name_site.partition("@")
        if name not in UNIMOD:
            raise ValueError(f"unsupported modification {name_site!r} in {sequence!r}")
        pos = int(pos)
        if pos == 0 or site in NTERM_SITES:
            if nterm is not None:
                raise ValueError(f"two N-terminal mods in {sequence!r}: {mods!r}")
            nterm = UNIMOD[name]
        else:
            if pos in per_pos:
                raise ValueError(f"two mods on residue {pos} in {sequence!r}: {mods!r}")
            per_pos[pos] = UNIMOD[name]
    out = []
    if nterm is not None:
        out.append(f"[UNIMOD:{nterm}]-")
    for i, aa in enumerate(sequence, start=1):
        out.append(aa)
        if i in per_pos:
            out.append(f"[UNIMOD:{per_pos[i]}]")
    return "".join(out)


def to_ladder(annotations, intensities, nAA, z3):
    """One precursor's (annotation, intensity) lists -> (nAA-1) rows of
    (b_z1, b_z2, y_z1, y_z2[, b_z3, y_z3]); the maximum is kept when a model reports the
    same ion twice; negative/masked values count as 0."""
    rows = np.zeros((nAA - 1, 6 if z3 else 4), dtype=np.float32)
    maxz = 3 if z3 else 2
    for a, v in zip(annotations, intensities):
        if v <= 0.0:
            continue
        p = parse_annotation(a)
        if p is None:
            continue
        series, length, z = p
        if z > maxz or length < 1 or length > nAA - 1:
            continue
        r = length - 1 if series == "b" else nAA - 1 - length
        if z <= 2:
            col = (0 if series == "b" else 2) + (z - 1)
        else:
            col = 4 if series == "b" else 5
        if v > rows[r, col]:
            rows[r, col] = v
    return rows


def read_rows(path):
    with open(path, "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        header = reader.fieldnames
        rows = [(r["sequence"], r["mods"], r["mod_sites"], int(r["charge"])) for r in reader]
    return header, rows


def write_chunk_inputs(chunks_dir, chunk_size, header, rows):
    """Split rows into chunks/chunk_NNNNN.tsv (same header), like run_carafe_chunked.py."""
    os.makedirs(chunks_dir, exist_ok=True)
    names = []
    for ci, start in enumerate(range(0, len(rows), chunk_size)):
        name = f"chunk_{ci:05d}"
        path = os.path.join(chunks_dir, name + ".tsv")
        if not os.path.exists(path):
            with open(path, "w", newline="") as f:
                w = csv.writer(f, delimiter="\t", lineterminator="\n")
                w.writerow(header)
                for seq, mods, sites, z in rows[start:start + chunk_size]:
                    w.writerow([seq, mods, sites, z])
        names.append((name, rows[start:start + chunk_size]))
    return names


def build_inputs(model_inputs, seqs, charges, args):
    """The model's declared inputs, filled from the rows and the CLI (sent only when the
    model declares them)."""
    n = len(seqs)
    inputs = {}
    for name in model_inputs:
        if name == "peptide_sequences":
            inputs[name] = np.array(seqs, dtype=object).reshape(-1, 1)
        elif name == "precursor_charges":
            inputs[name] = np.array(charges, dtype=np.int32).reshape(-1, 1)
        elif name == "collision_energies":
            inputs[name] = np.full((n, 1), args.nce, dtype=np.float32)
        elif name == "instrument_types":
            if not args.instrument:
                sys.exit("model needs --instrument (instrument_types input)")
            inputs[name] = np.array([args.instrument] * n, dtype=object).reshape(-1, 1)
        elif name == "fragmentation_types":
            if not args.fragmentation:
                sys.exit("model needs --fragmentation (fragmentation_types input)")
            inputs[name] = np.array([args.fragmentation] * n, dtype=object).reshape(-1, 1)
        else:
            sys.exit(f"model input {name!r} is not one this script knows how to fill")
    return inputs


def predict_batch(model, ann_key, seqs, charges, args, retries=6):
    """One synchronous Koina request for <= model.batchsize rows, with backoff retries.
    Returns (annotations, intensities) as (n, k) object / float arrays."""
    inputs = build_inputs(model.model_inputs, seqs, charges, args)
    delay = 5.0
    for attempt in range(retries):
        try:
            pred = model.predict(inputs, mode="sync", df_output=False, disable_progress_bar=True)
            inten = np.asarray(pred["intensities"], dtype=np.float32).reshape(len(seqs), -1)
            ann = np.asarray(pred[ann_key], dtype=object).reshape(len(seqs), -1)
            return ann, inten
        except Exception as e:   # transient server/gRPC errors: back off and retry this batch only
            if attempt == retries - 1:
                raise
            print(f"  koina error ({type(e).__name__}: {str(e)[:160]}), retry in {delay:.0f}s", flush=True)
            time.sleep(delay)
            delay *= 2


def predict_chunk(make_model, ann_key, rows, args):
    """All rows of one chunk -> (ladders: list of (nAA-1, k) arrays, n_skipped). Rows the
    model cannot encode (non-standard residues such as selenocysteine U, or outside
    --min-length/--max-length) are not sent and get an all-zero ladder, mirroring the Carafe
    path's zero record for an unpredictable row. Batches of model.batchsize rows go out as
    independent sync requests from a small thread pool, each with its own retries."""
    import threading
    from concurrent.futures import ThreadPoolExecutor
    seqs = []
    send = []
    for i, (seq, mods, sites, z) in enumerate(rows):
        if not (args.min_length <= len(seq) <= args.max_length) or not set(seq) <= STANDARD_AA:
            continue
        seqs.append(to_proforma(seq, mods, sites))
        send.append(i)
    ladders = [np.zeros((len(seq) - 1, 6 if args.z3 else 4), dtype=np.float32) for seq, _, _, _ in rows]
    local = threading.local()
    bs = make_model().batchsize

    def run(lo):
        if not hasattr(local, "model"):
            local.model = make_model()
        idx = send[lo:lo + bs]
        ann, inten = predict_batch(local.model, ann_key, seqs[lo:lo + bs], [rows[i][3] for i in idx], args)
        return idx, ann, inten

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        for idx, ann, inten in ex.map(run, range(0, len(send), bs)):
            for j, i in enumerate(idx):
                ladders[i] = to_ladder(ann[j], inten[j], len(rows[i][0]), args.z3)
    return ladders, len(rows) - len(send)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="in_tsv", required=True)
    ap.add_argument("--out", dest="out_dir", required=True)
    ap.add_argument("--model", default="Prosit_2020_intensity_TMT")
    ap.add_argument("--fragmentation", default="", help="HCD or CID, sent when the model has a fragmentation_types input")
    ap.add_argument("--instrument", default="", help="e.g. LUMOS / QE, sent when the model has an instrument_types input")
    ap.add_argument("--nce", type=float, default=30.0, help="sent when the model has a collision_energies input")
    ap.add_argument("--server", default="koina.wilhelmlab.org:443")
    ap.add_argument("--chunk-size", type=int, default=50000)
    ap.add_argument("--limit-chunks", type=int, default=0, help="stop after N newly predicted chunks (0 = all)")
    ap.add_argument("--min-length", type=int, default=1)
    ap.add_argument("--max-length", type=int, default=30)
    ap.add_argument("--z3", action="store_true", help="also write b_z3/y_z3 columns")
    ap.add_argument("--instrument-label", default="", help="informational 'instrument' column value (default: --instrument or the model name)")
    ap.add_argument("--workers", type=int, default=8, help="concurrent requests per chunk")
    args = ap.parse_args(argv)

    from koinapy import Koina
    probe = Koina(args.model, server_url=args.server, ssl=True)
    ann_keys = [o for o in probe.model_outputs if o.startswith("annotation")]
    if not ann_keys or "intensities" not in probe.model_outputs:
        sys.exit(f"model {args.model} outputs {list(probe.model_outputs)}: need intensities + annotation(s)")
    ann_key = ann_keys[0]
    make_model = lambda: Koina(args.model, server_url=args.server, ssl=True, targets=["intensities", ann_key])
    label = args.instrument_label or args.instrument or args.model

    header, rows = read_rows(args.in_tsv)
    print(f"{len(rows)} rows from {args.in_tsv}; model {args.model} (inputs {list(probe.model_inputs)}), batch "
          f"{probe.batchsize}, nce {args.nce}, instrument {args.instrument or '-'}, fragmentation "
          f"{args.fragmentation or '-'}, z3={args.z3}", flush=True)
    chunks_dir = os.path.join(args.out_dir, "chunks")
    preds_dir = os.path.join(args.out_dir, "chunk_preds")
    chunks = write_chunk_inputs(chunks_dir, args.chunk_size, header, rows)
    pred_cols = ["b_z1", "b_z2", "y_z1", "y_z2"] + (["b_z3", "y_z3"] if args.z3 else [])
    n_new = 0
    for name, crows in chunks:
        cdir = os.path.join(preds_dir, name)
        if os.path.isfile(os.path.join(cdir, ".done")):
            continue
        if args.limit_chunks and n_new >= args.limit_chunks:
            break
        t0 = time.time()
        os.makedirs(cdir, exist_ok=True)
        ladders, n_skipped = predict_chunk(make_model, ann_key, crows, args)
        with open(os.path.join(cdir, f"{name}_ms2_df.tsv"), "w", newline="") as fdf, \
             open(os.path.join(cdir, f"{name}_ms2_pred.tsv"), "w", newline="") as fpr:
            wdf = csv.writer(fdf, delimiter="\t", lineterminator="\n")
            wdf.writerow(["sequence", "mods", "mod_sites", "charge", "instrument", "nce", "nAA", "frag_start_idx", "frag_stop_idx"])
            fpr.write("\t".join(pred_cols) + "\n")
            start = 0
            for (seq, mods, sites, z), ladder in zip(crows, ladders):
                nAA = len(seq)
                wdf.writerow([seq, mods, sites, z, label, args.nce, nAA, start, start + nAA - 1])
                fpr.write("\n".join("\t".join(f"{x:.6g}" for x in row) for row in ladder) + "\n")
                start += nAA - 1
        with open(os.path.join(cdir, ".done"), "w") as f:
            f.write("")
        n_new += 1
        dt = time.time() - t0
        print(f"[{name}] {len(crows)} rows in {dt:.0f}s ({len(crows) / max(dt, 1e-9):.0f} rows/s)"
              + (f", {n_skipped} unencodable rows written as zeros" if n_skipped else ""), flush=True)
    done = sum(1 for name, _ in chunks if os.path.isfile(os.path.join(preds_dir, name, ".done")))
    print(f"done: {done}/{len(chunks)} chunks complete", flush=True)
    return 0 if done == len(chunks) else 1


if __name__ == "__main__":
    sys.exit(main())

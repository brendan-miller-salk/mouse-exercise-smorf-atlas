#!/usr/bin/env python3
"""Ribo-seq cartoon for every smORF that is Primary in at least one tissue.

One figure per pan_id (results/catalog/orfs.csv), 5' -> 3' left to right
(minus strand flipped), all rows on one x axis:
  1. host gene's Ensembl-canonical transcript: UTR exons thin, CDS (incl. stop) thick
  2. the smORF's CDS blocks (scoring/orf_candidates.bed12 of a tissue where it is
     Primary; pan_id guarantees the same structure in every tissue)
  3+. one Ribo-seq track per tissue: pooled P-sites of that run's libraries (the same
     ones scoring used), stacked by frame: relative to the smORF inside it, relative
     to the mORF inside the host CDS, relative to the smORF elsewhere. In frame wears
     the tissue's colour, +1/+2 are greys. Counts are divided by that tissue's P-sites in annotated CDS (per million)
     and all tracks share one y scale. Right of each track: call marker (filled Primary,
     open Comprehensive) and, if Primary, in-frame density / the run's median CDS.

Exons are at true nt scale, introns compressed to one fixed gap, and the smORF is
widened to at least MIN_SMORF_SHARE of the width. In UTRs,
frame is counted along the drawn exons from the nearest smORF end.

Host transcript (rows 1-2): the host gene's Ensembl-canonical transcript if its exon
chain over the smORF span is exactly the smORF's blocks; else the gene's Ensembl
transcript that is (coding first, then longest); else the catalogue host transcript
(e.g. MSTRG, no CDS) if it is; else the canonical anyway. Host gene = gene_id, or for
MSTRG gene_ids the Ensembl gene named host_gene_name (same strand, nearby).

    python smorf_cartoons.py --workers 16
    python smorf_cartoons.py --pan pan_000123,pan_004567 --out DIR

Writes results/catalog/cartoons/<pan_id>_<gene>_<type>.pdf and .png, plus index.tsv.
"""
import argparse
import glob
import math
import os
import re
import sys
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

import logging

import matplotlib
matplotlib.use("Agg")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import ConnectionPatch, Patch, Rectangle
from matplotlib.transforms import blended_transform_factory

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ROOT = str(rp.ROOT)   # project root
REFS = str(rp.REFS)   # RIBOSEQ_REFS env var overrides the default
ENSEMBL_GTF = f"{REFS}/ensembl110.GRCm39.chr.gtf"
NOVEL_GTF = str(rp.NOVEL_GTF)

# Tissue tracks, top to bottom. Colours carry meaning: heart crimson, skeletal muscle
# rose, liver bile-olive, adipose a brown -> beige -> white(gold) ramp. Checked in OKLab
# with Machado CVD simulation: every adjacent pair >= 8 dE; frame 0 vs both grays >= 8.
TISSUES = [("heart", "Heart", "#b3122e"),
           ("muscle", "Skeletal\nmuscle", "#e07a8e"),
           ("liver", "Liver", "#6e8b2e"),        # olive (ochre looked like WAT gold)
           ("brain", "Brain", "#6a3d9a"),
           ("kidney", "Kidney", "#0f7a6e"),     # teal (GSE94982, C57BL/6 P42)
           ("lung", "Lung", "#6c8fc9"),         # periwinkle; adjacent-pair min dE stays 10.8 (CVD-checked)
           ("bat", "Brown\nadipose", "#5a3519"),
           ("beige", "Beige\nadipose", "#a4683a"),
           ("wat", "White\nadipose", "#c9900f")]
RUN_DIR = dict(rp.RUNS)   # tag -> run folder
SHORT = {"heart": "heart", "muscle": "muscle", "liver": "liver", "brain": "brain", "kidney": "kidney",
         "lung": "lung", "bat": "BAT",
         "beige": "beige", "wat": "WAT"}
# P-site frames: in frame wears the dataset's colour (it names the track);
# +1/+2 greys, checked against every tissue colour (frame 0 vs both grays >= 8 dE).
OFF_COL = ("#a3a29c", "#dfded8")  # P-sites in frame +1 (~36% grey), +2 (~12%): >= 20% apart (Cell)
SMORF_COL = "#2a78d6"
START_COL, STOP_COL = "#1f9e4a", "#c51b8a"   # green start, magenta stop (Cell: never red + green)
CLIP_COL = "#000000"              # cap on bars taller than the panel's scale
ANN_W = 0.40                      # right gutter (in, x fs) for the call marker + density ratio
# smORF types defined against a host CDS: the drawn host must have one (else the coding transcript of the gene)
HOST_CDS_TYPES = {"uORF", "uoORF", "uaORF", "uaoORF", "dORF", "doORF", "daORF", "daoORF", "udORF", "iORF",
                  "riORF", "aORF", "N-Iso", "C-Iso", "NC-Iso", "Ins-Iso", "Del-Iso", "TrEMBL"}
CODON_MIN_W = 0.0035                          # min mark width, fraction of the x axis
CDS_COL = "#3d3d3a"               # host mORF CDS
UTR_COL = "#c9c8c1"               # UTR / non-coding exon
LINE_COL = "#8a8983"              # introns, axes
INK = "#000000"                   # all text black
MUTED = "#000000"

THICK, THIN = 0.62, 0.30          # exon box heights (row data units)
TARGET_BINS = 700                 # P-site bins across the full width (outside the smORF)
MIN_SMORF_SHARE = 0.28            # smORF gets at least this share of the exon width

# Arial (code/analysis/fonts/, Microsoft core fonts 2.82; see ARIAL_SOURCE.txt), embedded as
# TrueType so PDF text stays live and editable; every mark is a vector path.
for _ttf in glob.glob(os.path.join(rp.SCRIPTS, "fonts", "Arial*.ttf")):
    font_manager.fontManager.addfont(_ttf)
plt.rcParams.update({
    "font.family": "Arial",
    "font.sans-serif": ["Arial"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.linewidth": 0.6, "axes.edgecolor": LINE_COL,
    "xtick.color": MUTED, "ytick.color": MUTED,
})

ATTR = re.compile(r'(\S+) "([^"]*)"')


# ── references ────────────────────────────────────────────────────────────────

PAN_KEYS = os.path.join(rp.CATALOG, "pan_id_keys.tsv")


def load_tracks(path):
    """A figure's pickled track cache, or {} when it is stale: written before the last combine
    (pan_ids renumber on every combine, so its keys may name other ORFs now) or without every run
    in TISSUES. The figure then draws placeholders until its code/analysis/smorf_cartoons.py --save-job rewrites the cache."""
    import pickle
    path = str(path)
    if not os.path.exists(path):
        return {}
    if os.path.exists(PAN_KEYS) and os.path.getmtime(path) < os.path.getmtime(PAN_KEYS):
        print(f"track cache {os.path.basename(path)} predates the last combine (pan_id_keys.tsv): ignored")
        return {}
    with open(path, "rb") as fh:
        jobs = pickle.load(fh)
    runs = {t for t, _, _ in TISSUES}
    stale = [p for p, j in jobs.items() if isinstance(j, dict) and "counts" in j and not runs <= set(j["counts"])]
    if stale:
        print(f"track cache {os.path.basename(path)} lacks runs for {len(stale)} entries: ignored")
        return {}
    return jobs


def load_ensembl():
    """-> genes {gid: (name, chrom, strand, start0, end, biotype)},
          name_to_gids {name: [gid]}, canon {gid: canonical tid},
          gene_tx {gid: [tid]}, tx {tid: dict(chrom, strand, exons, cds, ...)} (every transcript)."""
    genes, name_to_gids, canon, gene_tx = {}, defaultdict(list), {}, defaultdict(list)
    tx = {}
    tid_re = re.compile(r'transcript_id "([^"]+)"')
    with open(ENSEMBL_GTF) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 8)
            feat = f[2]
            if feat == "gene":
                a = dict(ATTR.findall(f[8]))
                gid = a["gene_id"]
                name = a.get("gene_name", gid)
                genes[gid] = (name, f[0], f[6], int(f[3]) - 1, int(f[4]), a.get("gene_biotype", ""))
                name_to_gids[name].append(gid)
            elif feat == "transcript":
                a = dict(ATTR.findall(f[8]))
                tid, gid = a["transcript_id"], a["gene_id"]
                if "Ensembl_canonical" in f[8]:
                    canon[gid] = tid
                gene_tx[gid].append(tid)
                tx[tid] = {"chrom": f[0], "strand": f[6], "exons": [], "cds": [], "start": [], "stop": [],
                           "name": a.get("transcript_name", tid),
                           "biotype": a.get("transcript_biotype", ""),
                           "label": f'{tid}.{a.get("transcript_version", "")}'}
            elif feat in ("exon", "CDS", "stop_codon", "start_codon"):
                tid = tid_re.search(f[8]).group(1)
                iv = (int(f[3]) - 1, int(f[4]))
                if feat == "start_codon":
                    tx[tid]["start"].append(iv)
                    continue
                if feat == "stop_codon":
                    tx[tid]["stop"].append(iv)      # and it joins the CDS
                if feat == "CDS":
                    key5 = iv[0] if f[6] == "+" else -iv[1]
                    if "_c5" not in tx[tid] or key5 < tx[tid]["_c5"]:
                        tx[tid]["_c5"] = key5
                        tx[tid]["cds_phase"] = int(f[7])
                tx[tid]["exons" if feat == "exon" else "cds"].append(iv)
    for t in tx.values():
        t["exons"] = merge(t["exons"])
        t["cds"] = merge(t["cds"])
    return genes, dict(name_to_gids), canon, dict(gene_tx), tx


def load_host_exons(tids):
    """Exons for non-canonical host transcripts (Ensembl or MSTRG), by unversioned id."""
    want = {t.split(".")[0] if t.startswith("ENSMUST") else t for t in tids}
    out = {}
    for path in (ENSEMBL_GTF, NOVEL_GTF):
        with open(path) as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                f = line.split("\t", 8)
                if f[2] != "exon":
                    continue
                m = re.search(r'transcript_id "([^"]+)"', f[8])
                tid = m.group(1)
                if tid not in want:
                    continue
                t = out.setdefault(tid, {"chrom": f[0], "strand": f[6], "exons": [], "cds": [],
                                         "name": tid, "biotype": "novel" if tid.startswith("MSTRG") else "",
                                         "label": tid})
                t["exons"].append((int(f[3]) - 1, int(f[4])))
    for t in out.values():
        t["exons"] = merge(t["exons"])
    return out


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def read_bed12(path, wanted):
    blocks = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[3] not in wanted:
                continue
            s = int(f[1])
            sizes = [int(x) for x in f[10].rstrip(",").split(",")]
            starts = [int(x) for x in f[11].rstrip(",").split(",")]
            blocks[f[3]] = [(s + a, s + a + b) for a, b in zip(starts, sizes)]
    return blocks


def header_lines(path):
    """plastid bedGraphs open with '##' comment lines and a 'track' line."""
    with open(path) as fh:
        for i, line in enumerate(fh):
            if line.startswith("track"):
                return i + 1
            if not line.startswith("#"):
                return i
    return 0


class PSites:
    """Pooled P-site counts per strand, from plastid bedGraphs (intervals <= a few nt)."""

    def __init__(self, psite_dir):
        self.d = {}
        for strand, suffix in (("+", "_fw.bedgraph"), ("-", "_rc.bedgraph")):
            paths = sorted(glob.glob(f"{psite_dir}/*{suffix}"))
            if not paths:
                sys.exit(f"no *{suffix} in {psite_dir}")
            frames = [pd.read_csv(p, sep="\t", header=None, skiprows=header_lines(p),
                                  names=["c", "s", "e", "v"],
                                  dtype={"c": str, "s": np.int64, "e": np.int64, "v": np.float64})
                      for p in paths]
            df = pd.concat(frames)
            for chrom, g in df.groupby("c"):
                g = g.sort_values("s")
                self.d[(chrom, strand)] = (g["s"].to_numpy(), g["e"].to_numpy(), g["v"].to_numpy())
            self.maxlen = int((df["e"] - df["s"]).max())
        self.n_libraries = len(paths)

    def in_intervals(self, iv):
        """Total P-sites inside merged intervals {(chrom, strand): array[[s, e]]} (by interval start)."""
        tot = 0.0
        for key, (st, en, v) in self.d.items():
            a = iv.get(key)
            if a is None:
                continue
            i = np.searchsorted(a[:, 0], st, "right") - 1
            ok = (i >= 0) & (st < a[np.clip(i, 0, None), 1])
            tot += (v * (en - st))[ok].sum()
        return tot

    def counts(self, chrom, strand, s, e):
        """Per-nt pooled P-sites over [s, e) in genomic order."""
        out = np.zeros(e - s)
        key = (chrom, strand)
        if key not in self.d:
            return out
        st, en, v = self.d[key]
        i0 = np.searchsorted(st, s - self.maxlen, "left")
        i1 = np.searchsorted(st, e, "left")
        for a, b, x in zip(st[i0:i1], en[i0:i1], v[i0:i1]):
            a, b = max(a, s), min(b, e)
            if a < b:
                out[a - s:b - s] += x
        return out


# ── geometry ──────────────────────────────────────────────────────────────────

class Axis:
    """Every drawn nt (merged exons of host + smORF) laid out 5'->3' on x in [0, 1].

    Linear within exons, one fixed gap per intron. smORF nt get a larger scale
    (`zoom`) so the smORF covers at least MIN_SMORF_SHARE of the exon width.
    Flat arrays hold one entry per drawn nt, in display order:
      pos (genomic), inside (in the smORF), frame (relative to the smORF).
    `runs` are maximal stretches of flat that sit in one segment with one scale:
      (i0, i1, x0, scale)."""

    def __init__(self, segments, strand, blocks, min_share=None, cds=None, cds_phase=0):
        self.strand = strand
        segs = merge(segments)
        if strand == "-":
            segs = segs[::-1]
        self.segs = segs
        pos = [np.arange(s, e) if strand == "+" else np.arange(e - 1, s - 1, -1) for s, e in segs]
        seg_of = np.concatenate([np.full(len(p), i) for i, p in enumerate(pos)])
        self.pos = np.concatenate(pos)
        orf = np.concatenate([np.arange(s, e) for s, e in blocks])
        self.inside = np.isin(self.pos, orf)
        n_in, n_all = int(self.inside.sum()), len(self.pos)
        if n_in != len(orf):
            raise ValueError("smORF nt missing from display")
        # frame: exact inside the smORF; elsewhere counted along the drawn nt from the
        # smORF start upstream and from its stop codon's end downstream
        idx = np.arange(n_all)
        i_start, i_stop = idx[self.inside][0], idx[self.inside][-1]
        fr = (idx - i_start) % 3
        fr[idx > i_stop] = (idx[idx > i_stop] - i_stop - 1) % 3
        # inside the host mORF CDS (outside the smORF): the mORF's own frame, counted
        # along its CDS nt from the first complete codon (GTF phase of its 5'-most row)
        if cds:
            in_cds = np.isin(self.pos, np.concatenate([np.arange(a, b) for a, b in cds]))
            k_cds = np.cumsum(in_cds) - 1
            m = in_cds & ~self.inside
            fr[m] = (k_cds[m] - cds_phase) % 3
        fr[self.inside] = np.arange(n_in) % 3
        self.frame = fr.astype(np.int8)

        k = len(segs) - 1
        self.gap = min(0.025, 0.18 / k) if k else 0.0
        room = 1.0 - k * self.gap
        n_out = n_all - n_in
        min_share = MIN_SMORF_SHARE if min_share is None else min_share
        share = max(n_in / n_all, min_share) if n_out else 1.0
        self.k_in = share * room / n_in
        self.k_out = (1 - share) * room / n_out if n_out else self.k_in
        self.zoom = self.k_in / self.k_out

        # runs + per-nt left edge
        self.xl = np.empty(n_all)
        self.runs = []
        x, i = 0.0, 0
        while i < n_all:
            j = i
            while j < n_all and seg_of[j] == seg_of[i] and self.inside[j] == self.inside[i]:
                j += 1
            sc = self.k_in if self.inside[i] else self.k_out
            self.xl[i:j] = x + np.arange(j - i) * sc
            self.runs.append((i, j, x, sc))
            x += (j - i) * sc
            if j < n_all and seg_of[j] != seg_of[i]:
                x += self.gap
            i = j
        self.width = x

    def pieces(self, iv):
        """Genomic intervals -> drawn [(x_left, width)], contiguous x merged."""
        keep = np.zeros(len(self.pos), bool)
        for s, e in iv:
            keep |= (self.pos >= s) & (self.pos < e)
        out = []
        for i0, i1, x0, sc in self.runs:
            m = keep[i0:i1]
            if not m.any():
                continue
            # split this run at gaps in `keep`
            d = np.diff(np.concatenate([[0], m.astype(int), [0]]))
            for a, b in zip(np.where(d == 1)[0], np.where(d == -1)[0]):
                xa, w = x0 + a * sc, (b - a) * sc
                if out and abs(out[-1][0] + out[-1][1] - xa) < 1e-12:
                    out[-1] = (out[-1][0], out[-1][1] + w)
                else:
                    out.append((xa, w))
        return out


# ── drawing ───────────────────────────────────────────────────────────────────

def draw_structure(ax, axis, exons, cds, thick_col, thin_col, thin=THIN, yc=0.0, k=1.0):
    """Exons thin, CDS thick, centred on yc, heights scaled by k (two lanes when host CDS and smORF overlap)."""
    for x, w in axis.pieces(exons):
        ax.add_patch(Rectangle((x, yc - k * thin / 2), w, k * thin, fc=thin_col, ec="none", lw=0, zorder=2))
    for x, w in axis.pieces(cds):
        ax.add_patch(Rectangle((x, yc - k * THICK / 2), w, k * THICK, fc=thick_col, ec="none", lw=0, zorder=3))


def draw_introns(ax, axis, iv, color=LINE_COL, yc=0.0):
    """Thin line between consecutive drawn pieces of `iv`."""
    p = axis.pieces(iv)
    for (x1, w1), (x2, _) in zip(p, p[1:]):
        if x2 > x1 + w1 + 1e-12:
            ax.plot([x1 + w1, x2], [yc, yc], color=color, lw=0.8, zorder=1, solid_capstyle="butt")


def nice_top(v):
    """Tallest bar + 3%, rounded up at the second significant digit (1,131 -> 1,200; 38 -> 40)."""
    if v <= 0:
        return 1
    v *= 1.03
    step = 10 ** (math.floor(math.log10(v)) - 1)
    return round(math.ceil(v / step - 1e-9) * step, 10)


def fmt_num(v):
    return f"{v:g}" if v < 1000 else f"{v:,.0f}"


PS = {}          # tissue -> PSites; filled before the worker pool forks
CDS_TOT = {}     # tissue -> P-sites in annotated Ensembl CDS (depth normalizer)
CAPTION = "P-sites per nt per million CDS P-sites, one scale for all tissues"   # --unique rewrites it


def draw_ribo(ax, axis, cnt, colour, bin_out, bars=None):
    """P-sites stacked by frame: frame 0 in the tissue colour, +1/+2 greys. Inside the smORF one bar
    per nt; outside, the mean over ~bin_out nt. -> y max; (edges, totals) per run appended to `bars`."""
    cols = (colour, OFF_COL[0], OFF_COL[1])
    ymax = 0.0
    for i0, i1, x0, sc in axis.runs:
        n = i1 - i0
        nb = n if axis.inside[i0] else max(1, round(n / bin_out))
        cuts = np.unique(np.round(np.linspace(0, n, nb + 1)).astype(int))
        edges = x0 + cuts * sc
        widths = np.diff(cuts)
        c, f = cnt[i0:i1], axis.frame[i0:i1]
        base = np.zeros(len(widths))
        for k in range(3):
            v = np.add.reduceat(np.where(f == k, c, 0.0), cuts[:-1]) / widths
            ax.stairs(base + v, edges, baseline=base, fill=True, color=cols[k], lw=0, zorder=2)
            base = base + v
        ymax = max(ymax, base.max())
        if bars is not None:
            bars.append((edges, base))
    return ymax


def draw_codon(ax, geom, iv, colour, end, yc=0.0, k=1.0):
    """Start (end='start') or stop codon marks on the CDS, one per exon piece (a codon can
    be split by an intron). The piece at the CDS end is widened to CODON_MIN_W, inward."""
    p = geom.pieces(iv)
    if not p:
        return
    j = 0 if end == "start" else len(p) - 1
    for i, (x, w) in enumerate(p):
        if i == j and w < CODON_MIN_W:
            x, w = (x, CODON_MIN_W) if end == "start" else (x + w - CODON_MIN_W, CODON_MIN_W)
        ax.add_patch(Rectangle((x, yc - k * THICK / 2), w, k * THICK, fc=colour, ec="none", lw=0, zorder=4))


def key_items(short=False, smorf=True, calls=False, tissues=None):
    """Legend handles + labels for the track encoding, shared by every figure's key. In frame is a
    strip of the tissue colours (`tissues`: keys to include; default all); pass
    handler_map=KEY_HANDLER to legend()."""
    from matplotlib.lines import Line2D
    strip = tuple(Patch(fc=c, ec="none") for t, _, c in TISSUES if tissues is None or t in tissues)
    h = [strip if len(strip) > 1 else strip[0], Patch(fc=OFF_COL[0], ec="none"), Patch(fc=OFF_COL[1], ec="none")]
    lab = ["in frame" if short else "P-sites in frame", "+1", "+2"]
    if smorf:
        h.append(Patch(fc=SMORF_COL, ec="none"))
        lab.append("smORF")
    h += [Patch(fc=START_COL, ec="none"), Patch(fc=STOP_COL, ec="none")]
    lab += ["start", "stop"]
    if calls:      # per-track call markers (annotate=True; off by default, not intuitive)
        h += [Line2D([], [], ls="none", marker="o", ms=3.2, mfc=INK, mec=INK, mew=0.6),
              Line2D([], [], ls="none", marker="o", ms=3.2, mfc="white", mec=INK, mew=0.6)]
        lab += ["Primary", "Comprehensive"]
    return h, lab


KEY_HANDLER = {tuple: HandlerTuple(ndivide=None, pad=0)}

# one-line explanation of the per-track annotations, for figure captions
KEY_NOTE = ("\u25cf Primary, \u25cb Comprehensive in that dataset; "
            "n\u00d7 = in-frame density / the dataset's median CDS (* FDR < 0.05)")


def fmt_ratio(v, above):
    s = f"{v:.1f}" if v < 9.95 else f"{v:,.0f}"
    return f"{s}\u00d7" + ("*" if above else "")


def own_mask(r, blocks, ens_by_key):
    """smORF nt (5'->3') that no Ensembl CDS reads in the smORF's frame (the workflow's 'own sequence')."""
    strand = r["strand"]
    nt = np.concatenate([np.arange(s, e) for s, e in blocks])
    nt = nt if strand == "+" else nt[::-1]
    ph_orf = np.arange(len(nt)) % 3
    shared = np.zeros(len(nt), bool)
    lo, hi = nt.min(), nt.max() + 1
    for t in ens_by_key.get((r["chrom"], strand), []):
        if not t["cds"] or t["cds"][-1][1] <= lo or t["cds"][0][0] >= hi:
            continue
        c = np.concatenate([np.arange(a, b) for a, b in t["cds"]])
        c = c if strand == "+" else c[::-1]
        ph_c = (np.arange(len(c)) - t.get("cds_phase", 0)) % 3
        order = np.argsort(c)
        i = np.searchsorted(c[order], nt)
        ok = (i < len(c)) & (c[order][np.clip(i, 0, len(c) - 1)] == nt)
        shared |= ok & (ph_c[order][np.clip(i, 0, len(c) - 1)] == ph_orf)
    return ~shared


def orf_codons(axis):
    """smORF start and stop codon nt (genomic) from the drawn-nt order."""
    nt = axis.pos[axis.inside]
    return [(int(p), int(p) + 1) for p in nt[:3]], [(int(p), int(p) + 1) for p in nt[-3:]]


def track_counts(r, blocks, segs):
    """Per-tissue P-sites along the drawn nt (display order), per million CDS P-sites."""
    strand, chrom = r["strand"], r["chrom"]
    axis = Axis(segs, strand, blocks)
    return {t: np.concatenate([
        (lambda c: c if strand == "+" else c[::-1])(PS[t].counts(chrom, strand, s, e))
        for s, e in axis.segs]) * (1e6 / CDS_TOT[t]) for t, _, _ in TISSUES}


def profile_counts(r, blocks, flank):
    """Raw pooled P-sites per tissue along the spliced smORF (stop included) with
    `flank` genomic nt before the start and after the stop, 5'->3'. -> int32 [tissues, nt].
    Position 0 of the ORF part is the A of the start codon, so frame = (x - flank) % 3.
    The atlas (code/atlas/build) normalizes with CDS_TOT; nothing is scaled here."""
    strand, chrom = r["strand"], r["chrom"]
    first, last = blocks[0][0], blocks[-1][1]
    up = (max(0, first - flank), first) if strand == "+" else (last, last + flank)
    dn = (last, last + flank) if strand == "+" else (max(0, first - flank), first)
    segs = [up] + list(blocks) + [dn]
    rows = []
    for t, _, _ in TISSUES:
        c = [PS[t].counts(chrom, strand, s, e) for s, e in segs if e > s]
        if strand == "-":
            c = [x[::-1] for x in c][::-1]
        rows.append(np.concatenate(c))
    return np.rint(np.array(rows)).astype(np.int32)


def profile_job(job):
    r, _host, blocks, _segs, _status, _stem = job
    return r["pan_id"], r["chrom"], r["strand"], int(sum(e - s for s, e in blocks)), \
        profile_counts(r, blocks, PROFILE_FLANK)


PROFILE_FLANK = 100   # set from --flank before the Pool forks


def draw_panel(fig, box, r, host, blocks, segs, counts, labels=None, ink=INK, muted=MUTED,
               header=True, fs=1.0, t_row=None, caption_below=False, tissues=None, true_row=True,
               legend=True, caption=True, header_right=True, min_share=None, note="", scale_smorf=False, zero_tick=True,
               caption_text="P-sites per nt per million CDS P-sites, one scale for all tissues",
               fonts=None, legend_short=False, gutter=None, status=None, annotate=False, y_labels="first",
               own=None, frame_inset=False, legend_calls=True):
    """Draw the cartoon (host transcript, smORF, one Ribo-seq track per tissue) into
    `box` = (x0, y0, w, h) in inches on `fig`. `counts` from track_counts(). With t_row
    None the track height is fixed (0.5 in) and h must equal panel_height(); "fill" sizes
    the tracks to fill h. `tissues` (keys) draws only those tracks; true_row=False drops
    the true-scale transcript row and keeps the zoomed one.
    Where the smORF overlaps the host CDS the two are drawn on separate lanes; each
    track gets a call marker (filled Primary / open Comprehensive, from `status` or r['_status']) and the
    smORF's in-frame density vs the dataset's median annotated CDS (Primary only) in a right gutter
    (annotate=False drops it); bars above the scale are clipped; only the first track carries the
    scale label (y_labels='all' restores every track's). own (bool per smORF nt, 5'->3') underlines the
    smORF's own sequence; frame_inset adds per-track in-frame / +1 / +2 shares inside the smORF."""
    FW, FH = fig.get_size_inches()
    bx, by, bw, bh = box
    GX = 0.0864                       # left inset of swatches and header, inches
    # font sizes (pt); `fonts` overrides them independently of the geometry scale fs
    F = {"end": 6.5 * fs, "tick": 6 * fs, "label": 7 * fs, "legend": 6.5 * fs,
         "caption": 6.5 * fs, "header": 10 * fs, "header_right": 6.5 * fs, **(fonts or {})}
    strand = r["strand"]
    cds, ph = (host["cds"], host.get("cds_phase", 0)) if host is not None else (None, 0)
    axis = Axis(segs, strand, blocks, min_share=min_share, cds=cds, cds_phase=ph)   # zoomed
    true = Axis(segs, strand, blocks, min_share=0.0)             # true scale: row 1 (no frames drawn)
    tissues = [(t, (labels or {}).get(t, lab), c) for t, lab, c in TISSUES
               if tissues is None or t in tissues]
    n_t = len(tissues)
    head = (0.30 if header else 0.16) * fs
    s_row, s_gap, gap, t_gap, foot = 0.30 * fs, 0.15 * fs, 0.17 * fs, 0.06 * fs, 0.05 * fs
    if t_row is None:
        t_row = 0.50
    n_s = 2 if true_row else 1
    if t_row == "fill":
        t_row = (bh - head - n_s * s_row - (n_s - 1) * s_gap - gap - foot - (n_t - 1) * t_gap) / n_t
    gut = 0.95 * fs if gutter is None else gutter                 # tissue-name gutter, inches
    status = status if status is not None else (r.get("_status") or {})
    ann = annotate and bool(status)
    right_m = (0.20 + (ANN_W if ann else 0.0) + (0.30 if frame_inset else 0.0)) * fs
    L, R = (bx + gut) / FW, (bx + bw - right_m) / FW
    top = (by + bh) / FH
    s_top = top - head / FH
    s_bot = s_top - (n_s * s_row + (n_s - 1) * s_gap) / FH
    g1 = fig.add_gridspec(n_s, 1, hspace=s_gap / s_row, left=L, right=R, top=s_top, bottom=s_bot)
    t_bot = s_bot - gap / FH - (n_t * t_row + (n_t - 1) * t_gap) / FH
    g2 = fig.add_gridspec(n_t, 1, hspace=t_gap / t_row, left=L, right=R,
                          top=s_bot - gap / FH, bottom=t_bot)
    srows = [fig.add_subplot(g1[i]) for i in range(n_s)]
    ax1, ax2 = (srows[0], srows[1]) if true_row else (None, srows[0])
    rib = [fig.add_subplot(g2[i]) for i in range(n_t)]
    pad = 0.004
    for ax in srows + rib:
        ax.set_xlim(-pad, axis.width + pad)
    for ax in srows:
        ax.set_ylim(-0.5, 0.5)
        ax.axis("off")

    o_start, o_stop = orf_codons(axis)
    # host CDS and smORF overlapping -> two lanes (host above), so neither hides the other
    cds_nt = np.concatenate([np.arange(a, b) for a, b in host["cds"]]) if host is not None and host["cds"] else []
    lanes = len(cds_nt) > 0 and bool(np.isin(axis.pos[axis.inside], cds_nt).any())
    hy, oy, lk = (0.24, -0.24, 0.52) if lanes else (0.0, 0.0, 1.0)
    for ax, geom in ((ax1, true), (ax2, axis)) if true_row else ((ax2, axis),):
        if host is not None:
            draw_introns(ax, geom, host["exons"], yc=hy)
            draw_structure(ax, geom, host["exons"], host["cds"], CDS_COL, UTR_COL, yc=hy, k=lk)
            draw_codon(ax, geom, host.get("start", []), START_COL, "start", yc=hy, k=lk)
            draw_codon(ax, geom, host.get("stop", []), STOP_COL, "stop", yc=hy, k=lk)
        if geom is axis or lanes:
            draw_introns(ax, geom, blocks, yc=oy)
        draw_structure(ax, geom, [], blocks, SMORF_COL, SMORF_COL, yc=oy, k=lk)
        draw_codon(ax, geom, o_start, START_COL, "start", yc=oy, k=lk)
        draw_codon(ax, geom, o_stop, STOP_COL, "stop", yc=oy, k=lk)
        ax.text(-pad - 0.006, 0, "5'", ha="right", va="center", fontsize=F["end"], color=muted)
        ax.text(axis.width + pad + 0.006, 0, "3'", ha="left", va="center", fontsize=F["end"], color=muted)
    # zoom connectors: smORF start and end on row 1 -> on row 2
    t_p, z_p = true.pieces(blocks), axis.pieces(blocks)
    for xa, xb in ((t_p[0][0], z_p[0][0]), (t_p[-1][0] + t_p[-1][1], z_p[-1][0] + z_p[-1][1])) \
            if true_row else ():
        fig.add_artist(ConnectionPatch(xyA=(xa, oy - lk * THICK / 2), coordsA=ax1.transData,
                                       xyB=(xb, oy + lk * THICK / 2), coordsB=ax2.transData,
                                       color=LINE_COL, lw=0.5, zorder=1))

    if not true_row and axis.zoom >= 1.5:      # single row: say how much the smORF is enlarged
        ax2.text(axis.width, 0.5, f"smORF drawn \u00d7{axis.zoom:.0f}", ha="right", va="bottom",
                 fontsize=F["tick"], color=muted)
    bin_out = max(1, round(1 / (axis.k_out * TARGET_BINS)))
    orf_x = axis.pieces(blocks)
    # one shared y scale: P-sites per nt per million CDS P-sites of that tissue (depth-normalized),
    # topped at the tallest bar across all tracks
    ymax, bars = 0.0, {}
    for ax, (t, label, colour) in zip(rib, tissues):
        bars[t] = []
        ymax = max(ymax, draw_ribo(ax, axis, counts[t], colour, bin_out, bars[t]))
    if scale_smorf:     # y scale from the smORF's own bars (95th pct of non-zero nt, so one
        # start-codon spike doesn't flatten the rest); taller bars are clipped
        v = np.concatenate([counts[t][axis.inside] for t, _, _ in tissues])
        v = v[v > 0]
        ymax = float(np.percentile(v, 95)) if len(v) else ymax
    top_y = nice_top(ymax)
    for i_t, (ax, (t, label, colour)) in enumerate(zip(rib, tissues)):
        ax.set_ylim(0, top_y)
        show = y_labels == "all" or i_t == 0          # one scale for all tracks: label it once
        if zero_tick:
            ax.set_yticks([0, top_y])
            lo, hi = ax.set_yticklabels(["0", fmt_num(top_y)] if show else ["", ""], fontsize=F["tick"],
                                        color=muted)
            lo.set_va("bottom")          # keep both labels inside this track's own height
        else:                            # thin tracks: the baseline marks 0
            ax.set_yticks([top_y])
            (hi,) = ax.set_yticklabels([fmt_num(top_y)] if show else [""], fontsize=F["tick"], color=muted)
        hi.set_va("top")
        # bars taller than the scale are clipped silently (a black cap mark was not intuitive)
        # smORF span: blue bracket under the baseline (replaces the shaded band)
        trx = blended_transform_factory(ax.transData, ax.transAxes)
        bk = 0.014 * fs / t_row                      # bracket height: 0.014 in whatever the track height
        for x, w in orf_x:
            ax.add_patch(Rectangle((x, -bk), w, bk, transform=trx, fc=SMORF_COL, ec="none",
                                   clip_on=False, zorder=4))
        if own is not None:              # own sequence: dark tick row under the bracket
            o_nt = axis.inside.nonzero()[0]
            for a_, b_ in _runs(own):
                xa = axis.xl[o_nt[a_]]
                xb = axis.xl[o_nt[b_ - 1]] + axis.k_in
                ax.add_patch(Rectangle((xa, -2.3 * bk), xb - xa, bk, transform=trx, fc=INK, ec="none",
                                       clip_on=False, zorder=4))
        trf = blended_transform_factory(fig.transFigure, ax.transAxes)
        st = status.get(t) if ann else None
        if st and st.get("orf_set") in ("primary", "comprehensive"):
            prim = st["orf_set"] == "primary"
            ax.plot([R + 0.07 * fs / FW], [0.5], transform=trf, ls="none", marker="o", ms=3.2 * fs,
                    mfc=INK if prim else "white", mec=INK, mew=0.6, clip_on=False, zorder=6)
            v = st.get("ratio")
            if prim and v is not None and np.isfinite(v):
                ax.text(R + 0.13 * fs / FW, 0.5, fmt_ratio(v, bool(st.get("above"))), transform=trf,
                        ha="left", va="center", fontsize=F["tick"], color=ink)
        if frame_inset:                  # in-frame / +1 / +2 shares inside the smORF
            c_in, f_in = counts[t][axis.inside], axis.frame[axis.inside]
            tot_in = c_in.sum()
            if tot_in > 0:
                x0f = R + ((ANN_W if ann else 0.0) + 0.06) * fs / FW
                for kf, colf in enumerate((colour, OFF_COL[0], OFF_COL[1])):
                    share = c_in[f_in == kf].sum() / tot_in
                    ax.add_patch(Rectangle((x0f + kf * 0.075 * fs / FW, 0.0), 0.06 * fs / FW, share * 0.95,
                                           transform=trf, fc=colf, ec="none", clip_on=False, zorder=6))
        ax.tick_params(axis="y", length=2, width=0.5, pad=1.5, colors=muted)
        ax.set_xticks([])
        for sp in ("top", "right", "bottom"):
            ax.spines[sp].set_visible(False)
        ax.axhline(0, color=LINE_COL, lw=0.6, zorder=3)
        # tissue swatch + name in the left gutter
        tr = blended_transform_factory(fig.transFigure, ax.transAxes)
        sw = 0.085 * fs / t_row
        ax.add_patch(Rectangle(((bx + GX) / FW, 0.5 - sw / 2), 0.085 * fs / FW, sw,
                               transform=tr, fc=colour, ec="none", clip_on=False))
        ax.text((bx + GX + 0.13 * fs) / FW, 0.5, label, transform=tr, ha="left",
                va="center", fontsize=F["label"], color=ink, linespacing=1.0)

    # one legend line above the first track: P-site frames, then codon marks
    if legend:
        hh, ll = key_items(short=True, smorf=False, calls=ann and legend_calls, tissues=[t for t, _, _ in tissues])
        rib[0].legend(handles=hh, labels=ll, handler_map=KEY_HANDLER,
                      loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=len(hh), frameon=False,
                      fontsize=F["legend"], handlelength=1.8, handleheight=0.8, handletextpad=0.4,
                      columnspacing=0.8 if legend_short else 1.2,
                      borderaxespad=0.05, borderpad=0.1, labelcolor=muted)
    cap = caption_text
    if not caption:
        pass
    elif caption_below:           # compact panels: the legend takes the whole line above track 1
        rib[-1].text(0, -0.08, cap, transform=rib[-1].transAxes, ha="left", va="top",
                     fontsize=F["caption"], color=muted, linespacing=1.15)
    else:
        rib[0].text(0, 1.02, cap, transform=rib[0].transAxes, ha="left", va="bottom",
                    fontsize=F["caption"], color=muted)

    hx = (bx + GX) / FW
    if header:
        fig.text(hx, top - 0.07 * fs / FH, f"{r['gene_label']}   {r['smorf_type']}", fontsize=F["header"],
                 color=ink, ha="left", va="top")
        right = ([host["label"] if host else "no annotated host transcript",
                  f"smORF {r['aa_length']} aa", r["pan_id"]] if header_right
                 else [f"{r['aa_length']} aa"] + ([note] if note else []))
        fig.text(R, top - 0.09 * fs / FH, "      ".join(right), fontsize=F["header_right"], color=muted,
                 ha="right", va="top")
    return rib


def _runs(mask):
    """[(start, end)] of True stretches in a bool array."""
    d = np.diff(np.concatenate([[0], np.asarray(mask, int), [0]]))
    return list(zip(np.where(d == 1)[0], np.where(d == -1)[0]))


def panel_height(n_t=None, header=True, fs=1.0, t_row=0.50):
    n_t = len(TISSUES) if n_t is None else n_t
    head = (0.30 if header else 0.16) * fs
    return head + (2 * 0.30 + 0.15 + 0.17) * fs + n_t * t_row + (n_t - 1) * 0.06 * fs + 0.05 * fs


def render(job):
    r, host, blocks, segs, _status, out_stem = job
    counts = track_counts(r, blocks, segs)
    W, H, CAP_H = 7.2, panel_height(), 0.18
    fig = plt.figure(figsize=(W, H + CAP_H))
    # 7.2 in canvas printed at Cell full width (17.4 cm) shrinks x0.95: these land at 6-8 pt
    draw_panel(fig, (0, CAP_H, W, H), r, host, blocks, segs, counts,
               caption_text=CAPTION,
               caption_below=True,
               fonts={"end": 6.5, "tick": 6.5, "label": 7, "legend": 6.5, "caption": 6.5,
                      "header": 8.4, "header_right": 6.5})
    fig.savefig(out_stem + ".pdf")
    fig.savefig(out_stem + ".png", dpi=300)
    plt.close(fig)
    return out_stem


# ── main ──────────────────────────────────────────────────────────────────────

def safe(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "-", str(s)).strip("-") or "NA"


def encodes(t, blk):
    """True if transcript t's exon chain, clipped to the smORF span, is exactly the smORF's blocks."""
    s0, e1 = blk[0][0], blk[-1][1]
    clip = [(max(s, s0), min(e, e1)) for s, e in t["exons"] if s < e1 and e > s0]
    return clip == [tuple(b) for b in blk]


def pick_host(r, blk, genes, name_to_gids, canon, gene_tx, ens, other):
    """Transcript for row 1 -> (transcript, gid, kind). The Ensembl-canonical transcript if it
    encodes the smORF's exact structure; else a same-gene Ensembl transcript that does
    (coding first, then longest); else the catalogue host transcript if it does; else the
    canonical anyway (kind 'canonical_mismatch') so the mORF is still shown."""
    chrom, strand = r["chrom"], r["strand"]
    s, e = blk[0][0], blk[-1][1]
    gid = r["gene_id"] if isinstance(r["gene_id"], str) else ""
    cands = [gid] if gid in genes else []
    name = r["host_gene_name"] if isinstance(r["host_gene_name"], str) else ""
    if name:
        cands += [g for g in name_to_gids.get(name, []) if g != gid]
    cands = [g for g in cands if genes[g][1] == chrom and genes[g][2] == strand
             and genes[g][4] > s - 5000 and genes[g][3] < e + 5000]
    for g in cands:
        t = ens.get(canon.get(g))
        if t and encodes(t, blk):
            return t, g, "canonical"
    alt = [(g, ens[tid]) for g in cands for tid in gene_tx.get(g, []) if encodes(ens[tid], blk)]
    if alt:
        alt.sort(key=lambda gt: (not gt[1]["cds"], gt[1]["biotype"] != "protein_coding",
                                 -sum(b - a for a, b in gt[1]["exons"])))
        return alt[0][1], alt[0][0], "ensembl_alt"
    ct = r["catalogue_tid"] if isinstance(r["catalogue_tid"], str) else ""
    t = ens.get(ct) or other.get(ct)
    if t and t["chrom"] == chrom and t["strand"] == strand and encodes(t, blk):
        return t, (cands[0] if cands else ""), "catalogue"
    for g in cands:
        t = ens.get(canon.get(g))
        if t:
            return t, g, "canonical_mismatch"
    if t and t["chrom"] == chrom and t["strand"] == strand:
        return t, "", "catalogue_mismatch"
    return None, "", "none"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pan", help="comma-separated pan_ids (default: every smORF Primary in any tissue)")
    ap.add_argument("--out", default=f"{rp.CATALOG}/cartoons")
    ap.add_argument("--dry", action="store_true", help="choose transcripts and report, draw nothing")
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))
    ap.add_argument("--save-job", help="with --pan: pickle {pan_id: structure + per-tissue tracks} "
                                       "here (read by code/figures/figure1.py), draw nothing")
    ap.add_argument("--comprehensive", action="store_true",
                    help="also keep smORFs that are Comprehensive but Primary nowhere (Figure 4)")
    ap.add_argument("--unique", action="store_true",
                    help="P-sites from uniquely mapped reads only (results/psites/unique/, STAR MAPQ 255), "
                         "normalized by unique CDS P-sites: psORFs without their parent gene's reads")
    ap.add_argument("--any-set", action="store_true",
                    help="with --pan: also draw smORFs excluded in every tissue (e.g. Figure 5's controls)")
    ap.add_argument("--save-profiles", help="also write raw per-tissue P-site counts along every smORF "
                                            "(+/- --flank nt) as a .npz (read by code/atlas/build/build_atlas_data.py)")
    ap.add_argument("--flank", type=int, default=100, help="flank nt each side in --save-profiles (default 100)")
    ap.add_argument("--index", action="store_true",
                    help="with --pan: also write <out>/index.tsv (code/analysis/smorf_cartoons.py --pan, for the atlas)")
    a = ap.parse_args()
    global PROFILE_FLANK
    PROFILE_FLANK = a.flank
    os.makedirs(a.out, exist_ok=True)
    if a.unique:
        global CAPTION
        CAPTION = "Unique reads only: P-sites/nt per million unique CDS P-sites"

    cols = ["pan_id", "tissue", "orf_id", "primary_in", "orf_set", "is_smorf", "chrom", "start", "end",
            "strand", "host_gene_name", "gene_id", "smorf_type", "aa_length", "pif", "cds_median_density_ratio",
            "above_cds_median"]
    allr = pd.read_csv(f"{rp.CATALOG}/orfs.csv", usecols=cols,
                       dtype={"gene_id": str, "host_gene_name": str, "primary_in": str, "is_smorf": str})
    if a.pan:
        allr = allr[allr["pan_id"].isin(a.pan.split(","))]
    sets = ["primary", "comprehensive"] if a.comprehensive or a.any_set else ["primary"]
    if a.any_set:
        assert a.pan, "--any-set needs --pan"
        sets.append("excluded")
    keep = allr.loc[allr["orf_set"].isin(sets) & (allr["is_smorf"] == "True"), "pan_id"].unique()
    allr = allr[allr["pan_id"].isin(keep)]
    order = {t: i for i, (t, _, _) in enumerate(TISSUES)}
    allr = allr.assign(_o=allr["tissue"].map(order), _p=allr["orf_set"].map({"primary": 0, "comprehensive": 1}).fillna(2))
    # representative row per pan_id: a Primary one (else Comprehensive, else excluded), first in TISSUES order
    rep = allr[allr["orf_set"].isin(sets)].sort_values(["pan_id", "_p", "_o"]).drop_duplicates("pan_id")
    print(f"{len(rep)} smORFs {' or '.join(sets).capitalize()} in at least one tissue", flush=True)
    if a.pan and len(rep) < len(set(a.pan.split(","))):
        print(f"dropped (not {'/'.join(sets)} anywhere): "
              f"{sorted(set(a.pan.split(',')) - set(rep['pan_id']))}", flush=True)

    blocks, cat_tid = {}, {}
    for t, _, _ in TISSUES:
        res = str(rp.run_results(RUN_DIR[t]))
        sub = rep[rep["tissue"] == t]
        if sub.empty:
            continue
        b = read_bed12(f"{res}/scoring/orf_candidates.bed12", set(sub["orf_id"]))
        cat = pd.read_csv(f"{res}/catalogue/cohort.catalogue.tsv", sep="\t", usecols=["orf_id", "transcript_id"])
        cat = dict(zip(cat["orf_id"], cat["transcript_id"]))
        for pan, oid in zip(sub["pan_id"], sub["orf_id"]):
            if oid not in b:
                if a.any_set:                     # an excluded ORF may never have been scored there
                    print(f"skipped {pan}: {t} {oid} not in orf_candidates.bed12", flush=True)
                    continue
                sys.exit(f"{t} {oid} missing from orf_candidates.bed12")
            blocks[pan] = b[oid]
            cat_tid[pan] = cat.get(oid)
    rep = rep[rep["pan_id"].isin(blocks)]               # (--any-set may skip some)
    rep = rep.assign(catalogue_tid=rep["pan_id"].map(cat_tid))

    genes, name_to_gids, canon, gene_tx, ens = load_ensembl()
    other = load_host_exons([t for t in rep["catalogue_tid"].dropna().unique() if not t.startswith("ENSMUST")])
    print(f"references loaded: {len(ens)} Ensembl transcripts", flush=True)
    cds_iv = defaultdict(list)
    for t in ens.values():
        cds_iv[(t["chrom"], t["strand"])] += t["cds"]
    cds_iv = {k: np.array(merge(v)) for k, v in cds_iv.items() if v}
    for t, _, _ in TISSUES:
        PS[t] = PSites(f"{rp.run_results(RUN_DIR[t])}/psites" + ("/unique" if a.unique else ""))
        CDS_TOT[t] = PS[t].in_intervals(cds_iv)
        print(f"P-sites loaded: {t}, {PS[t].n_libraries} libraries, {CDS_TOT[t]:,.0f} in CDS", flush=True)

    status = defaultdict(dict)
    for row in allr[["pan_id", "tissue", "orf_set", "pif", "cds_median_density_ratio",
                     "above_cds_median"]].itertuples(index=False):
        ratio = row.cds_median_density_ratio
        status[row.pan_id][row.tissue] = {"orf_set": row.orf_set, "pif": row.pif,
                                          "ratio": float(ratio) if pd.notna(ratio) else None,
                                          "above": str(row.above_cds_median).lower() == "true"}
    # own-sequence mask (figure jobs only): Ensembl transcripts with a CDS, by (chrom, strand)
    ens_by_key = defaultdict(list)
    if a.save_job:
        for t in ens.values():
            if t["cds"]:
                ens_by_key[(t["chrom"], t["strand"])].append(t)

    def coding_host(r, blk):
        """A host-CDS smORF type drawn on a non-coding transcript: the gene's coding transcript
        (canonical first, then the longest CDS) overlapping the smORF, so the mORF is shown."""
        gid = r["gene_id"] if isinstance(r["gene_id"], str) else ""
        name = r["host_gene_name"] if isinstance(r["host_gene_name"], str) else ""
        gids = ([gid] if gid in genes else []) + [g for g in name_to_gids.get(name, []) if g != gid]
        s0, e1 = blk[0][0], blk[-1][1]
        best = None
        for g in gids:
            for tid in gene_tx.get(g, []):
                t = ens[tid]
                if not t["cds"] or t["strand"] != r["strand"] or t["exons"][-1][1] <= s0 or t["exons"][0][0] >= e1:
                    continue
                key = (tid != canon.get(g), -sum(b - a_ for a_, b in t["cds"]))
                if best is None or key < best[0]:
                    best = (key, t, g)
        return (best[1], best[2]) if best else (None, "")

    jobs, index, kinds = [], [], defaultdict(int)
    for r in rep.to_dict("records"):
        blk = blocks[r["pan_id"]]
        host, gid, kind = pick_host(r, blk, genes, name_to_gids, canon, gene_tx, ens, other)
        if r["smorf_type"] in HOST_CDS_TYPES and (host is None or not host["cds"]):
            h2, g2 = coding_host(r, blk)
            if h2 is not None:
                host, gid, kind = h2, g2, "coding_context"
        kinds[kind] += 1
        if host is not None:
            host = dict(host)
        gene = (r["host_gene_name"] if isinstance(r["host_gene_name"], str) and r["host_gene_name"]
                else genes[r["gene_id"]][0] if r["gene_id"] in genes
                else host["name"] if host else "intergenic")
        r["gene_label"] = gene
        segs = list(blk) + (host["exons"] if host else [])
        stem = f"{a.out}/{r['pan_id']}_{safe(gene)}_{safe(r['smorf_type'])}"
        r["_status"] = dict(status[r["pan_id"]])
        if a.save_job:
            r["_own"] = own_mask(r, blk, ens_by_key)
        jobs.append((r, host, blk, segs, status[r["pan_id"]], stem))
        index.append({"pan_id": r["pan_id"], "file": os.path.basename(stem) + ".pdf",
                      "host_gene_name": gene, "smorf_type": r["smorf_type"], "aa_length": r["aa_length"],
                      "primary_in": r["primary_in"],
                      "host_transcript": host["label"] if host else "",
                      "host_kind": kind})

    print("row-1 transcript:", dict(kinds), flush=True)
    if a.save_job:
        import pickle
        out = {r["pan_id"]: {"r": r, "host": host, "blocks": blk, "segs": segs,
                             "counts": track_counts(r, blk, segs)}
               for r, host, blk, segs, _st, _stem in jobs}
        with open(a.save_job, "wb") as fh:
            pickle.dump(out, fh)
        print(f"wrote {a.save_job}", flush=True)
        return
    if a.dry:
        return
    if a.workers > 1:
        with Pool(a.workers) as pool:
            for i, _ in enumerate(pool.imap_unordered(render, jobs, chunksize=4), 1):
                if i % 500 == 0:
                    print(f"  {i}/{len(jobs)}", flush=True)
            if a.save_profiles:
                profiles = list(pool.imap(profile_job, jobs, chunksize=64))
    else:
        for j in jobs:
            render(j)
        if a.save_profiles:
            profiles = [profile_job(j) for j in jobs]
    if a.save_profiles:
        counts = np.concatenate([p[4] for p in profiles], axis=1) if profiles else np.zeros((len(TISSUES), 0), np.int32)
        lens = np.array([p[4].shape[1] for p in profiles], np.int64)
        np.savez_compressed(
            a.save_profiles,
            pan_id=np.array([p[0] for p in profiles]), chrom=np.array([p[1] for p in profiles]),
            strand=np.array([p[2] for p in profiles]), n_orf_nt=np.array([p[3] for p in profiles], np.int64),
            offsets=np.concatenate([[0], np.cumsum(lens)]), counts=counts,
            tissues=np.array([t for t, _, _ in TISSUES]),
            cds_tot=np.array([CDS_TOT[t] for t, _, _ in TISSUES]),
            n_libraries=np.array([PS[t].n_libraries for t, _, _ in TISSUES]),
            flank=np.array(a.flank), unique=np.array(bool(a.unique)))
        print(f"wrote {a.save_profiles}: {len(profiles)} smORFs, {counts.shape[1]:,} nt, flank {a.flank}", flush=True)
    if not a.pan or a.index:
        pd.DataFrame(index).to_csv(f"{a.out}/index.tsv", sep="\t", index=False)
    print(f"done: {len(jobs)} cartoons in {a.out}", flush=True)


if __name__ == "__main__":
    main()

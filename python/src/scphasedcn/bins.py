"""Genomic tilings (regular bins), masks and per-bin annotation."""
from __future__ import annotations

import gzip
from dataclasses import dataclass

import numpy as np


@dataclass
class Tiling:
    """Non-overlapping, sorted tiles on one chromosome (0-based half-open)."""

    chrom: str
    starts: np.ndarray
    ends: np.ndarray
    regular: int = 0  # bin size when the tiling is a regular grid from 0

    @classmethod
    def regular_grid(cls, chrom: str, length: int, binsize: int) -> "Tiling":
        if binsize <= 0:
            raise ValueError(f"bin size must be positive, not {binsize}")
        n = int(np.ceil(length / binsize))
        starts = np.arange(n, dtype=np.int64) * binsize
        ends = np.minimum(starts + binsize, length)
        return cls(chrom, starts, ends, regular=binsize)

    def __len__(self):
        return len(self.starts)

    def bin_of(self, pos: np.ndarray) -> np.ndarray:
        """Tile index of each position, -1 outside all tiles."""
        pos = np.asarray(pos, dtype=np.int64)
        if self.regular:
            idx = pos // self.regular
            bad = (pos < 0) | (idx >= len(self))
            idx[bad] = -1
            ok = ~bad
            idx[ok] = np.where(pos[ok] < self.ends[idx[ok]], idx[ok], -1)
            return idx
        idx = np.searchsorted(self.starts, pos, side="right") - 1
        ok = (idx >= 0) & (pos < self.ends[np.clip(idx, 0, max(len(self) - 1, 0))])
        idx[~ok] = -1
        return idx

    def bins_overlapping(self, start: np.ndarray, end: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(fragment index, tile index) for every tile a fragment [start, end) overlaps (>= 1 bp)."""
        start = np.asarray(start, dtype=np.int64); end = np.asarray(end, dtype=np.int64)
        lo = np.searchsorted(self.ends, start, side="right")     # first tile with end > start
        hi = np.searchsorted(self.starts, end, side="left")      # tiles with start < end are [0, hi)
        n = np.maximum(hi - lo, 0)
        fi = np.repeat(np.arange(len(start)), n)
        off = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
        return fi, np.repeat(lo, n) + off

    def frame(self):
        import pandas as pd
        return pd.DataFrame({"chrom": self.chrom, "start": self.starts, "end": self.ends})


def _bed_records(path: str):
    """Fields of the data lines of a BED file (plain or gzip; tab- or space-separated; header lines skipped)."""
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            yield line.split()


def read_bed_intervals(path: str | None, chrom: str) -> tuple[np.ndarray, np.ndarray]:
    """Sorted, merged intervals of one chromosome from a BED (3+ columns, separated by tabs or spaces); empty arrays
    when path is None. Lines named `chrom` are used; when the file has none, the lines of its other names
    (names.contig_names: chr1 <-> 1, chrM <-> M / MT), so that a file in the other naming convention applies too."""
    from .names import contig_names
    if path is None:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    alias = set(contig_names(chrom)[1:])
    s, e, sa, ea = [], [], [], []
    for f in _bed_records(path):
        if f[0] == chrom:
            s.append(int(f[1])); e.append(int(f[2]))
        elif not s and f[0] in alias:
            sa.append(int(f[1])); ea.append(int(f[2]))
    if not s:
        s, e = sa, ea
    return merge_intervals(np.asarray(s, dtype=np.int64), np.asarray(e, dtype=np.int64))


def first_bed_contig(path: str | None) -> str | None:
    """Contig of the first data line of a BED file (None: no file or no data line)."""
    if path is None:
        return None
    for f in _bed_records(path):
        return f[0]
    return None


def bed_mask_warning(path: str | None, chrom: str, n_intervals: int, contigs, what: str) -> str | None:
    """A warning when the BED file `path` (option --`what`) gave no interval on `chrom` and its first data line is on
    a contig that is not one of `contigs` (the BAM's references) under any of its names: the file likely uses other
    contig names and masks nothing anywhere. A file that is merely empty on `chrom` (no peaks on chrY) is not
    warned about. None when there is nothing to warn about."""
    from .names import contig_names
    if not path or n_intervals:
        return None
    c = first_bed_contig(path)
    if c is None or any(x in contigs for x in contig_names(c)):
        return None
    return (f"--{what} {path} gives no interval on {chrom}, and its first record is on {c}, which is no reference of "
            f"the BAM (nor is {' / '.join(contig_names(c)[1:])}): the file applies nothing; check its contig names")


def merge_intervals(starts: np.ndarray, ends: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    if len(starts) == 0:
        return starts.astype(np.int64), ends.astype(np.int64)
    o = np.argsort(starts, kind="stable"); starts, ends = starts[o], ends[o]
    ms, me = [starts[0]], [ends[0]]
    for s, e in zip(starts[1:], ends[1:]):
        if s <= me[-1]:
            me[-1] = max(me[-1], e)
        else:
            ms.append(s); me.append(e)
    return np.asarray(ms, dtype=np.int64), np.asarray(me, dtype=np.int64)


def in_intervals(pos: np.ndarray, starts: np.ndarray, ends: np.ndarray) -> np.ndarray:
    """Boolean: position falls in a (merged, sorted) interval set."""
    pos = np.asarray(pos, dtype=np.int64)
    if len(starts) == 0:
        return np.zeros(len(pos), dtype=bool)
    i = np.searchsorted(starts, pos, side="right") - 1
    return (i >= 0) & (pos < ends[np.clip(i, 0, len(starts) - 1)])


def overlap_bp(tiling: Tiling, starts: np.ndarray, ends: np.ndarray) -> np.ndarray:
    """Bases of each tile covered by a (merged) interval set."""
    out = np.zeros(len(tiling), dtype=np.int64)
    if len(starts) == 0:
        return out
    fi, bi = tiling.bins_overlapping(starts, ends)
    ov = np.minimum(ends[fi], tiling.ends[bi]) - np.maximum(starts[fi], tiling.starts[bi])
    np.add.at(out, bi, ov)
    return out


CENTROMERE_COLUMNS = ("chr", "start", "cen.left.base", "cen.right.base", "end")


def read_centromere(path: str, chrom: str) -> tuple[int, int] | None:
    """Battenberg chromosome_coordinates file: chr start cen.left.base cen.right.base end (1-based), with that header
    line (a table without the columns cen.left.base and cen.right.base is an error)."""
    names = {chrom, {"chrX": "chr23", "chrY": "chr24"}.get(chrom, chrom)}   # Battenberg names chrX / chrY chr23 / chr24
    with open(path) as fh:
        header = fh.readline().split()
        if not {"cen.left.base", "cen.right.base"} <= set(header):
            raise SystemExit(f"centromere table {path}: expected a header line with the columns "
                             f"{', '.join(CENTROMERE_COLUMNS)} (Battenberg chromosome coordinates, 1-based); its first "
                             f"line is: {' '.join(header)[:100]}")
        for line in fh:
            f = line.split()
            if f and f[0] in names:
                d = dict(zip(header, f))
                return int(d["cen.left.base"]) - 1, int(d["cen.right.base"])
    return None


def gc_per_tile(fasta_path: str | None, tiling: Tiling) -> tuple[np.ndarray, np.ndarray]:
    """GC fraction (NaN when no ACGT) and number of N bases per tile."""
    gc = np.full(len(tiling), np.nan); nn = np.zeros(len(tiling), dtype=np.int64)
    if fasta_path is None:
        return gc, nn
    import pysam
    with pysam.FastaFile(fasta_path) as fa:
        if tiling.chrom not in fa.references:   # checked before the BAM pass (cli.check_chrom_reference)
            raise SystemExit(f"{tiling.chrom} is not in the FASTA {fasta_path}: no GC content for its bins")
        for i, (s, e) in enumerate(zip(tiling.starts, tiling.ends)):
            seq = fa.fetch(tiling.chrom, int(s), int(e)).upper()
            g = seq.count("G") + seq.count("C"); at = seq.count("A") + seq.count("T")
            nn[i] = seq.count("N")
            gc[i] = g / (g + at) if (g + at) else np.nan
    return gc, nn


def annotate_tiling(tiling: Tiling, ref: dict, peaks: str | None = None, gc: bool = True):
    """Per-tile annotation frame: gc, n_N, frac_blacklist, frac_trf, is_centromere, peak_bp, width. `gc` False: no GC
    content (NaN, n_N 0) although `ref` has a FASTA (a chromosome the FASTA lacks or has with another length)."""
    import pandas as pd
    df = tiling.frame()
    df["width"] = df["end"] - df["start"]
    gc, nn = gc_per_tile(ref.get("fasta") if gc else None, tiling)
    df["gc"] = gc; df["n_N"] = nn
    bs, be = read_bed_intervals(ref.get("blacklist"), tiling.chrom)
    df["frac_blacklist"] = overlap_bp(tiling, bs, be) / df["width"].values
    ts, te = read_bed_intervals(ref.get("trf"), tiling.chrom)
    df["frac_trf"] = overlap_bp(tiling, ts, te) / df["width"].values
    cen = read_centromere(ref["centromeres"], tiling.chrom) if ref.get("centromeres") else None
    if cen is None:
        df["is_centromere"] = False
    else:
        df["is_centromere"] = (df["start"].values < cen[1]) & (df["end"].values > cen[0])
    ps, pe = read_bed_intervals(peaks, tiling.chrom)
    df["peak_bp"] = overlap_bp(tiling, ps, pe)
    df.index = [f"{tiling.chrom}:{s}-{e}" for s, e in zip(df["start"], df["end"])]
    return df

"""Combine the extraction directories of several sequencing libraries of one sample into one (`lasco combine`,
`lasco combine-cdna`).

A sample sequenced as several libraries (e.g. replicate libraries, or a tumour and its matched normal called together
in tumour mode) is extracted one library at a time (`lasco run`, or `extract` + `merge`). `combine_extractions` joins
the finished extraction directories into one that the R caller reads like any other:

- cells: the cells of every input, renamed `<barcode>-<label>` with one label per input (the same barcode can occur in
  two libraries of the 10x barcode space). Labels are given in the order of the inputs (default `L1`, `L2`, ...); a
  label is letters, digits, `_` or `.`, and not `1` (the caller drops a trailing `-1` from barcodes it is given) or
  `NA` (read as a missing value in the `library` column).
- `bins_<tag>.h5ad`: the cells of the inputs stacked in input order (X, layers, obsm and the per-cell QC in obs);
  `var` (the bins) is that of the inputs, which must be identical. `peak_bp` depends on the `--peaks` file of each
  extraction: when the inputs differ in it, it is written as 0 (the caller then uses no peak covariate), with a warning.
- `alleles_dna.h5ad` (when the inputs have it): cells stacked; the SNP table must be identical in every input (same
  records, phases and phase sets: one phased VCF); the per-SNP counters `n_other` and `n_lowbq` are summed.
- `fragments.tsv.gz` + `.tbi`: the inputs' tables merged by start position per chromosome, the cell column renamed.
  The tables are streamed (never loaded), one chromosome per worker process (`jobs`).
- `cells_qc.tsv`: the inputs' tables with the renamed cells and a `library` column (the label), in the cell order of
  the bins file.
- `cell_meta.tsv`: `cell`, `library` and, with `normal` labels, `flat` (TRUE for the cells of those libraries): the
  `--cell-meta` of the caller's command line. In tumour mode the `flat` cells are the cells the caller fits its input
  null on (copy-number-normal cells, e.g. a matched normal library).
- the cDNA allele layer (`combine_cdna`): when every input directory holds one (`alleles_cdna.h5ad` and
  `cdna_votes.tsv.gz` of `merge-cdna`), it is combined too; layers kept in other directories are combined afterwards
  with `lasco combine-cdna`.
- `summary.json` (written last): `format_version`, `n_cells`, the inputs (directory, label, number of cells and their
  own summary.json), the shared parameters, and what was combined.

Refused (SystemExit): inputs without a finished merge (summary.json), of another format version, with a different
bins file name or bins (bin size, chromosomes, reference annotation), different extraction options that change counts
or votes (`assign`, `min_mapq`, `min_bq`, `phased`, `vote_ps`), different layers, or different SNP tables; cDNA layers
that do not fit (see `check_cdna_layers`). Different VCFs are not reconciled: extract every library with the same
phased VCF.

Outputs are written to a staging directory inside the output directory (STAGE) and moved into place only when every
output has been written; outputs of an earlier unfinished combine that this one does not write (another bins file,
the fragment table, the allele or cDNA layers) are removed then, and summary.json is written last. A refusal or a
failure leaves the output directory as it was (the R package does not warn about a directory without summary.json
unless it has `partials/`, which a combined directory never has).
"""
from __future__ import annotations

import heapq
import json
import re
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .writers import FORMAT_VERSION, FRAGMENT_COLUMNS, write_json, write_via_tmp, write_indexed_via_tmp, concat_bgzf

LABEL_RE = re.compile(r"^[A-Za-z0-9_.]+$")
# summary.json params that must be equal in every input (they change the counts, the bins or the haplotype votes)
SAME_PARAMS = ("binsize", "assign", "min_mapq", "min_bq", "phased", "vote_ps")
# bins var columns that come from the reference (must be equal); peak_bp comes from the per-library --peaks
REF_VAR = ("chrom", "start", "end", "gc", "frac_blacklist", "frac_trf", "is_centromere")
SNP_KEY = ["chrom", "pos", "ref", "alt", "hap_of_alt", "ps"]
SNP_SUMMED = ("n_other", "n_lowbq")
CDNA_FILES = ("alleles_cdna.h5ad", "cdna_votes.tsv.gz", "summary_cdna.json")
# cDNA layer params (uns/params of alleles_cdna.h5ad) that must be equal in every combined layer
CDNA_SAME = ("binsize", "min_mapq", "min_bq", "phased")
# staging directory of `combine` inside the output directory (never matched by the R reader's bins_*.h5ad pattern)
STAGE = ".tmp.combine"
# the outputs of `combine` in the order they are moved into place (data before its index; the cDNA vote table before
# its h5ad, as merge-cdna writes them); the bins file (bins_<tag>.h5ad) goes first
OUTPUTS = ("cells_qc.tsv", "cell_meta.tsv", "alleles_dna.h5ad", "fragments.tsv.gz", "fragments.tsv.gz.tbi",
           "cdna_votes.tsv.gz", "alleles_cdna.h5ad", "summary_cdna.json")


def _say(log):
    return log or (lambda *a: print(*a, file=sys.stderr, flush=True))


def check_labels(labels: list[str] | None, n: int) -> list[str]:
    """The labels of `n` inputs: `labels`, else L1..Ln. Each label is letters, digits, `_` or `.`, not `1` or `NA`,
    unique."""
    if labels is None:
        return [f"L{i + 1}" for i in range(n)]
    if len(labels) != n:
        raise SystemExit(f"combine: {len(labels)} labels ({','.join(labels)}) for {n} inputs: give one label per input")
    for lab in labels:
        if not LABEL_RE.match(lab):
            raise SystemExit(f"combine: label {lab!r}: use letters, digits, '_' or '.' only")
        if lab == "1":
            raise SystemExit("combine: label '1' is not allowed: cell ids would end in '-1', which the caller drops from "
                             "the barcodes it is given (cell metadata, null cells, multiplets)")
        if lab == "NA":
            raise SystemExit("combine: label 'NA' is not allowed: the `library` column of cells_qc.tsv / cell_meta.tsv "
                             "would be read as a missing value")
    dup = sorted({x for x in labels if labels.count(x) > 1})
    if dup:
        raise SystemExit(f"combine: labels must be unique ({', '.join(dup)} repeated)")
    return list(labels)


def _rename(cells, label: str) -> pd.Index:
    return pd.Index([f"{c}-{label}" for c in cells], dtype=object)


def _load_json(p: Path) -> dict:
    with open(p) as fh:
        return json.load(fh)


def _same(a, b) -> bool:
    return json.dumps(a, sort_keys=True, default=str) == json.dumps(b, sort_keys=True, default=str)


def _bins_file(d: Path) -> Path:
    files = sorted(d.glob("bins_*.h5ad"))
    if len(files) != 1:
        raise SystemExit(f"combine: {d} has {len(files)} bins_*.h5ad files ({', '.join(f.name for f in files) or 'none'});"
                         f" an extraction directory has exactly one")
    return files[0]


def _plain_frame(df: pd.DataFrame) -> pd.DataFrame:
    """Object-dtype string index and columns (the R reader and anndata < 0.11 do not take nullable string arrays)."""
    df = df.copy()
    df.index = pd.Index(df.index.astype(str), dtype=object)
    for c in df.columns:
        if isinstance(df[c].dtype, pd.StringDtype) or df[c].dtype == object:
            if df[c].isna().any():
                continue
            df[c] = df[c].astype(str).astype(object)
    return df


def _uns_params(params: dict) -> dict:
    from .merge import _uns_safe
    return _uns_safe(params)


def _common_params(ps: list[dict]) -> dict:
    """Keys of the inputs' summary.json `params` whose values are equal in every input."""
    out = {}
    for k, v in ps[0].items():
        if all(k in p and _same(p[k], v) for p in ps[1:]):
            out[k] = v
    return out


def _var_equal(a: pd.Series, b: pd.Series) -> bool:
    if len(a) != len(b):
        return False
    if pd.api.types.is_float_dtype(a) or pd.api.types.is_float_dtype(b):
        x, y = a.to_numpy(dtype=float), b.to_numpy(dtype=float)
        return bool(np.array_equal(x, y, equal_nan=True))
    return bool(np.array_equal(a.astype(str).to_numpy(), b.astype(str).to_numpy()))


def _h5_var_obs(path: Path):
    """var and obs names of an h5ad without loading its matrices."""
    import anndata as ad
    a = ad.read_h5ad(path, backed="r")
    try:
        return a.var.copy(), pd.Index(a.obs_names.astype(str), dtype=object)
    finally:
        a.file.close()


def check_inputs(dirs: list[Path], labels: list[str]) -> dict:
    """Read and check the inputs (SystemExit on the first problem); returns what the combine needs."""
    for d in dirs:
        if not (d / "summary.json").exists():
            raise SystemExit(f"combine: {d} has no summary.json: not a finished extraction directory (run `lasco merge` "
                             f"first)")
    if len({d.resolve() for d in dirs}) != len(dirs):
        raise SystemExit("combine: the same input directory is given twice")
    sums = [_load_json(d / "summary.json") for d in dirs]
    fvs = [s.get("format_version", 1) for s in sums]
    if any(fv != fvs[0] for fv in fvs) or fvs[0] > FORMAT_VERSION:
        raise SystemExit(f"combine: format versions of the inputs are {fvs}; this extractor writes and combines version "
                         f"{FORMAT_VERSION}: extract the libraries with one version of lasco")
    if any(s.get("libraries") for s in sums):
        raise SystemExit("combine: an input is itself a combined directory; combine the library extractions directly")
    params = [s.get("params") or {} for s in sums]
    for k in SAME_PARAMS:
        vals = [p.get(k) for p in params]
        if any(not _same(v, vals[0]) for v in vals):
            raise SystemExit(f"combine: the inputs were extracted with different {k} ("
                             + ", ".join(f"{lab}: {v}" for lab, v in zip(labels, vals))
                             + "); extract every library with the same options")
    layers = [sorted(p.get("layers") or []) for p in params]
    if any(x != layers[0] for x in layers):
        raise SystemExit("combine: the inputs have different layers (" + "; ".join(
            f"{lab}: {','.join(x)}" for lab, x in zip(labels, layers)) + "); extract the same layers in every library")
    bins = [_bins_file(d) for d in dirs]
    if any(b.name != bins[0].name for b in bins):
        raise SystemExit("combine: the inputs' bins files differ (" + ", ".join(f"{lab}: {b.name}" for lab, b in
                         zip(labels, bins)) + "): extract every library with the same --binsize / --tag")
    var0 = None
    peak_differs = False
    cells = []
    for d, lab, b in zip(dirs, labels, bins):
        var, obs = _h5_var_obs(b)
        if var0 is None:
            var0 = var
        else:
            if len(var) != len(var0) or not var.index.equals(var0.index):
                raise SystemExit(f"combine: the bins of {d} ({len(var)}) differ from those of {dirs[0]} ({len(var0)}): "
                                 f"same bin size, chromosomes and chromosome sizes are needed")
            for c in REF_VAR:
                if (c in var0) != (c in var) or (c in var0 and not _var_equal(var0[c], var[c])):
                    raise SystemExit(f"combine: the bins of {d} differ from those of {dirs[0]} in `{c}`: extract every "
                                     f"library with the same reference files (FASTA, chromosome sizes, blacklist, "
                                     f"tandem repeats, centromeres)")
            if "peak_bp" in var0 and ("peak_bp" not in var or not _var_equal(var0["peak_bp"], var["peak_bp"])):
                peak_differs = True
        if obs.duplicated().any():
            raise SystemExit(f"combine: {b} has duplicated cell names")
        cells.append(obs)
        q = pd.read_csv(d / "cells_qc.tsv", sep="\t", usecols=[0], dtype=str).iloc[:, 0]
        if set(q) != set(obs):
            raise SystemExit(f"combine: {d}: cells_qc.tsv and {b.name} hold different cells")
    has_al = [(d / "alleles_dna.h5ad").exists() for d in dirs]
    if any(has_al) and not all(has_al):
        raise SystemExit("combine: alleles_dna.h5ad is in " + ", ".join(lab for lab, h in zip(labels, has_al) if h)
                         + " but not in " + ", ".join(lab for lab, h in zip(labels, has_al) if not h))
    if all(has_al):
        v0 = None
        for d in dirs:
            v, obs = _h5_var_obs(d / "alleles_dna.h5ad")
            if v0 is None:
                v0 = v
                continue
            miss = [k for k in SNP_KEY if k not in v]
            if miss or len(v) != len(v0) or not v.index.equals(v0.index) or \
                    not all(_var_equal(v0[k], v[k]) for k in SNP_KEY):
                raise SystemExit(f"combine: the SNP table of {d / 'alleles_dna.h5ad'} ({len(v)} SNPs) differs from that "
                                 f"of {dirs[0] / 'alleles_dna.h5ad'} ({len(v0)} SNPs) in records, phases or phase sets: "
                                 f"extract every library with the same phased VCF (`--snps ... --phased`); different "
                                 f"VCFs are not reconciled")
    has_fr = [(d / "fragments.tsv.gz").exists() for d in dirs]
    if any(has_fr) and not all(has_fr):
        raise SystemExit("combine: fragments.tsv.gz is in some inputs only")
    if all(has_fr):
        for d in dirs:
            if not Path(f"{d / 'fragments.tsv.gz'}.tbi").exists():
                raise SystemExit(f"combine: {d / 'fragments.tsv.gz'} has no tabix index (.tbi)")
            hdr = _fragment_header(d / "fragments.tsv.gz")
            if hdr != FRAGMENT_COLUMNS:
                raise SystemExit(f"combine: {d / 'fragments.tsv.gz'} has the columns {hdr}, not {FRAGMENT_COLUMNS}")
    return {"summaries": sums, "params": params, "bins": bins, "cells": cells, "peak_differs": peak_differs,
            "alleles": all(has_al), "fragments": all(has_fr)}


def _fragment_header(path: Path) -> list[str] | None:
    import gzip
    with gzip.open(path, "rt") as fh:
        line = fh.readline()
    return line.lstrip("#").rstrip("\n").split("\t") if line.startswith("#") else None


# ----------------------------------------------------------------------------------------------- fragments
def _contig_lines(tbx, contig: str, i: int, suffix: str):
    """(start, input index, line with the cell renamed) of one input's records on `contig`, in file order."""
    for line in tbx.fetch(contig):
        f = line.split("\t", 4)
        yield int(f[1]), i, f"{f[0]}\t{f[1]}\t{f[2]}\t{f[3]}{suffix}\t{f[4]}\n"


def merge_contig(task) -> tuple[str, int]:
    """One chromosome of the fragment tables (worker process): the inputs' records merged by start (records with the
    same start in input order, within an input in file order), the cell renamed, written to a header-less BGZF part."""
    import pysam
    contig, paths, suffixes, part = task
    tbxs = [pysam.TabixFile(str(p)) for p in paths]
    n = 0
    try:
        its = [_contig_lines(t, contig, i, s) for i, (t, s) in enumerate(zip(tbxs, suffixes)) if contig in t.contigs]
        with pysam.BGZFile(str(part), "wb") as oh:
            buf = []
            for _, _, line in heapq.merge(*its):
                buf.append(line)
                if len(buf) >= 100_000:
                    oh.write("".join(buf).encode()); n += len(buf); buf = []
            if buf:
                oh.write("".join(buf).encode()); n += len(buf)
    finally:
        for t in tbxs:
            t.close()
    return contig, n


def combine_fragments(paths: list[Path], labels: list[str], dest: Path, jobs: int = 1, log=None) -> dict:
    """Merge the inputs' fragment tables into `dest` (+ .tbi): per chromosome (the first input's order, then those of
    later inputs), streamed, `jobs` chromosomes in parallel; parts are concatenated (BGZF) and indexed."""
    import pysam
    log = _say(log)
    order = []
    for p in paths:
        with pysam.TabixFile(str(p)) as t:
            order += [c for c in t.contigs if c not in order]
    tmpd = dest.parent / f".tmp.{dest.name}.parts"
    shutil.rmtree(tmpd, ignore_errors=True)
    tmpd.mkdir(parents=True)
    suffixes = [f"-{lab}" for lab in labels]
    tasks = [(c, [str(p) for p in paths], suffixes, str(tmpd / f"{i:04d}.gz")) for i, c in enumerate(order)]
    counts = {}
    try:
        if jobs <= 1:
            for t in tasks:
                c, n = merge_contig(t); counts[c] = n
        else:
            import multiprocessing
            from concurrent.futures import ProcessPoolExecutor
            # spawned, not forked: the parent reads h5ad files (HDF5) in another thread meanwhile
            with ProcessPoolExecutor(max_workers=jobs, mp_context=multiprocessing.get_context("spawn")) as ex:
                for c, n in ex.map(merge_contig, tasks):
                    counts[c] = n
        parts = [t[3] for t in tasks]

        def write(p):
            concat_bgzf(parts, str(p), header=FRAGMENT_COLUMNS)
            pysam.tabix_index(str(p), seq_col=0, start_col=1, end_col=2, zerobased=True, force=True, meta_char="#")
        write_indexed_via_tmp(dest, write)
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)
    n = int(sum(counts.values()))
    log(f"combine: fragments: {n} records on {len(order)} chromosomes -> {dest}")
    return {"n_fragments": n, "contigs": order}


# ----------------------------------------------------------------------------------------------- h5ad
def _stack_h5ad(paths: list[Path], labels: list[str]):
    """Read the inputs' h5ad files and stack their cells: X, layers, obsm (vstack), obs (concatenated, renamed)."""
    import anndata as ad
    ads = [ad.read_h5ad(p) for p in paths]
    names = [sorted(k for k in a.layers.keys() if k is not None) for a in ads]
    if any(n != names[0] for n in names):
        raise SystemExit(f"combine: the layers of {paths[0].name} differ between the inputs ({names})")
    obsm = [sorted(a.obsm.keys()) for a in ads]
    if any(o != obsm[0] for o in obsm):
        raise SystemExit(f"combine: the obsm of {paths[0].name} differ between the inputs ({obsm})")
    X = sp.vstack([sp.csr_matrix(a.X) for a in ads], format="csr")
    layers = {k: sp.vstack([sp.csr_matrix(a.layers[k]) for a in ads], format="csr") for k in names[0]}
    om = {}
    for k in obsm[0]:
        w = {np.asarray(a.obsm[k]).shape[1:] for a in ads}
        if len(w) != 1:
            raise SystemExit(f"combine: obsm {k} of {paths[0].name} has different widths in the inputs")
        om[k] = np.vstack([np.asarray(a.obsm[k]) for a in ads])
    obs = []
    for a, lab in zip(ads, labels):
        o = a.obs.copy()
        o.index = _rename(a.obs_names.astype(str), lab)
        obs.append(o)
    cols = list(obs[0].columns)
    for o in obs[1:]:
        cols += [c for c in o.columns if c not in cols]
    part = sorted({c for o in obs for c in cols if c not in o.columns})
    if part:
        print(f"combine: warning: obs column(s) {', '.join(part)} of {paths[0].name} are not in every input (missing "
              f"values there)", file=sys.stderr, flush=True)
    obs = pd.concat([o.reindex(columns=cols) for o in obs])
    return ads, X, layers, om, obs


def combine_bins(paths: list[Path], labels: list[str], dest: Path, params: dict, combined: dict, peak_differs: bool,
                 log=None) -> dict:
    import anndata as ad
    log = _say(log)
    ads, X, layers, om, obs = _stack_h5ad(paths, labels)
    var = ads[0].var.copy()
    if peak_differs and "peak_bp" in var:
        var["peak_bp"] = np.zeros(len(var), dtype=var["peak_bp"].dtype)
        log("combine: warning: the inputs' bins have different peak_bp (extracted with different --peaks): written as 0 "
            "(no peak covariate in the caller)")
    out = ad.AnnData(X=X, obs=_plain_frame(obs), var=_plain_frame(var), layers=layers, obsm=om)
    out.uns["params"] = _uns_params(params)
    out.uns["combined"] = _uns_params(combined)
    if "obsm_layout" in ads[0].uns:
        out.uns["obsm_layout"] = ads[0].uns["obsm_layout"]
    out.uns["format_version"] = FORMAT_VERSION
    del ads
    write_via_tmp(dest, lambda p: out.write_h5ad(p, compression="gzip"))
    return {"n_bins": int(out.n_vars), "total_counts": int(X.sum()), "layers": list(layers.keys()),
            "cells": list(out.obs_names)}


def combine_alleles(paths: list[Path], labels: list[str], dest: Path, params: dict, combined: dict) -> dict:
    import anndata as ad
    ads, X, layers, _, obs = _stack_h5ad(paths, labels)
    var = ads[0].var.copy()
    for k in SNP_SUMMED:
        if all(k in a.var for a in ads):
            var[k] = np.sum([a.var[k].to_numpy(dtype=np.int64) for a in ads], axis=0).astype(np.int64)
    out = ad.AnnData(X=X, obs=pd.DataFrame(index=pd.Index(obs.index, dtype=object)), var=_plain_frame(var),
                     layers=layers)
    out.uns["params"] = _uns_params(params)
    out.uns["combined"] = _uns_params(combined)
    out.uns["format_version"] = FORMAT_VERSION
    del ads
    write_via_tmp(dest, lambda p: out.write_h5ad(p, compression="gzip"))
    return {"n_snps": int(out.n_vars), "n_phased": int((var["hap_of_alt"] > 0).sum()), "total_dp": int(X.sum()),
            "total_ad": int(layers["AD"].sum()) if "AD" in layers else None}


# ----------------------------------------------------------------------------------------------- DNA
def _publish(stage: Path, out: Path, bins_name: str, log) -> None:
    """Move the staged outputs into `out` (OUTPUTS order, the bins file first) and remove the outputs of an earlier
    unfinished combine in `out` that this one did not write (another bins file, fragments, allele / cDNA layers)."""
    for old in sorted(out.glob("bins_*.h5ad")):
        if old.name != bins_name:
            old.unlink()
            log(f"combine: removed {old.name} of {out}: an earlier bins file (now {bins_name})")
    for name in OUTPUTS:
        if not (stage / name).exists() and (out / name).exists():
            (out / name).unlink()
            log(f"combine: removed {name} of {out}: an output of an earlier combine that this one does not write")
    if (stage / "fragments.tsv.gz").exists():   # never new data next to an old index
        Path(out / "fragments.tsv.gz.tbi").unlink(missing_ok=True)
    for name in (bins_name,) + OUTPUTS:
        if (stage / name).exists():
            (stage / name).replace(out / name)


def combine_extractions(out, inputs: list, labels: list[str] | None = None, normal: list[str] | None = None,
                        jobs: int = 4, cdna: bool = True, log=None) -> dict:
    """Combine the extraction directories `inputs` (one per library) into `out` (see the module docstring). `labels`:
    one per input (default L1, L2, ...); `normal`: labels whose cells are `flat` in cell_meta.tsv; `jobs`: chromosomes
    of the fragment tables merged in parallel; `cdna`: combine the cDNA layers when every input has one. Everything is
    written to `<out>/.tmp.combine/` and moved into place at the end. Returns the summary (also written to
    `<out>/summary.json`, last)."""
    t0 = time.time()
    log = _say(log)
    dirs = [Path(d) for d in inputs]
    if len(dirs) < 2:
        raise SystemExit("combine: give two or more extraction directories")
    labels = check_labels(labels, len(dirs))
    normal = list(normal or [])
    bad = [x for x in normal if x not in labels]
    if bad:
        raise SystemExit(f"combine: --normal {','.join(bad)} is not a label of the inputs ({','.join(labels)})")
    out = Path(out)
    if any(out.resolve() == d.resolve() for d in dirs if d.exists()):
        raise SystemExit(f"combine: --out {out} is one of the inputs")
    if (out / "summary.json").exists() or (out / "partials").exists():
        raise SystemExit(f"combine: {out} already holds an extraction (summary.json or partials/); give a new directory "
                         f"or delete it first")
    for d in dirs:
        if not d.is_dir():
            raise SystemExit(f"combine: input {d} is not a directory")
    chk = check_inputs(dirs, labels)
    n_cells = [len(c) for c in chk["cells"]]
    # cDNA layers: checked here, before anything is written
    has_c = [all((d / f).exists() for f in CDNA_FILES) for d in dirs]
    do_cdna = cdna and all(has_c)
    if do_cdna:
        if not chk["alleles"]:
            raise SystemExit("combine: the inputs have cDNA layers but no alleles_dna.h5ad: the cDNA layer must match the "
                             "DNA's SNP table")
        dna_cells = pd.Index(np.concatenate([_rename(c, lab).to_numpy() for c, lab in zip(chk["cells"], labels)]),
                             dtype=object)
        check_cdna_layers(dirs, labels, _h5_var_obs(dirs[0] / "alleles_dna.h5ad")[0], dna_cells, who="combine")
    elif cdna and any(has_c):
        log("combine: warning: a cDNA layer is in " + ", ".join(lab for lab, h in zip(labels, has_c) if h) + " only: not"
            " combined (combine the layers of every library with `lasco combine-cdna`)")
    log(f"combine: {len(dirs)} inputs, " + ", ".join(f"{lab} {n} cells" for lab, n in zip(labels, n_cells))
        + f" -> {out}")
    created = not out.exists()
    out.mkdir(parents=True, exist_ok=True)
    stage = out / STAGE
    shutil.rmtree(stage, ignore_errors=True)
    stage.mkdir()
    params = _common_params(chk["params"])
    params["format_version"] = FORMAT_VERSION
    combined = {"labels": labels, "inputs": [str(d) for d in dirs], "n_cells": n_cells,
                "normal": ",".join(normal) if normal else "none"}
    missing = []   # chromosomes the inputs were merged without (--allow-missing); equal bins, so the same in every input
    for s in chk["summaries"]:
        missing += [c for c in (s.get("missing") or []) if c not in missing]
    summary = {"format_version": FORMAT_VERSION, "chroms": chk["summaries"][0].get("chroms"), "missing": missing,
               "n_cells": int(sum(n_cells)), "params": params,
               "libraries": [{"label": lab, "dir": str(d), "n_cells": n, "normal": lab in normal, "summary": s}
                             for lab, d, n, s in zip(labels, dirs, n_cells, chk["summaries"])]}
    bins_name = chk["bins"][0].name
    fut = ex = None
    ok = False
    try:
        # --- fragment tables (the long part): worker processes, started before the h5ad files are read here ---
        if chk["fragments"]:
            from concurrent.futures import ThreadPoolExecutor
            ex = ThreadPoolExecutor(max_workers=1)
            fut = ex.submit(combine_fragments, [d / "fragments.tsv.gz" for d in dirs], labels,
                            stage / "fragments.tsv.gz", jobs, log)
        b = combine_bins(chk["bins"], labels, stage / bins_name, params, combined, chk["peak_differs"], log)
        cells = b.pop("cells")
        summary["bins"] = b
        if chk["peak_differs"]:
            summary["peak_bp"] = "set to 0: the inputs were extracted with different --peaks"
        # cells_qc.tsv in the cell order of the bins file, with the library column
        qcs = []
        for d, lab in zip(dirs, labels):
            q = pd.read_csv(d / "cells_qc.tsv", sep="\t", index_col=0)
            q.index = _rename(q.index.astype(str), lab)
            q["library"] = lab
            qcs.append(q)
        qc = pd.concat(qcs).reindex(pd.Index(cells, dtype=object))
        qc.index.name = "cell"
        qc.to_csv(stage / "cells_qc.tsv", sep="\t")
        for k in ("n_pass", "n_clean"):
            if k in qc:
                summary[f"median_{k}"] = float(np.median(qc[k]))
        cm = pd.DataFrame({"cell": qc.index, "library": qc["library"].to_numpy()})
        if normal:
            cm["flat"] = np.where(cm["library"].isin(normal), "TRUE", "FALSE")
            summary["n_flat"] = int((cm["flat"] == "TRUE").sum())
        cm.to_csv(stage / "cell_meta.tsv", sep="\t", index=False)
        if chk["alleles"]:
            summary["alleles_dna"] = combine_alleles([d / "alleles_dna.h5ad" for d in dirs], labels,
                                                     stage / "alleles_dna.h5ad", params, combined)
        if fut is not None:
            summary["fragments"] = fut.result()
            summary["fragments"]["path"] = str(out / "fragments.tsv.gz")
        # --- cDNA layers (checked above) ---
        if do_cdna:
            summary["cdna"] = combine_cdna(stage, dirs, labels, log=log, dna_cells=cells,
                                           dna_var=_h5_var_obs(stage / "alleles_dna.h5ad")[0])
        ok = True
    finally:
        if ex is not None:   # the fragment merge writes into the staging directory: wait for it before removing it
            ex.shutdown(wait=True)
        if not ok:
            shutil.rmtree(stage, ignore_errors=True)
            if created:
                try:
                    out.rmdir()   # only when empty
                except OSError:
                    pass
    _publish(stage, out, bins_name, log)
    shutil.rmtree(stage, ignore_errors=True)
    summary["combine_seconds"] = round(time.time() - t0, 1)
    write_via_tmp(out / "summary.json", lambda p: write_json(p, summary))
    log(f"combine: {summary['n_cells']} cells, {summary['combine_seconds']} s -> {out}")
    return summary


# ----------------------------------------------------------------------------------------------- cDNA
def _plain(v):
    """A uns value as a plain Python value (numpy scalars and arrays of h5ad uns), for comparisons."""
    if isinstance(v, np.ndarray):
        return [_plain(x) for x in v.tolist()]
    if isinstance(v, np.generic):
        return v.item()
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    return v


def check_cdna_layers(cdirs: list[Path], labels: list[str], dna_var: pd.DataFrame, dna_cells, out: Path | None = None,
                      who: str = "combine-cdna") -> list[dict]:
    """Check per-library cDNA layers (`merge-cdna` outputs in `cdirs`, one per label) against the combined DNA (its SNP
    table `dna_var`, its cell ids `dna_cells`) without loading their matrices (SystemExit on the first problem): the
    three files present, no directory twice or equal to `out`, the SNP table that of the DNA, each library's cDNA cells
    its DNA cells, the vote table's columns, and equal CDNA_SAME params. Returns the layers' uns params."""
    import anndata as ad
    from .cdna import VOTE_COLUMNS
    cdirs = [Path(d) for d in cdirs]
    if len({d.resolve() for d in cdirs}) != len(cdirs):
        raise SystemExit(f"{who}: the same cDNA layer directory is given twice")
    if out is not None and any(d.resolve() == Path(out).resolve() for d in cdirs):
        raise SystemExit(f"{who}: a cDNA layer directory is the combined directory {out}: give the libraries' own layers")
    for d in cdirs:
        miss = [f for f in CDNA_FILES if not (d / f).exists()]
        if miss:
            raise SystemExit(f"{who}: {d} lacks {', '.join(miss)} (run `lasco merge-cdna --out {d}` first)")
    dna_cells = pd.Index(dna_cells, dtype=object)
    pars, allc = [], []
    for d, lab in zip(cdirs, labels):
        c = ad.read_h5ad(d / "alleles_cdna.h5ad", backed="r")
        try:
            v = c.var.copy()
            cells = _rename(c.obs_names.astype(str), lab)
            p = {k: _plain(x) for k, x in dict(c.uns.get("params", {})).items()}
        finally:
            c.file.close()
        if len(v) != len(dna_var) or not np.array_equal(v.index.astype(str), dna_var.index.astype(str)) or \
                not all(k in v and _var_equal(v[k], dna_var[k]) for k in SNP_KEY):
            raise SystemExit(f"{who}: the SNP table of {d / 'alleles_cdna.h5ad'} ({len(v)} SNPs) is not that of "
                             f"the combined DNA layer ({len(dna_var)} SNPs): build every library's cDNA layer with the "
                             f"--snps / --phased / --vcf-sample of the DNA extraction and merge it in the DNA's "
                             f"chromosome order")
        mine = dna_cells[dna_cells.str.endswith(f"-{lab}")]
        if set(cells) != set(mine):
            raise SystemExit(f"{who}: the cDNA layer {d} holds {len(cells)} cells, the DNA of library {lab} "
                             f"{len(mine)} ({len(set(cells) - set(mine))} not in the DNA): run alleles-cdna with the "
                             f"--barcodes of the DNA extraction")
        try:
            cols = list(pd.read_csv(d / "cdna_votes.tsv.gz", sep="\t", nrows=0).columns)
        except pd.errors.EmptyDataError:
            cols = []
        if cols != VOTE_COLUMNS:
            raise SystemExit(f"{who}: {d / 'cdna_votes.tsv.gz'} has the columns {cols}, not {VOTE_COLUMNS}")
        pars.append(p)
        allc.append(cells)
    bss = [p.get("binsize") for p in pars]
    if any(b is None for b in bss):
        raise SystemExit(f"{who}: a cDNA layer records no vote bin size ({bss}): merge it with this version of lasco")
    for k in CDNA_SAME:
        vals = [p.get(k) for p in pars]
        if any(not _same(x, vals[0]) for x in vals):
            what = "vote bin sizes" if k == "binsize" else k
            raise SystemExit(f"{who}: the cDNA layers have different {what} ("
                             + ", ".join(f"{lab}: {x}" for lab, x in zip(labels, vals))
                             + "): run alleles-cdna with the same options for every library")
    n_all = sum(len(c) for c in allc)
    if n_all != len(dna_cells) or set().union(*map(set, allc)) != set(dna_cells):
        raise SystemExit(f"{who}: the cDNA layers hold {n_all} cells, the combined DNA {len(dna_cells)}: give "
                         f"one cDNA layer per library of the combined directory")
    return pars


def combine_cdna(out, cdna_dirs: list, labels: list[str] | None = None, log=None, dna_cells=None, dna_var=None) -> dict:
    """Combine per-library cDNA allele layers (`merge-cdna` outputs: alleles_cdna.h5ad, cdna_votes.tsv.gz,
    summary_cdna.json) into `<out>`, a directory written by `combine_extractions`: cell ids get the labels of the
    combined DNA (default: the labels in `<out>/summary.json`, in the order of `cdna_dirs`), the rows follow the cell
    order of the combined DNA, and the layers must pass `check_cdna_layers` (SNP table of the combined
    alleles_dna.h5ad, each library's cDNA cells those of its DNA, equal vote bin size, --min-mapq, --min-bq and
    --phased). The layers are assigned to the libraries by their order; when two libraries have the same barcodes the
    order cannot be checked (a warning). `n_other` / `n_lowbq` are summed. Writes the vote table, the h5ad and
    summary_cdna.json in that order (as merge-cdna). Returns the summary."""
    import anndata as ad
    from .cdna import VOTE_COLUMNS
    t0 = time.time()
    log = _say(log)
    out = Path(out)
    cdirs = [Path(d) for d in cdna_dirs]
    if dna_cells is None:
        if not (out / "summary.json").exists():
            raise SystemExit(f"combine-cdna: {out} has no summary.json: run `lasco combine` first")
        s = _load_json(out / "summary.json")
        libs = s.get("libraries")
        if not libs:
            raise SystemExit(f"combine-cdna: {out} is not a directory written by `lasco combine`")
        if labels is None:
            labels = [x["label"] for x in libs]
        if len(labels) != len(cdirs):
            raise SystemExit(f"combine-cdna: {len(cdirs)} cDNA directories for the {len(labels)} libraries "
                             f"({','.join(labels)}) of {out}: give one per library, in that order")
        labels = check_labels(labels, len(cdirs))
        unknown = [x for x in labels if x not in {lib["label"] for lib in libs}]
        if unknown:
            raise SystemExit(f"combine-cdna: label(s) {','.join(unknown)} are not libraries of {out}")
        if not (out / "alleles_dna.h5ad").exists():
            raise SystemExit(f"combine-cdna: {out} has no alleles_dna.h5ad (the cDNA layer must match the DNA's SNP "
                             f"table)")
        dna_var, dna_cells = _h5_var_obs(out / "alleles_dna.h5ad")
        check_cdna_layers(cdirs, labels, dna_var, dna_cells, out=out)
        bc = {lab: frozenset(x[: -len(lab) - 1] for x in dna_cells if x.endswith(f"-{lab}")) for lab in labels}
        same = [f"{a} and {b}" for i, a in enumerate(labels) for b in labels[i + 1:] if bc[a] == bc[b]]
        if same:
            log("combine-cdna: warning: libraries " + "; ".join(same) + " have the same barcodes, so the cDNA layers "
                "are assigned to them by their order only: give them in the order of the labels ("
                + ",".join(labels) + ")")
    if dna_var is None:
        raise SystemExit("combine: the inputs have cDNA layers but no alleles_dna.h5ad: the cDNA layer must match the "
                         "DNA's SNP table")
    dna_cells = pd.Index(dna_cells, dtype=object)
    mats, var0, pars, vts, per = [], None, [], [], []
    for d, lab in zip(cdirs, labels):
        c = ad.read_h5ad(d / "alleles_cdna.h5ad")
        cells = _rename(c.obs_names.astype(str), lab)
        pars.append(dict(c.uns.get("params", {})))
        mats.append((cells, sp.csr_matrix(c.X), sp.csr_matrix(c.layers["AD"])))
        if var0 is None:
            var0 = c.var.copy()
        else:
            for k in SNP_SUMMED:
                if k in var0 and k in c.var:
                    var0[k] = var0[k].to_numpy(dtype=np.int64) + c.var[k].to_numpy(dtype=np.int64)
        try:
            vo = pd.read_csv(d / "cdna_votes.tsv.gz", sep="\t", dtype={"cell": str, "chrom": str})
        except pd.errors.EmptyDataError:
            vo = pd.DataFrame(columns=VOTE_COLUMNS)
        vo["cell"] = vo["cell"].astype(str) + f"-{lab}"
        vts.append(vo)
        sc = _load_json(d / "summary_cdna.json")
        per.append({"label": lab, "dir": str(d), "n_cells": int(c.n_obs), "summary": sc})
    allc = pd.Index(np.concatenate([m[0].to_numpy() for m in mats]), dtype=object)
    o = allc.get_indexer(dna_cells)
    X = sp.vstack([m[1] for m in mats], format="csr")[o]
    AD = sp.vstack([m[2] for m in mats], format="csr")[o]
    var = _plain_frame(var0)
    for k in ("chrom", "ref", "alt"):
        if k in var:
            var[k] = var[k].astype(str).astype(object)
    common = _common_params(pars)
    common["binsize"] = pars[0]["binsize"]
    common["format_version"] = FORMAT_VERSION
    combined = {"labels": list(labels), "inputs": [str(d) for d in cdirs]}
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=pd.Index(dna_cells.to_numpy(), dtype=object)), var=var,
                   layers={"AD": AD})
    a.uns["params"] = _uns_params(common)
    a.uns["combined"] = _uns_params(combined)
    a.uns["format_version"] = FORMAT_VERSION
    votes = pd.concat(vts, ignore_index=True)
    summary = {"format_version": FORMAT_VERSION, "n_cells": int(a.n_obs), "binsize": int(common["binsize"]),
               "alleles_cdna": {"n_snps": int(a.n_vars), "n_phased": int((var["hap_of_alt"] > 0).sum()),
                                "total_dp": int(X.sum()), "total_ad": int(AD.sum())},
               "votes": {"n_rows": int(len(votes)), "n_umi_votes": int(votes.nA.sum() + votes.nB.sum()),
                         "n_cells_with_votes": int(votes.cell.nunique())},
               "params": common, "libraries": per}
    for f in CDNA_FILES:
        (out / f).unlink(missing_ok=True)
    write_via_tmp(out / "cdna_votes.tsv.gz",
                  lambda p: votes.to_csv(p, sep="\t", index=False, compression={"method": "gzip", "mtime": 0}))
    write_via_tmp(out / "alleles_cdna.h5ad", lambda p: a.write_h5ad(p, compression="gzip"))
    summary["combine_seconds"] = round(time.time() - t0, 1)
    write_via_tmp(out / "summary_cdna.json", lambda p: write_json(p, summary))
    log(f"combine-cdna: {len(cdirs)} layers, {a.n_obs} cells, {a.n_vars} SNPs, {summary['votes']['n_umi_votes']} UMI "
        f"votes -> {out}")
    return {k: v for k, v in summary.items() if k not in ("params", "libraries")}

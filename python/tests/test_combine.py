"""lasco combine / combine-cdna: extraction directories of several libraries joined into one (synthetic sample of
conftest.extracted, used as two libraries)."""
from __future__ import annotations

import gzip
import json
import shutil
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pysam
import pytest

from conftest import CELL_A, CELL_B, sample_args, write_vcf
from lasco.cli import main

FR = "fragments.tsv.gz"


def frags(d):
    f = pd.read_csv(d / FR, sep="\t")
    f.columns = [c.lstrip("#") for c in f.columns]
    return f


@pytest.fixture(scope="module")
def two_libs(extracted, tmp_path_factory):
    """Two copies of the synthetic extraction (the same barcodes in both, as two libraries of one barcode space)."""
    d = tmp_path_factory.mktemp("libs")
    a, b = d / "libA", d / "libB"
    shutil.copytree(extracted, a); shutil.copytree(extracted, b)
    return a, b


@pytest.fixture(scope="module")
def combined(two_libs, tmp_path_factory):
    out = tmp_path_factory.mktemp("comb") / "joint"
    a, b = two_libs
    assert main(["combine", str(a), str(b), "--out", str(out), "--labels", "R1,N", "--normal", "N", "--jobs", "2"]) == 0
    return out


def test_cell_ids_unique_and_counts_preserved(extracted, combined):
    o = ad.read_h5ad(extracted / "bins_100kb.h5ad")
    c = ad.read_h5ad(combined / "bins_100kb.h5ad")
    cells = list(o.obs_names)
    assert list(c.obs_names) == [f"{x}-R1" for x in cells] + [f"{x}-N" for x in cells]
    assert c.obs_names.is_unique and all(isinstance(x, str) for x in c.obs_names)
    # bins are the same bins (not summed): var identical, cells stacked
    pd.testing.assert_frame_equal(c.var, o.var, check_dtype=False)
    for lab in ("R1", "N"):
        rows = [list(c.obs_names).index(f"{x}-{lab}") for x in cells]
        assert (c.X[rows] != o.X).nnz == 0
        for k in o.layers.keys():
            if k is not None:
                assert (c.layers[k][rows] != o.layers[k]).nnz == 0
        for k in o.obsm.keys():
            assert np.array_equal(np.asarray(c.obsm[k])[rows], np.asarray(o.obsm[k]))
        assert list(c.obs["n_pass"].iloc[rows]) == list(o.obs["n_pass"])
    assert int(c.X.sum()) == 2 * int(o.X.sum())
    assert c.uns["format_version"] == o.uns["format_version"] and int(c.uns["params"]["binsize"]) == 100_000


def test_cells_qc_cell_meta_summary(extracted, combined):
    q0 = pd.read_csv(extracted / "cells_qc.tsv", sep="\t", index_col=0)
    q = pd.read_csv(combined / "cells_qc.tsv", sep="\t", index_col=0)
    assert q.index.name == "cell" and list(q.columns) == list(q0.columns) + ["library"]
    assert list(q.index) == list(ad.read_h5ad(combined / "bins_100kb.h5ad", backed="r").obs_names)
    assert q.loc[f"{CELL_A}-N", "library"] == "N" and q.loc[f"{CELL_B}-R1", "library"] == "R1"
    got = q.loc[[f"{x}-N" for x in q0.index], q0.columns]
    got.index = q0.index
    pd.testing.assert_frame_equal(got, q0)
    m = pd.read_csv(combined / "cell_meta.tsv", sep="\t")
    assert list(m.columns) == ["cell", "library", "flat"]
    assert m.set_index("cell")["flat"].to_dict() == {f"{CELL_A}-R1": False, f"{CELL_B}-R1": False,
                                                     f"{CELL_A}-N": True, f"{CELL_B}-N": True}
    s = json.loads((combined / "summary.json").read_text())
    assert s["format_version"] == 1 and s["n_cells"] == 4 and s["n_flat"] == 2
    assert [x["label"] for x in s["libraries"]] == ["R1", "N"] and [x["normal"] for x in s["libraries"]] == [False, True]
    assert all(x["summary"]["n_cells"] == 2 for x in s["libraries"])
    assert s["fragments"]["n_fragments"] == 2 * len(frags(extracted))


def test_alleles_stacked_and_snp_counters_summed(extracted, combined):
    o = ad.read_h5ad(extracted / "alleles_dna.h5ad")
    c = ad.read_h5ad(combined / "alleles_dna.h5ad")
    cells = list(o.obs_names)
    assert list(c.obs_names) == [f"{x}-R1" for x in cells] + [f"{x}-N" for x in cells]
    cols = ["chrom", "pos", "ref", "alt", "hap_of_alt", "ps"]
    pd.testing.assert_frame_equal(c.var[cols], o.var[cols], check_dtype=False)
    assert list(c.var_names) == list(o.var_names)
    for k in ("n_other", "n_lowbq"):   # per-SNP counters of the libraries: summed
        assert list(c.var[k]) == [2 * x for x in o.var[k]]
    assert o.var["n_other"].sum() > 0
    for half in (slice(0, 2), slice(2, 4)):
        assert (c.X[half] != o.X).nnz == 0 and (c.layers["AD"][half] != o.layers["AD"]).nnz == 0


def test_fragments_votes_preserved(extracted, combined):
    f0 = frags(extracted)
    f = frags(combined)
    assert len(f) == 2 * len(f0)
    for lab in ("R1", "N"):
        g = f[f.cell.str.endswith(f"-{lab}")].copy()
        g["cell"] = g["cell"].str[: -len(lab) - 1]
        key = ["chrom", "start", "end", "cell", "read_id"]
        a = g.sort_values(key).reset_index(drop=True)
        b = f0.sort_values(key).reset_index(drop=True)
        pd.testing.assert_frame_equal(a, b)   # every record, its haplotype vote, nsnp and phase set
        assert g.groupby("cell").size().to_dict() == f0.groupby("cell").size().to_dict()
        assert g.groupby(["cell", "hap"]).size().to_dict() == f0.groupby(["cell", "hap"]).size().to_dict()
    for ch, g in f.groupby("chrom", sort=False):   # sorted by start within each chromosome (tabix)
        assert g["start"].is_monotonic_increasing
    with pysam.TabixFile(str(combined / FR)) as t:
        rows = [r.split("\t") for r in t.fetch("chr2")]
    assert len(rows) == 2 * (f0.chrom == "chr2").sum()
    r1 = [r for r in rows if r[1] == "900"]
    assert sorted(r[3] for r in r1) == [f"{CELL_A}-N", f"{CELL_A}-R1"]


def test_default_labels_and_no_normal(two_libs, tmp_path):
    a, b = two_libs
    assert main(["combine", str(a), str(b), "--out", str(tmp_path / "j"), "--jobs", "1"]) == 0
    c = ad.read_h5ad(tmp_path / "j" / "bins_100kb.h5ad", backed="r")
    assert set(c.obs_names) == {f"{x}-{lab}" for x in (CELL_A, CELL_B) for lab in ("L1", "L2")}
    m = pd.read_csv(tmp_path / "j" / "cell_meta.tsv", sep="\t")
    assert list(m.columns) == ["cell", "library"]


@pytest.mark.parametrize("extra, msg", [
    (["--labels", "A,1"], "label '1'"),
    (["--labels", "A,A"], "unique"),
    (["--labels", "A"], "one label per input"),
    (["--labels", "A,B-2"], "letters, digits"),
    (["--labels", "A,B", "--normal", "C"], "not a label"),
])
def test_refuses_bad_labels(two_libs, tmp_path, capsys, extra, msg):
    a, b = two_libs
    with pytest.raises(SystemExit) as e:
        main(["combine", str(a), str(b), "--out", str(tmp_path / "j")] + extra)
    assert msg in str(e.value)
    assert not (tmp_path / "j").exists()


def test_refuses_bad_out_and_inputs(two_libs, extracted, tmp_path):
    a, b = two_libs
    for args, msg in ((["combine", str(a), str(b), "--out", str(a)], "one of the inputs"),
                      (["combine", str(a), "--out", str(tmp_path / "x")], "two or more"),
                      (["combine", str(a), str(a), "--out", str(tmp_path / "x")], "twice"),
                      (["combine", str(a), str(b), "--out", str(extracted)], "already holds an extraction")):
        with pytest.raises(SystemExit) as e:
            main(args)
        assert msg in str(e.value), msg
    # an unfinished input (no summary.json)
    c = tmp_path / "c"
    shutil.copytree(b, c); (c / "summary.json").unlink()
    with pytest.raises(SystemExit, match="no summary.json"):
        main(["combine", str(a), str(c), "--out", str(tmp_path / "y")])


def test_refuses_different_options_and_layers(two_libs, tmp_path):
    a, b = two_libs
    c = tmp_path / "c"
    shutil.copytree(b, c)
    s = json.loads((c / "summary.json").read_text()); s["params"]["min_mapq"] = 20
    (c / "summary.json").write_text(json.dumps(s))
    with pytest.raises(SystemExit, match="different min_mapq"):
        main(["combine", str(a), str(c), "--out", str(tmp_path / "y")])
    d = tmp_path / "d"
    shutil.copytree(b, d); (d / "alleles_dna.h5ad").unlink()
    with pytest.raises(SystemExit, match="alleles_dna.h5ad is in"):
        main(["combine", str(a), str(d), "--out", str(tmp_path / "z")])


def test_refuses_other_binsize(genome, bam, vcf, two_libs, tmp_path):
    a, _ = two_libs
    o = tmp_path / "b50"
    assert main(["run", "--chroms", "chr1,chr2,chrM,chrX", "--jobs", "1"]
                + sample_args(genome, bam, vcf, o, binsize=50_000)) == 0
    with pytest.raises(SystemExit, match="different binsize"):
        main(["combine", str(a), str(o), "--out", str(tmp_path / "j")])
    s = json.loads((o / "summary.json").read_text()); s["params"]["binsize"] = 100_000   # same name, other bins
    (o / "summary.json").write_text(json.dumps(s))
    (o / "bins_50kb.h5ad").rename(o / "bins_100kb.h5ad")
    with pytest.raises(SystemExit, match="bins of"):
        main(["combine", str(a), str(o), "--out", str(tmp_path / "j")])


def test_refuses_other_snp_set(genome, bam, two_libs, tmp_path):
    """A library extracted with another phasing of the same sites (phase set and one phase changed) is refused."""
    a, _ = two_libs
    other = write_vcf(tmp_path / "other.vcf", [("chr2", 1001, "A", "G", "PASS", ["1|0:900"]),
                                               ("chr2", 1501, "C", "T", "PASS", ["1|0:900"]),
                                               ("chr2", 2001, "G", "A", "PASS", ["0/1:."]),
                                               ("chr2", 3001, "G", "A", "LowQual", ["0/1:."]),
                                               ("chr2", 4001, "GT", "A", "PASS", ["0/1:."])])
    o = tmp_path / "o"
    assert main(["run", "--chroms", "chr1,chr2,chrM,chrX", "--jobs", "1"] + sample_args(genome, bam, other, o)) == 0
    with pytest.raises(SystemExit, match="SNP table"):
        main(["combine", str(a), str(o), "--out", str(tmp_path / "j")])
    assert not (tmp_path / "j" / "summary.json").exists()


# ----------------------------------------------------------------------------------------------- cDNA
def _cdna_layer(request, genome, vcf, out):
    """A cDNA layer of the synthetic cDNA BAM (test_cdna) on chr2 with the DNA extraction's VCF, merged in `out`."""
    from test_cdna import cdna_args   # fixtures cdna_bam / barcode_map of test_cdna (imported below)
    assert main(cdna_args(genome, request.getfixturevalue("cdna_bam"), vcf, request.getfixturevalue("barcode_map"),
                          out, chrom="chr2")) == 0
    assert main(["merge-cdna", "--out", str(out)]) == 0


from test_cdna import barcode_map, cdna_bam, cdna_vcf  # noqa: E402,F401  (fixtures used through request.getfixturevalue)


@pytest.fixture(scope="module")
def cdna_libs(request, extracted, genome, vcf, tmp_path_factory):
    d = tmp_path_factory.mktemp("cdna_libs")
    a, b = d / "a", d / "b"
    shutil.copytree(extracted, a)
    _cdna_layer(request, genome, vcf, a)
    shutil.copytree(a, b)
    return a, b


def test_cdna_layers_combined(cdna_libs, tmp_path):
    a, b = cdna_libs
    out = tmp_path / "j"
    assert main(["combine", str(a), str(b), "--out", str(out), "--labels", "R1,N", "--jobs", "1"]) == 0
    c = ad.read_h5ad(out / "alleles_cdna.h5ad")
    d = ad.read_h5ad(out / "alleles_dna.h5ad")
    o = ad.read_h5ad(a / "alleles_cdna.h5ad")
    assert list(c.obs_names) == list(d.obs_names)
    cols = ["chrom", "pos", "ref", "alt", "hap_of_alt", "ps"]
    pd.testing.assert_frame_equal(c.var[cols], d.var[cols], check_dtype=False)
    assert list(c.var["n_other"]) == [2 * x for x in o.var["n_other"]]
    for lab in ("R1", "N"):
        rows = [list(c.obs_names).index(f"{x}-{lab}") for x in o.obs_names]
        assert (c.X[rows] != o.X).nnz == 0 and (c.layers["AD"][rows] != o.layers["AD"]).nnz == 0
    assert int(c.uns["params"]["binsize"]) == 100_000 and int(c.X.sum()) == 2 * int(o.X.sum()) > 0
    v0 = pd.read_csv(a / "cdna_votes.tsv.gz", sep="\t")
    v = pd.read_csv(out / "cdna_votes.tsv.gz", sep="\t")
    assert list(v.columns) == list(v0.columns) and len(v) == 2 * len(v0) > 0
    for lab in ("R1", "N"):
        g = v[v.cell.str.endswith(f"-{lab}")].copy(); g["cell"] = g["cell"].str[: -len(lab) - 1]
        pd.testing.assert_frame_equal(g.reset_index(drop=True), v0)
    s = json.loads((out / "summary_cdna.json").read_text())
    assert s["votes"]["n_umi_votes"] == 2 * int(v0.nA.sum() + v0.nB.sum())
    assert "cdna" in json.loads((out / "summary.json").read_text())
    # the same layers kept in other directories: combine-cdna afterwards gives the same files
    out2 = tmp_path / "j2"
    assert main(["combine", str(a), str(b), "--out", str(out2), "--labels", "R1,N", "--no-cdna", "--jobs", "1"]) == 0
    assert not (out2 / "alleles_cdna.h5ad").exists()
    assert main(["combine-cdna", str(a), str(b), "--out", str(out2)]) == 0
    c2 = ad.read_h5ad(out2 / "alleles_cdna.h5ad")
    assert list(c2.obs_names) == list(c.obs_names) and (c2.X != c.X).nnz == 0
    assert (out2 / "cdna_votes.tsv.gz").read_bytes() == (out / "cdna_votes.tsv.gz").read_bytes()


def test_cdna_refuses_other_snp_table(cdna_libs, request, genome, tmp_path):
    a, b = cdna_libs
    out = tmp_path / "j"
    assert main(["combine", str(a), str(b), "--out", str(out), "--no-cdna", "--jobs", "1"]) == 0
    x = tmp_path / "x"
    _cdna_layer(request, genome, request.getfixturevalue("cdna_vcf"), x)   # another VCF than the DNA's
    with pytest.raises(SystemExit, match="SNP table"):
        main(["combine-cdna", str(a), str(x), "--out", str(out)])
    with pytest.raises(SystemExit, match="one per library"):
        main(["combine-cdna", str(a), "--out", str(out)])
    assert not (out / "alleles_cdna.h5ad").exists()


# ----------------------------------------------------------------------------------------------- review follow-up
def test_refuses_label_na(two_libs, tmp_path):
    a, b = two_libs
    with pytest.raises(SystemExit, match="label 'NA'"):
        main(["combine", str(a), str(b), "--out", str(tmp_path / "j"), "--labels", "A,NA"])
    assert not (tmp_path / "j").exists()


def _drop_contig(d, contig):
    """Rewrite d/fragments.tsv.gz (+ .tbi) without the records of `contig`."""
    f = d / FR
    lines = [x for x in gzip.open(f, "rt") if not x.startswith(f"{contig}\t")]
    f.unlink(); Path(f"{f}.tbi").unlink()
    plain = d / "fragments.tsv"
    plain.write_text("".join(lines))
    pysam.tabix_index(str(plain), seq_col=0, start_col=1, end_col=2, zerobased=True, meta_char="#")


def test_contig_in_some_inputs_only(two_libs, extracted, tmp_path):
    """A chromosome missing from one input's fragment table: merged from the inputs that have it, still indexed."""
    a, b = two_libs
    c = tmp_path / "c"
    shutil.copytree(b, c)
    _drop_contig(c, "chr2")
    with pysam.TabixFile(str(c / FR)) as t:
        assert "chr2" not in t.contigs
    out = tmp_path / "j"
    assert main(["combine", str(a), str(c), "--out", str(out), "--labels", "A,B", "--jobs", "2"]) == 0
    f0, f = frags(extracted), frags(out)
    for ch, n in f0.chrom.value_counts().items():
        assert (f.chrom == ch).sum() == (n if ch == "chr2" else 2 * n), ch
    assert f.loc[f.chrom == "chr2", "cell"].str.endswith("-A").all()
    with pysam.TabixFile(str(out / FR)) as t:
        assert len(list(t.fetch("chr2"))) == (f0.chrom == "chr2").sum()
        assert len(list(t.fetch("chr1"))) == 2 * (f0.chrom == "chr1").sum()


def test_peak_bp_differs_written_as_zero(two_libs, tmp_path, capsys):
    a, b = two_libs
    c = tmp_path / "c"
    shutil.copytree(b, c)
    x = ad.read_h5ad(c / "bins_100kb.h5ad")
    assert "peak_bp" in x.var
    x.var["peak_bp"] = np.arange(x.n_vars, dtype=x.var["peak_bp"].dtype) + 1
    x.write_h5ad(c / "bins_100kb.h5ad", compression="gzip")
    out = tmp_path / "j"
    assert main(["combine", str(a), str(c), "--out", str(out), "--jobs", "1"]) == 0
    assert "different peak_bp" in capsys.readouterr().err
    v = ad.read_h5ad(out / "bins_100kb.h5ad", backed="r").var
    assert (v["peak_bp"] == 0).all()
    assert "different --peaks" in json.loads((out / "summary.json").read_text())["peak_bp"]


def test_missing_chromosomes_kept_in_summary(two_libs, tmp_path):
    a, b = two_libs
    libs = []
    for x in (a, b):
        y = tmp_path / x.name
        shutil.copytree(x, y)
        s = json.loads((y / "summary.json").read_text()); s["missing"] = ["chrY"]
        (y / "summary.json").write_text(json.dumps(s))
        libs.append(str(y))
    assert main(["combine", *libs, "--out", str(tmp_path / "j"), "--jobs", "1"]) == 0
    assert json.loads((tmp_path / "j" / "summary.json").read_text())["missing"] == ["chrY"]


def test_stale_outputs_replaced_and_failure_leaves_out_unchanged(two_libs, tmp_path):
    a, b = two_libs
    out = tmp_path / "j"
    out.mkdir()
    # outputs of an earlier unfinished combine (no summary.json): another bins file, a cDNA layer
    shutil.copy(a / "bins_100kb.h5ad", out / "bins_50kb.h5ad")
    (out / "summary_cdna.json").write_text("{}")
    (out / "notes.txt").write_text("mine")
    # a refusal while the outputs are written (an h5ad layer missing in one input, found when the bins are stacked,
    # after the fragment merge started): nothing in out changes and no staging directory is left
    c = tmp_path / "c"
    shutil.copytree(b, c)
    x = ad.read_h5ad(c / "bins_100kb.h5ad")
    k = sorted(k for k in x.layers.keys() if k is not None)[0]
    del x.layers[k]
    x.write_h5ad(c / "bins_100kb.h5ad", compression="gzip")
    before = sorted(p.name for p in out.iterdir())
    with pytest.raises(SystemExit, match="layers of bins_100kb.h5ad differ"):
        main(["combine", str(a), str(c), "--out", str(out), "--jobs", "2"])
    assert sorted(p.name for p in out.iterdir()) == before
    with pytest.raises(SystemExit, match="layers of bins_100kb.h5ad differ"):
        main(["combine", str(a), str(c), "--out", str(tmp_path / "new"), "--jobs", "1"])
    assert not (tmp_path / "new").exists()
    # a successful combine into the same directory removes what it does not write, keeps other files
    assert main(["combine", str(a), str(b), "--out", str(out), "--no-cdna", "--jobs", "1"]) == 0
    names = {p.name for p in out.iterdir()}
    assert "bins_50kb.h5ad" not in names and "summary_cdna.json" not in names and ".tmp.combine" not in names
    assert {"bins_100kb.h5ad", "cells_qc.tsv", "cell_meta.tsv", "alleles_dna.h5ad", FR, f"{FR}.tbi", "summary.json",
            "notes.txt"} <= names


def test_cdna_refused_in_combine_before_writing(cdna_libs, request, genome, tmp_path):
    """A cDNA layer with another SNP table inside an input directory: combine refuses before writing anything."""
    a, b = cdna_libs
    x = tmp_path / "x"
    _cdna_layer(request, genome, request.getfixturevalue("cdna_vcf"), x)
    c = tmp_path / "c"
    shutil.copytree(b, c)
    for f in ("alleles_cdna.h5ad", "cdna_votes.tsv.gz", "summary_cdna.json"):
        shutil.copy(x / f, c / f)
    out = tmp_path / "j"
    with pytest.raises(SystemExit, match="SNP table"):
        main(["combine", str(a), str(c), "--out", str(out), "--jobs", "1"])
    assert not out.exists()


def test_combine_cdna_refuses_other_options_and_repeats(cdna_libs, tmp_path, capsys):
    a, b = cdna_libs
    out = tmp_path / "j"
    assert main(["combine", str(a), str(b), "--out", str(out), "--no-cdna", "--jobs", "1"]) == 0
    c = tmp_path / "c"
    shutil.copytree(b, c)
    x = ad.read_h5ad(c / "alleles_cdna.h5ad")
    x.uns["params"]["min_bq"] = int(x.uns["params"]["min_bq"]) + 10
    x.write_h5ad(c / "alleles_cdna.h5ad", compression="gzip")
    with pytest.raises(SystemExit, match="different min_bq"):
        main(["combine-cdna", str(a), str(c), "--out", str(out)])
    with pytest.raises(SystemExit, match="twice"):
        main(["combine-cdna", str(a), str(a), "--out", str(out)])
    with pytest.raises(SystemExit, match="is the combined directory"):
        main(["combine-cdna", str(a), str(out), "--out", str(out)])
    assert not (out / "alleles_cdna.h5ad").exists()
    # the two libraries have the same barcodes: combined, with a warning that the order is not checked
    capsys.readouterr()
    assert main(["combine-cdna", str(a), str(b), "--out", str(out)]) == 0
    assert "same barcodes" in capsys.readouterr().err

"""Robustness of the extractor: format stamp, votes without the alleles layer, mask files, the BAM index, select-hets
samples and index, atomic VCF outputs, re-merge of fewer layers, clean errors and the contig-name helper (expected values
of the synthetic BAM in conftest.bam)."""
import gzip
import json
import os
import shutil
from pathlib import Path

import anndata as ad
import h5py
import pandas as pd
import pysam
import pytest

from conftest import write_vcf
from scphasedcn.cli import main


def _common(genome, bam, out, *extra):
    return ["--bam", str(bam), "--barcodes", str(genome / "whitelist.tsv"), "--out", str(out),
            "--chrom-sizes", str(genome / "chrom.sizes"), "--no-gc", "--no-masks", *extra]


def _same_npz(a, b):
    from scphasedcn.writers import load_csr_dict
    x, y = load_csr_dict(a), load_csr_dict(b)
    return sorted(x) == sorted(y) and all(x[k].shape == y[k].shape and (x[k] != y[k]).nnz == 0 for k in x)


def _gunzip(path):
    with gzip.open(path, "rb") as fh:
        return fh.read()


# --------------------------------------------------------------------------------------------- 1 format stamp, params
def test_format_version_and_sample_level_params(extracted):
    from scphasedcn.writers import FORMAT_VERSION
    s = json.load(open(extracted / "summary.json"))
    assert FORMAT_VERSION == 1 and s["format_version"] == FORMAT_VERSION
    for f in ("bins_100kb.h5ad", "alleles_dna.h5ad"):
        with h5py.File(extracted / f, "r") as h:
            assert int(h["uns/format_version"][()]) == FORMAT_VERSION
            assert int(h["uns/params/format_version"][()]) == FORMAT_VERSION
    p = s["params"]
    parts = [json.load(open(extracted / "partials" / c / "params.json")) for c in s["chroms"]]
    # per-chromosome keys of the partials are not presented as the sample's: dropped or summed over the chromosomes
    assert "chrom" not in p and "region" not in p and "command" not in p
    assert p["chroms"] == ["chr1", "chr2", "chrM", "chrX"]
    assert p["n_fragments"] == sum(q["n_fragments"] for q in parts) and p["n_fragments"] > parts[0]["n_fragments"]
    assert p["n_clean"] == sum(q["n_clean"] for q in parts)
    assert isinstance(p["seconds"], float) and p["seconds"] == pytest.approx(sum(q["seconds"] for q in parts), abs=0.06)
    assert p["dash"]["n_records"] == sum(q["dash"]["n_records"] for q in parts)
    assert p["binsize"] == 100_000 and p["layers"] == ["alleles", "depth", "fragments", "qc"] and p["phased"] is True
    a = ad.read_h5ad(extracted / "bins_100kb.h5ad")
    assert "chrom" not in a.uns["params"] and list(a.uns["params"]["chroms"]) == p["chroms"]
    assert list(a.uns["obsm_layout"]["mapq_hist"]) == ["mapq0", "mapq1_29", "mapq30_59", "mapq60"]


# --------------------------------------------------------------------------------------------- 2 votes without alleles
def test_fragments_get_haplotype_votes_without_the_alleles_layer(genome, bam, vcf, tmp_path):
    """--layers depth,fragments with --snps: the fragments table carries the same votes (hap, nsnp, ps) as with all
    layers; no allele layer is written."""
    snp = ["--snps", str(vcf), "--phased"]
    for x, lay in (("all", []), ("nofrag", ["--layers", "depth,fragments"])):
        assert main(["extract", "--chrom", "chr2"] + lay + snp + _common(genome, bam, tmp_path / x)) == 0
    pa, pn = (tmp_path / x / "partials" / "chr2" for x in ("all", "nofrag"))
    assert _gunzip(pa / "fragments.tsv.gz") == _gunzip(pn / "fragments.tsv.gz")
    f = pd.read_csv(pn / "fragments.tsv.gz", sep="\t", header=None)
    assert (f[10] > 0).sum() == 2
    assert not (pn / "alleles.npz").exists() and _same_npz(pa / "layers.npz", pn / "layers.npz")
    done = json.load(open(pn / "DONE"))
    assert sorted(done["layers"]) == ["depth", "fragments"]
    assert done["layers"]["fragments"]["inputs"]["phased"] is True and done["layers"]["fragments"]["inputs"]["snps"]
    assert main(["merge", "--out", str(tmp_path / "nofrag"), "--chroms", "chr2"]) == 0
    assert not (tmp_path / "nofrag" / "alleles_dna.h5ad").exists()
    # run: the VCF is checked up front for a fragments-only run too
    two = write_vcf(tmp_path / "two.vcf", [("chr2", 1001, "A", "G", "PASS", ["0|1:1000", "0|1:1000"])],
                    samples=("S1", "S2"))
    with pytest.raises(SystemExit, match="2 samples"):
        main(["run", "--chroms", "chr2", "--jobs", "1", "--layers", "fragments", "--snps", str(two)]
             + _common(genome, bam, tmp_path / "r"))
    assert not (tmp_path / "r" / "partials").exists()


# --------------------------------------------------------------------------------------------- 3 mask files
def test_bed_masks_with_spaces_or_other_contig_names(genome, tmp_path):
    from scphasedcn.bins import read_bed_intervals
    tab = read_bed_intervals(str(genome / "blacklist.bed"), "chr1")
    assert tab[0].tolist() == [900000] and tab[1].tolist() == [910000]
    variants = {"spaces.bed": "chr1 900000 910000 High Signal Region\n",
                "nochr.bed": "1\t900000\t910000\n",
                "nochr_spaces.bed.gz": "track name=x\n1  900000   910000\n"}
    for fn, txt in variants.items():
        p = tmp_path / fn
        if fn.endswith(".gz"):
            with gzip.open(p, "wt") as fh:
                fh.write(txt)
        else:
            p.write_text(txt)
        s, e = read_bed_intervals(str(p), "chr1")
        assert s.tolist() == [900000] and e.tolist() == [910000], fn
        assert len(read_bed_intervals(str(p), "chr2")[0]) == 0
    both = tmp_path / "both.bed"                                    # exact names win over the alias
    both.write_text("chr1\t100\t200\n1\t900000\t910000\n")
    assert read_bed_intervals(str(both), "chr1")[0].tolist() == [100]
    mt = tmp_path / "mt.bed"
    mt.write_text("MT\t10\t20\n")
    assert read_bed_intervals(str(mt), "chrM")[0].tolist() == [10]


def test_mask_without_intervals_warns_once(genome, bam, tmp_path, capsys):
    base = ["--bam", str(bam), "--barcodes", str(genome / "whitelist.tsv"), "--chrom-sizes", str(genome / "chrom.sizes"),
            "--no-gc", "--no-trf", "--centromeres", str(genome / "centromeres.tsv")]
    nochr = tmp_path / "bl_nochr.bed"
    nochr.write_text("1\t900000\t910000\tx\n")
    ref = tmp_path / "ref"
    assert main(["extract", "--chrom", "chr1", "--out", str(ref), "--blacklist", str(genome / "blacklist.bed")] + base) == 0
    o = tmp_path / "o"
    assert main(["extract", "--chrom", "chr1", "--out", str(o), "--blacklist", str(nochr)] + base) == 0
    pr, po = ref / "partials" / "chr1", o / "partials" / "chr1"   # the `1`-named blacklist masks like `chr1`
    assert _same_npz(pr / "layers.npz", po / "layers.npz")
    for f in ("bins.tsv", "qc.tsv"):
        assert (pr / f).read_bytes() == (po / f).read_bytes()
    # a mask file whose contigs are no reference of the BAM under either naming: one warning per file
    other = tmp_path / "other.bed"
    other.write_text("chrUn_x\t10\t20\nchrUn_x\t100\t200\n")
    capsys.readouterr()
    assert main(["run", "--chroms", "chr1,chr2", "--jobs", "1", "--out", str(tmp_path / "r"), "--blacklist", str(other),
                 "--peaks", str(other)] + base) == 0
    err = capsys.readouterr().err
    assert err.count("WARNING: --blacklist") == 1 and err.count("WARNING: --peaks") == 1
    assert "chrUn_x" in err and "no interval" in err
    # a legitimately empty chromosome (no peaks on chr2 in a chr-named file) is not warned about
    capsys.readouterr()
    assert main(["extract", "--chrom", "chrX", "--out", str(tmp_path / "x"), "--peaks", str(genome / "peaks.bed")]
                + base) == 0
    assert "WARNING" not in capsys.readouterr().err


# --------------------------------------------------------------------------------------------- 4 BAM index
def test_check_index_takes_the_index_htslib_takes(bam, tmp_path):
    """With a .csi and a .bai next to the BAM, htslib uses the .csi: check_index must judge that one (here an
    unusable .csi next to a good .bai: pysam cannot fetch)."""
    from scphasedcn.bam import check_index
    b = tmp_path / "o.bam"
    shutil.copy(bam, b)
    pysam.index(str(b))
    Path(f"{b}.csi").write_bytes(b"not an index")
    assert check_index(str(b))["bai"] == f"{b}.csi"
    with pytest.raises((ValueError, OSError)):
        with pysam.AlignmentFile(str(b), "rb") as f:
            list(f.fetch("chr1"))


def test_check_index_finds_a_csi_index(bam, genome, tmp_path):
    from scphasedcn.bam import check_index
    b = tmp_path / "c.bam"
    shutil.copy(bam, b)
    pysam.index("-c", str(b))
    assert (tmp_path / "c.bam.csi").exists() and not (tmp_path / "c.bam.bai").exists()
    info = check_index(str(b))
    assert info["exists"] and not info["stale"] and info["bai"].endswith(".csi")
    assert main(["index-check", "--bam", str(b)]) == 0
    assert main(["extract", "--chrom", "chr1"] + _common(genome, b, tmp_path / "o")) == 0


def test_extract_and_run_refuse_a_stale_or_missing_index(bam, genome, tmp_path, capsys):
    b = tmp_path / "s.bam"
    shutil.copy(bam, b)
    bai = Path(f"{b}.bai")
    shutil.copy(f"{bam}.bai", bai)
    t = os.path.getmtime(b)
    os.utime(bai, (t - 10, t - 10))                               # index older than its BAM
    for cmd in (["extract", "--chrom", "chr1"], ["run", "--chroms", "chr1,chr2", "--jobs", "1"]):
        with pytest.raises(SystemExit, match=r"older than the BAM.*--allow-stale-index"):
            main(cmd + _common(genome, b, tmp_path / "o"))
    assert not (tmp_path / "o" / "partials").exists()
    capsys.readouterr()
    assert main(["run", "--chroms", "chr1,chr2", "--jobs", "1", "--allow-stale-index"]
                + _common(genome, b, tmp_path / "o")) == 0
    assert capsys.readouterr().err.count("older than the BAM") == 1    # checked once, in the parent
    assert main(["extract", "--chrom", "chr1", "--allow-stale-index"] + _common(genome, b, tmp_path / "e")) == 0
    bai.unlink()
    with pytest.raises(SystemExit, match="no index"):
        main(["extract", "--chrom", "chr1", "--allow-stale-index"] + _common(genome, b, tmp_path / "m"))
    assert not (tmp_path / "m").exists()


# --------------------------------------------------------------------------------------------- 5 select-hets
_HDR = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"x\">\n"
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"x\">\n")


def _calls(tmp_path, name, samples, rows, index=True):
    p = tmp_path / f"{name}.vcf"
    p.write_text(_HDR + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n"
                 + "".join(f"chr1\t{pos}\t.\t{r}\t{a}\t50\tPASS\t.\tGT:GQ:DP\t" + "\t".join(g) + "\n"
                           for pos, r, a, g in rows))
    if not index:
        return str(p)
    pysam.tabix_compress(str(p), f"{p}.gz", force=True); pysam.tabix_index(f"{p}.gz", preset="vcf", force=True)
    return f"{p}.gz"


def test_select_hets_sample_and_index(tmp_path):
    rows = [(1001, "A", "G", ("0|1:30:40", "0|0:30:40")), (2001, "C", "T", ("1|1:30:40", "0|1:30:40")),
            (3001, "G", "A", ("0|1:30:40", "0|1:30:40"))]
    v = _calls(tmp_path, "two", ("S1", "S2"), rows)
    out = tmp_path / "het.vcf.gz"
    base = ["select-hets", "--vcf", v, "--out", str(out), "--contigs", "chr1", "--dp-quantile", "1"]
    with pytest.raises(SystemExit, match=r"2 samples \(S1, S2\).*--sample"):
        main(base)
    with pytest.raises(SystemExit, match="--sample S3 is not a sample"):
        main(base + ["--sample", "S3"])
    assert main(base + ["--sample", "S2"]) == 0
    assert [r.pos for r in pysam.VariantFile(str(out))] == [2001, 3001]
    assert main(base + ["--sample", "S1"]) == 0
    assert [r.pos for r in pysam.VariantFile(str(out))] == [1001, 3001]
    one = _calls(tmp_path, "one", ("S1",), [(p, r, a, g[:1]) for p, r, a, g in rows])
    assert main(["select-hets", "--vcf", one, "--out", str(out), "--contigs", "chr1", "--dp-quantile", "1"]) == 0
    assert [r.pos for r in pysam.VariantFile(str(out))] == [1001, 3001]
    # unindexed inputs: a clean message naming the file and the fix
    plain = _calls(tmp_path, "plain", ("S1",), [(p, r, a, g[:1]) for p, r, a, g in rows], index=False)
    with pytest.raises(SystemExit, match=r"--vcf .*plain\.vcf.*no index.*tabix -p vcf.*bcftools index"):
        main(["select-hets", "--vcf", plain, "--out", str(tmp_path / "x.vcf.gz"), "--contigs", "chr1"])
    loci = tmp_path / "loci.vcf.gz"
    shutil.copy(one, loci)                                         # bgzipped, no index
    with pytest.raises(SystemExit, match=r"--loci .*loci\.vcf\.gz.*no index"):
        main(["select-hets", "--vcf", one, "--out", str(out), "--contigs", "chr1", "--loci", str(loci)])
    assert out.exists() and Path(f"{out}.tbi").exists()            # an input error leaves the earlier output


# --------------------------------------------------------------------------------------------- 6 atomic outputs
def test_select_hets_and_hybrid_phase_write_atomically(tmp_path, monkeypatch):
    from test_hybrid import write_blocks, write_pop
    one = _calls(tmp_path, "one", ("S1",), [(1001, "A", "G", ("0|1:30:40",)), (2001, "C", "T", ("1|0:30:50",))])
    blocks, pop = write_blocks(tmp_path / "blocks.vcf.gz"), write_pop(tmp_path / "pop.vcf.gz")
    # (arguments, extra arguments of a second run whose output differs)
    jobs = {"hets": (["select-hets", "--vcf", one, "--contigs", "chr1", "--dp-quantile", "1"], ["--min-dp", "45"]),
            "hyb": (["hybrid-phase", "--blocks", str(blocks), "--population", str(pop)], ["--fill-unphased"])}

    def killed(*a, **k):                                           # killed while indexing
        raise MemoryError("killed")
    for key, (args, other) in jobs.items():
        d = tmp_path / key
        d.mkdir()
        out = d / "out.vcf.gz"
        assert main(args + ["--out", str(out)]) == 0
        before = {p.name: p.read_bytes() for p in d.iterdir()}
        assert sorted(before) == ["out.vcf.gz", "out.vcf.gz.tbi"]
        with monkeypatch.context() as mp:
            mp.setattr(pysam, "tabix_index", killed)
            with pytest.raises(MemoryError):
                main(args + other + ["--out", str(out)])
        assert {p.name: p.read_bytes() for p in d.iterdir()} == before, key   # previous pair intact, no temp file
        assert main(args + other + ["--out", str(out)]) == 0
        assert (d / "out.vcf.gz").read_bytes() != before["out.vcf.gz"]
        with pysam.VariantFile(str(out)) as vf:
            assert len(list(vf.fetch("chr1"))) > 0                  # the new pair: data with its own index


def test_hybrid_phase_decompresses_next_to_the_output(tmp_path, monkeypatch):
    import tempfile
    from test_hybrid import write_blocks, write_pop
    blocks, pop = write_blocks(tmp_path / "blocks.vcf.gz"), write_pop(tmp_path / "pop.vcf.gz", mode="gzip")
    seen = []
    real = tempfile.mkstemp

    def spy(*a, **k):
        seen.append(k.get("dir"))
        return real(*a, **k)
    monkeypatch.setattr(tempfile, "mkstemp", spy)
    d = tmp_path / "res"
    d.mkdir()
    assert main(["hybrid-phase", "--blocks", str(blocks), "--population", str(pop), "--out", str(d / "o.vcf.gz")]) == 0
    assert seen and all(x is not None and Path(x).resolve() == d.resolve() for x in seen)
    assert sorted(p.name for p in d.iterdir()) == ["o.vcf.gz", "o.vcf.gz.tbi"]


# --------------------------------------------------------------------------------------------- 7 re-merge
def test_remerge_removes_outputs_of_layers_that_are_gone(genome, bam, vcf, tmp_path, capsys):
    o = tmp_path / "o"
    assert main(["extract", "--chrom", "chr2", "--snps", str(vcf), "--phased"] + _common(genome, bam, o)) == 0
    assert main(["merge", "--out", str(o), "--chroms", "chr2"]) == 0
    assert (o / "alleles_dna.h5ad").exists()
    assert main(["extract", "--chrom", "chr2", "--no-snps"] + _common(genome, bam, o)) == 0
    capsys.readouterr()
    assert main(["merge", "--out", str(o), "--chroms", "chr2"]) == 0
    assert not (o / "alleles_dna.h5ad").exists() and "removed alleles_dna.h5ad" in capsys.readouterr().err
    assert sorted(p.name for p in o.iterdir() if p.is_file()) == [
        "bins_100kb.h5ad", "cells_qc.tsv", "fragments.tsv.gz", "fragments.tsv.gz.tbi", "summary.json"]
    # no depth layer in the partials merged now: no bins file or cells_qc.tsv of an earlier merge
    assert main(["extract", "--chrom", "chr1", "--layers", "fragments"] + _common(genome, bam, o)) == 0
    assert main(["merge", "--out", str(o), "--chroms", "chr1"]) == 0
    assert sorted(p.name for p in o.iterdir() if p.is_file()) == ["fragments.tsv.gz", "fragments.tsv.gz.tbi",
                                                                   "summary.json"]
    # no fragments layer: no fragments table of an earlier merge (nor its index)
    assert main(["extract", "--chrom", "chrX", "--layers", "depth"] + _common(genome, bam, o)) == 0
    assert main(["merge", "--out", str(o), "--chroms", "chrX"]) == 0
    assert sorted(p.name for p in o.iterdir() if p.is_file()) == ["bins_100kb.h5ad", "cells_qc.tsv", "summary.json"]
    # a failing merge removes nothing
    (o / "keep.txt").write_text("not ours")
    with pytest.raises(SystemExit):
        main(["merge", "--out", str(o), "--chroms", "chrX,chr1"])
    assert sorted(p.name for p in o.iterdir() if p.is_file()) == ["bins_100kb.h5ad", "cells_qc.tsv", "keep.txt",
                                                                   "summary.json"]


# --------------------------------------------------------------------------------------------- 8 clean errors
def test_bad_binsize_and_region(genome, bam, tmp_path):
    from scphasedcn.cli import _region
    for bs in ("0", "-5"):
        for cmd in (["extract", "--chrom", "chr1"], ["run", "--chroms", "chr1", "--jobs", "1"]):
            with pytest.raises(SystemExit, match="--binsize must be a positive"):
                main(cmd + _common(genome, bam, tmp_path / "o", "--binsize", bs))
    for r, msg in (("chr1:100", "chrom:start-end"), ("chr1", "chrom:start-end"), ("chr1:a-b", "chrom:start-end"),
                   ("chr1:200-100", "start .* less than"), ("chr1:100-100", "start .* less than")):
        with pytest.raises(SystemExit, match=f"--region {r}: .*{msg}"):
            _region(r)
    assert _region("HLA-A*01:01:01:01:100-2,000") == ("HLA-A*01:01:01:01", (100, 2000))
    assert _region("chr1:1,000-2,000") == ("chr1", (1000, 2000))
    with pytest.raises(SystemExit, match="--chrom chr1 and --region chr2:1-100"):
        main(["extract", "--chrom", "chr1", "--region", "chr2:1-100"] + _common(genome, bam, tmp_path / "o"))
    assert not (tmp_path / "o").exists()


def test_config_errors_and_unknown_keys(genome, bam, tmp_path, capsys):
    import yaml
    from scphasedcn.config import sample_from_config

    def cfg(obj, name="s.yaml"):
        p = tmp_path / name
        p.write_text(yaml.safe_dump(obj) if obj is not None else "")
        return str(p)
    base = ["--chrom-sizes", str(genome / "chrom.sizes"), "--no-gc", "--no-masks", "--chrom", "chr1"]
    good = {"bam": str(bam), "barcodes": str(genome / "whitelist.tsv")}
    y = cfg({"samples": {"s1": good, "s2": good}, "outputs": {"root": str(tmp_path / "res")}})
    with pytest.raises(SystemExit, match=r"--sample s3 is not a sample of .*s\.yaml \(samples: s1, s2\)"):
        main(["extract", "--config", y, "--sample", "s3"] + base)
    with pytest.raises(SystemExit, match=r"has samples \(s1, s2\).*--sample"):
        main(["extract", "--config", y] + base)
    with pytest.raises(SystemExit, match="has no samples"):
        main(["extract", "--config", cfg(None, "empty.yaml"), "--sample", "s1"] + base)
    with pytest.raises(SystemExit, match="must be a mapping"):
        main(["extract", "--config", cfg(["a", "b"], "list.yaml"), "--sample", "s1"] + base)
    nobam = cfg({"samples": {"s1": {"barcodes": str(genome / "whitelist.tsv")}}}, "nobam.yaml")
    with pytest.raises(SystemExit, match="sample s1 in .*nobam.yaml has no `bam`"):
        main(["extract", "--config", nobam, "--sample", "s1", "--out", str(tmp_path / "o")] + base)
    assert main(["extract", "--config", nobam, "--sample", "s1", "--out", str(tmp_path / "o"), "--bam", str(bam)]
                + base) == 0
    # --config with a reference block only and explicit inputs: valid, silent
    ref_only = cfg({"reference": {"chrom_sizes": str(genome / "chrom.sizes")}}, "ref.yaml")
    capsys.readouterr()
    assert main(["extract", "--config", ref_only] + _common(genome, bam, tmp_path / "r") + ["--chrom", "chr1"]) == 0
    err = capsys.readouterr().err
    assert "WARNING" not in err and "note:" not in err
    # samples in the config but none chosen, with explicit inputs: valid, with a note that the samples are not used
    assert main(["extract", "--config", y] + _common(genome, bam, tmp_path / "r") + ["--chrom", "chr1"]) == 0
    assert "has samples (s1, s2) but no --sample was given" in capsys.readouterr().err
    # unknown keys (a typo means "no SNPs"): a warning naming them; the R caller's keys are known
    typo = {"samples": {"s1": {**good, "phased_vfc": "x.vcf.gz", "type": "normal", "sex": "female", "events": {},
                               "extract_dir": "x"}}}
    msgs = []
    sc = sample_from_config(typo, "s1", log=msgs.append)
    assert sc.snps is None and len(msgs) == 1 and "phased_vfc" in msgs[0] and "type" not in msgs[0]
    capsys.readouterr()
    assert main(["extract", "--config", cfg(typo, "typo.yaml"), "--sample", "s1", "--out", str(tmp_path / "t")]
                + base) == 0
    assert "unknown key(s) phased_vfc" in capsys.readouterr().err
    # run: said once (by the parent), not once per chromosome
    yrun = cfg({"reference": {"chrom_sizes": str(genome / "chrom.sizes"), "fasta_typo": "x"}, **typo}, "run.yaml")
    assert main(["run", "--config", yrun, "--sample", "s1", "--chroms", "chr1,chr2", "--jobs", "1", "--out",
                 str(tmp_path / "rr"), "--no-gc", "--no-masks"]) == 0
    err = capsys.readouterr().err
    assert err.count("unknown key(s) phased_vfc") == 1 and err.count("unknown key(s) fasta_typo") == 1


def test_centromere_table_without_the_expected_columns(genome, tmp_path):
    from scphasedcn.bins import read_centromere
    bad = tmp_path / "cen.tsv"
    bad.write_text("chrom\tstart\tend\nchr1\t500000\t520000\n")
    with pytest.raises(SystemExit, match=r"cen\.left\.base, cen\.right\.base"):
        read_centromere(str(bad), "chr1")
    assert read_centromere(str(genome / "centromeres.tsv"), "chr1") == (500000, 520000)


def test_contig_names_helper():
    from scphasedcn.names import contig_alias, contig_names, bare_contig
    assert contig_alias("chr2") == "2" and contig_alias("2") == "chr2"
    assert contig_alias("chrM") == "MT" and contig_alias("MT") == "chrM"
    assert contig_names("chr1") == ["chr1", "1"] and contig_names("1") == ["1", "chr1"]
    assert contig_names("chrM") == ["chrM", "M", "MT"] and contig_names("MT") == ["MT", "chrMT", "chrM"]
    assert contig_names("M") == ["M", "chrM", "MT"]
    # hybrid-phase / select-hets keep their names (no chrM <-> MT): a population `MT` is not chrM's
    assert contig_names("chrM", mito=False) == ["chrM", "M"] and contig_names("MT", mito=False) == ["MT", "chrMT"]
    assert bare_contig("Chr7") == "7" and bare_contig("chrX") == "X" and bare_contig("MT") == "MT"


def test_hybrid_phase_contig_names_unchanged_for_chrm(tmp_path):
    """chrM in the blocks and `MT` in the population file: not matched (as before); `M` is (as before)."""
    from test_hybrid import write_blocks, write_pop
    rows = [("chrM", 100, "A", "C", "0|1", 100), ("chrM", 200, "G", "T", "1|0", 100)]
    blocks = tmp_path / "b.vcf.gz"
    txt = (Path(write_blocks(blocks, rows)).with_suffix(""))
    txt.write_text(txt.read_text().replace("##contig=<ID=chr1,length=100000>", "##contig=<ID=chrM,length=16569>"))
    pysam.tabix_compress(str(txt), str(blocks), force=True); pysam.tabix_index(str(blocks), preset="vcf", force=True)
    for name, ok in (("M", True), ("MT", False)):
        pr = [(name, 100, "A", "C", "1|0", False), (name, 200, "G", "T", "0|1", False)]
        pop = write_pop(tmp_path / f"pop_{name}.vcf.gz", rows=pr)
        out = tmp_path / f"o_{name}.vcf.gz"
        if ok:
            assert main(["hybrid-phase", "--blocks", str(blocks), "--population", str(pop), "--out", str(out)]) == 0
            with pysam.VariantFile(str(out)) as vf:
                assert [r.samples[0]["GT"] for r in vf] == [(1, 0), (0, 1)]     # flipped by the population
        else:
            with pytest.raises(SystemExit, match="no overlapping sites"):
                main(["hybrid-phase", "--blocks", str(blocks), "--population", str(pop), "--out", str(out)])


def test_merge_keep_partials_is_accepted(genome, bam, tmp_path):
    from scphasedcn.merge import merge_sample
    assert main(["extract", "--chrom", "chrM"] + _common(genome, bam, tmp_path)) == 0
    merge_sample(str(tmp_path), ["chrM"], keep_partials=False, log=lambda *a: None)
    assert (tmp_path / "partials" / "chrM" / "DONE").exists() and (tmp_path / "summary.json").exists()

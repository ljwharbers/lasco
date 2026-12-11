#!/usr/bin/env python
"""tiny_extraction.py: write the extraction directory of the Python test suite's synthetic BAM (python/tests/conftest.py,
fixture `extracted`: two cells, chr1 / chr2 / chrM / chrX, phased SNPs on chr2) to a directory, so that other tools
(the R readers, tools/check_extraction_io.R) can read real extractor output.

The fixture code runs through pytest (one test of test_extract.py, which uses the fixture); its output directory is
copied to OUT. A second extraction of the same sample at a 50 kb bin size (`lasco run --binsize 50000`, so its
bins file is bins_50kb.h5ad) is written to OUT_50kb, next to OUT, and `lasco combine` of OUT with a copy of itself (two
libraries with the same barcodes, labels A and B, B the normal library) to OUT_combined. lasco must be importable
(installed, or PYTHONPATH=python/src).
Usage: python tools/tiny_extraction.py OUT
"""
import shutil
import sys
import tempfile
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent.parent / "python" / "tests"


BINSIZE2 = 50_000


class Grab:
    """pytest plugin: copy the `extracted` fixture's directory to `out` when the test that uses it runs, and extract the
    same sample at BINSIZE2 into `out2` (while the fixture's BAM and reference files exist)."""

    def __init__(self, out, out2):
        self.out, self.out2 = out, out2
        self.path = None
        self.rc2 = None

    @pytest.hookimpl(tryfirst=True)
    def pytest_runtest_call(self, item):
        fa = getattr(item, "funcargs", {})
        if "extracted" in fa:
            self.path = Path(fa["extracted"])
            shutil.copytree(self.path, self.out, dirs_exist_ok=False)
            from conftest import sample_args
            from lasco.cli import main
            self.rc2 = main(["run", "--chroms", "chr1,chr2,chrM,chrX", "--jobs", "1"]
                            + sample_args(fa["genome"], fa["bam"], fa["vcf"], self.out2, binsize=BINSIZE2))


def main(argv):
    if len(argv) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    out = Path(argv[0]).resolve()
    out2 = out.with_name(out.name + "_50kb")
    out3 = out.with_name(out.name + "_combined")
    for o in (out, out2, out3):
        if o.exists():
            print(f"tiny_extraction: {o} exists", file=sys.stderr)
            return 2
    grab = Grab(out, out2)
    with tempfile.TemporaryDirectory(prefix="tiny_extraction_") as tmp:
        rc = pytest.main(["-q", "-p", "no:cacheprovider", f"--basetemp={tmp}/pytest",
                          f"{TESTS}/test_extract.py::test_summary_and_params"], plugins=[grab])
    if rc != 0 or grab.path is None or not out.is_dir() or grab.rc2 != 0 or not out2.is_dir():
        print(f"tiny_extraction: the extraction failed (pytest exit {rc}, {BINSIZE2} bp extraction {grab.rc2})",
              file=sys.stderr)
        return 1
    from lasco.cli import main as lasco_main
    with tempfile.TemporaryDirectory(prefix="tiny_extraction_") as tmp:
        lib2 = Path(tmp) / "copy"
        shutil.copytree(out, lib2)
        rc3 = lasco_main(["combine", str(out), str(lib2), "--out", str(out3), "--labels", "A,B", "--normal", "B",
                          "--jobs", "1"])
    if rc3 != 0 or not (out3 / "summary.json").exists():
        print(f"tiny_extraction: lasco combine failed (exit {rc3})", file=sys.stderr)
        return 1
    for o in (out, out2, out3):
        print(f"extraction directory: {o}")
        for p in sorted(o.iterdir()):
            print(f"  {p.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

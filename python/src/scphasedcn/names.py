"""Read-name conventions of the SPLONGGET DNA BAMs: `<CB>_#<uuid>_<sign><piece>of<npieces>`."""
from __future__ import annotations

import hashlib
import re

_NAME = re.compile(r"^([^_]*)_#([0-9a-fA-F-]{36})_([+-])(\d+)of(\d+)$")


def _name_id(name: str) -> int:
    """Stable 64-bit id of a read name (blake2b; unlike hash(), the same in every process)."""
    return int.from_bytes(hashlib.blake2b(name.encode(), digest_size=8).digest(), "big")


def bare_contig(c: str) -> str:
    """Contig name without a leading `chr` (case-insensitive): chr7 / Chr7 -> 7; MT -> MT."""
    return c[3:] if c[:3].lower() == "chr" else c


MITO = ("chrM", "MT")   # the mitochondrial contig in the two common namings (UCSC / Ensembl)


def contig_names(c: str, mito: bool = True) -> list[str]:
    """Names a contig may have in another file, in the order to try them: `c` itself, then its other `chr` form
    (chr2 <-> 2, chrM <-> M), then, with `mito`, the other mitochondrial names (chrM <-> MT). The first two are the
    names hybrid-phase and select-hets have always tried (they call this with mito=False)."""
    b = bare_contig(c)
    out = [c, b if b != c else "chr" + c]
    if mito and b.upper() in ("M", "MT"):
        out += [x for x in MITO if x not in out]
    return out


def contig_alias(c: str) -> str:
    """The other naming convention of `c` (for hints in error messages, and the second name to try): chrM <-> MT,
    else the other `chr` form (chr2 <-> 2)."""
    if c in MITO:
        return MITO[1 - MITO.index(c)]
    return contig_names(c, mito=False)[1]


def parse_name(name: str) -> tuple[str, int, int, int, int]:
    """Return (cb_prefix, read_id, piece, n_pieces, sign) where read_id is the first 64 bits of the raw-read uuid.

    Pieces of one raw read share the uuid (same `read_id`), so two fragments with equal read_id come from the same
    raw read. Unparseable names get read_id = a stable 64-bit digest of the whole name, piece 1 of 1, sign 0.
    """
    m = _NAME.match(name)
    if m is None:
        return name, _name_id(name), 1, 1, 0
    cb, u, sign, p, n = m.groups()
    rid = int(u[0:8] + u[9:13] + u[14:18], 16)
    return cb, rid, int(p), int(n), (1 if sign == "+" else -1)

# Cap the length of the phase sets of molecule votes

Replaces each vote's phase set by one that is unique per chromosome,
original phase set and `span` bp chunk of the vote's atom
(`floor(atom start / span)`): a phase set longer than `span` becomes
several unrelated phase sets, so every later step (regime detection,
block orientation, clone pseudobulks) trusts the phase over at most
`span` bp. Meant for chromosome-scale phase sets whose population phase
has switch errors (a hybrid phase) in tumour mode (caller parameter
`phase_span`,
[`caller_defaults()`](https://ljwharbers.github.io/scphasedcn/reference/caller_defaults.md)).

## Usage

``` r
cap_phase_span(votes, atoms, span, chroms = NULL)
```

## Arguments

- votes:

  votes table
  ([`read_votes()`](https://ljwharbers.github.io/scphasedcn/reference/read_votes.md):
  `cell, atom, ps, nA, nB`)

- atoms:

  atoms table of the votes
  ([`atoms_from_regions()`](https://ljwharbers.github.io/scphasedcn/reference/atoms_from_regions.md))

- span:

  chunk length (bp; one positive number); NULL or `Inf` returns `votes`
  unchanged

- chroms:

  NULL (all chromosomes) or the chromosome names whose votes are capped
  (names not in `atoms` are ignored; an empty vector caps nothing)

## Value

votes table with the capped `ps` (passes
[`check_votes()`](https://ljwharbers.github.io/scphasedcn/reference/check_tables.md))

## Details

The new id is the integer-valued double
`(code x 2^31 + ps) x 2^15 + chunk`, a function of the chromosome name,
the original phase set and the chunk alone (not of the cells or rows
present). `code` is the chromosome number for `chr1`-`chr99` (or
`1`-`99`), 100 for X, 101 for Y, 102 for M / MT; votes on any other
chromosome stop, as do phase sets that are not whole numbers in \[0,
2^31) (a VCF `PS` is a 32-bit integer) and a `span` whose chunks do not
fit in 15 bits on the atoms' chromosomes
(`max(atom start) / span >= 32768`, e.g. a span below 7.6 kb on a 249 Mb
chromosome). Within one atom the order of the phase sets is kept, so the
rows keep the order of
[`read_votes()`](https://ljwharbers.github.io/scphasedcn/reference/read_votes.md)
(`cell, atom, ps`).

With `chroms`, only the votes whose atom lies on one of these
chromosomes get the new id; the other rows are returned as they are
(their phase sets, chromosome names and atoms are not checked). A
chromosome is capped in full or not at all, and phase sets are only ever
compared within a chromosome (orientation per region and phase set, the
regime per chromosome and phase set), so capped and uncapped ids never
meet; they could not coincide anyway (capped ids are at least 2^46, a
VCF phase set is below 2^31).

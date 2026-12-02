# Calling policy: which class x state is called at which level

Normal tissue (the score rule, `gain_rule = "score"`): per cell,
chromosomes in every state and arm / 50 Mb losses and CN-LOH are
reportable; 20 Mb losses / CN-LOH and sub-chromosome gains are computed
per cell but not reportable (`reportable = FALSE`, recall 0.24-0.74 per
cell); 5 / 10 Mb tiles and sub-chromosome gains are pooled
(`level = "pool"`, every class x state reportable). Named `event`
regions are reportable per cell. Tumour: per-cell rows (detection /
clone assignment) are not reportable; the state is reported at clone
level. A called per-cell loss / CN-LOH row that
`caller_normal(loh_label = "z")` (the default) relabels (e.g. to an
allele-specific gain,
[`resolve_loh_label()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_loh_label.md))
keeps its reportable flag.

## Usage

``` r
call_policy(mode = c("normal", "tumour"), sex = NULL, gain_rule = "score")
```

## Arguments

- mode:

  "normal" or "tumour"

- sex:

  "female", "male" or NULL (unknown, treated as female)

- gain_rule:

  normal mode: `"score"` (default) or `"window"` (adds the `rule`
  column, see Details): the rule as applied
  ([`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md)
  records it in `null_fit$gain_rule`)

## Value

data.table class, state, level (cell \| pool \| clone), reportable, chrx
(+ rule with `gain_rule = "window"`)

## Details

Column `chrx` says whether rows on chrX are reportable at that level. In
normal tissue of a female (or unknown sex) chrX pools are not
reportable: X-inactivation makes neighbouring cells share the active X,
so allelic imbalance of chrX at neighbourhood (pool) scale is expected
biology, not a copy-number event; per-cell chrX calls stay reportable.
Male chrX is depth-only and its pools are reportable. Pass a policy with
`chrx = TRUE` to override.

Per-cell gains under the window rule (`gain_rule = "window"`: the rule
[`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md)
applies by default, `gain_rule = "auto"`, when the features carry the
gain window columns of chromosome-scale phasing;
[`resolve_window_gain()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_window_gain.md)):
the policy gets a column `rule`, `"window"` on the cell-level gain rows
of chromosomes, arms, 50 Mb and 20 Mb tiles (`"score"` elsewhere). On
the rows that rule covers (autosomal, allele channel, with gain window
columns) a gain is reportable exactly when it passes the rule, whatever
`reportable` says, so with the window rule sub-chromosome gains (arms,
50 Mb and 20 Mb tiles) are reportable per cell through the rule;
`reportable` keeps the score rule's value for the rows outside its scope
(chrX, depth-only rows). Under the score rule (`"score"`, this
function's default: the rule a run without gain window columns falls
back to) the policy has no `rule` column. The policy takes the rule a
run resolved to, never `"auto"`.

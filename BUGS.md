# Bug log

A repo-wide log of bugs found in the analysis code, workbooks, and notebooks, and how they were fixed. Newest
first. Several areas keep their own detailed, dated change log; this file is the index across all of them and
the place to look first for "was this number ever wrong, and why."

## 2026-11-26 -- Norite Fe double-counted in `C-Slab-Source-and-Shielding.ipynb`

**What:** Cell 10 built norite's Fe content as `Unit_conversion(FeOT) + Unit_conversion(Fe2O3)`. `FeOT` already
represents *total* iron, expressed as FeO-equivalent (per the comment on that row); adding `Fe2O3` on top of it
double-counts the Fe³⁺ portion. For orthopyroxene this pushed the oxide weight-percent total to about 104.8%
instead of 100% (the separate `FeO` row was never read by `Unit_conversion`, so it played no part in the bug).

**Effect:** norite Fe mass fraction overstated: 8.830% (buggy) vs. 8.186% (fixed). Only Fe is affected; the other
twelve tracked elements are unchanged.

**Fix:** iron is now counted once, via `FeOT` only. A before/after comparison plot was added to the notebook and
saved to `2-Flux/figures/norite-fe-doublecount-fix.pdf`. This mirrors a fix already present in
`2-Flux/SOURCES/analysis/decay_chains_data.xlsx` ("Norite Density" tab, `included` column) since 2026-11-18 — the
workbook was already correct; only the notebook that originated the numbers still had the bug.

**Status:** Fixed in the notebook (not yet committed).

## 2026-11-19 -- Wrong Ra-226 half-life and Fr-223 branching ratios in archived `decay_chains.py`

**What:** `decay_chains.py` (now archived at `2-Flux/archive/decay-chain-crosschecks/`) had the wrong Ra-226
half-life and wrong Fr-223 branching fractions (alpha to At-219, beta to Ra-223).

**Fix:** Ra-226 half-life corrected to `1600*365*24*3600` s; Fr-223 branches corrected to alpha At-219 0.00006,
beta Ra-223 0.99994.

**Status:** Fixed, commit `3b49763` (PR 22).

## 2026-11-16 through 2026-11-18 -- Several bugs in `decay_chains_data.xlsx`

**What:** a 10x unit-conversion error in the density tabs; the workbook's "ppb" used atoms-per-atom-of-matrix
instead of the radiopurity-literature convention of a mass-fraction ppb (~11x too many seed atoms as a result);
wrong U-235 chain equilibrium ratios carried over from a Mathematica cross-check; a stale At-218 half-life (1.5 s
vs. ENSDF's 1.28 s, 17% high); a wrong C-13 abundance upper bound; several other stale half-lives; and a missing
At-218 beta branch / Rn-218 side branch.

**Fix:** see the full, dated writeup in
[`2-Flux/SOURCES/analysis/changelog.md`](2-Flux/SOURCES/analysis/changelog.md) — the "Summary: what changed the
numbers" table and "Changes by date" section give the exact cells, commits, and size of each effect.

**Status:** Fixed in the workbook. The SOURCES inputs/results built from the pre-fix numbers still need
regenerating (tracked in that same changelog's "Still open" section, not duplicated here).

## Adding a new entry

New entries go at the top (newest first):

    ## YYYY-MM-DD -- short description

    **What:** what was wrong and why (root cause).

    **Effect:** who/what it affected, with a size if known (e.g. "~5% high").

    **Fix:** what changed.

    **Status:** Fixed, commit `<hash>` (PR `<n>`) / Fixed, not yet committed / Open.

If the area already keeps its own detailed change log (e.g. `2-Flux/SOURCES/analysis/changelog.md`), link to it
for the full detail instead of duplicating it here.

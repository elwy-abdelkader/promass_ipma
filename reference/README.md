# Genetic code expansion reference spectrum

A simulated intact-mass spectrum whose composition is known exactly, for checking that a
deconvolution and assignment pipeline returns the right answer rather than a plausible one.

Nothing here is measured. Every species, mass and abundance was declared before the file was built,
so a pipeline can be told it is wrong, not merely different. That is the one thing a real reference
spectrum cannot do.

## Files

| File | What it is |
|---|---|
| `reference_spectrum.txt` | the spectrum, two columns (m/z, intensity), tab separated |
| `ground_truth.json` | the construct, the species with their masses and abundances, the expected metrics, and the pass criteria |
| `make_reference.js` | the generator. `node make_reference.js` rebuilds both files byte for byte |

## The construct

A designed sequence, not a natural protein, so the file carries no provenance question. One amber
site, no cysteine, and lysine at position 2 so the initiator methionine is kept — the reference
should test incorporation outcomes, not pile unrelated ambiguities on top of them.

The His tag deliberately **precedes** the ncAA codon. A chain terminated at the codon therefore
still binds IMAC, and suppression efficiency is measurable. A construct tagged only at its
C-terminus cannot give that number at all, which is the single most common reason published
suppression efficiencies are not comparable.

## What it contains

Full-length protein with the ncAA, termination at the amber codon, two near-cognate
misincorporations, an ncAA whose side chain has reacted, a ragged C-terminal truncation, a sodium
adduct and a gluconoylated form — the outcomes the four reported metrics are built from. Exact
masses and abundances are in `ground_truth.json`.

## Running it

Load `reference_spectrum.txt`, enter the sequence from `ground_truth.json`, choose AzidoPhe (AzF)
at the site, and set:

- press **Fit range to sequence**, which sets 3,400–13,000 Da and charges 2–21 here
- mass bin 0.5 Da
- minimum peak height 0.5 % — the ragged truncation is near 1 % and is invisible at the 3 % default
- assignment tolerance 0.3 Da
- termination at the ncAA codon on, terminal truncation 20 residues, near-cognate residues Q and F

## Two abundances, and why they differ

`abundance_pct` is the composition the file was built from. `observable_abundance_pct` is what the
acquired m/z range actually contains, once the part of each charge envelope lying outside the window
is lost. **A pipeline is scored against the observable column**, because no algorithm can recover
signal that was never acquired.

The gap is not noise. About 92 % of each large species falls inside the window against about 60 % of
the 4 kDa terminated chain, so the terminated species is under-counted by nearly half before any
processing happens. That is the same systematic under-counting of light truncation products that
distorts suppression efficiency in real measurements, and it is reproduced here deliberately.

## Known traps, included on purpose

- **Harmonics.** The most intense species produces small artefact peaks near one half and one third
  of its mass. A pipeline should flag them, not report them as species.
- **Tyrosine versus azide-reduced AzF.** These differ by 0.98 Da, which average-mass data cannot
  separate at any realistic resolving power, so a reduced ncAA is readily reported as tyrosine
  misincorporation. Tyr was left out of this file for exactly that reason: a reference must not set
  a task that is impossible in principle. Treat the pair as a caution for real samples.

## Pass criteria

In `ground_truth.json`. In short: every species within 0.3 Da and 2 percentage points of its
observable abundance, every assignment correct, each of the four metrics within 3 points of
`expected_metrics_from_observable_abundances`, and unassigned area below 5 %.

ProMass IPMA v1.13.0 passes with every mass within 0.13 Da and every abundance within 0.19 points.

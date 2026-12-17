# ProMass + IPMA

Sequence-to-mass calculation and intact protein MS analysis in one browser page, with automatic peak annotation.
Everything runs client-side; data never leave the browser.

**Live:** https://elwy-abdelkader.github.io/promass_ipma/


**[User guide](https://elwy-abdelkader.github.io/promass_ipma/docs/guide.html)** — how to use the tool, step by step, with screenshots.

## Workflow
1. **Sequence** — paste the construct; mark non-canonical amino acid (ncAA) sites with `X` and pick the ncAA for each (72 built in, plus custom). Reports length, pI, ε280, elemental formula, and expected average and monoisotopic masses (computed from elemental formulas; ncAA formulas derived from their SMILES).
2. **Expected species** — N-terminal Met retained / removed / removed + acetylated (E. coli MetAP rule for the default), 0…n disulfides, fluorescent-protein chromophore maturation (GFP-type −H₂O −2H; red DsRed/mCherry-type −H₂O −4H; immature and dehydrated intermediates; red-chromophore acylimine hydrolysis fragments; custom shift; triad found automatically), ncAA incorporated vs misincorporated natural residue vs truncation at the ncAA site, uncleaved vs protease-cleaved product (TEV, HRV 3C, thrombin, factor Xa, enterokinase; product = fragment without His₆), ragged N- and C-terminal truncations (proteolysis; up to 20 residues from each end by default, never into the chromophore).
3. **Spectrum** — open a Thermo `.raw` file directly (RAW v64/v66, profile MS1; independent JavaScript decoder, no Thermo software), or an **mzML / mzXML** file from any vendor (indexed or not, `.gz` accepted; 32/64-bit, zlib, MS-Numpress linear/pic/slof; centroided spectra are rendered as Gaussian peaks), and select the elution window on the TIC, or paste a text spectrum. Bruker, Waters, Agilent, SCIEX and Shimadzu data: convert with ProteoWizard msConvert to mzML, MS1, profile mode (no peak picking).
   **LC features** — optionally find every species across the run: RT segments are deconvolved and masses linked into mass × RT features; each feature gets an extracted-ion chromatogram from the raw scans (its clean charge states summed, background subtracted) with apex, half-height elution window, S/N and % of total. The strongest features (default 6) are confirmed by re-deconvolving their own window at the full settings; features not found there as a real, non-harmonic peak are hidden. Click a feature to analyse its window.
4. **Deconvolution** — charge-smoothed Richardson–Lucy to neutral average mass; apex and intensity-weighted average mass per peak.
5. **Error bars** — independent mass from every charge state (centroid of the measured signal), reported as mean ± SD (n), with robust outlier flagging of charge states affected by overlapping species.
6. **Reporting block** — one text and JSON block carrying what another laboratory needs to repeat and compare the measurement: the definition of each figure, each figure with the two areas it was computed from, every acquisition and processing parameter, the construct and its tags, the caveats the software raised, the exact version, and the SHA-256 of the source file. The pipeline has no random component, so the same file and parameters reproduce the same numbers. Copy as text or JSON, or download the JSON.
7. **Purification tags** — the sequence is scanned for poly-His, Strep-tag II and Twin-Strep, FLAG and 3×FLAG, HA, c-Myc, V5, S-tag, T7, calmodulin-binding peptide, SBP, AviTag and the sortase motif, and for TEV, HRV-3C, thrombin, Factor Xa and enterokinase cleavage sites, which are drawn on a position track alongside the ncAA sites. Every expected species then states which tags it still carries: a truncation that loses its only affinity tag is marked as one that affinity purification would have removed before the measurement, and a poly-His shortened to four or five histidines is marked as weakened rather than lost. The protease-fragment choice and the suppression-efficiency caveat both use this instead of looking only for a His-tag.
8. **Unknown residue at the ncAA site** — for every peak that will not assign, the observed mass minus the expected chain without its ncAA residue gives the mass of whatever occupies that position. Candidates are restricted to what the experiment can produce: a canonical residue (near-cognate misincorporation), the supplied ncAA with its side chain changed, and either plus one modification, adduct or sample-handling artefact anywhere on the chain, with each modification's residue, N-terminus and tag requirements checked against the sequence. The rest of the ncAA list is searched only on request, as contamination or carryover, since an amino acid that was never in the medium cannot be incorporated. Candidates are tiered by plausibility and each tier carries the number of its members expected within the tolerance by chance.
9. **Genetic code expansion** — from the assigned peak areas: suppression efficiency (read-through ÷ read-through + termination at the ncAA codon), incorporation fidelity (ncAA ÷ ncAA + near-cognate residue), intact ncAA yield and side-chain integrity, each with the areas it was computed from. Caveats are returned with the numbers: a His-tag placed after the ncAA codon means IMAC removed the terminated species, so suppression efficiency is an artefact of the purification; a terminated species outside the mass or charge range cannot be measured; a large unassigned fraction bounds every ratio.
10. **Isotopic distribution** — for the selected peak's assignment (or any expected species), the theoretical isotope profile at a chosen charge, drawn over the raw spectrum; peak width fitted to the data in that window (or set by resolving power), optional alignment, cosine agreement, mono / most-abundant / average masses; CSV and SVG export.
11. **Monoisotopic mode** — fits the theoretical isotope pattern (species formula, or averagine) to each resolved charge state of the raw spectrum; mono mass ± SD; annotation in ppm.
12. **Annotation** — each peak matched to expected species, alone or with known modifications/adducts (formula-based table + custom shifts; residue requirements enforced), plus ncAA side-chain reactions (boronic acid, azide, nitro, halides). Ranked by a penalised score (departures from the expected product, modification rarity, mass error) and labelled confident / tentative / unassigned. A decoy search (200 shifted masses) gives each assignment a chance-match probability p and a Benjamini–Hochberg q; confident calls need p ≤ 0.05. With resolved isotopes, an isotope-envelope check fits each candidate's own pattern to the raw data and excludes candidates more than 3σ off.
6a. **MagTran-style tools** — residual view (signal the fit leaves unexplained, with its share of the total), Gaussian fit of the visible mass range (Levenberg–Marquardt; independent or shared widths; centres, FWHM and area % per component), and linear m/z recalibration from reference m/z values (applied to every spectrum loaded afterwards in the session).
6b. **Background thread** — deconvolution runs in a Web Worker built from the page's own code, so the page stays responsive during long runs, batches and feature finding (falls back to running on the page where workers are blocked).
7b. **Adduct ladders** — recurring mass differences between peaks (4–600 Da), kept only if they occur more often than chance (Poisson test on all peak pairs) and not just a difference between two expected species; recurring steps are scored as common adducts. An optional **private adduct library** remembers ladders across files in the browser's local storage (export/import as JSON; nothing is uploaded); steps seen in ≥ 2 different files are treated as common.
13. **Quantification** — composition from peak areas of confident assignments (optionally tentative; ambiguous attributes counted as unassigned): % ncAA incorporation / misincorporation / truncation, % cleaved, Met processing, disulfides, modified vs unmodified (semi-quantitative: assumes equal ionisation).
14. **Comparison** — pin a result as reference and overlay or mirror another; paired peak table with Δ mass and Δ abundance.
15. **Batch** — select many `.raw` files or a folder: automatic elution window (or a fixed one), deconvolution and annotation per file; summary table, CSV, and a ZIP with per-file peaks, spectra and figures.
16. **Sessions and reports** — save/load a session (spectrum + every setting; re-runs exactly); one-click HTML report with figures, tables, composition and parameters.
17. **Export** — CSV (spectra, peaks with SD/mono/assignments, expected species, charge states, composition, comparison, charge map, TIC), journal-style SVG/PNG, JSON parameters.

Assignments from intact mass are hypotheses: isobaric alternatives cannot be distinguished and should be confirmed by MS/MS or orthogonal data.

## Isotope-resolved mode

Where the charge states show baseline-separated isotope peaks, the mass scale can be switched from average mass to **isotope-resolved (monoisotopic)**: each charge state is modelled as its whole isotope envelope on a grid of monoisotopic mass, so species a few daltons apart separate instead of merging into one broad peak, and assignment runs against monoisotopic masses at the ppm tolerance. Switching the mode raises the iterations, narrows the mass bin and shrinks the peak window, because a resolved grid converges slowly and an average-mass peak window would swallow neighbouring species.

## Offline use, and no third-party requests

The page loads its fonts and its structure drawer from this repository, not from a CDN, so opening it makes no request to any third party. `promass_ipma_offline.html` is a single self-contained file with every asset inlined: download it once and it runs with no network at all — useful next to an instrument that is off the network, and as something to archive alongside a paper. Both builds are produced by `src/build.py`; the offline one was verified with all network access blocked.

## Numbered sequence

The sequence box is followed by a numbered view, ten residues to a block, with ncAA sites marked, affinity tags shaded and cleavage points ruled; the header gives the length and the position of every ncAA site, and clicking a residue reports its number. Row length follows the available width, and **Expand** opens the same view full width at sixty residues per row with a column ruler. The residue under the text cursor is outlined as the sequence is edited.

## Custom ncAAs

An ncAA that is not in the list is defined by name plus the free amino acid as a SMILES, a formula or a bare mass. From a SMILES the page derives the residue formula, the monoisotopic mass, the isotope envelope, the structure drawing and the side-chain degradation products; from a formula, everything but the structure and the degradations; from a mass, an average mass and a statement that nothing else is available. Nothing is looked up online, and custom definitions travel inside a construct-library export.

## Construct library

Save the sequence, the ncAA at each site, the chromophore and every expected-species setting under a name, and load it back for the next run of the same protein. Stored in the browser; **Export** and **Import** move the library between machines or share it with a collaborator, and an import never overwrites a construct already saved under the same name. **Export all** and **Import all** move everything the browser holds — constructs, custom ncAA definitions and learned adduct ladders — in a single file. A construct stores a copy of the custom ncAAs it was saved with, but loading one merges rather than overwrites: a definition you corrected is kept, and the disagreement is reported.

**Reset settings** in section 3 puts every deconvolution setting back to its default; settings are otherwise remembered between visits.

## Algorithm

Charge-smoothed Richardson–Lucy iteration on a charge × mass grid ([Richardson 1972](https://doi.org/10.1364/JOSA.62.000055), [Lucy 1974](https://doi.org/10.1086/111605)), with smoothing along the charge axis following UniDec ([Marty et al. 2015](https://doi.org/10.1021/acs.analchem.5b00140)) to suppress harmonic solutions. Isotope distributions use the averagine model ([Senko et al. 1995](https://doi.org/10.1016/1044-0305%2895%2900017-8)); assignment p-values adapt target–decoy estimation ([Elias & Gygi 2007](https://doi.org/10.1038/nmeth1019)) with Benjamini–Hochberg q-values ([Benjamini & Hochberg 1995](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)). The user guide's [algorithm section](https://elwy-abdelkader.github.io/promass_ipma/docs/guide.html#method) has the full list and what each is used for.

## Figure axes

The zero-charge mass spectrum can plot its y axis either as relative intensity in per cent (the default) or normalised to 1 with the title **Intensity**. The choice applies to the on-screen figure and to the SVG and PNG exports, in both the screen and journal figure styles.

## Mass range

The default range is 4,000–60,000 Da at charges 3–80. **Fit range to sequence** sets it from the expected species instead, truncations included, and narrows the charge range to the states the acquired m/z window can actually hold; a warning appears whenever an expected species falls outside the current range.

## Reference spectrum

`reference/` holds a simulated spectrum whose composition is declared rather than measured, so a pipeline can be told it is wrong rather than merely different: full-length protein with the ncAA, termination at the amber codon, two near-cognate misincorporations, a reacted ncAA side chain, a ragged truncation, a sodium adduct and a gluconoylated form, with the expected metrics and pass criteria in `ground_truth.json` and a generator that rebuilds the file byte for byte. It reports both the composition it was built from and the fraction of each species that the acquired m/z range actually contains, since a light truncation product loses far more of its charge envelope than a large one.

## Licence
Apache License 2.0 (see `LICENSE`).

## Third-party notice
The `.raw` reading code is a JavaScript port of parts of **OpenTFRaw** (https://github.com/Sigilweaver/OpenTFRaw), Apache License 2.0. See `NOTICE`.
Thermo, Xcalibur and Orbitrap are trademarks of Thermo Fisher Scientific; this project is not affiliated with or endorsed by Thermo Fisher Scientific.

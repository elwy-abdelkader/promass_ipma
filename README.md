# ProMass + IPMA

Sequence-to-mass calculation and intact protein MS analysis in one browser page, with automatic peak annotation.
Everything runs client-side; data never leave the browser.

**Live:** https://elwy-abdelkader.github.io/promass_ipma/

## Workflow
1. **Sequence** — paste the construct; mark non-canonical amino acid (ncAA) sites with `X` and pick the ncAA for each (72 built in, plus custom). Reports length, pI, ε280, elemental formula, and expected average and monoisotopic masses (computed from elemental formulas; ncAA formulas derived from their SMILES).
2. **Expected species** — N-terminal Met retained / removed / removed + acetylated (E. coli MetAP rule for the default), 0…n disulfides, fluorescent-protein chromophore maturation (GFP-type −H₂O −2H; red DsRed/mCherry-type −H₂O −4H; immature and dehydrated intermediates; red-chromophore acylimine hydrolysis fragments; custom shift; triad found automatically), ncAA incorporated vs misincorporated natural residue vs truncation at the ncAA site, uncleaved vs protease-cleaved product (TEV, HRV 3C, thrombin, factor Xa, enterokinase; product = fragment without His₆), ragged N- and C-terminal truncations (proteolysis; up to 20 residues from each end by default, never into the chromophore).
3. **Spectrum** — open a Thermo `.raw` file directly (RAW v64/v66, profile MS1; independent JavaScript decoder, no Thermo software), or an **mzML / mzXML** file from any vendor (indexed or not, `.gz` accepted; 32/64-bit, zlib, MS-Numpress linear/pic/slof; centroided spectra are rendered as Gaussian peaks), and select the elution window on the TIC, or paste a text spectrum. Bruker, Waters, Agilent, SCIEX and Shimadzu data: convert with ProteoWizard msConvert to mzML, MS1, profile mode (no peak picking).
   **LC features** — optionally find every species across the run: RT segments are deconvolved and masses linked into mass × RT features; each feature gets an extracted-ion chromatogram from the raw scans (its clean charge states summed, background subtracted) with apex, half-height elution window, S/N and % of total. The strongest features (default 6) are confirmed by re-deconvolving their own window at the full settings; features not found there as a real, non-harmonic peak are hidden. Click a feature to analyse its window.
4. **Deconvolution** — charge-smoothed Richardson–Lucy to neutral average mass; apex and intensity-weighted average mass per peak.
5. **Error bars** — independent mass from every charge state (centroid of the measured signal), reported as mean ± SD (n), with robust outlier flagging of charge states affected by overlapping species.
6. **Isotopic distribution** — for the selected peak's assignment (or any expected species), the theoretical isotope profile at a chosen charge, drawn over the raw spectrum; peak width fitted to the data in that window (or set by resolving power), optional alignment, cosine agreement, mono / most-abundant / average masses; CSV and SVG export.
6. **Monoisotopic mode** — fits the theoretical isotope pattern (species formula, or averagine) to each resolved charge state of the raw spectrum; mono mass ± SD; annotation in ppm.
7. **Annotation** — each peak matched to expected species, alone or with known modifications/adducts (formula-based table + custom shifts; residue requirements enforced), plus ncAA side-chain reactions (boronic acid, azide, nitro, halides). Ranked by a penalised score (departures from the expected product, modification rarity, mass error) and labelled confident / tentative / unassigned. A decoy search (200 shifted masses) gives each assignment a chance-match probability p and a Benjamini–Hochberg q; confident calls need p ≤ 0.05. With resolved isotopes, an isotope-envelope check fits each candidate's own pattern to the raw data and excludes candidates more than 3σ off.
6a. **MagTran-style tools** — residual view (signal the fit leaves unexplained, with its share of the total), Gaussian fit of the visible mass range (Levenberg–Marquardt; independent or shared widths; centres, FWHM and area % per component), and linear m/z recalibration from reference m/z values (applied to every spectrum loaded afterwards in the session).
6b. **Background thread** — deconvolution runs in a Web Worker built from the page's own code, so the page stays responsive during long runs, batches and feature finding (falls back to running on the page where workers are blocked).
7b. **Adduct ladders** — recurring mass differences between peaks (4–600 Da), kept only if they occur more often than chance (Poisson test on all peak pairs) and not just a difference between two expected species; recurring steps are scored as common adducts. An optional **private adduct library** remembers ladders across files in the browser's local storage (export/import as JSON; nothing is uploaded); steps seen in ≥ 2 different files are treated as common.
8. **Quantification** — composition from peak areas of confident assignments (optionally tentative; ambiguous attributes counted as unassigned): % ncAA incorporation / misincorporation / truncation, % cleaved, Met processing, disulfides, modified vs unmodified (semi-quantitative: assumes equal ionisation).
9. **Comparison** — pin a result as reference and overlay or mirror another; paired peak table with Δ mass and Δ abundance.
10. **Batch** — select many `.raw` files or a folder: automatic elution window (or a fixed one), deconvolution and annotation per file; summary table, CSV, and a ZIP with per-file peaks, spectra and figures.
11. **Sessions and reports** — save/load a session (spectrum + every setting; re-runs exactly); one-click HTML report with figures, tables, composition and parameters.
12. **Export** — CSV (spectra, peaks with SD/mono/assignments, expected species, charge states, composition, comparison, charge map, TIC), journal-style SVG/PNG, JSON parameters.

Assignments from intact mass are hypotheses: isobaric alternatives cannot be distinguished and should be confirmed by MS/MS or orthogonal data.

## Licence
Apache License 2.0 (see `LICENSE`).

## Third-party notice
The `.raw` reading code is a JavaScript port of parts of **OpenTFRaw** (https://github.com/Sigilweaver/OpenTFRaw), Apache License 2.0. See `NOTICE`.
Thermo, Xcalibur and Orbitrap are trademarks of Thermo Fisher Scientific; this project is not affiliated with or endorsed by Thermo Fisher Scientific.

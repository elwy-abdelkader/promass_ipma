# ProMass + IPMA

Sequence-to-mass calculation and intact protein MS analysis in one browser page, with automatic peak annotation.
Everything runs client-side; data never leave the browser.

**Live:** https://elwy-abdelkader.github.io/promass_ipma/

## Workflow
1. **Sequence** — paste the construct; mark non-canonical amino acid (ncAA) sites with `X` and pick the ncAA for each (72 built in, plus custom). Reports length, pI, ε280, elemental formula, and expected average and monoisotopic masses (computed from elemental formulas; ncAA formulas derived from their SMILES).
2. **Expected species** — N-terminal Met retained / removed / removed + acetylated (E. coli MetAP rule for the default), 0…n disulfides, fluorescent-protein chromophore maturation (GFP-type −H₂O −2H; red DsRed/mCherry-type −H₂O −4H; immature and dehydrated intermediates; red-chromophore acylimine hydrolysis fragments; custom shift; triad found automatically), ncAA incorporated vs misincorporated natural residue vs truncation at the ncAA site, uncleaved vs protease-cleaved product (TEV, HRV 3C, thrombin, factor Xa, enterokinase; product = fragment without His₆).
3. **Spectrum** — open a Thermo `.raw` file directly (RAW v64/v66, profile MS1; independent JavaScript decoder, no Thermo software) and select the elution window on the TIC, or paste a text spectrum.
4. **Deconvolution** — charge-smoothed Richardson–Lucy to neutral average mass; apex and intensity-weighted average mass per peak.
5. **Error bars** — independent mass from every charge state (centroid of the measured signal), reported as mean ± SD (n), with robust outlier flagging of charge states affected by overlapping species.
6. **Monoisotopic mode** — fits the theoretical isotope pattern (species formula, or averagine) to each resolved charge state of the raw spectrum; mono mass ± SD; annotation in ppm.
7. **Annotation** — each peak matched to expected species, alone or with known modifications/adducts (formula-based table + custom shifts), ranked by fewest modifications, then closeness to the expected product, then error.
8. **Quantification** — composition from peak areas: % ncAA incorporation / misincorporation / truncation, % cleaved, Met processing, disulfides, modified vs unmodified (semi-quantitative: assumes equal ionisation).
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

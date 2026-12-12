# ProMass + IPMA

Sequence-to-mass calculation and intact protein MS analysis in one browser page, with automatic peak annotation.
Everything runs client-side; data never leave the browser.

**Live:** https://elwy-abdelkader.github.io/promass_ipma/

## Workflow
1. **Sequence** — paste the construct; mark non-canonical amino acid (ncAA) sites with `X` and pick the ncAA for each (72 built in, plus custom). Reports length, pI, ε280 and the expected average mass.
2. **Expected species** — generated automatically: N-terminal Met retained / removed / removed + acetylated (E. coli MetAP rule for the default), 0…n disulfides, ncAA incorporated vs misincorporated natural residue vs truncation at the ncAA site, and uncleaved vs protease-cleaved product (TEV, HRV 3C, thrombin, factor Xa, enterokinase; product = fragment without His₆).
3. **Spectrum** — open a Thermo `.raw` file directly (RAW v64/v66, profile MS1; independent JavaScript decoder, no Thermo software) and select the elution window on the TIC, or paste a text spectrum.
4. **Deconvolution** — charge-smoothed Richardson–Lucy to neutral average mass; apex and intensity-weighted average mass per peak.
5. **Annotation** — each peak is matched to the expected species, alone or with known modifications/adducts (average-mass table + custom shifts), ranked by fewest modifications, then closeness to the expected product, then error.
6. **Export** — CSV (spectra, peaks with assignments, expected species, charge map, TIC), journal-style SVG/PNG figures, JSON parameters.

Assignments from intact mass are hypotheses: isobaric alternatives cannot be distinguished and should be confirmed by MS/MS or orthogonal data.

## Licence
Apache License 2.0 (see `LICENSE`).

## Third-party notice
The `.raw` reading code is a JavaScript port of parts of **OpenTFRaw** (https://github.com/Sigilweaver/OpenTFRaw), Apache License 2.0. See `NOTICE`.
Thermo, Xcalibur and Orbitrap are trademarks of Thermo Fisher Scientific; this project is not affiliated with or endorsed by Thermo Fisher Scientific.

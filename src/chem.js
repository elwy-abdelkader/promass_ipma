// ===== Chemistry: elements, formulas, SMILES → formula, isotope patterns =====
// Isotope masses and abundances: IUPAC/NIST representative values.
const ELEM = {
  H: [[1.00782503207, 0.999885], [2.0141017778, 0.000115]],
  C: [[12, 0.9893], [13.0033548378, 0.0107]],
  N: [[14.0030740048, 0.99636], [15.0001088982, 0.00364]],
  O: [[15.99491461956, 0.99757], [16.99913170, 0.00038], [17.9991610, 0.00205]],
  S: [[31.97207100, 0.9499], [32.97145876, 0.0075], [33.96786690, 0.0425], [35.96708076, 0.0001]],
  P: [[30.97376163, 1]], F: [[18.99840322, 1]], I: [[126.904473, 1]],
  Cl: [[34.96885268, 0.7576], [36.96590259, 0.2424]],
  Br: [[78.9183371, 0.5069], [80.9162906, 0.4931]],
  Se: [[73.9224764, 0.0089], [75.9192136, 0.0937], [76.9199140, 0.0763], [77.9173091, 0.2377], [79.9165213, 0.4961], [81.9166994, 0.0873]],
  B: [[10.0129370, 0.199], [11.0093054, 0.801]],
  Si: [[27.9769265325, 0.92223], [28.976494700, 0.04685], [29.97377017, 0.03092]],
  Na: [[22.9897692809, 1]],
  K: [[38.96370668, 0.932581], [39.96399848, 0.000117], [40.96182576, 0.067302]],
  Ni: [[57.9353429, 0.680769], [59.9307864, 0.262231], [60.9310560, 0.011399], [61.9283451, 0.036345], [63.9279660, 0.009256]],
  Zn: [[63.9291422, 0.4917], [65.9260334, 0.2773], [66.9271273, 0.0404], [67.9248442, 0.1845], [69.9253193, 0.0061]], // IUPAC 2013
  Cu: [[62.9295975, 0.6915], [64.9277895, 0.3085]],
  Ca: [[39.96259098, 0.96941], [41.95861801, 0.00647], [42.9587666, 0.00135], [43.9554818, 0.02086], [45.9536926, 0.00004], [47.952534, 0.00187]],
  Mg: [[23.985041700, 0.7899], [24.98583692, 0.1000], [25.982592929, 0.1101]],
  Fe: [[53.9396105, 0.05845], [55.9349375, 0.91754], [56.9353940, 0.02119], [57.9332756, 0.00282]],
  Co: [[58.9331950, 1]], Mn: [[54.9380451, 1]]
};
const MONO = {}, AVG = {};
for (const [e, iso] of Object.entries(ELEM)) { MONO[e] = iso.reduce((a, b) => b[1] > 0 && (a === null || b[0] < a) ? b[0] : a, null); let s = 0, w = 0; for (const [m, p] of iso) { s += m * p; w += p; } AVG[e] = s / w; }
// lightest isotope is the monoisotopic one for every element listed except where it's rare (convention: most abundant lightest); keep lightest
const ELECTRON = 0.00054857990946;

function parseFormula(str) { // "C6H12O6", "C2H-1Na", "H-2"
  const f = {}; const re = /([A-Z][a-z]?)(-?\d*)/g; let m, any = false;
  while ((m = re.exec(str))) { if (!m[0]) break; if (!(m[1] in ELEM)) throw new Error('Unknown element ' + m[1]); f[m[1]] = (f[m[1]] || 0) + (m[2] === '' ? 1 : m[2] === '-' ? -1 : +m[2]); any = true; }
  if (!any) throw new Error('Empty formula'); return f;
}
function fAdd(a, b, k = 1) { const o = { ...a }; for (const e in b) { o[e] = (o[e] || 0) + k * b[e]; if (!o[e]) delete o[e]; } return o; }
function fMono(f) { let m = 0; for (const e in f) m += MONO[e] * f[e]; return m; }
function fAvg(f) { let m = 0; for (const e in f) m += AVG[e] * f[e]; return m; }
function fStr(f) { const order = ['C', 'H', 'N', 'O', 'S', 'P', 'Se']; const ks = Object.keys(f).sort((a, b) => { const ia = order.indexOf(a), ib = order.indexOf(b); return (ia < 0 ? 99 : ia) - (ib < 0 ? 99 : ib) || a.localeCompare(b); }); return ks.map(e => e + (f[e] === 1 ? '' : f[e])).join(''); }

// SMILES → molecular formula (organic subset + bracket atoms; implicit H from default valences;
// aromatic atoms: used valence = Σ non-aromatic bond orders + n(aromatic bonds) + 1)
function smilesFormula(smi) {
  const VAL = { B: [3], C: [4], N: [3, 5], O: [2], P: [3, 5], S: [2, 4, 6], F: [1], Cl: [1], Br: [1], I: [1] };
  const atoms = [], stack = [], ring = {}; let prev = -1, bond = 1, explicit = false, i = 0;
  const link = (a, b, ord) => { for (const x of [a, b]) { if (ord === 1.5) atoms[x].na++; else atoms[x].s += ord; } };
  const add = (el, arom, h, br) => {
    atoms.push({ el, arom, h, br, na: 0, s: 0 }); const id = atoms.length - 1;
    if (prev >= 0) link(prev, id, explicit ? (bond === 1.5 ? 1.5 : bond) : (arom && atoms[prev].arom ? 1.5 : 1));
    prev = id; bond = 1; explicit = false;
  };
  while (i < smi.length) {
    const c = smi[i];
    if (c === '(') { stack.push(prev); i++; continue; }
    if (c === ')') { prev = stack.pop(); i++; continue; }
    if (c === '-' || c === '=' || c === '#' || c === ':') { bond = { '-': 1, '=': 2, '#': 3, ':': 1.5 }[c]; explicit = true; i++; continue; }
    if (c === '/' || c === '\\') { i++; continue; }
    if (c === '.') { prev = -1; i++; continue; }
    if (c === '[') {
      const j = smi.indexOf(']', i), t = smi.slice(i + 1, j); i = j + 1;
      const m = t.match(/^(\d*)([A-Z][a-z]?|[a-z]{1,2})(@*)(H\d*)?/);
      if (!m) throw new Error('Bad bracket atom [' + t + ']');
      let el = m[2], arom = false; if (el[0] === el[0].toLowerCase()) { arom = true; el = el[0].toUpperCase() + el.slice(1); }
      add(el, arom, m[4] ? (m[4] === 'H' ? 1 : +m[4].slice(1)) : 0, true); continue;
    }
    if (/\d/.test(c) || c === '%') {
      let num; if (c === '%') { num = smi.slice(i + 1, i + 3); i += 3; } else { num = c; i++; }
      if (ring[num]) { const r = ring[num]; const ord = explicit ? bond : (r.explicit ? r.bond : (atoms[r.a].arom && atoms[prev].arom ? 1.5 : 1)); link(r.a, prev, ord); delete ring[num]; }
      else ring[num] = { a: prev, bond, explicit };
      bond = 1; explicit = false; continue;
    }
    const two = smi.slice(i, i + 2);
    if (two === 'Cl' || two === 'Br') { add(two, false, null, false); i += 2; continue; }
    if ('BCNOPSFI'.includes(c)) { add(c, false, null, false); i++; continue; }
    if ('bcnops'.includes(c)) { add(c.toUpperCase(), true, null, false); i++; continue; }
    throw new Error('Unsupported SMILES character "' + c + '"');
  }
  const f = {};
  for (const a of atoms) {
    f[a.el] = (f[a.el] || 0) + 1;
    let h = a.h;
    if (!a.br) {
      const vals = VAL[a.el] || [0];
      if (a.arom) { const used = a.s + a.na + 1; h = used <= vals[0] ? vals[0] - used : 0; }
      else { const used = a.s, v = vals.find(x => x >= used); h = v === undefined ? 0 : v - used; }
    }
    if (h) f.H = (f.H || 0) + h;
  }
  return f;
}

// Aggregated isotope distribution (peaks at nominal shifts k with intensity-weighted exact masses)
function isotopePattern(f, maxPeaks = 200, cut = 1e-9) {
  let P = [1], M = [0]; // P[k]: probability, M[k]: probability-weighted mass
  const conv = (A, Am, B, Bm) => { const n = Math.min(A.length + B.length - 1, maxPeaks), P2 = new Float64Array(n), M2 = new Float64Array(n); for (let i = 0; i < A.length; i++) { if (A[i] < cut) continue; for (let j = 0; j < B.length && i + j < n; j++) { const p = A[i] * B[j]; P2[i + j] += p; M2[i + j] += Am[i] * B[j] + Bm[j] * A[i]; } } return [Array.from(P2), Array.from(M2)]; };
  for (const e in f) {
    let n = f[e]; if (n < 0) throw new Error('Negative atom count for ' + e); if (!n) continue;
    const iso = ELEM[e], base = Math.round(iso[0][0]);
    const len = Math.round(iso[iso.length - 1][0]) - base + 1;
    let eP = new Array(len).fill(0), eM = new Array(len).fill(0);
    for (const [m, p] of iso) { const k = Math.round(m) - base; eP[k] += p; eM[k] += p * m; }
    // power by squaring
    let rP = [1], rM = [0], bP = eP, bM = eM;
    while (n > 0) { if (n & 1) [rP, rM] = conv(rP, rM, bP, bM); n >>= 1; if (n) [bP, bM] = conv(bP, bM, bP, bM); }
    [P, M] = conv(P, M, rP, rM);
  }
  const out = []; let tot = 0; for (const p of P) tot += p;
  for (let k = 0; k < P.length; k++) if (P[k] > 1e-7) out.push({ k, p: P[k] / tot, m: M[k] / P[k] });
  return out;
}

// Averagine formula for a given average mass (Senko et al. 1995)
function averagine(avgMass) {
  const unit = { C: 4.9384, H: 7.7583, N: 1.3577, O: 1.4773, S: 0.0417 }, uAvg = fAvg(unit), n = avgMass / uAvg;
  const f = {}; for (const e in unit) f[e] = Math.round(unit[e] * n);
  f.H += Math.round((avgMass - fAvg(f)) / AVG.H); if (f.H < 0) f.H = 0;
  return f;
}

// Residue formulas (residue = amino acid − H2O)
const RES_F = {
  G: 'C2H3NO', A: 'C3H5NO', S: 'C3H5NO2', P: 'C5H7NO', V: 'C5H9NO', T: 'C4H7NO2', C: 'C3H5NOS', L: 'C6H11NO', I: 'C6H11NO',
  N: 'C4H6N2O2', D: 'C4H5NO3', Q: 'C5H8N2O2', K: 'C6H12N2O', E: 'C5H7NO3', M: 'C5H9NOS', H: 'C6H7N3O', F: 'C9H9NO',
  R: 'C6H12N4O', Y: 'C9H9NO2', W: 'C11H10N2O'
};
const RESF = {}; for (const k in RES_F) RESF[k] = parseFormula(RES_F[k]);
const F_H2O = parseFormula('H2O');

// Modification formulas (delta). Metals bound: element − n·H.
const MOD_F = {
  'Na adduct (+Na −H)': 'NaH-1', 'K adduct (+K −H)': 'KH-1', 'NH4 adduct': 'NH3', 'Phosphate adduct (H3PO4)': 'H3PO4', 'Sulfate adduct (H2SO4)': 'H2SO4',
  'TFA adduct': 'C2HF3O2', 'Acetonitrile adduct': 'C2H3N', 'Oxidation (+O)': 'O', 'Deamidation (N/Q→D/E)': 'H-1N-1O', 'Disulfide bond (−2H)': 'H-2',
  'Water loss': 'H-2O-1', 'Ammonia loss / succinimide': 'H-3N-1', 'Pyro-Glu from N-term Gln': 'H-3N-1', 'Pyro-Glu from N-term Glu': 'H-2O-1',
  'Carbamylation (urea)': 'CHNO', 'Formylation': 'CO', 'Carbamidomethyl (IAA)': 'C2H3NO', 'N-ethylmaleimide': 'C6H7NO2', 'β-mercaptoethanol adduct': 'C2H4OS',
  'DTT adduct': 'C4H8O2S2', 'Nitration': 'H-1NO2', 'N-terminal Met removal': 'C-5H-9N-1O-1S-1', 'Met removal + N-acetylation': 'C-3H-7N-1S-1',
  'Gluconoylation (His-tag, E. coli)': 'C6H10O6', 'Phosphogluconoylation (His-tag, E. coli)': 'C6H11O9P', 'N-formyl-Met retained': 'CO',
  'Acetylation': 'C2H2O', 'Methylation': 'CH2', 'Dimethylation': 'C2H4', 'Trimethylation': 'C3H6', 'Phosphorylation': 'HPO3', 'Sulfation': 'SO3',
  'Hexose (glycation / Hex)': 'C6H10O5', 'HexNAc': 'C8H13NO5', 'NeuAc (sialic acid)': 'C11H17NO8', 'Cysteinylation': 'C3H5NO2S', 'Glutathionylation': 'C10H15N3O6S',
  'Myristoylation': 'C14H26O', 'Palmitoylation': 'C16H30O', 'Farnesylation': 'C15H24', 'Geranylgeranylation': 'C20H32', 'Lipoylation': 'C8H12OS2',
  'Biotinylation': 'C10H14N2O2S', 'GlyGly (ubiquitin remnant)': 'C4H6N2O2', 'ADP-ribosylation': 'C15H21N5O13P2', 'Citrullination': 'H-1N-1O', 'C-terminal amidation': 'HNO-1',
  'Ni²⁺ (−2H)': 'NiH-2', 'Zn²⁺ (−2H)': 'ZnH-2', 'Cu²⁺ (−2H)': 'CuH-2', 'Ca²⁺ (−2H)': 'CaH-2', 'Mg²⁺ (−2H)': 'MgH-2', 'Fe³⁺ (−3H)': 'FeH-3', 'Co²⁺ (−2H)': 'CoH-2', 'Mn²⁺ (−2H)': 'MnH-2'
};
function attachModFormulas(mods) { for (const m of mods) { const s = MOD_F[m.n]; if (s) { m.f = parseFormula(s); m.dm = fMono(m.f); m.d = +fAvg(m.f).toFixed(4); } } return mods; }
// ncAA residue formula from SMILES of the free amino acid (null if unknown)
// A user-defined ncAA is registered here, so everything that works from a structure — monoisotopic
// mass, the isotope envelope, the drawing, the side-chain degradation products — works for it too.
const CUSTOM_NCAA = {};
function customNcaaSmiles(name) { const c = CUSTOM_NCAA[name]; return c && c.smiles || null; }
function ncaaResidueFormula(name) { const c = CUSTOM_NCAA[name]; if (c && c.f) return c.f;
  const smi = (typeof SMILES_DB !== 'undefined') && SMILES_DB[name]; if (!smi) return null; try { return fAdd(smilesFormula(smi), F_H2O, -1); } catch { return null; } }

if (typeof module !== 'undefined') module.exports = { ncaaResidueFormula, CUSTOM_NCAA, customNcaaSmiles, ELEM, MONO, AVG, parseFormula, fAdd, fMono, fAvg, fStr, smilesFormula, isotopePattern, averagine, RESF, F_H2O, MOD_F, attachModFormulas };

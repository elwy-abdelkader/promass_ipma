// ===== Deconvolution core (shared by page and Node tests) =====
const PROTON = 1.007276467;
const ISO_DM = 1.00235; // averagine mean isotope spacing (Da)

function parseSpectrum(text) {
  const pts = [];
  for (const line of text.split(/\r?\n/)) {
    const t = line.trim();
    if (!t) continue;
    const toks = t.split(/[\s,;]+/);
    const nums = [];
    for (const s of toks) {
      if (s === '') continue;
      const v = Number(s);
      if (Number.isFinite(v)) nums.push(v); else if (nums.length) break;
    }
    if (nums.length >= 2 && nums[0] > 0 && nums[1] >= 0 && toks.length >= 2) pts.push([nums[0], nums[1]]);
  }
  pts.sort((a, b) => a[0] - b[0]);
  const mz = [], y = [];
  for (const [a, b] of pts) {
    if (mz.length && a === mz[mz.length - 1]) { y[y.length - 1] += b; continue; }
    mz.push(a); y.push(b);
  }
  return { mz: Float64Array.from(mz), y: Float64Array.from(y) };
}

function medianSpacing(mz) {
  const n = mz.length; if (n < 2) return 0;
  const d = [];
  const stride = Math.max(1, Math.floor(n / 5000));
  for (let i = 0; i + 1 < n; i += stride) d.push(mz[i + 1] - mz[i]);
  d.sort((a, b) => a - b);
  return d[d.length >> 1];
}

function gaussSmooth(y, sigPts) {
  if (!(sigPts > 0.3)) return y;
  const r = Math.ceil(4 * sigPts), k = new Float64Array(2 * r + 1);
  let s = 0;
  for (let i = -r; i <= r; i++) { k[i + r] = Math.exp(-0.5 * (i / sigPts) ** 2); s += k[i + r]; }
  for (let i = 0; i < k.length; i++) k[i] /= s;
  const n = y.length, out = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    let a = 0, w = 0;
    const lo = Math.max(0, i - r), hi = Math.min(n - 1, i + r);
    for (let j = lo; j <= hi; j++) { a += y[j] * k[j - i + r]; w += k[j - i + r]; }
    out[i] = a / w;
  }
  return out;
}

// sliding-window min (van Herk / Gil-Werman style via deque)
function slideMin(y, w) {
  const n = y.length, out = new Float64Array(n), dq = new Int32Array(n);
  let h = 0, t = 0;
  for (let i = 0; i < n + w; i++) {
    if (i < n) { while (t > h && y[dq[t - 1]] >= y[i]) t--; dq[t++] = i; }
    const c = i - w; // center index
    if (c >= 0) { while (dq[h] < c - w) h++; out[c] = y[dq[h]]; }
  }
  return out;
}
function slideMax(y, w) {
  const neg = y.map(v => -v);
  return slideMin(neg, w).map(v => -v);
}

// Crop, resample to uniform grid, smooth, baseline, normalise
function preprocess(mz, y, o) {
  const lo0 = Math.max(o.mzMin || mz[0], mz[0]);
  const hi0 = Math.min(o.mzMax || mz[mz.length - 1], mz[mz.length - 1]);
  if (!(hi0 > lo0)) throw new Error('Empty m/z range after cropping.');
  const step = o.step;
  const n = Math.floor((hi0 - lo0) / step) + 1;
  if (n > 3e6) throw new Error('Resampled grid too large (' + n + ' points). Increase the grid step or narrow the m/z range.');
  const x = new Float64Array(n), sum = new Float64Array(n), cnt = new Uint32Array(n);
  for (let i = 0; i < n; i++) x[i] = lo0 + i * step;
  for (let i = 0; i < mz.length; i++) {
    const k = Math.round((mz[i] - lo0) / step);
    if (k >= 0 && k < n) { sum[k] += y[i]; cnt[k]++; }
  }
  let out = new Float64Array(n);
  let p = 0;
  for (let i = 0; i < n; i++) {
    if (cnt[i]) { out[i] = sum[i] / cnt[i]; continue; }
    const xv = x[i];
    while (p + 1 < mz.length && mz[p + 1] < xv) p++;
    if (p + 1 >= mz.length) { out[i] = y[mz.length - 1]; continue; }
    const t = (xv - mz[p]) / (mz[p + 1] - mz[p]);
    out[i] = y[p] + Math.min(1, Math.max(0, t)) * (y[p + 1] - y[p]);
  }
  if (o.smoothFWHM > 0) out = gaussSmooth(out, o.smoothFWHM / 2.354820045 / step);
  let base = null;
  if (o.baselineWidth > 0) {
    const w = Math.max(1, Math.round(o.baselineWidth / step / 2));
    base = gaussSmooth(slideMax(slideMin(out, w), w), w / 2);
    for (let i = 0; i < n; i++) out[i] = out[i] - base[i];
  }
  let mx = 0;
  for (let i = 0; i < n; i++) { if (out[i] < 0) out[i] = 0; if (out[i] > mx) mx = out[i]; }
  if (!(mx > 0)) throw new Error('No signal in the selected m/z range.');
  for (let i = 0; i < n; i++) out[i] /= mx;
  return { x, y: out, step, scale: mx };
}

// Estimate FWHM (m/z) of the tallest peak in processed data
function estimateFWHM(x, y) {
  let k = 0;
  for (let i = 1; i < y.length; i++) if (y[i] > y[k]) k = i;
  const h = y[k] / 2;
  let l = k, r = k;
  while (l > 0 && y[l] > h) l--;
  while (r < y.length - 1 && y[r] > h) r++;
  const xl = x[l] + (h - y[l]) / (y[l + 1] - y[l] || 1) * (x[l + 1] - x[l]);
  const xr = x[r - 1] + (y[r - 1] - h) / (y[r - 1] - y[r] || 1) * (x[r] - x[r - 1]);
  return { fwhm: xr - xl, at: x[k] };
}

// ---- Engine: 2-D (charge x mass) Richardson-Lucy with charge-state smoothing ----
function createEngine(x, y, p) {
  const B = Math.floor((p.massMax - p.massMin) / p.massStep) + 1;
  const Z = p.zMax - p.zMin + 1;
  if (!(B > 1) || !(Z > 0)) throw new Error('Check mass and charge ranges.');
  const N = x.length, x0 = x[0], dx = x[1] - x[0], xN = x[N - 1];
  const sig = p.fwhm / 2.354820045, R = 3 * sig;
  const LR = 128, lut = new Float64Array(3 * LR + 3);
  for (let i = 0; i < lut.length; i++) lut[i] = i <= 3 * LR ? Math.exp(-0.5 * (i / LR) ** 2) : 0;
  const sc = dx / sig * LR; // index-units -> lut index
  // Isotope-resolved mode: the grid is over MONOISOTOPIC mass and each cell's kernel is the whole
  // isotope envelope, not one Gaussian. On resolved data this is the correct forward model, and it
  // separates species that merge once their envelopes are collapsed into an average-mass peak.
  const iso = !!p.isoRes;
  let pats = null, patTop = null;
  if (iso) {
    pats = new Array(B); patTop = new Int32Array(B);
    for (let j = 0; j < B; j++) {
      const mono = p.massMin + j * p.massStep, lam = mono / 111.1254 * 0.0555, d = poissonDist(lam);
      let mx = 0, at = 0;
      for (let t = 0; t < d.length; t++) if (d[t] > mx) { mx = d[t]; at = t; }
      // keep the peaks that carry the envelope; the tails cost work and add nothing
      let last = d.length - 1; while (last > at && d[last] < mx * 0.01) last--;
      let first = 0; while (first < at && d[first] < mx * 0.01) first++;
      const w = new Float64Array(last - first + 1);
      for (let t = first; t <= last; t++) w[t - first] = d[t] / mx;
      pats[j] = { w, first };            // first = index of the lightest isotope kept
      patTop[j] = at - first;
    }
  }
  const M = Z * B;
  // An impossible job has to be refused before the kernel is built, not after: building it is the
  // expensive part, and a check that comes later leaves the page apparently stuck on "Preparing".
  const CAP = 4e7;
  if (iso) {
    // Resolved mode models separate isotope peaks. Where the measured peaks are wider than the
    // isotope spacing there are no separate peaks to model, whatever the mass range, so say that
    // rather than letting the user chase the settings.
    const sp0 = ISO_DM / p.zMin;                       // widest spacing, at the lowest charge
    if (p.fwhm > 0.8 * sp0) throw new Error(`Isotope-resolved mode needs a spectrum whose isotope peaks are separated, and this one's are not: the peak width is ${p.fwhm} m/z against an isotope spacing of ${sp0.toFixed(3)} m/z at charge ${p.zMin} and ${(ISO_DM / p.zMax).toFixed(3)} m/z at charge ${p.zMax}. Use Average mass for this data. (If the peak width is simply stale, press "Estimate from data" first.)`);
  }
  if (iso) {
    const midPat = pats[Math.floor(B / 2)].w.length, zMid = (p.zMin + p.zMax) / 2;
    const perCell = (midPat - 1) * (ISO_DM / zMid / dx) + 2 * R / dx;
    if (M * perCell > CAP * 8) throw new Error(`Isotope-resolved deconvolution of ${Math.round((p.massMax - p.massMin) / 1000)} kDa at a ${p.massStep} Da bin over charges ${p.zMin}-${p.zMax} is far too large to compute. Press "Fit range to sequence", or narrow the mass range by hand, and keep the charge range to the states this sample actually shows.`);
  }
  const lo = new Int32Array(M).fill(-1), hi = new Int32Array(M), ci = new Float64Array(M);
  const colsum = new Float64Array(M), inR = new Uint8Array(M), act = new Uint8Array(M);
  let ymax = 0; for (let i = 0; i < N; i++) if (y[i] > ymax) ymax = y[i];
  let work = 0;
  for (let zi = 0; zi < Z; zi++) {
    const z = p.zMin + zi;
    for (let j = 0; j < B; j++) {
      const m = p.massMin + j * p.massStep;
      const pw = iso ? pats[j].w : null, dIdx = iso ? ISO_DM / z / dx : 0;
      // c is the lightest kept isotope; in average-mass mode it is the peak itself
      const c = (m + (iso ? pats[j].first * ISO_DM : 0) + z * PROTON) / z;
      const cTop = iso ? c + patTop[j] * ISO_DM / z : c;   // the most abundant isotope
      if (cTop < x0 || cTop > xN) continue;
      const e = zi * B + j;
      inR[e] = 1;
      const cIdx = (c - x0) / dx;
      // the prefilter must look where the signal is: for a large protein the monoisotopic peak is
      // a fraction of a per cent of the envelope, and testing there would reject every real cell
      if (p.thresh > 0) { const ti = Math.round((cTop - x0) / dx); if (ti < 0 || ti >= N || y[ti] < p.thresh * ymax) continue; }
      const span = iso ? (pw.length - 1) * dIdx : 0;
      let a = Math.max(0, Math.ceil((c - R - x0) / dx)), b = Math.min(N - 1, Math.floor((c + span * dx + R - x0) / dx));
      if (b < a) { a = b = Math.round(cIdx); }
      let s = 0;
      for (let k = a; k <= b; k++) {
        if (!iso) { s += lut[Math.min(lut.length - 1, Math.round(Math.abs(k - cIdx) * sc))]; continue; }
        let v = 0;
        for (let t = 0; t < pw.length; t++) { const d2 = Math.abs(k - (cIdx + t * dIdx)) * sc; if (d2 < lut.length - 1) v += pw[t] * lut[Math.round(d2)]; }
        s += v;
      }
      if (!(s > 0)) continue;
      lo[e] = a; hi[e] = b; ci[e] = cIdx; colsum[e] = s; act[e] = 1; work += b - a + 1;
      if (iso && work > CAP) throw new Error('Isotope-resolved deconvolution of this range would be too slow. Press "Fit range to sequence", raise the mass bin, or narrow the charge range.');
    }
  }
  // cache kernel weights when affordable (Float32, <= ~160 MB)
  let W = null, off = null;
  if (work <= 4e7) {
    W = new Float32Array(work); off = new Int32Array(M); let q = 0;
    for (let e = 0; e < M; e++) {
      if (!act[e]) continue; off[e] = q; const c = ci[e];
      const pw = iso ? pats[e % B].w : null, dIdx = iso ? ISO_DM / (p.zMin + Math.floor(e / B)) / dx : 0;
      for (let k = lo[e]; k <= hi[e]; k++) {
        if (!iso) { W[q++] = lut[Math.min(lut.length - 1, Math.round(Math.abs(k - c) * sc))]; continue; }
        let v = 0;
        for (let t = 0; t < pw.length; t++) { const d2 = Math.abs(k - (c + t * dIdx)) * sc; if (d2 < lut.length - 1) v += pw[t] * lut[Math.round(d2)]; }
        W[q++] = v;
      }
    }
  }
  const F = new Float64Array(M);
  for (let e = 0; e < M; e++) if (act[e]) F[e] = 1;
  const colHas = new Uint8Array(B);
  for (let e = 0; e < M; e++) if (act[e]) colHas[e % B] = 1;
  const cols = []; for (let j = 0; j < B; j++) if (colHas[j]) cols.push(j);
  let na = 0; for (let e = 0; e < M; e++) if (act[e]) na++;
  const AL = new Int32Array(na); na = 0; for (let e = 0; e < M; e++) if (act[e]) AL[na++] = e;
  const yhat = new Float64Array(N), ratio = new Float64Array(N), lg = new Float64Array(Z);
  const eps = 1e-12;
  let iter = 0;

  function forward() {
    yhat.fill(0);
    if (W) {
      for (let a = 0; a < AL.length; a++) {
        const e = AL[a], f = F[e]; if (!(f > 0)) continue;
        let q = off[e];
        for (let k = lo[e], b = hi[e]; k <= b; k++) yhat[k] += f * W[q++];
      }
      return;
    }
    for (let e = 0; e < M; e++) {
      const f = F[e]; if (!(f > 0)) continue;
      const c = ci[e];
      for (let k = lo[e], b = hi[e]; k <= b; k++) yhat[k] += f * lut[Math.min(lut.length - 1, Math.round(Math.abs(k - c) * sc))];
    }
  }
  function step(n) {
    const beta = p.zSmooth || 0;
    for (let it = 0; it < n; it++) {
      forward();
      for (let k = 0; k < N; k++) ratio[k] = yhat[k] > eps ? y[k] / yhat[k] : 0;
      for (let a = 0; a < AL.length; a++) {
        const e = AL[a]; if (!(F[e] > 0)) continue;
        let s = 0;
        if (W) { let q = off[e]; for (let k = lo[e], b = hi[e]; k <= b; k++) s += ratio[k] * W[q++]; }
        else { const c = ci[e]; for (let k = lo[e], b = hi[e]; k <= b; k++) s += ratio[k] * lut[Math.min(lut.length - 1, Math.round(Math.abs(k - c) * sc))]; }
        F[e] *= s / colsum[e];
      }
      if (beta > 0) {
        let fmax = 0; for (let a = 0; a < AL.length; a++) if (F[AL[a]] > fmax) fmax = F[AL[a]];
        const floor = fmax * 1e-6, lf = Math.log(floor);
        for (const j of cols) {
          for (let zi = 0; zi < Z; zi++) { const e = zi * B + j; const f = F[e]; lg[zi] = f > floor ? Math.log(f) : lf; }
          for (let zi = 0; zi < Z; zi++) {
            const e = zi * B + j; if (!act[e] || !(F[e] > 0)) continue;
            let s = lg[zi], c = 1;
            if (zi > 0 && inR[e - B]) { s += lg[zi - 1]; c++; }
            if (zi < Z - 1 && inR[e + B]) { s += lg[zi + 1]; c++; }
            F[e] = Math.exp((1 - beta) * lg[zi] + beta * s / c);
          }
        }
      }
      iter++;
    }
  }
  function result() {
    forward();
    const S = new Float64Array(B);
    for (let zi = 0; zi < Z; zi++) for (let j = 0; j < B; j++) S[j] += F[zi * B + j];
    let ss = 0, st = 0, mean = 0;
    for (let k = 0; k < N; k++) mean += y[k]; mean /= N;
    for (let k = 0; k < N; k++) { ss += (y[k] - yhat[k]) ** 2; st += (y[k] - mean) ** 2; }
    const mass = new Float64Array(B); for (let j = 0; j < B; j++) mass[j] = p.massMin + j * p.massStep;
    return { mass, S, yhat: Float64Array.from(yhat), F: Float64Array.from(F), Z, B, r2: 1 - ss / st, iter };
  }
  return { step, result, work, B, Z, get iter() { return iter; } };
}

// ---- Peak picking with apex and intensity-weighted (average) mass ----
function pickPeaks(mass, S, o) {
  const B = S.length, dM = mass[1] - mass[0];
  let mx = 0; for (let j = 0; j < B; j++) if (S[j] > mx) mx = S[j];
  const w = Math.max(1, Math.round((o.window || 10) / dM));
  const thr = (o.thresh || 0.05) * mx, frac = o.frac ?? 0.1;
  const peaks = [];
  for (let j = 1; j < B - 1; j++) {
    const v = S[j]; if (v < thr) continue;
    let ok = true;
    for (let k = Math.max(0, j - w); k <= Math.min(B - 1, j + w); k++) if (S[k] > v || (S[k] === v && k < j)) { ok = false; break; }
    if (!ok) continue;
    const a = S[j - 1], b = S[j + 1], den = a - 2 * v + b;
    const off = den < 0 ? 0.5 * (a - b) / den : 0;
    const apex = mass[j] + off * dM;
    const cut = frac * v;
    let l = j, r = j;
    while (l > 0 && S[l - 1] >= cut && S[l - 1] <= S[l] * 1.0001) l--;
    while (r < B - 1 && S[r + 1] >= cut && S[r + 1] <= S[r] * 1.0001) r++;
    let sm = 0, s = 0;
    for (let k = l; k <= r; k++) { sm += mass[k] * S[k]; s += S[k]; }
    const h = v / 2; let hl = j, hr = j;
    while (hl > 0 && S[hl] > h) hl--;
    while (hr < B - 1 && S[hr] > h) hr++;
    const xl = mass[hl] + (h - S[hl]) / ((S[hl + 1] - S[hl]) || 1) * dM;
    const xr = mass[hr - 1] + (S[hr - 1] - h) / ((S[hr - 1] - S[hr]) || 1) * dM;
    peaks.push({ idx: j, apex, avg: sm / s, height: v / mx * 100, area: s * dM, lo: mass[l], hi: mass[r], loIdx: l, hiIdx: r, fwhm: xr - xl });
  }
  const tot = peaks.reduce((a, q) => a + q.area, 0);
  for (const q of peaks) q.pct = q.area / tot * 100;
  // harmonic flags
  for (const q of peaks) {
    q.flag = '';
    for (const r of peaks) {
      if (r === q || r.height <= q.height) continue;
      for (const f of [2, 3, 0.5, 1 / 3, 2 / 3, 3 / 2]) {
        if (Math.abs(q.avg - r.avg * f) < Math.max(3 * dM, 2e-4 * q.avg)) q.flag = 'possible ' + ({2:'2×',3:'3×',0.5:'1/2',1.5:'3/2'}[f] || (Math.abs(f-1/3)<1e-9?'1/3':'2/3')) + ' harmonic of ' + r.avg.toFixed(1);
      }
    }
  }
  return peaks;
}

// charge contribution of a mass window
function chargeProfile(res, zMin, loIdx, hiIdx) {
  const out = [];
  for (let zi = 0; zi < res.Z; zi++) {
    let s = 0; for (let j = loIdx; j <= hiIdx; j++) s += res.F[zi * res.B + j];
    out.push({ z: zMin + zi, v: s });
  }
  return out;
}

// ---- Synthetic example: averagine Poisson isotopes, Gaussian charge envelope ----
function poissonDist(lam) {
  const out = []; let p = Math.exp(-lam), k = 0, cum = 0;
  while (k < 400) { if (p > 1e-5 || k < lam) out.push(p); cum += p; k++; p = p * lam / k; if (k > lam && p < 1e-5) break; }
  return out;
}
function makeExample(o) {
  // species: [{avg, rel}]
  const species = o.species, R = o.resolution, lo = o.mzMin, hi = o.mzMax, step = o.step;
  const n = Math.floor((hi - lo) / step) + 1;
  const x = new Float64Array(n), y = new Float64Array(n);
  for (let i = 0; i < n; i++) x[i] = lo + i * step;
  let seed = 12345; const rnd = () => (seed = (seed * 1664525 + 1013904223) >>> 0) / 4294967296;
  for (const sp of species) {
    const lam = sp.avg / 111.1254 * 0.0555; // averagine heavy-isotope expectation
    const iso = poissonDist(lam), mono = sp.avg - lam * ISO_DM;
    const z0 = sp.avg / (o.zCentreMz || 1100), zsd = o.zsd || 4;
    for (let z = Math.max(1, Math.round(z0 - 3.5 * zsd)); z <= Math.round(z0 + 3.5 * zsd); z++) {
      const env = Math.exp(-0.5 * ((z - z0) / zsd) ** 2) * sp.rel;
      for (let k = 0; k < iso.length; k++) {
        const c = (mono + k * ISO_DM + z * PROTON) / z;
        if (c < lo || c > hi) continue;
        const s = c / R / 2.354820045, a = env * iso[k];
        const i0 = Math.max(0, Math.floor((c - 5 * s - lo) / step)), i1 = Math.min(n - 1, Math.ceil((c + 5 * s - lo) / step));
        for (let i = i0; i <= i1; i++) y[i] += a * Math.exp(-0.5 * ((x[i] - c) / s) ** 2);
      }
    }
  }
  let mx = 0; for (let i = 0; i < n; i++) if (y[i] > mx) mx = y[i];
  for (let i = 0; i < n; i++) y[i] = Math.max(0, y[i] / mx * 1e6 + (o.noise || 0) * 1e6 * (rnd() - 0.5) * 2 + (o.baseline || 0) * 1e6);
  return { mz: x, y };
}

// ---------- Methods and their sources ----------
// Kept here so the page, the exported report and the reporting block all cite the same list: a
// methods section assembled from a report should not have to be reconciled with the user guide.
const ALGORITHM_NOTE = 'Charge states were deconvolved by a charge-smoothed Richardson-Lucy iteration on a charge x mass grid under a Gaussian peak shape, with smoothing along the charge axis between iterations to suppress harmonic solutions. Each mass is the intensity-weighted centroid of its charge states, and the quoted standard deviation is the spread of the per-charge masses after outlier rejection.';
const METHOD_REFS = [
  { use: 'iterative deconvolution', cite: 'Richardson WH (1972) Bayesian-based iterative method of image restoration. J Opt Soc Am 62:55-59', doi: '10.1364/JOSA.62.000055' },
  { use: 'iterative deconvolution', cite: 'Lucy LB (1974) An iterative technique for the rectification of observed distributions. Astron J 79:745', doi: '10.1086/111605' },
  { use: 'charge smoothing on a charge x mass grid (approach followed, not an implementation of it)', cite: 'Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP, Robinson CV (2015) Bayesian deconvolution of mass and ion mobility spectra: from binary interactions to polydisperse ensembles. Anal Chem 87:4370-4376', doi: '10.1021/acs.analchem.5b00140' },
  { use: 'charge-state deconvolution of electrospray spectra', cite: 'Mann M, Meng CK, Fenn JB (1989) Interpreting mass spectra of multiply charged ions. Anal Chem 61:1702-1708', doi: '10.1021/ac00190a023' },
  { use: 'charge-state deconvolution of electrospray spectra', cite: 'Zhang Z, Marshall AG (1998) A universal algorithm for fast and automated charge state deconvolution of electrospray mass-to-charge ratio spectra. J Am Soc Mass Spectrom 9:225-233', doi: '10.1016/S1044-0305(97)00284-5' },
  { use: 'isotope distributions (averagine)', cite: 'Senko MW, Beu SC, McLafferty FW (1995) Determination of monoisotopic masses and ion populations for large biomolecules from resolved isotopic distributions. J Am Soc Mass Spectrom 6:229-233', doi: '10.1016/1044-0305(95)00017-8' },
  { use: 'decoy p-values for assignments (idea adapted; no decoy database is searched)', cite: 'Elias JE, Gygi SP (2007) Target-decoy search strategy for increased confidence in large-scale protein identifications by mass spectrometry. Nat Methods 4:207-214', doi: '10.1038/nmeth1019' },
  { use: 'q-values for multiple testing', cite: 'Benjamini Y, Hochberg Y (1995) Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B 57:289-300', doi: '10.1111/j.2517-6161.1995.tb02031.x' }
];
const doiUrl = d => 'https://doi.org/' + d.replace(/\(/g, '%28').replace(/\)/g, '%29');

// ---------- Purification tags and cleavage sites ----------
// Which tag a chain still carries decides whether it survives affinity purification, and therefore
// whether its absence from the spectrum means it was not made or only that it was washed away.
const TAGS = [
  { n: 'Poly-His', re: /H{6,}/g, m: 'IMAC (Ni-NTA, Co-TALON)', k: 'affinity', v: s => `His${s.length}` },
  { n: 'Twin-Strep-tag', re: /WSHPQFEK[A-Z]{0,20}?WSHPQFEK/g, m: 'Strep-Tactin XT', k: 'affinity' },
  { n: 'Strep-tag II', re: /WSHPQFEK/g, m: 'Strep-Tactin', k: 'affinity' },
  { n: '3×FLAG', re: /DYKDHDGDYKDHDIDYKDDDDK/g, m: 'anti-FLAG resin', k: 'affinity' },
  { n: 'FLAG', re: /DYKDDDDK/g, m: 'anti-FLAG resin', k: 'affinity' },
  { n: 'HA', re: /YPYDVPDYA/g, m: 'anti-HA resin', k: 'affinity' },
  { n: 'c-Myc', re: /EQKLISEEDL/g, m: 'anti-Myc resin', k: 'affinity' },
  { n: 'V5', re: /GKPIPNPLLGLDST/g, m: 'anti-V5 resin', k: 'affinity' },
  { n: 'S-tag', re: /KETAAAKFERQHMDS/g, m: 'S-protein resin', k: 'affinity' },
  { n: 'T7-tag', re: /MASMTGGQQMG/g, m: 'anti-T7 resin', k: 'affinity' },
  { n: 'Calmodulin-binding peptide', re: /KRRWKKNFIAVSAANRFKKISSSGAL/g, m: 'calmodulin resin, Ca²⁺-dependent', k: 'affinity' },
  { n: 'Streptavidin-binding peptide (SBP)', re: /MDEKTTGWRGGHVVEGLAGELEQLRARLEHHPQGQREP/g, m: 'streptavidin resin', k: 'affinity' },
  { n: 'AviTag (BirA biotinylation)', re: /GLNDIFEAQKIEWHE/g, m: 'streptavidin, once biotinylated', k: 'affinity' },
  { n: 'Sortase A motif', re: /LPETG/g, m: 'sortase ligation, not purification', k: 'other' },
  { n: 'Strep-tag I', re: /AWRHPQFGG/g, m: 'streptavidin', k: 'affinity' }
];
const CLEAVE = [
  { n: 'TEV protease', re: /ENLYFQ(?=[GSAMC])/g, cut: 6 },
  { n: 'HRV-3C / PreScission', re: /LEVLFQ(?=GP)/g, cut: 6 },
  { n: 'Thrombin', re: /LVPR(?=GS)/g, cut: 4 },
  { n: 'Factor Xa', re: /I[ED]GR/g, cut: 4 },
  { n: 'Enterokinase', re: /DDDDK/g, cut: 5 }
];
// Tags are reported longest-first so that a short tag inside a longer one is not reported twice
// (Strep-tag II inside Twin-Strep, FLAG inside 3×FLAG, the enterokinase site inside FLAG).
function findTags(seq) {
  const s = (seq || '').toUpperCase(), L = s.length, tags = [], taken = [];
  const overlaps = (a, b) => taken.some(t => a < t.end && b > t.start);
  for (const t of TAGS) {
    t.re.lastIndex = 0; let m;
    while ((m = t.re.exec(s))) {
      const start = m.index, end = m.index + m[0].length;
      if (!overlaps(start, end)) { taken.push({ start, end }); tags.push({ n: t.v ? t.v(m[0]) : t.n, full: t.n, m: t.m, k: t.k, start: start + 1, end, seq: m[0] }); }
      t.re.lastIndex = m.index + 1;
    }
  }
  const sites = [];
  for (const c of CLEAVE) {
    c.re.lastIndex = 0; let m;
    while ((m = c.re.exec(s))) {
      const start = m.index, end = m.index + m[0].length;
      sites.push({ n: c.n, start: start + 1, end, cut: start + c.cut, inTag: tags.find(t => start >= t.start - 1 && end <= t.end) || null });
      c.re.lastIndex = m.index + 1;
    }
  }
  for (const t of tags) t.loc = t.start <= 6 ? 'N-terminal' : t.end >= L - 5 ? 'C-terminal' : 'internal';
  tags.sort((a, b) => a.start - b.start); sites.sort((a, b) => a.start - b.start);
  return { tags, sites, length: L };
}
// Which of those a chain spanning residues [lo, hi] of the parent still carries.
function tagsKept(tagInfo, lo, hi) {
  const aff = (tagInfo.tags || []).filter(t => t.k === 'affinity');
  const kept = [], weak = [], lost = [];
  for (const t of aff) {
    const n = Math.min(t.end, hi) - Math.max(t.start, lo) + 1;
    if (n >= t.end - t.start + 1) { kept.push(t); continue; }
    // a poly-His tag shortened by a residue or two still binds, just more weakly; an epitope tag
    // read by an antibody is all or nothing, so any loss is a loss
    if (/^His\d+$/.test(t.n) && n >= 4) weak.push({ ...t, left: n }); else lost.push(t);
  }
  return { kept, weak, lost, anyAffinity: aff.length > 0, purifiable: !aff.length || kept.length > 0 || weak.length > 0 };
}

if (typeof module !== 'undefined') module.exports = { PROTON, parseSpectrum, medianSpacing, preprocess, estimateFWHM, createEngine, pickPeaks, chargeProfile, makeExample, TAGS, CLEAVE, findTags, tagsKept, METHOD_REFS, ALGORITHM_NOTE, doiUrl };

// ---- Known modifications / adducts (AVERAGE mass shifts, Da) ----
// Values from average atomic weights (C 12.0107, H 1.00794, N 14.0067, O 15.9994, S 32.065, P 30.973762, Na 22.98977, K 39.0983).
const MODS = [
  // adducts & salts
  { n: 'Na adduct (+Na −H)', s: 'Na', d: 21.9819, c: 'adduct', cm: true },
  { n: 'K adduct (+K −H)', s: 'K', d: 38.0904, c: 'adduct', cm: true },
  { n: 'NH4 adduct', d: 17.0305, c: 'adduct' },
  { n: 'Phosphate adduct (H3PO4)', s: 'H₃PO₄', d: 97.9952, c: 'adduct', cm: true },
  { n: 'Sulfate adduct (H2SO4)', s: 'H₂SO₄', d: 98.0785, c: 'adduct' },
  { n: 'TFA adduct', d: 114.0233, c: 'adduct' },
  { n: 'Acetonitrile adduct', d: 41.0519, c: 'adduct' },
  // chemical / sample-handling
  { n: 'Oxidation (+O)', s: 'Ox', d: 15.9994, c: 'chemical', cm: true },
  { n: 'Deamidation (N/Q→D/E)', s: 'Deamid.', d: 0.9848, c: 'chemical', r: 'NQ' },
  { n: 'Disulfide bond (−2H)', s: 'S–S', ns: true, d: -2.0159, c: 'chemical' },
  { n: 'Water loss', s: 'H₂O', d: -18.0153, c: 'chemical' },
  { n: 'Ammonia loss / succinimide', s: 'NH₃', d: -17.0305, c: 'chemical', r: 'NQD' },
  { n: 'Pyro-Glu from N-term Gln', s: 'pyroGlu', ns: true, d: -17.0305, c: 'chemical', nt: 'Q' },
  { n: 'Pyro-Glu from N-term Glu', s: 'pyroGlu', ns: true, d: -18.0153, c: 'chemical', nt: 'E' },
  { n: 'Carbamylation (urea)', d: 43.0247, c: 'chemical' },
  { n: 'Formylation', d: 28.0101, c: 'chemical' },
  { n: 'Carbamidomethyl (IAA)', s: 'CAM', d: 57.0513, c: 'chemical', r: 'C' },
  { n: 'N-ethylmaleimide', d: 125.1253, c: 'chemical', r: 'C' },
  { n: 'β-mercaptoethanol adduct', d: 76.1176, c: 'chemical', cm: true, r: 'C' },
  { n: 'DTT adduct', d: 152.2349, c: 'chemical', r: 'C' },
  { n: 'Nitration', d: 44.9976, c: 'chemical', r: 'YW' },
  // expression / processing (E. coli etc.)
  { n: 'N-terminal Met removal', s: 'Met', d: -131.1926, c: 'expression' },
  { n: 'Met removal + N-acetylation', s: 'Met +Ac', d: -89.1559, c: 'expression' },
  { n: 'Gluconoylation (His-tag, E. coli)', s: 'Gluconoyl', d: 178.1400, c: 'expression', cm: true, tag: 'HHHHHH' },
  { n: 'Phosphogluconoylation (His-tag, E. coli)', s: 'P-gluconoyl', d: 258.1199, c: 'expression', cm: true, tag: 'HHHHHH' },
  { n: 'N-formyl-Met retained', d: 28.0101, c: 'expression', cm: true, nt: 'M' },
  // biological PTMs
  { n: 'Acetylation', s: 'Ac', d: 42.0367, c: 'ptm' },
  { n: 'Methylation', s: 'Me', d: 14.0266, c: 'ptm', r: 'KR' },
  { n: 'Dimethylation', s: 'Me₂', d: 28.0532, c: 'ptm', r: 'KR' },
  { n: 'Trimethylation', s: 'Me₃', d: 42.0797, c: 'ptm', r: 'K' },
  { n: 'Phosphorylation', s: 'Phospho', d: 79.9799, c: 'ptm', r: 'STY' },
  { n: 'Sulfation', d: 80.0632, c: 'ptm', r: 'Y' },
  { n: 'Hexose (glycation / Hex)', s: 'Hex', d: 162.1406, c: 'ptm' },
  { n: 'HexNAc', d: 203.1925, c: 'ptm', r: 'STN' },
  { n: 'NeuAc (sialic acid)', d: 291.2546, c: 'ptm' },
  { n: 'Cysteinylation', d: 119.1442, c: 'ptm', r: 'C' },
  { n: 'Glutathionylation', d: 305.3076, c: 'ptm', r: 'C' },
  { n: 'Myristoylation', d: 210.3556, c: 'ptm' },
  { n: 'Palmitoylation', d: 238.4088, c: 'ptm', r: 'C' },
  { n: 'Farnesylation', d: 204.3511, c: 'ptm', r: 'C' },
  { n: 'Geranylgeranylation', d: 272.4681, c: 'ptm', r: 'C' },
  { n: 'Lipoylation', d: 188.3027, c: 'ptm', r: 'K' },
  { n: 'Biotinylation', d: 226.2954, c: 'ptm', r: 'K' },
  { n: 'GlyGly (ubiquitin remnant)', s: 'GG', d: 114.1026, c: 'ptm', r: 'K' },
  { n: 'ADP-ribosylation', d: 541.3005, c: 'ptm' },
  { n: 'Citrullination', d: 0.9848, c: 'ptm', r: 'R' },
  { n: 'C-terminal amidation', d: -0.9848, c: 'ptm' },
  // metal ions bound (replacing protons for charge balance: M(n+) − n·H)
  { n: 'Ni²⁺ (−2H)', s: 'Ni²⁺', d: 56.6775, c: 'metal' },
  { n: 'Zn²⁺ (−2H)', s: 'Zn²⁺', d: 63.3641, c: 'metal' },
  { n: 'Cu²⁺ (−2H)', s: 'Cu²⁺', d: 61.5301, c: 'metal' },
  { n: 'Ca²⁺ (−2H)', s: 'Ca²⁺', d: 38.0621, c: 'metal' },
  { n: 'Mg²⁺ (−2H)', s: 'Mg²⁺', d: 22.2891, c: 'metal' },
  { n: 'Fe³⁺ (−3H)', s: 'Fe³⁺', d: 52.8212, c: 'metal' },
  { n: 'Co²⁺ (−2H)', s: 'Co²⁺', d: 56.9173, c: 'metal' },
  { n: 'Mn²⁺ (−2H)', s: 'Mn²⁺', d: 52.9221, c: 'metal' }
];

// Assign each peak's mass difference from a reference to single modifications, multiples (n× one mod)
// and combinations of up to `depth` modifications. Candidates within `tol` Da, simplest first.
function assignMods(peaks, refMass, mods, o) {
  const tol = o.tol, depth = Math.max(1, Math.min(3, o.depth || 2)), maxMult = o.maxMult || 3, topN = o.topN || 3;
  // build the candidate list once: multisets of mods with total count ≤ max(depth, multiples)
  const cand = [];
  const m = mods.length;
  for (let i = 0; i < m; i++) for (let k = 1; k <= maxMult; k++) { cand.push({ ids: Array(k).fill(i), d: mods[i].d * k }); if (o.allowLoss) cand.push({ ids: Array(k).fill(i), d: -mods[i].d * k, loss: true }); }
  if (depth >= 2) for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) { const d = mods[i].d + mods[j].d; if (Math.abs(d) >= 0.5) cand.push({ ids: [i, j], d }); }
  if (depth >= 3) for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) for (let k = j + 1; k < m; k++) { const d = mods[i].d + mods[j].d + mods[k].d; if (Math.abs(d) >= 0.5) cand.push({ ids: [i, j, k], d }); }
  const label = ids => { const cnt = new Map(); for (const i of ids) cnt.set(i, (cnt.get(i) || 0) + 1); return [...cnt].map(([i, c]) => (c > 1 ? c + '× ' : '') + mods[i].n).join(' + '); };
  const shortLabel = (ids, sgn) => { const cnt = new Map(); for (const i of ids) cnt.set(i, (cnt.get(i) || 0) + 1); return [...cnt].map(([i, c]) => { const md = mods[i], bare = md.s || md.n.replace(/\s*\(.*$/, ''); const sign = md.d * sgn < 0 ? '−' : '+'; return (md.ns && sgn > 0 ? '' : sign) + (c > 1 ? c + '×' : '') + bare; }).join(' '); };
  return peaks.map(q => {
    const delta = q.avg - refMass;
    if (Math.abs(delta) <= tol) return { delta, matches: [], isRef: true };
    const hits = [];
    for (const c of cand) { const err = delta - c.d; if (Math.abs(err) <= tol) hits.push({ n: c.ids.length + (c.loss ? 0.5 : 0), err, d: c.d, text: (c.loss ? '− (' + label(c.ids) + ') vs reference' : label(c.ids)), short: shortLabel(c.ids, c.loss ? -1 : 1) }); }
    hits.sort((a, b) => a.n - b.n || Math.abs(a.err) - Math.abs(b.err));
    const seen = new Set(), top = [];
    for (const h of hits) { if (seen.has(h.text)) continue; seen.add(h.text); top.push(h); if (top.length >= topN) break; }
    return { delta, matches: top, isRef: false };
  });
}
function parseCustomMods(text) {
  const out = [];
  for (const line of String(text || '').split(/\r?\n/)) {
    const t = line.trim(); if (!t || t.startsWith('#')) continue;
    const mm = t.match(/^(.*?)[,;\t ]+([+-]?\d+(?:\.\d+)?)\s*$/);
    if (mm && mm[1].trim()) out.push({ n: mm[1].trim(), d: +mm[2], c: 'custom' });
  }
  return out;
}
// A custom ncAA given as a formula or a SMILES carries everything a library entry does. A bare mass
// is still accepted, and still gives a mass and nothing else: no isotope pattern, no degradations.
function parseCustomNcaa(text) {
  const out = [], errs = [];
  if (typeof CUSTOM_NCAA !== 'undefined') for (const k of Object.keys(CUSTOM_NCAA)) delete CUSTOM_NCAA[k];
  for (const line of String(text || '').split(/\r?\n/)) {
    const t = line.trim(); if (!t || t.startsWith('#')) continue;
    const m = t.match(/^(.*?)[,;\t]+(.+?)\s*$/) || t.match(/^(.*?)\s+(\S+)\s*$/);
    if (!m || !m[1].trim()) { errs.push(`"${t}" needs a name and a mass, formula or SMILES, separated by a comma.`); continue; }
    const name = m[1].trim(); let spec = m[2].trim(), mw = null, f = null, smiles = null;
    const tag = spec.match(/^(smiles|formula)\s*[:=]\s*(.+)$/i);
    const forced = tag ? tag[1].toLowerCase() : null; if (tag) spec = tag[2].trim();
    try {
      if (!forced && /^[+-]?\d+(?:\.\d+)?$/.test(spec)) mw = +spec;
      // a formula is only element symbols and counts; anything with a bracket, bond or ring digit
      // after a lowercase atom is a SMILES
      else if (forced === 'formula' || (!forced && /^(?:[A-Z][a-z]?\d*)+$/.test(spec) && /\d/.test(spec))) { f = fAdd(parseFormula(spec), F_H2O, -1); mw = fAvg(parseFormula(spec)); }
      else { smiles = spec; const ff = smilesFormula(spec); f = fAdd(ff, F_H2O, -1); mw = fAvg(ff); }
    } catch (e) { errs.push(`"${name}": ${spec.slice(0, 40)} is not a mass, a formula or a SMILES.`); continue; }
    if (!(mw > 0)) { errs.push(`"${name}" came out with no usable mass.`); continue; }
    if (typeof CUSTOM_NCAA !== 'undefined' && (f || smiles)) CUSTOM_NCAA[name + ' (custom)'] = { f, smiles };
    out.push({ n: name, d: mw, f, smiles, c: 'custom' });
  }
  return { list: out, errs };
}
if (typeof module !== 'undefined') Object.assign(module.exports, { MODS, assignMods, parseCustomMods, parseCustomNcaa });

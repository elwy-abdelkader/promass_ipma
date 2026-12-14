// ===== Analysis helpers: per-charge masses, monoisotopic fit, composition, ZIP =====
function median(a) { if (!a.length) return NaN; const s = a.slice().sort((x, y) => x - y), n = s.length; return n % 2 ? s[n >> 1] : (s[n / 2 - 1] + s[n / 2]) / 2; }
function meanSD(a) { const n = a.length; if (!n) return { mean: NaN, sd: NaN, n: 0 }; const m = a.reduce((x, y) => x + y, 0) / n; const sd = n > 1 ? Math.sqrt(a.reduce((x, y) => x + (y - m) ** 2, 0) / (n - 1)) : NaN; return { mean: m, sd, n, sem: sd / Math.sqrt(n) }; }
function lbArr(a, v) { let lo = 0, hi = a.length; while (lo < hi) { const m = (lo + hi) >> 1; if (a[m] < v) lo = m + 1; else hi = m; } return lo; }

// Independent mass estimate from each charge state: centroid of the measured (pre-processed) signal
// inside the peak's mass window mapped to that charge. Robust outlier rejection (median ± max(3·1.4826·MAD, 30 ppm)).
function chargeMasses(q, pre, charges) {
  const rows = [];
  for (const c of charges) {
    const z = c.z, a = (q.lo + z * PROTON) / z, b = (q.hi + z * PROTON) / z;
    const i0 = lbArr(pre.x, a), i1 = lbArr(pre.x, b);
    if (i1 - i0 < 2) continue;
    let s = 0, sm = 0; for (let i = i0; i < i1; i++) { s += pre.y[i]; sm += pre.x[i] * pre.y[i]; }
    if (!(s > 0)) continue;
    const mz = sm / s; rows.push({ z, mz, mass: z * (mz - PROTON), I: s });
  }
  if (!rows.length) return { rows: [], n: 0, mean: NaN, sd: NaN };
  const Imax = Math.max(...rows.map(r => r.I));
  const use = rows.filter(r => r.I >= 0.1 * Imax);
  const med = median(use.map(r => r.mass)), mad = 1.4826 * median(use.map(r => Math.abs(r.mass - med)));
  const lim = Math.max(3 * mad, 30e-6 * med);
  for (const r of rows) { r.rel = r.I / Imax; r.weak = r.I < 0.1 * Imax; r.out = !r.weak && Math.abs(r.mass - med) > lim; }
  const st = meanSD(rows.filter(r => !r.weak && !r.out).map(r => r.mass));
  return { rows, ...st, lim };
}

// Resolution model from the raw (unsmoothed) spectrum: FWHM of the tallest raw peak.
function rawResolution(raw) {
  let k = 0; for (let i = 1; i < raw.y.length; i++) if (raw.y[i] > raw.y[k]) k = i;
  const h = raw.y[k] / 2; let l = k, r = k;
  while (l > 0 && raw.y[l] > h) l--; while (r < raw.y.length - 1 && raw.y[r] > h) r++;
  const fw = raw.mz[r] - raw.mz[l];
  return { fw0: fw, mz0: raw.mz[k] };
}
function fwhmAt(mz, R, analyzer) { return analyzer === 'tof' ? R.fw0 * mz / R.mz0 : R.fw0 * Math.pow(mz / R.mz0, 1.5); }

// Monoisotopic mass by fitting the theoretical isotope pattern to each resolved charge state of the raw spectrum.
function fitMono(q, raw, R, formula, analyzer, charges) {
  const f = formula || averagine(q.avg), src = formula ? 'formula' : 'averagine';
  const pat0 = isotopePattern(f), pmax = Math.max(...pat0.map(p => p.p));
  const pat = pat0.filter(p => p.p >= 1e-3 * pmax);
  const m0 = pat0[0].m; let pa = 0, ps = 0; for (const p of pat0) { pa += p.p * p.m; ps += p.p; }
  const d0 = q.avg - pa / ps; // initial offset: mono = m0 + d0
  const per = [];
  const zlist = charges.slice().sort((a, b) => b.v - a.v).slice(0, 14);
  for (const c of zlist) {
    const z = c.z, mzc = (q.avg + z * PROTON) / z, fw = fwhmAt(mzc, R, analyzer), spacing = 1.00235 / z;
    if (!(fw < 0.6 * spacing)) { per.push({ z, resolved: false, fw, spacing }); continue; }
    const sig = fw / 2.354820045, lo = (m0 + d0 - 3.5 + z * PROTON) / z, hi = (pat[pat.length - 1].m + d0 + 3.5 + z * PROTON) / z;
    const i0 = lbArr(raw.mz, lo), i1 = lbArr(raw.mz, hi);
    if (i1 - i0 < 10) { per.push({ z, resolved: true, ok: false, why: 'too few points' }); continue; }
    let yy = 0; for (let i = i0; i < i1; i++) yy += raw.y[i] * raw.y[i];
    if (!(yy > 0)) continue;
    const g = new Float64Array(i1 - i0);
    const score = d => {
      g.fill(0);
      for (const p of pat) {
        const cc = (p.m + d + z * PROTON) / z, a = lbArr(raw.mz, cc - 4 * sig), b = lbArr(raw.mz, cc + 4 * sig);
        for (let i = Math.max(a, i0); i < Math.min(b, i1); i++) { const t = (raw.mz[i] - cc) / sig; g[i - i0] += p.p * Math.exp(-0.5 * t * t); }
      }
      let yg = 0, gg = 0; for (let i = 0; i < g.length; i++) { yg += raw.y[i0 + i] * g[i]; gg += g[i] * g[i]; }
      return gg > 0 ? { ssr: yy - yg * yg / gg, cos: yg / Math.sqrt(yy * gg) } : { ssr: yy, cos: 0 };
    };
    let best = d0, bs = Infinity;
    for (let d = d0 - 2.5; d <= d0 + 2.5; d += 0.02) { const s = score(d).ssr; if (s < bs) { bs = s; best = d; } }
    const c0 = best; for (let d = c0 - 0.03; d <= c0 + 0.03; d += 0.001) { const s = score(d).ssr; if (s < bs) { bs = s; best = d; } }
    const sc = score(best);
    per.push({ z, resolved: true, ok: sc.cos >= 0.7, cos: sc.cos, mono: m0 + best, mzMono: (m0 + best + z * PROTON) / z });
  }
  const good = per.filter(p => p.ok);
  if (!good.length) return { mono: NaN, n: 0, per, src, reason: per.length && per.every(p => !p.resolved) ? 'isotopes not resolved' : 'no charge state fitted well' };
  const med = median(good.map(p => p.mono)), mad = 1.4826 * median(good.map(p => Math.abs(p.mono - med))), lim = Math.max(3 * mad, 0.02);
  for (const p of good) p.out = Math.abs(p.mono - med) > lim;
  const s = meanSD(good.filter(p => !p.out).map(p => p.mono));
  return { mono: s.mean, sd: s.sd, n: s.n, per, src, formula: f };
}

// Gaussian fit of a mass-domain region (MagTran-style "Gaussian deconvolution"): y ≈ b + Σ A_k·exp(−(x−μ_k)²/2σ_k²),
// Levenberg–Marquardt on all parameters. A_k ≥ 0 and b ≥ 0 are enforced by clipping; σ_k is kept inside
// [sMin, sMax]; with opts.shared one σ is fitted for all components. Returns components with area
// fractions and formal standard errors from (JᵀJ)⁻¹·s² (formal only: deconvolved intensities are not
// independent measurements).
function fitGaussians(x, y, init, opts = {}) {
  const n = x.length, K = init.length, shared = !!opts.shared, sMin = opts.sMin || 1e-3, sMax = opts.sMax || 1e9;
  // parameter vector: [b, A1, μ1, (σ1), A2, μ2, (σ2), …, (σ)]
  let P = [Math.max(0, Math.min(...y))]; for (const g of init) { P.push(g.A, g.mu); if (!shared) P.push(g.sigma); }
  if (shared) P.push(init.reduce((a, g) => a + g.sigma, 0) / K);
  const np = P.length, sig = (Q, k) => shared ? Q[np - 1] : Q[1 + 3 * k + 2], Ai = k => shared ? 1 + 2 * k : 1 + 3 * k;
  const clamp = Q => { Q[0] = Math.max(0, Q[0]); for (let k = 0; k < K; k++) { const a = Ai(k); Q[a] = Math.max(0, Q[a]); Q[a + 1] = Math.min(x[n - 1], Math.max(x[0], Q[a + 1])); if (!shared) Q[a + 2] = Math.min(sMax, Math.max(sMin, Q[a + 2])); } if (shared) Q[np - 1] = Math.min(sMax, Math.max(sMin, Q[np - 1])); return Q; };
  const model = Q => { const f = new Float64Array(n).fill(Q[0]); for (let k = 0; k < K; k++) { const a = Ai(k), A = Q[a], mu = Q[a + 1], s_ = sig(Q, k); for (let i = 0; i < n; i++) { const t = (x[i] - mu) / s_; if (t > -8 && t < 8) f[i] += A * Math.exp(-0.5 * t * t); } } return f; };
  const ssr = f => { let s2 = 0; for (let i = 0; i < n; i++) s2 += (y[i] - f[i]) ** 2; return s2; };
  const jac = Q => { const J = Array.from({ length: np }, () => new Float64Array(n)); J[0].fill(1);
    for (let k = 0; k < K; k++) { const a = Ai(k), A = Q[a], mu = Q[a + 1], s_ = sig(Q, k), js = shared ? np - 1 : a + 2;
      for (let i = 0; i < n; i++) { const d = x[i] - mu, t = d / s_; if (t <= -8 || t >= 8) continue; const e = Math.exp(-0.5 * t * t); J[a][i] = e; J[a + 1][i] += A * e * d / (s_ * s_); J[js][i] += A * e * d * d / (s_ * s_ * s_); } }
    return J; };
  const solve = (M, v) => { const m = v.length, A = M.map((r, i) => [...r, v[i]]); for (let c = 0; c < m; c++) { let p = c; for (let r = c + 1; r < m; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r; [A[c], A[p]] = [A[p], A[c]]; const d = A[c][c]; if (Math.abs(d) < 1e-300) return null; for (let r = 0; r < m; r++) { if (r === c) continue; const f = A[r][c] / d; for (let k = c; k <= m; k++) A[r][k] -= f * A[c][k]; } } return A.map((r, i) => r[m] / r[i]); };
  P = clamp(P); let f = model(P), S0 = ssr(f), lam = 1e-3, it = 0, conv = false;
  for (; it < (opts.maxIter || 200) && !conv; it++) {
    const J = jac(P), r = Float64Array.from(y, (v, i) => v - f[i]);
    const JTJ = Array.from({ length: np }, (_, a) => Array.from({ length: np }, (_, b) => { let s2 = 0; const Ja = J[a], Jb = J[b]; for (let i = 0; i < n; i++) s2 += Ja[i] * Jb[i]; return s2; }));
    const JTr = Array.from({ length: np }, (_, a) => { let s2 = 0; for (let i = 0; i < n; i++) s2 += J[a][i] * r[i]; return s2; });
    let improved = false;
    for (let tries = 0; tries < 12; tries++) {
      const M = JTJ.map((row, a) => row.map((v, b) => a === b ? v * (1 + lam) + 1e-12 : v)), dP = solve(M, JTr);
      if (!dP) { lam *= 10; continue; }
      const Q = clamp(P.map((v, i) => v + dP[i])), fq = model(Q), S1 = ssr(fq);
      if (S1 < S0) { const rel = (S0 - S1) / (S0 || 1); P = Q; f = fq; S0 = S1; lam = Math.max(1e-9, lam / 3); improved = true; if (rel < 1e-9) conv = true; break; }
      lam *= 4;
    }
    if (!improved) break;
  }
  // formal standard errors
  const J = jac(P), JTJ = Array.from({ length: np }, (_, a) => Array.from({ length: np }, (_, b) => { let s2 = 0; for (let i = 0; i < n; i++) s2 += J[a][i] * J[b][i]; return s2; }));
  const s2 = S0 / Math.max(1, n - np), se = new Array(np).fill(NaN);
  for (let a = 0; a < np; a++) { const e = new Array(np).fill(0); e[a] = 1; const c = solve(JTJ, e); if (c) se[a] = Math.sqrt(Math.max(0, c[a] * s2)); }
  let mean = 0; for (const v of y) mean += v; mean /= n; let st = 0; for (const v of y) st += (v - mean) ** 2;
  const comps = []; for (let k = 0; k < K; k++) { const a = Ai(k), sg = sig(P, k); comps.push({ mu: P[a + 1], muSE: se[a + 1], A: P[a], sigma: sg, fwhm: 2.35482 * sg, area: P[a] * sg * Math.sqrt(2 * Math.PI) }); }
  const tot = comps.reduce((a, c) => a + c.area, 0); for (const c of comps) c.pct = tot > 0 ? c.area / tot * 100 : 0;
  comps.sort((a, b) => a.mu - b.mu);
  return { comps, baseline: P[0], r2: 1 - S0 / (st || 1), fit: f, iter: it, shared };
}
// Linear m/z recalibration (MagTran-style): reference m/z values are matched to the most intense
// point within ±tolPpm of each, refined to the half-height centroid; ref = a + b·obs by least squares
// (one reference: offset only). Returns the fit, residuals (ppm) and the relative standard deviation.
function calibrateLinear(mz, y, refs, tolPpm) {
  const pts = [];
  for (const r of refs) {
    const tol = r * tolPpm * 1e-6; let lo = lbF(mz, r - tol), hi = lbF(mz, r + tol), k = -1;
    for (let i = lo; i < hi; i++) if (k < 0 || y[i] > y[k]) k = i;
    if (k < 0 || !(y[k] > 0)) continue;
    let l = k, h = k; while (l > 0 && y[l - 1] >= y[k] / 2 && y[l - 1] <= y[l]) l--; while (h < mz.length - 1 && y[h + 1] >= y[k] / 2 && y[h + 1] <= y[h]) h++;
    let w = 0, m = 0; for (let i = l; i <= h; i++) { w += y[i]; m += mz[i] * y[i]; }
    pts.push({ ref: r, obs: m / w, height: y[k] });
  }
  if (!pts.length) return { n: 0, pts };
  let a, b;
  if (pts.length === 1) { b = 1; a = pts[0].ref - pts[0].obs; }
  else { const N = pts.length, sx = pts.reduce((s, p) => s + p.obs, 0), sy = pts.reduce((s, p) => s + p.ref, 0), sxx = pts.reduce((s, p) => s + p.obs * p.obs, 0), sxy = pts.reduce((s, p) => s + p.obs * p.ref, 0); b = (N * sxy - sx * sy) / (N * sxx - sx * sx); a = (sy - b * sx) / N; }
  for (const p of pts) { p.before = (p.obs - p.ref) / p.ref * 1e6; p.after = (a + b * p.obs - p.ref) / p.ref * 1e6; }
  const rsd = pts.length > 2 ? Math.sqrt(pts.reduce((s, p) => s + p.after ** 2, 0) / (pts.length - 2)) : NaN;
  return { n: pts.length, a, b, rsd, pts };
}

// Adduct ladders: mass differences that recur between peaks of one spectrum. For every pair of real
// (non-harmonic) peaks 4–600 Da apart the difference heavier − lighter is collected; differences
// within 2·tol are clustered. A step is a ladder when it links ≥ 2 different lighter peaks, or forms a
// chain (M, M+Δ, M+2Δ). Steps are named from the modification table (single entries or 2×) when one
// lies within 2·tol. lib = cross-run library ({steps:[{d, runs, name}]}) is consulted only for names.
// Chance coincidences are common with few peaks, so each step is tested: with Np pairs spread over
// 596 Da, the number of other pairs falling in a 2·tol window is Poisson(λ = (Np−1)·2·tol/596); the
// expected number of steps this good by chance is E = Np·P(X ≥ pairs−1). Kept if E < 0.05, or < 0.5
// when the step matches a known adduct/modification. Pairs of peaks that both match expected species
// whose masses differ by the same amount (e.g. two misincorporation products) are species
// differences, not adducts, and are left out (speciesMasses = masses of the expected species).
function findLadders(peaks, tol, mods, lib, speciesMasses) {
  const P = peaks.map((q, i) => ({ q, i })).filter(o => !/harmonic/.test(o.q.flag || ''));
  const SM = (speciesMasses || []).slice().sort((a, b) => a - b);
  const isSp = m => { let lo = 0, hi = SM.length; while (lo < hi) { const k = (lo + hi) >> 1; if (SM[k] < m - tol) lo = k + 1; else hi = k; } return lo < SM.length && SM[lo] <= m + tol; };
  const pairs = [];
  for (let a = 0; a < P.length; a++) for (let b = 0; b < P.length; b++) {
    const d = P[b].q.avg - P[a].q.avg; if (!(d >= 4 && d <= 600)) continue;
    if (SM.length && isSp(P[a].q.avg) && isSp(P[b].q.avg)) continue;
    pairs.push({ lo: P[a].i, hi: P[b].i, d });
  }
  const Np = pairs.length, lam = Math.max(1e-9, (Np - 1) * 2 * tol / 596);
  const pois = k => { if (k <= 0) return 1; let t = Math.exp(-lam), c = t; for (let i = 1; i < k; i++) { t *= lam / i; c += t; } return Math.max(0, 1 - c); };
  pairs.sort((x, y) => x.d - y.d);
  const tc = 2 * tol, cl = [];
  for (const pr of pairs) { const c = cl[cl.length - 1]; if (c && pr.d - c.d0 <= tc) c.m.push(pr); else cl.push({ d0: pr.d, m: [pr] }); }
  const steps = [];
  for (const c of cl) {
    const bases = new Set(c.m.map(x => x.lo)), his = new Set(c.m.map(x => x.hi));
    const chain = c.m.some(x => his.has(x.lo));
    if (bases.size < 2 && !chain) continue;
    const w = c.m.reduce((a, x) => a + Math.min(peaks[x.lo].area, peaks[x.hi].area), 0);
    const d = c.m.reduce((a, x) => a + x.d * Math.min(peaks[x.lo].area, peaks[x.hi].area), 0) / (w || 1);
    const sd = c.m.length > 1 ? Math.sqrt(c.m.reduce((a, x) => a + (x.d - d) ** 2, 0) / (c.m.length - 1)) : 0;
    let name = '', bd = tc;
    for (const m of mods || []) { if (!Number.isFinite(m.d)) continue; for (const k of [1, 2]) { const e = Math.abs(k * m.d - d); if (e <= bd) { bd = e; name = (k === 2 ? '2× ' : '') + m.n; } } }
    const L = lib && lib.steps ? lib.steps.find(t => Math.abs(t.d - d) <= tc) : null;
    const E = Np * pois(c.m.length - 1);
    if (E >= (name || (L && L.runs >= 2) ? 0.5 : 0.05)) continue;
    steps.push({ d, sd, n: bases.size, chain, pairs: c.m.map(x => [x.lo, x.hi]), weight: w, name, libRuns: L ? L.runs : 0, E });
  }
  steps.sort((a, b) => b.n - a.n || b.weight - a.weight);
  // a peak is a ladder member if it is the heavier partner of a pair in a ladder step
  const links = new Map();
  for (const st of steps) for (const [lo, hi] of st.pairs) if (!links.has(hi)) links.set(hi, { base: lo, step: st });
  return { steps, links };
}
// merge one run's ladder steps (n ≥ 2 or chains) into the cross-run library. "runs" counts distinct
// files: re-analysing the same file updates the step but does not count again.
function libMerge(lib, steps, runName, tol) {
  lib = lib && lib.steps ? lib : { version: 1, runs: 0, files: [], steps: [] };
  lib.files = lib.files || []; const key = runName || ('run ' + new Date().toISOString());
  if (!lib.files.includes(key)) lib.files.push(key);
  lib.runs = lib.files.length;
  for (const s of steps) {
    let t = lib.steps.find(t => Math.abs(t.d - s.d) <= 2 * tol);
    if (!t) { t = { d: s.d, runs: 0, name: s.name || '', files: [] }; lib.steps.push(t); }
    if (!t.files.includes(key)) { t.d = (t.d * t.runs + s.d) / (t.runs + 1); t.runs++; t.files.push(key); }
    if (!t.name && s.name) t.name = s.name;
    t.last = new Date().toISOString().slice(0, 10);
  }
  lib.steps.sort((a, b) => b.runs - a.runs || a.d - b.d);
  return lib;
}

// LC feature linking. segs: [{rt, rt0, rt1, dur, peaks:[{avg, area, flag}]}] in RT order. A peak joins
// the open feature with the nearest mass within tolDa that was seen in one of the previous maxGap+1
// segments; otherwise it starts a new feature. Feature mass = area-weighted mean over its segments;
// total = Σ area × segment duration; RT apex, start and end from its elution profile.
function linkFeatures(segs, tolDa = 2, maxGap = 1) {
  const feats = [];
  segs.forEach((sg, si) => {
    const open = feats.filter(f => si - f.last <= maxGap + 1), used = new Set();
    for (const q of sg.peaks.slice().sort((a, b) => b.area - a.area)) {
      let best = null, bd = tolDa;
      for (const f of open) { if (used.has(f)) continue; const d = Math.abs(f.mass - q.avg); if (d <= bd) { bd = d; best = f; } }
      if (!best) { best = { pts: [], mass: q.avg, last: si, harm: 0 }; feats.push(best); }
      used.add(best);
      best.pts.push({ rt: sg.rt, rt0: sg.rt0, rt1: sg.rt1, mass: q.avg, area: q.area, a: q.area * sg.dur, seg: si });
      if (/harmonic/.test(q.flag || '')) best.harm++;
      let w = 0, m = 0; for (const p of best.pts) { w += p.a; m += p.mass * p.a; } best.mass = m / w; best.last = si;
    }
  });
  // merge features within 2·tolDa whose segments never overlap (one species whose mass wobbled
  // between segments); features seen together in the same segment are distinct species.
  // Mass-sorted sweep: each feature is compared only with neighbours within 2·tolDa.
  for (let pass = 0; pass < 5; pass++) {
    feats.sort((a, b) => a.mass - b.mass);
    for (const f of feats) f.segs = new Set(f.pts.map(p => p.seg));
    let merged = 0;
    for (let i = 0; i < feats.length; i++) {
      const A = feats[i]; if (A.dead) continue;
      for (let j = i + 1; j < feats.length && feats[j].mass - A.mass <= 2 * tolDa; j++) {
        const B = feats[j]; if (B.dead) continue;
        let clash = false; for (const sg of B.segs) if (A.segs.has(sg)) { clash = true; break; }
        if (clash) continue;
        A.pts = A.pts.concat(B.pts).sort((x, y) => x.seg - y.seg); A.harm += B.harm; for (const sg of B.segs) A.segs.add(sg);
        let w = 0, m = 0; for (const p of A.pts) { w += p.a; m += p.mass * p.a; } A.mass = m / w; B.dead = true; merged++;
      }
    }
    if (!merged) break;
    for (let k = feats.length - 1; k >= 0; k--) if (feats[k].dead) feats.splice(k, 1);
  }
  for (const f of feats) delete f.segs;
  for (const f of feats) {
    f.total = f.pts.reduce((a, p) => a + p.a, 0);
    const ap = f.pts.reduce((a, p) => p.area > a.area ? p : a, f.pts[0]);
    f.apexRT = ap.rt; f.rtStart = f.pts[0].rt0; f.rtEnd = f.pts[f.pts.length - 1].rt1; f.n = f.pts.length;
    // half-height window of the elution profile (at least the apex segment)
    let l = f.pts.indexOf(ap), r = l; while (l > 0 && f.pts[l - 1].area >= ap.area / 2) l--; while (r < f.pts.length - 1 && f.pts[r + 1].area >= ap.area / 2) r++;
    f.win = [f.pts[l].rt0, f.pts[r].rt1];
    const ms = f.pts.map(p => p.mass), mu = ms.reduce((a, v) => a + v, 0) / ms.length;
    f.massSD = ms.length > 1 ? Math.sqrt(ms.reduce((a, v) => a + (v - mu) ** 2, 0) / (ms.length - 1)) : 0;
  }
  const tot = feats.reduce((a, f) => a + f.total, 0);
  for (const f of feats) f.pct = f.total / tot * 100;
  // a feature at ~M/2 or ~2M of a stronger co-eluting feature, mostly flagged as harmonic, is an artefact
  for (const f of feats) {
    f.artefact = feats.some(g => g !== f && g.total > f.total && Math.abs(g.apexRT - f.apexRT) <= Math.max(0.3, (f.rtEnd - f.rtStart) / 2) &&
      [0.5, 2, 1 / 3, 1.5, 2 / 3].some(r => Math.abs(f.mass - g.mass * r) <= Math.max(tolDa, 2e-4 * f.mass))) && f.harm >= f.n / 2;
  }
  return feats.sort((a, b) => b.total - a.total);
}

// Isotope-envelope check of candidate assignments (resolved data only). Each candidate's own isotope
// pattern is fitted to the raw charge states (fitMono), giving the monoisotopic mass the data imply
// for that formula; compared with the candidate's theoretical monoisotopic mass this gives a ppm
// error. sigma = instrument accuracy (accPpm, taken as 2σ) combined with the fit's standard error.
// z > 3 → excluded; z ≤ 2 → consistent. The shape (mean cosine) is reported but distinguishes
// formulas only when they differ by heavy atoms or isotope labels.
function envelopeCheck(q, raw, R, analyzer, cands, accPpm) {
  const rows = [];
  for (const h of cands) {
    if (!h.f) continue;
    const fm = fitMono(q, raw, R, h.f, analyzer, q.charges); if (!Number.isFinite(fm.mono)) continue;
    const theo = fMono(h.f), d = (fm.mono - theo) / theo * 1e6, se = fm.n > 1 ? fm.sd / Math.sqrt(fm.n) / theo * 1e6 : 0;
    const ok = fm.per.filter(p => p.ok && !p.out), cos = ok.reduce((a, p) => a + p.cos, 0) / Math.max(1, ok.length);
    const sig = Math.sqrt((accPpm / 2) ** 2 + se * se), z = Math.abs(d) / sig;
    rows.push({ h, text: h.text, short: h.short, theo, fit: fm.mono, ppm: d, se, cos, n: fm.n, z, verdict: z > 3 ? 'excluded' : z <= 2 ? 'consistent' : 'marginal' });
  }
  rows.sort((a, b) => a.z - b.z);
  const cons = rows.filter(r => r.verdict === 'consistent');
  let summary;
  if (!rows.length) summary = 'no candidate could be fitted';
  else if (!cons.length) summary = 'no candidate is consistent with the envelope (all > 2σ)';
  else if (cons.length === 1) summary = `only "${cons[0].short || cons[0].text}" is consistent (${cons[0].ppm >= 0 ? '+' : ''}${cons[0].ppm.toFixed(1)} ppm)`;
  else { const sp = new Set(cons.map(r => r.h.sp)), dd = Math.max(...cons.map(r => r.theo)) - Math.min(...cons.map(r => r.theo)); summary = `${cons.length} candidates are consistent and cannot be told apart by the envelope (${dd.toFixed(4)} Da = ${(dd / cons[0].theo * 1e6).toFixed(1)} ppm apart${sp.size === 1 ? '; same species, different modification' : ''})`; }
  const cs = rows.map(r => r.cos), shapeInfo = rows.length > 1 && Math.max(...cs) - Math.min(...cs) < 0.01 ? 'shapes indistinguishable' : '';
  return { rows, summary, shapeInfo, accPpm };
}

// Composition from peak areas, grouped by the top assignment's species attributes.
// Composition from peak areas. Only peaks whose best assignment is confident are counted (tentative
// ones too if opts.tentative); the rest go to "unassigned / ambiguous". Peaks flagged as harmonics are
// artefacts and are left out of the total. Within a group, a peak whose near-equal alternatives disagree
// on that group's attribute is counted as ambiguous for that group only.
const COMP_GROUPS = ['ncAA site', 'Termini', 'Tag cleavage', 'N-terminal Met', 'Chromophore', 'Disulfides', 'Modification'];
function compAttrs(h) {
  const sp = h.sp, a = {};
  if (sp.siteRemoved) a['ncAA site'] = 'site removed by truncation';
  if (sp.ncaaState) a['ncAA site'] = sp.ncaaState === 'incorporated' ? 'ncAA incorporated' : sp.ncaaState === 'degraded' ? 'ncAA incorporated, side chain changed' : sp.ncaaState === 'truncated' ? 'truncated at ncAA site' : sp.ncaaState.replace('mis:', '') + ' misincorporated';
  a['Termini'] = sp.term === 'N' ? 'N-terminally truncated' : sp.term === 'C' ? 'C-terminally truncated' : sp.frag ? 'chromophore-hydrolysis fragment' : 'intact termini';
  if (sp.cleave) a['Tag cleavage'] = sp.cleave;
  if (sp.met) a['N-terminal Met'] = sp.met === 'kept' ? 'Met retained' : sp.met === 'removed' ? 'Met removed' : 'Met removed + acetylated';
  if (sp.chrom || sp.frag) a['Chromophore'] = sp.frag ? 'acylimine hydrolysed (fragments)' : { green: 'mature (green)', red: 'mature (red)', custom: 'mature', dehydrated: 'cyclised, not oxidised', immature: 'immature' }[sp.chrom] || sp.chrom;
  a['Disulfides'] = sp.ss + ' S–S';
  a['Modification'] = h.n === 0 ? 'unmodified' : 'modified / adduct';
  return a;
}
function composition(peaks, opts = {}) {
  const real = peaks.filter(q => !/harmonic/.test(q.flag || ''));
  const tot = real.reduce((a, q) => a + q.area, 0); if (!(tot > 0)) return [];
  const groups = {}, U = 'unassigned / ambiguous';
  const add = (g, k, v) => { (groups[g] = groups[g] || {})[k] = (groups[g][k] || 0) + v; };
  let anySeq = false;
  for (const q of real) {
    const v = q.area / tot * 100, m = q.mod;
    if (m && m.seq) anySeq = true;
    const useMono = m && m.monoMatches && m.monoMatches.length;
    const top = m && m.seq && (useMono ? m.monoMatches[0] : m.matches[0]);
    const tier = top ? top.tier : 'unassigned';
    if (!top || !(tier === 'confident' || (opts.tentative && tier === 'tentative'))) { for (const g of COMP_GROUPS) add(g, U, v); continue; }
    const a = compAttrs(top), alts = (useMono ? m.monoAlts : m.alts) || [];
    const altA = alts.map(compAttrs);
    for (const g of COMP_GROUPS) { if (!(g in a)) continue; add(g, altA.some(x => g in x && x[g] !== a[g]) ? U : a[g], v); }
  }
  if (!anySeq) return [];
  return Object.entries(groups).map(([g, o]) => ({ title: g, rows: Object.entries(o).sort((a, b) => (a[0] === U) - (b[0] === U) || b[1] - a[1]).map(([k, v]) => ({ label: k, pct: v })) })).filter(g => g.rows.length > 1 || g.rows[0].label !== U);
}

// Minimal ZIP (stored, no compression)
function makeZip(files) {
  const crcT = makeZip.t || (makeZip.t = (() => { const t = new Uint32Array(256); for (let n = 0; n < 256; n++) { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; } return t; })());
  const crc = u8 => { let c = 0xffffffff; for (let i = 0; i < u8.length; i++) c = crcT[(c ^ u8[i]) & 0xff] ^ (c >>> 8); return (c ^ 0xffffffff) >>> 0; };
  const enc = new TextEncoder(), parts = [], central = []; let off = 0;
  const d = new Date(), dt = ((d.getHours() << 11) | (d.getMinutes() << 5) | (d.getSeconds() >> 1)) & 0xffff, dd = (((d.getFullYear() - 1980) << 9) | ((d.getMonth() + 1) << 5) | d.getDate()) & 0xffff;
  for (const f of files) {
    const name = enc.encode(f.name), data = typeof f.data === 'string' ? enc.encode(f.data) : f.data, c = crc(data);
    const lh = new DataView(new ArrayBuffer(30));
    lh.setUint32(0, 0x04034b50, true); lh.setUint16(4, 20, true); lh.setUint16(6, 0x0800, true); lh.setUint16(8, 0, true); lh.setUint16(10, dt, true); lh.setUint16(12, dd, true);
    lh.setUint32(14, c, true); lh.setUint32(18, data.length, true); lh.setUint32(22, data.length, true); lh.setUint16(26, name.length, true); lh.setUint16(28, 0, true);
    parts.push(new Uint8Array(lh.buffer), name, data);
    const ch = new DataView(new ArrayBuffer(46));
    ch.setUint32(0, 0x02014b50, true); ch.setUint16(4, 20, true); ch.setUint16(6, 20, true); ch.setUint16(8, 0x0800, true); ch.setUint16(10, 0, true); ch.setUint16(12, dt, true); ch.setUint16(14, dd, true);
    ch.setUint32(16, c, true); ch.setUint32(20, data.length, true); ch.setUint32(24, data.length, true); ch.setUint16(28, name.length, true); ch.setUint32(42, off, true);
    central.push(new Uint8Array(ch.buffer), name);
    off += 30 + name.length + data.length;
  }
  const cs = central.reduce((a, b) => a + b.length, 0), end = new DataView(new ArrayBuffer(22));
  end.setUint32(0, 0x06054b50, true); end.setUint16(8, files.length, true); end.setUint16(10, files.length, true); end.setUint32(12, cs, true); end.setUint32(16, off, true);
  return new Blob([...parts, ...central, new Uint8Array(end.buffer)], { type: 'application/zip' });
}
function b64enc(ta) { const u8 = new Uint8Array(ta.buffer, ta.byteOffset, ta.byteLength); let s = ''; for (let i = 0; i < u8.length; i += 0x8000) s += String.fromCharCode.apply(null, u8.subarray(i, i + 0x8000)); return btoa(s); }
function b64dec(str, Type) { const bin = atob(str), u8 = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) u8[i] = bin.charCodeAt(i); return new Type(u8.buffer); }

// ---------- Genetic code expansion: suppression, fidelity, side-chain integrity ----------
// Buckets the assigned peak area by what happened at the amber (ncAA) codon, then derives the three
// ratios a GCE experiment is judged on. Everything rests on the assignments, so the caveats that
// decide whether the numbers mean anything are returned with them, not buried in a footnote.
function gceBucket(h) {
  const sp = h.sp;
  if (sp.siteRemoved) return 'removed';            // the site is not in this fragment: says nothing about the codon
  if (!sp.ncaaState) return null;
  if (sp.ncaaState === 'incorporated') return 'ncaa';
  if (sp.ncaaState === 'degraded') return 'deg';
  if (sp.ncaaState === 'truncated') return 'trunc';
  return sp.ncaaState;                              // 'mis:Y', 'mis:Q+F', ...
}
function gceStats(peaks, opts = {}) {
  const real = (peaks || []).filter(q => !/harmonic/.test(q.flag || ''));
  const tot = real.reduce((a, q) => a + q.area, 0);
  if (!(tot > 0)) return null;
  const B = { ncaa: 0, deg: 0, trunc: 0, removed: 0, unassigned: 0, mis: {} };
  let anySite = false;
  for (const q of real) {
    const v = q.area / tot * 100, m = q.mod;
    const useMono = m && m.monoMatches && m.monoMatches.length;
    const top = m && m.seq && (useMono ? m.monoMatches[0] : m.matches[0]);
    const tier = top ? top.tier : 'unassigned';
    if (!top || !(tier === 'confident' || (opts.tentative && tier === 'tentative'))) { B.unassigned += v; continue; }
    const b = gceBucket(top);
    if (b === null) continue;                       // sequence has no ncAA site
    anySite = true;
    const alts = (useMono ? m.monoAlts : m.alts) || [];
    if (alts.some(a => gceBucket(a) !== b)) { B.unassigned += v; continue; }
    if (b.startsWith('mis:')) B.mis[b.slice(4)] = (B.mis[b.slice(4)] || 0) + v; else B[b] += v;
  }
  if (!anySite) return null;
  const mis = Object.values(B.mis).reduce((a, v) => a + v, 0);
  const read = B.ncaa + B.deg + mis, site = read + B.trunc;
  const mk = (key, label, num, den, hint) => ({ key, label, value: den > 0 ? num / den * 100 : null, hint,
    basis: den > 0 ? `${num.toFixed(1)}% ÷ ${den.toFixed(1)}% of the total peak area` : 'no assigned area in the denominator' });
  const metrics = [
    mk('supp', 'Suppression efficiency', read, site, 'read through the ncAA codon ÷ (read through + terminated at it)'),
    mk('fid', 'Incorporation fidelity', B.ncaa + B.deg, read, 'ncAA ÷ (ncAA + near-cognate residue), among chains that read through'),
    mk('yield', 'Intact ncAA yield', B.ncaa, site, 'ncAA with an unchanged side chain ÷ every chain covering the site'),
    mk('integ', 'Side-chain integrity', B.ncaa, B.ncaa + B.deg, 'unchanged ÷ (unchanged + side-chain reaction or degradation)')
  ];
  const rows = [
    { label: 'ncAA incorporated', pct: B.ncaa, cls: 'good' },
    { label: 'ncAA incorporated, side chain changed', pct: B.deg, cls: 'warn' },
    ...Object.entries(B.mis).sort((a, b) => b[1] - a[1]).map(([a, v]) => ({ label: a.replace(/\+/g, ' + ') + ' misincorporated', pct: v, cls: 'bad' })),
    { label: 'terminated at the ncAA codon', pct: B.trunc, cls: 'bad' },
    { label: 'site removed by terminal truncation', pct: B.removed, cls: 'na' },
    { label: 'unassigned / ambiguous', pct: B.unassigned, cls: 'na' }
  ].filter(r => r.pct > 0.01);
  // --- caveats ---
  const W = [], seq = (opts.seq || '').toUpperCase(), sites = [];
  for (let i = 0; i < seq.length; i++) if (seq[i] === 'X') sites.push(i);
  const lastSite = sites.length ? sites[sites.length - 1] : -1;
  // every affinity tag, not just a His-tag: a chain terminated at the codon keeps only the tags that
  // precede it, and a tag it has lost means affinity capture removed that species before the run
  const ti = typeof findTags === 'function' ? findTags(seq) : { tags: [] };
  const lostOnTrunc = ti.tags.filter(t => t.k === 'affinity' && lastSite >= 0 && t.start > lastSite + 1);
  const keptOnTrunc = ti.tags.filter(t => t.k === 'affinity' && lastSite >= 0 && t.end <= lastSite);
  if (lostOnTrunc.length && !keptOnTrunc.length)
    W.push({ k: 'tag', t: `The ${lostOnTrunc.map(t => `${t.n} tag at residues ${t.start}–${t.end}`).join(' and ')} sits after the ncAA codon, and no affinity tag precedes it, so a chain terminated at the codon carries no tag at all. If this sample was affinity-purified (${lostOnTrunc[0].m}), that species was removed before the measurement and the suppression efficiency below is an artefact of the purification rather than of the suppression. Measure it on clarified lysate, or move a tag in front of the site.` });
  else if (lostOnTrunc.length && keptOnTrunc.length)
    W.push({ k: 'tagok', t: `The ${keptOnTrunc.map(t => t.n).join(' and ')} tag precedes the ncAA codon, so a chain terminated at the codon still binds ${keptOnTrunc[0].m} and survives purification. Suppression efficiency is measurable here, though the terminated chain also lacks the ${lostOnTrunc.map(t => t.n).join(' and ')} that follows the site.` });
  const tSp = (opts.species || []).filter(s => s.ncaaState === 'truncated');
  if (tSp.length) {
    const lo = opts.massMin, hi = opts.massMax, inRange = tSp.filter(s => s.mass >= lo && s.mass <= hi);
    if (!inRange.length) W.push({ k: 'range', t: `The terminated species (${tSp.map(s => Math.round(s.mass).toLocaleString()).join(', ')} Da) falls outside the deconvolution range ${Math.round(lo).toLocaleString()}–${Math.round(hi).toLocaleString()} Da, so no suppression efficiency can be measured from this run. Widen the mass range to cover it and deconvolve again.` });
    const mzLo = opts.mzLo, mzHi = opts.mzHi, zMin = opts.zMin, zMax = opts.zMax;
    if (inRange.length && mzLo > 0 && zMax >= zMin) {
      const bad = inRange.filter(s => { for (let z = zMin; z <= zMax; z++) { const mz = (s.mass + z * 1.00728) / z; if (mz >= mzLo && mz <= mzHi) return false; } return true; });
      if (bad.length) W.push({ k: 'z', t: `No charge state of the terminated species (${bad.map(s => Math.round(s.mass).toLocaleString()).join(', ')} Da) falls in the acquired m/z range ${Math.round(mzLo)}–${Math.round(mzHi)} at charges ${zMin}–${zMax}, so it cannot appear in the spectrum. Widen the charge range, or re-acquire over a lower m/z range.` });
    }
  } else if (sites.length) {
    W.push({ k: 'notrunc', t: 'Termination at the ncAA codon was not modelled, so suppression efficiency cannot be measured. Switch on "Truncation at the ncAA site" in the sequence panel.' });
  }
  if (B.unassigned > 20) W.push({ k: 'unassigned', t: `${B.unassigned.toFixed(0)}% of the peak area has no confident assignment, so these ratios rest on ${(100 - B.unassigned).toFixed(0)}% of the sample. Treat them as a lower bound on what is really there.` });
  if (B.removed > 5) W.push({ k: 'removed', t: `${B.removed.toFixed(0)}% of the area is chains truncated past the ncAA site, which carry no information about the codon. They are left out of every ratio above.` });
  if (sites.length > 1) W.push({ k: 'multi', t: `${sites.length} ncAA sites: these figures are for all sites together, since a single intact mass cannot say which site is occupied unless the ncAAs differ in mass.` });
  W.push({ k: 'resp', t: 'Every figure is an area ratio and assumes the species ionise equally. Truncated chains are shorter and often ionise differently, so suppression efficiency in particular is semi-quantitative.' });
  return { metrics, rows, warnings: W, unassigned: B.unassigned, sites: sites.length };
}

// ---------- Unknown residue at the ncAA site ----------
// A peak that will not assign is often the expected chain carrying something unexpected at the ncAA
// position. Subtracting the rest of the chain gives the mass of whatever sits there; that residue
// mass is then searched against every canonical residue, the whole ncAA library, the chosen ncAA's
// degradation products, and each library entry plus one common modification. The implied mass is
// reported whether or not anything matches: it is the number the user actually needs.
function siteSolver(peaks, opts = {}) {
  const main = (opts.species || []).find(s => s.main) || (opts.species || [])[0];
  const ncaa = (opts.ncaa || []).filter(n => n && n.mw > 0);
  if (!main || !ncaa.length || !Number.isFinite(main.mass)) return null;
  const H2O = 18.015, tol = Math.max(0.05, +opts.tol || 1);
  // Candidates are only what could chemically be there. The supplied ncAA is the one non-canonical
  // residue in the medium, so the whole ncAA list is not a candidate set: a ribosome cannot install
  // an amino acid the cell was never given. What can account for the mass is a canonical residue
  // (near-cognate misincorporation), the ncAA with its side chain changed, or either of those plus a
  // modification, adduct or sample-handling artefact anywhere on the chain. Library entries are
  // searched only on request, as contamination or carryover, never as incorporation.
  const mods = (opts.mods || []).filter(m => Number.isFinite(m.d) && !m.ns);
  const seqAt = r => (opts.seq || '').replace(/X/g, r);
  const modOK = (m, chain) => {
    if (m.r && ![...m.r].some(a => chain.includes(a))) return false;
    if (m.nt && chain[0] !== m.nt) return false;
    if (m.tag && !chain.includes(m.tag)) return false;
    return true;
  };
  const cands = [];
  const push = (res, name, kind, tier) => { if (Number.isFinite(res)) cands.push({ res, name, kind, tier }); };
  // tier 1 — what a genetic code expansion experiment actually produces
  for (const [a, m] of Object.entries(typeof RES !== 'undefined' ? RES : {}))
    push(m, `${a} — canonical residue (near-cognate misincorporation)`, 'canonical', 1);
  for (const n of ncaa) for (const g of (typeof ncaaDegradations === 'function' ? ncaaDegradations(n.name) : []))
    push(n.mw - H2O + g.d, `${n.name} ${g.lab}`, 'ncAA side-chain change', 1);
  // tiers 2 and 3 — the same, plus one modification, adduct or artefact anywhere on the chain
  for (const m of mods) {
    const tier = m.cm ? 2 : 3;
    for (const [a, r] of Object.entries(typeof RES !== 'undefined' ? RES : {}))
      if (modOK(m, seqAt(a))) push(r + m.d, `${a} + ${m.n}`, 'canonical + modification', tier);
    for (const n of ncaa) {
      const chain = seqAt('X');
      if (!modOK(m, chain)) continue;
      push(n.mw - H2O + m.d, `${n.name} + ${m.n}`, 'ncAA + modification', tier);
      for (const g of (typeof ncaaDegradations === 'function' ? ncaaDegradations(n.name) : []))
        push(n.mw - H2O + g.d + m.d, `${n.name} ${g.lab} + ${m.n}`, 'ncAA side-chain change + modification', tier);
    }
  }
  // opt-in only: other ncAAs cannot be incorporated, but can reach the sample as contamination or
  // carryover from another preparation on the same instrument
  if (opts.library) for (const [v, n] of (opts.lib || []))
    push(+v - H2O, `${n} — contamination / carryover only`, 'other ncAA', 4);
  // candidates that coincide in mass are one candidate, not several: listing 4-AzaTrp and 5-AzaTrp
  // separately would crowd out real alternatives and overstate how many things match
  cands.sort((a, b) => a.res - b.res);
  const grp = [];
  for (const c of cands) {
    const g = grp[grp.length - 1];
    if (g && Math.abs(g.res - c.res) < 0.004) { if (g.names.length < 3) g.names.push(c.name); else g.more++; g.tier = Math.min(g.tier, c.tier); continue; }
    grp.push({ res: c.res, names: [c.name], more: 0, kind: c.kind, tier: c.tier });
  }
  for (const g of grp) g.name = g.names.join(' / ') + (g.more ? ` (+${g.more} more of the same mass)` : '');
  // how many of these would fall within the tolerance of ANY residue mass purely by chance
  const lo = grp[0] ? grp[0].res : 0, hi = grp.length ? grp[grp.length - 1].res : 0;
  const span = hi - lo, chanceOf = n => span > 0 ? n * 2 * tol / span : 0;
  const chance = chanceOf(grp.length);
  const tiers = [1, 2, 3, 4].map(t => ({ tier: t, n: grp.filter(g => g.tier === t).length })).filter(t => t.n)
    .map(t => ({ ...t, chance: chanceOf(t.n) }));
  const out = [];
  for (let i = 0; i < peaks.length; i++) {
    const q = peaks[i];
    if (/harmonic/.test(q.flag || '')) continue;
    const m = q.mod, useMono = m && m.monoMatches && m.monoMatches.length;
    const top = m && m.seq && (useMono ? m.monoMatches[0] : m.matches[0]);
    const tier = top ? top.tier : 'unassigned';
    if (tier === 'confident' || (opts.tentative !== false && tier === 'tentative')) continue;
    // one row per distinct chosen ncAA, since the rest of the chain depends on which site is solved
    const seen = new Set();
    for (let k = 0; k < ncaa.length; k++) {
      const key = ncaa[k].name + '|' + ncaa[k].mw; if (seen.has(key)) continue; seen.add(key);
      const base = main.mass - (ncaa[k].mw - H2O), implied = q.avg - base;
      const row = { peak: i + 1, mass: q.avg, area: q.area, site: ncaa.length > 1 ? `X${k + 1}` : null, ncaa: ncaa[k].name, implied, hits: [], note: '' };
      if (!(implied > 40) || implied > 600) {
        row.note = implied <= 40
          ? 'Lighter than any residue: this peak is not the expected chain with a different residue here — look at truncation, a fragment, or a different backbone.'
          : 'Heavier than any single residue: a modification elsewhere on the chain, a conjugate, or a different backbone is more likely than one unusual residue here.';
      } else {
        // best two from each plausibility tier, so a strong near-cognate match is never buried
        // under a closer but far less likely residue-plus-rare-modification coincidence
        const scored = grp.map(c => ({ ...c, d: implied - c.res })).sort((a, b) => Math.abs(a.d) - Math.abs(b.d));
        // within each tier: the matches inside the tolerance, or else the closest one, provided it is
        // near enough to be worth printing at all
        row.hits = [1, 2, 3, 4].flatMap(t => { const h = scored.filter(x => x.tier === t); const near = h.filter(x => Math.abs(x.d) <= tol);
          return near.length ? near.slice(0, 2) : (h[0] && Math.abs(h[0].d) <= 5 * tol ? [h[0]] : []); });
        row.within = row.hits.filter(h => Math.abs(h.d) <= tol).length;
        if (!row.within) row.note = `No candidate is within ${tol} Da of this residue mass. If the chain really is the expected product, what sits here is not a canonical residue, the supplied ncAA with a changed side chain, or either of those plus one modification or adduct.`;
      }
      out.push(row);
    }
  }
  return out.length ? { rows: out, tol, nCand: grp.length, chance, tiers } : null;
}

if (typeof module !== 'undefined') module.exports = { fitGaussians, calibrateLinear, findLadders, libMerge, linkFeatures, envelopeCheck, median, meanSD, chargeMasses, rawResolution, fwhmAt, fitMono, composition, gceStats, siteSolver, makeZip };

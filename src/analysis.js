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

// Composition from peak areas, grouped by the top assignment's species attributes.
// Composition from peak areas. Only peaks whose best assignment is confident are counted (tentative
// ones too if opts.tentative); the rest go to "unassigned / ambiguous". Peaks flagged as harmonics are
// artefacts and are left out of the total. Within a group, a peak whose near-equal alternatives disagree
// on that group's attribute is counted as ambiguous for that group only.
const COMP_GROUPS = ['ncAA site', 'Tag cleavage', 'N-terminal Met', 'Chromophore', 'Disulfides', 'Modification'];
function compAttrs(h) {
  const sp = h.sp, a = {};
  if (sp.ncaaState) a['ncAA site'] = sp.ncaaState === 'incorporated' ? 'ncAA incorporated' : sp.ncaaState === 'degraded' ? 'ncAA incorporated, side chain changed' : sp.ncaaState === 'truncated' ? 'truncated at ncAA site' : sp.ncaaState.replace('mis:', '') + ' misincorporated';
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

if (typeof module !== 'undefined') module.exports = { median, meanSD, chargeMasses, rawResolution, fwhmAt, fitMono, composition, makeZip };

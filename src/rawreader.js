// ===== Thermo .raw reader (JavaScript port of the parts of OpenTFRaw needed for profile MS1) =====
// Supports format versions 64 and 66 (Q Exactive, Exploris, Fusion/Lumos/Eclipse/Ascend era).
// Random access through Blob.slice(), so multi-GB files are never loaded whole.
// Frequency-to-m/z conversion uses the per-scan "Conversion Parameter A-E" trailer values:
//   m/z = A + B/f^2 + C/f^4 + D/f^6 + E/f^8  (+ per-chunk correction stored in the profile packet)

class RawBytes {
  constructor(dv, base) { this.dv = dv; this.base = base; this.p = 0; }
  need(n) { if (this.p + n > this.dv.byteLength) throw new RangeError('EOF@' + (this.base + this.p)); }
  u8() { this.need(1); return this.dv.getUint8(this.p++); }
  i8() { this.need(1); return this.dv.getInt8(this.p++); }
  u16() { this.need(2); const v = this.dv.getUint16(this.p, true); this.p += 2; return v; }
  i16() { this.need(2); const v = this.dv.getInt16(this.p, true); this.p += 2; return v; }
  u32() { this.need(4); const v = this.dv.getUint32(this.p, true); this.p += 4; return v; }
  i32() { this.need(4); const v = this.dv.getInt32(this.p, true); this.p += 4; return v; }
  u64() { this.need(8); const lo = this.dv.getUint32(this.p, true), hi = this.dv.getUint32(this.p + 4, true); this.p += 8; return hi * 4294967296 + lo; }
  f32() { this.need(4); const v = this.dv.getFloat32(this.p, true); this.p += 4; return v; }
  f64() { this.need(8); const v = this.dv.getFloat64(this.p, true); this.p += 8; return v; }
  skip(n) { this.need(n); this.p += n; }
  utf16(nbytes) { this.need(nbytes); let s = ''; for (let i = 0; i < nbytes; i += 2) { const c = this.dv.getUint16(this.p + i, true); if (!c) break; s += String.fromCharCode(c); } this.p += nbytes; return s; }
  pascal() { const n = this.u32(); if (n > 1e6) throw new Error('Implausible string length ' + n + ' at ' + (this.base + this.p - 4)); return n ? this.utf16(n * 2) : ''; }
}

async function blobBytes(blob, off, len) {
  len = Math.max(0, Math.min(len, blob.size - off));
  const ab = await blob.slice(off, off + len).arrayBuffer();
  return new RawBytes(new DataView(ab), off);
}

const GT_SIZE = { 0: 0, 1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 6: 2, 7: 2, 8: 4, 9: 4, 10: 4, 11: 8 };

function tryGDH(b) { // GenericDataHeader::try_read
  const start = b.p;
  try {
    const n = b.u32(); if (n < 2 || n > 500) { b.p = start; return null; }
    const fields = [];
    for (let i = 0; i < n; i++) {
      const t = b.u32(); if (t > 13) { b.p = start; return null; }
      const len = b.u32();
      const cc = b.dv.getUint32(b.p, true); if (cc > 200) { b.p = start; return null; }
      const label = b.pascal();
      fields.push({ t, len, label });
    }
    const named = fields.filter(f => f.label).length;
    const size = fields.reduce((a, f) => a + (f.t === 12 ? f.len : f.t === 13 ? f.len * 2 : GT_SIZE[f.t]), 0);
    if (named < 2 || size <= 0) { b.p = start; return null; }
    return { fields, size };
  } catch (e) { b.p = start; if (e instanceof RangeError) return null; throw e; }
}

function readRecord(b, hdr) {
  const o = {};
  for (const f of hdr.fields) {
    let v;
    switch (f.t) {
      case 0: v = null; break;
      case 1: v = b.i8(); break;
      case 2: case 3: case 4: v = b.u8() !== 0; break;
      case 5: v = b.u8(); break;
      case 6: v = b.i16(); break;
      case 7: v = b.u16(); break;
      case 8: v = b.i32(); break;
      case 9: v = b.u32(); break;
      case 10: v = b.f32(); break;
      case 11: v = b.f64(); break;
      case 12: { let s = ''; for (let i = 0; i < f.len; i++) { const c = b.u8(); if (c && s.length === i) s += String.fromCharCode(c); } v = s; break; }
      case 13: v = b.utf16(f.len * 2); break;
    }
    if (f.label) o[f.label.replace(/:\s*$/, '').trim()] = v;
  }
  return o;
}

async function openRaw(blob, onStep) {
  const step = t => onStep && onStep(t);
  step('Reading file header');
  let b = await blobBytes(blob, 0, 4 * 1024 * 1024);
  if (b.u16() !== 0xa101) throw new Error('Not a Thermo .raw file (bad magic number).');
  if (b.utf16(18) !== 'Finnigan') throw new Error('Not a Thermo .raw file (missing "Finnigan" signature).');
  b.skip(16);
  const version = b.u32();
  if (version !== 64 && version !== 66) throw new Error('RAW format version ' + version + ' is not supported here (only 64 and 66: Q Exactive, Exploris and Tribrid-era instruments).');
  b.skip(112 * 2 + 4 + 60);
  b.utf16(1028);
  // SeqRow
  b.skip(12); b.utf16(12); b.skip(40);
  for (let i = 0; i < 14; i++) b.pascal();
  b.pascal(); b.pascal(); b.u32();
  for (let i = 0; i < 15; i++) b.pascal();
  // ASInfo
  b.skip(24); b.pascal();
  // RawFileInfo preamble (v64+)
  const rfi = b.p;
  b.skip(4); const year = b.u16(), month = b.u16(); b.u16(); const day = b.u16(), hour = b.u16(), minute = b.u16();
  b.p = rfi + 28; const controllerCount = b.u32();
  b.p = rfi + 808; const dataAddr = b.u64(); b.skip(8);
  const rhAddrs = []; for (let i = 0; i < Math.max(2, controllerCount); i++) { rhAddrs.push(b.u64()); b.skip(8); }

  step('Reading run header');
  let rh = null;
  for (const a of rhAddrs) {
    if (!a || a >= blob.size) continue;
    const r = await blobBytes(blob, a, 7600);
    const h = { firstScan: (r.p = 8, r.u32()), lastScan: r.u32(), instLogLen: r.u32(), errLogLen: r.u32() };
    r.p = 592; h.fileName = r.utf16(520);
    r.p = 7376; h.ntrailer = r.u32(); h.nparams = r.u32(); h.nsegs = r.u32();
    r.p = 7408; h.scanIndexAddr = r.u64(); h.dataAddr = r.u64(); h.instLogAddr = r.u64(); h.errorLogAddr = r.u64(); h.unkAddr = r.u64(); h.scanTrailerAddr = r.u64(); h.scanParamsAddr = r.u64();
    if (h.ntrailer > 0 || h.dataAddr === dataAddr) { rh = h; break; }
    if (!rh) rh = h;
  }
  if (!rh) throw new Error('No mass-spectrometer run header found.');
  const nScans = rh.lastScan >= rh.firstScan ? rh.lastScan - rh.firstScan + 1 : 0;
  if (!nScans) throw new Error('The file contains no scans.');

  step('Reading scan index (' + nScans + ' scans)');
  const esz = version >= 66 ? 88 : 80;
  const si = await blobBytes(blob, rh.scanIndexAddr, nScans * esz);
  const index = [];
  for (let i = 0; i < nScans; i++) {
    si.p = i * esz; si.skip(4); si.u32(); const ev = si.u16(), seg = si.u16(); si.skip(8);
    const dataSize = si.u32(), rt = si.f64(), tic = si.f64(), bpi = si.f64(), bpmz = si.f64(), low = si.f64(), high = si.f64(), offset = si.u64();
    index.push({ scan: rh.firstScan + i, event: ev, segment: seg, dataSize, rt, tic, bpi, bpmz, low, high, offset });
  }

  step('Reading scan parameter schema');
  // error log: position just after it is where the trailer-extra schema search starts
  let afterErr = rh.errorLogAddr;
  {
    const e = await blobBytes(blob, rh.errorLogAddr, Math.min(4 * 1024 * 1024, blob.size - rh.errorLogAddr));
    if (rh.errLogLen > 0) { e.u32(); for (let i = 0; i < rh.errLogLen; i++) { e.f32(); e.pascal(); } }
    afterErr = rh.errorLogAddr + e.p;
  }
  const tail = blob.size - rh.scanParamsAddr, per = Math.floor(tail / nScans);
  const want = per >= 4 ? per : null;
  const dist = Math.max(0, rh.scanTrailerAddr - afterErr);
  const sb = await blobBytes(blob, afterErr, Math.min(dist, 4 * 1024 * 1024));
  let gdh = null;
  for (let pass = 0; pass < 2 && !gdh; pass++) {
    for (let off = 0; off + 4 <= sb.dv.byteLength; off += 2) {
      const n = sb.dv.getUint32(off, true); if (n < 2 || n > 500) continue;
      sb.p = off; const h = tryGDH(sb);
      if (h && (pass === 1 || !want || h.size === want)) { gdh = h; break; }
    }
    if (!want) break;
  }
  const paramCache = new Map();
  async function params(scan) {
    if (!gdh) return null;
    if (paramCache.has(scan)) return paramCache.get(scan);
    const i = scan - rh.firstScan;
    const r = await blobBytes(blob, rh.scanParamsAddr + i * gdh.size, gdh.size);
    const rec = readRecord(r, gdh); paramCache.set(scan, rec); return rec;
  }
  // bulk read of all trailer records (needed to classify scans)
  async function allParams(onProg) {
    if (!gdh) return [];
    const out = [], CH = 2000;
    for (let i0 = 0; i0 < nScans; i0 += CH) {
      const n = Math.min(CH, nScans - i0);
      const r = await blobBytes(blob, rh.scanParamsAddr + i0 * gdh.size, n * gdh.size);
      for (let k = 0; k < n; k++) { r.p = k * gdh.size; const rec = readRecord(r, gdh); paramCache.set(rh.firstScan + i0 + k, rec); out.push(rec); }
      onProg && onProg(i0 + n, nScans);
    }
    return out;
  }

  async function packet(scan) {
    const e = index[scan - rh.firstScan]; if (!e) throw new Error('No scan ' + scan);
    const r = await blobBytes(blob, dataAddr + e.offset, Math.max(e.dataSize, 64));
    r.u32(); const profileSize = r.u32(), peakListSize = r.u32(), layout = r.u32(); r.skip(16); r.f32(); r.f32();
    if (!profileSize) return { profile: null, layout };
    const firstValue = r.f64(), stp = r.f64(), nChunks = r.u32(), nbins = r.u32();
    const hasFudge = (layout & 0xff) !== 0;
    const chunks = [];
    for (let c = 0; c < nChunks; c++) {
      const firstBin = r.u32(), n = r.u32(), fudge = hasFudge ? r.f32() : 0;
      const sig = new Float32Array(n); for (let j = 0; j < n; j++) sig[j] = r.f32();
      chunks.push({ firstBin, sig, fudge: Number.isFinite(fudge) ? fudge : 0 });
    }
    return { profile: { firstValue, step: stp, nbins, chunks }, layout };
  }

  function coefficients(p) {
    if (!p) return null;
    const g = k => { const v = p['Conversion Parameter ' + k]; return typeof v === 'number' ? v : 0; };
    const c = { A: g('A'), B: g('B'), C: g('C'), D: g('D'), E: g('E') };
    return c.B ? c : null;
  }
  // profile of one scan as chunks of (m/z, intensity)
  async function profile(scan) {
    const [pk, p] = await Promise.all([packet(scan), params(scan)]);
    if (!pk.profile) return null;
    const pr = pk.profile, co = coefficients(p);
    const freqAxis = co !== null;
    return pr.chunks.map(ch => {
      const n = ch.sig.length, mz = new Float64Array(n);
      for (let j = 0; j < n; j++) {
        const f = pr.firstValue + (ch.firstBin + j) * pr.step;
        if (freqAxis) { const f2 = f * f; mz[j] = co.A + co.B / f2 + co.C / (f2 * f2) + co.D / (f2 * f2 * f2) + co.E / (f2 * f2 * f2 * f2) + ch.fudge; }
        else mz[j] = f + ch.fudge;
      }
      return { mz, y: ch.sig, firstBin: ch.firstBin };
    });
  }

  return { version, nScans, firstScan: rh.firstScan, lastScan: rh.lastScan, index, schema: gdh, params, allParams, packet, profile, coefficients, acquired: year ? `${year}-${String(month).padStart(2, '0')}-${String(day).padStart(2, '0')} ${String(hour).padStart(2, '0')}:${String(minute).padStart(2, '0')}` : '', fileName: rh.fileName };
}

// Average the profile spectra of the given scans.
// Each scan is converted with its own calibration, then interpolated (within its own chunks only)
// onto a common grid made of the union of all scans' m/z points, and the mean is taken.
async function averageScans(raw, scans, onProg) {
  const parts = []; let total = 0;
  for (let i = 0; i < scans.length; i++) {
    const ch = await raw.profile(scans[i]);
    if (ch) for (const c of ch) if (c.mz.length) { parts.push(c); total += c.mz.length; }
    onProg && onProg(i + 1, scans.length);
  }
  if (!parts.length) throw new Error('None of the selected scans holds profile data.');
  const all = new Float64Array(total); let q = 0;
  for (const c of parts) { all.set(c.mz, q); q += c.mz.length; }
  all.sort();
  const g = []; let last = -1;
  for (let i = 0; i < all.length; i++) { const v = Math.round(all[i] * 1e6) / 1e6; if (v !== last) { g.push(v); last = v; } }
  const grid = Float64Array.from(g), acc = new Float64Array(grid.length);
  for (const c of parts) {
    let m = c.mz, y = c.y;
    if (m.length > 1 && m[0] > m[m.length - 1]) { m = Float64Array.from(m).reverse(); y = Float32Array.from(y).reverse(); }
    const n = m.length;
    if (n === 1) { const k = lbF(grid, m[0]); if (k < grid.length) acc[k] += y[0]; continue; }
    let k = lbF(grid, m[0]); let j = 0;
    for (; k < grid.length && grid[k] <= m[n - 1]; k++) {
      const x = grid[k];
      while (j + 1 < n - 1 && m[j + 1] < x) j++;
      const t = (x - m[j]) / (m[j + 1] - m[j]);
      acc[k] += y[j] + Math.max(0, Math.min(1, t)) * (y[j + 1] - y[j]);
    }
  }
  for (let i = 0; i < acc.length; i++) acc[i] /= scans.length;
  return { mz: grid, y: acc };
}
function lbF(a, v) { let lo = 0, hi = a.length; while (lo < hi) { const m = (lo + hi) >> 1; if (a[m] < v) lo = m + 1; else hi = m; } return lo; }

if (typeof module !== 'undefined') module.exports = { openRaw, averageScans };

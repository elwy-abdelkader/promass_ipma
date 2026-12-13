// mzML / mzXML reader (open formats; any vendor via ProteoWizard msConvert or vendor export).
// Returns an object with the same interface as openRaw (index, allParams, params, coefficients,
// profile), so the chromatogram, averaging, batch and feature tools work unchanged.
// Supported: indexed and non-indexed files, .gz-compressed files, 32/64-bit float and integer
// arrays, zlib compression, MS-Numpress linear / pic / slof (with or without zlib), profile and
// centroid spectra (centroids are rendered as Gaussian peaks, FWHM = m/z ÷ R, R = opts.centroidR).

const MSX_TD = new TextDecoder('iso-8859-1'); // one char per byte: string index = byte offset

async function msxBlob(file) {
  const head = new Uint8Array(await file.slice(0, 2).arrayBuffer());
  if (head[0] === 0x1f && head[1] === 0x8b) { // gzip
    const ds = file.stream().pipeThrough(new DecompressionStream('gzip'));
    return await new Response(ds).blob();
  }
  return file;
}
async function msxText(blob, a, b) { return MSX_TD.decode(new Uint8Array(await blob.slice(a, b).arrayBuffer())); }

// all byte offsets of `tag` in the file, read in chunks (used when the file has no usable index)
async function msxScanOffsets(blob, tag, onStep) {
  const CH = 8 << 20, out = []; let pos = 0, carry = '';
  while (pos < blob.size) {
    const t = carry + await msxText(blob, pos, Math.min(blob.size, pos + CH)), base = pos - carry.length;
    let i = 0; while ((i = t.indexOf(tag, i)) >= 0) { out.push(base + i); i += tag.length; }
    carry = t.slice(-tag.length); pos += CH; onStep && onStep(`Indexing ${Math.min(100, Math.round(pos / blob.size * 100))}%`);
  }
  return [...new Set(out)].sort((a, b) => a - b);
}
async function msxIndex(blob, kind) {
  // indexedmzML: <indexListOffset>; mzXML: <indexOffset>
  const tail = await msxText(blob, Math.max(0, blob.size - 4096), blob.size);
  const m = kind === 'mzML' ? /<indexListOffset>\s*(\d+)\s*</.exec(tail) : /<indexOffset>\s*(\d+)\s*</.exec(tail);
  if (m) {
    const off = +m[1];
    if (off > 0 && off < blob.size) {
      const t = await msxText(blob, off, blob.size);
      const sec = kind === 'mzML' ? (/<index\s+name="spectrum"[^>]*>([\s\S]*?)<\/index>/.exec(t) || [])[1] : (/<index\s+name="scan"[^>]*>([\s\S]*?)<\/index>/.exec(t) || [])[1];
      if (sec) {
        const offs = [...sec.matchAll(/<offset[^>]*>\s*(\d+)\s*<\/offset>/g)].map(x => +x[1]);
        const tag = kind === 'mzML' ? '<spectrum' : '<scan';
        if (offs.length && (await msxText(blob, offs[0], offs[0] + tag.length)) === tag) return { offs, end: off };
      }
    }
  }
  return null;
}

function b64bytes(s) { const bin = atob(s.replace(/\s+/g, '')), u = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i); return u; }
async function inflate(u, fmt = 'deflate') { const ds = new Blob([u]).stream().pipeThrough(new DecompressionStream(fmt)); return new Uint8Array(await new Response(ds).arrayBuffer()); }

// ---- MS-Numpress (Teleman et al. 2014; reference implementation ms-numpress) ----
function npFixed(d) { return new DataView(d.buffer, d.byteOffset, 8).getFloat64(0, false); }
function npInt(d, st) { // st = {di, half}; returns unsigned 32-bit int
  let head; if (st.half === 0) head = d[st.di] >> 4; else { head = d[st.di] & 0xf; st.di++; } st.half = 1 - st.half;
  let res = 0, n;
  if (head <= 8) n = head; else { n = head - 8; for (let i = 0; i < n; i++) res |= (0xf0000000 >>> (4 * i)); }
  if (n === 8) return res >>> 0;
  for (let i = 0; i < 8 - n; i++) { let hb; if (st.half === 0) hb = d[st.di] >> 4; else { hb = d[st.di] & 0xf; st.di++; } res |= hb << (i * 4); st.half = 1 - st.half; }
  return res >>> 0;
}
function npLinear(d) {
  if (d.length < 8) return new Float64Array(0);
  const fp = npFixed(d), dv = new DataView(d.buffer, d.byteOffset, d.length), out = [];
  if (d.length < 12) return new Float64Array(0);
  let i0 = 0, i1 = dv.getUint32(8, true), i2; out.push(i1 / fp);
  if (d.length < 16) return Float64Array.from(out);
  i2 = dv.getUint32(12, true); out.push(i2 / fp);
  const st = { di: 16, half: 0 };
  while (st.di < d.length) {
    if (st.di === d.length - 1 && st.half === 1 && (d[st.di] & 0xf) === 0) break;
    i0 = i1; i1 = i2; const diff = npInt(d, st) | 0, y = i1 + (i1 - i0) + diff; out.push(y / fp); i2 = y;
  }
  return Float64Array.from(out);
}
function npPic(d) { const out = [], st = { di: 0, half: 0 }; while (st.di < d.length) { if (st.di === d.length - 1 && st.half === 1 && (d[st.di] & 0xf) === 0) break; out.push(npInt(d, st)); } return Float64Array.from(out); }
function npSlof(d) { const fp = npFixed(d), n = (d.length - 8) >> 1, out = new Float64Array(n), dv = new DataView(d.buffer, d.byteOffset, d.length); for (let i = 0; i < n; i++) out[i] = Math.exp(dv.getUint16(8 + 2 * i, true) / fp) - 1; return out; }

// decode one binary array; enc = {bits, int, zlib, numpress: 'linear'|'pic'|'slof'|null, big}
async function msxDecode(b64, enc) {
  let u = b64bytes(b64); if (!u.length) return new Float64Array(0);
  if (enc.zlib) u = await inflate(u);
  if (enc.numpress === 'linear') return npLinear(u);
  if (enc.numpress === 'pic') return npPic(u);
  if (enc.numpress === 'slof') return npSlof(u);
  const dv = new DataView(u.buffer, u.byteOffset, u.length), sz = enc.bits / 8, n = Math.floor(u.length / sz), out = new Float64Array(n), le = !enc.big;
  for (let i = 0; i < n; i++) {
    const o = i * sz;
    out[i] = enc.int ? (sz === 4 ? dv.getInt32(o, le) : Number(dv.getBigInt64(o, le))) : (sz === 4 ? dv.getFloat32(o, le) : dv.getFloat64(o, le));
  }
  return out;
}

// centroid → profile: Gaussian per centroid on a grid of FWHM/6 within ±3 FWHM
function msxRender(mz, y, R) {
  if (!mz.length) return { mz: new Float64Array(0), y: new Float32Array(0) };
  const xs = [], ys = [];
  const idx = Array.from(mz.keys()).sort((a, b) => mz[a] - mz[b]);
  let last = -Infinity;
  for (const i of idx) {
    const c = mz[i], fw = c / R, s = fw / 2.3548, st = fw / 6;
    const a = Math.max(c - 3 * fw, last + st * 0.5);
    for (let x = a; x <= c + 3 * fw; x += st) { xs.push(x); ys.push(0); }
    last = xs[xs.length - 1];
  }
  const X = Float64Array.from(xs), Y = new Float32Array(X.length);
  for (const i of idx) {
    const c = mz[i], fw = c / R, s = fw / 2.3548;
    let k = lbF(X, c - 3 * fw);
    for (; k < X.length && X[k] <= c + 3 * fw; k++) Y[k] += y[i] * Math.exp(-0.5 * ((X[k] - c) / s) ** 2);
  }
  return { mz: X, y: Y };
}

const CV = (t, acc) => { const m = new RegExp(`accession="${acc}"[^>]*?value="([^"]*)"`).exec(t) || new RegExp(`value="([^"]*)"[^>]*?accession="${acc}"`).exec(t); return m ? m[1] : null; };
const HAS = (t, acc) => t.includes(`accession="${acc}"`);

function mzmlHeader(t) {
  const ms = +(CV(t, 'MS:1000511') || 1), centroid = HAS(t, 'MS:1000127') && !HAS(t, 'MS:1000128');
  let rt = NaN; const m = /<cvParam[^>]*accession="MS:1000016"[^>]*>/.exec(t);
  if (m) { const v = +(/value="([^"]*)"/.exec(m[0]) || [])[1]; const unit = (/unitAccession="([^"]*)"/.exec(m[0]) || [])[1] || (/unitName="([^"]*)"/.exec(m[0]) || [])[1] || ''; rt = /UO:0000031|minute/.test(unit) ? v : v / 60; }
  const tic = CV(t, 'MS:1000285'), wlo = CV(t, 'MS:1000501'), whi = CV(t, 'MS:1000500'), lo = wlo ?? CV(t, 'MS:1000528'), hi = whi ?? CV(t, 'MS:1000527');
  const id = (/<spectrum\s[^>]*\bid="([^"]*)"/.exec(t) || [])[1] || '';
  return { ms, centroid, rt, tic: tic != null ? +tic : NaN, low: lo != null ? +lo : NaN, high: hi != null ? +hi : NaN, window: wlo != null && whi != null, id };
}
function mzxmlHeader(t) {
  const tag = (/<scan\s[^>]*>/.exec(t) || [''])[0], at = n => (new RegExp(`\\b${n}="([^"]*)"`).exec(tag) || [])[1];
  const rts = at('retentionTime') || '', m = /^P(?:T)?(?:(\d+(?:\.\d+)?)H)?(?:(\d+(?:\.\d+)?)M)?(?:(\d+(?:\.\d+)?)S)?$/.exec(rts);
  const rt = m ? (+(m[1] || 0)) * 60 + (+(m[2] || 0)) + (+(m[3] || 0)) / 60 : +rts / 60;
  return { ms: +(at('msLevel') || 1), centroid: at('centroided') === '1', rt, tic: +(at('totIonCurrent') ?? NaN), low: +(at('startMz') ?? at('lowMz') ?? NaN), high: +(at('endMz') ?? at('highMz') ?? NaN), window: at('startMz') != null && at('endMz') != null, id: at('num') || '' };
}

async function openMsXml(file, onStep, opts = {}) {
  const blob = await msxBlob(file);
  const head = await msxText(blob, 0, Math.min(blob.size, 65536));
  const kind = /<mzML[\s>]|<indexedmzML[\s>]/.test(head) ? 'mzML' : /<mzXML[\s>]|<msRun[\s>]/.test(head) ? 'mzXML' : null;
  if (!kind) throw new Error('Not an mzML or mzXML file.');
  const tag = kind === 'mzML' ? '<spectrum ' : '<scan ', endTag = kind === 'mzML' ? '</spectrum>' : '</scan>';
  onStep && onStep('Reading index');
  let ix = await msxIndex(blob, kind), offs, end;
  if (ix) { offs = ix.offs; end = ix.end; } else { offs = await msxScanOffsets(blob, tag, onStep); end = blob.size; }
  // mzML: spectra only (skip chromatograms, whose <chromatogram> tags are separate); the scan-tag search
  // above already excludes "<spectrumList" because of the trailing space
  const order = offs.slice().sort((a, b) => a - b);
  const nextOf = new Map(); order.forEach((o, i) => nextOf.set(o, i + 1 < order.length ? order[i + 1] : end));
  const R = opts.centroidR || 30000;
  // headers: read the start of each spectrum (cvParams come before the binary arrays)
  const index = [], hdr = kind === 'mzML' ? mzmlHeader : mzxmlHeader;
  for (let i = 0; i < offs.length; i++) {
    const o = offs[i]; let n = 4096, t;
    for (;;) { t = await msxText(blob, o, Math.min(nextOf.get(o), o + n)); if (/<binaryDataArrayList|<peaks[\s>]/.test(t) || o + n >= nextOf.get(o) || n > 1 << 20) break; n *= 4; }
    const h = hdr(t);
    index.push({ scan: i + 1, offset: o, rt: Number.isFinite(h.rt) ? h.rt : i, tic: h.tic, low: h.low, high: h.high, window: h.window, ms: h.ms, centroid: h.centroid, id: h.id });
    if (i % 200 === 0) onStep && onStep(`Reading spectrum headers ${i + 1} / ${offs.length}`);
  }
  async function arrays(e) {
    const t = await msxText(blob, e.offset, nextOf.get(e.offset));
    const stop = t.indexOf(endTag); const body = stop >= 0 ? t.slice(0, stop + endTag.length) : t;
    if (kind === 'mzML') {
      let mz = null, y = null;
      for (const m of body.matchAll(/<binaryDataArray[\s>][\s\S]*?<\/binaryDataArray>/g)) {
        const a = m[0], bin = (/<binary>([\s\S]*?)<\/binary>/.exec(a) || [])[1] || '';
        const np = HAS(a, 'MS:1002312') || HAS(a, 'MS:1002746') ? 'linear' : HAS(a, 'MS:1002313') || HAS(a, 'MS:1002747') ? 'pic' : HAS(a, 'MS:1002314') || HAS(a, 'MS:1002748') ? 'slof' : null;
        const enc = { bits: HAS(a, 'MS:1000523') || HAS(a, 'MS:1000522') ? 64 : 32, int: HAS(a, 'MS:1000519') || HAS(a, 'MS:1000522'), zlib: HAS(a, 'MS:1000574') || HAS(a, 'MS:1002746') || HAS(a, 'MS:1002747') || HAS(a, 'MS:1002748'), numpress: np, big: false };
        if (HAS(a, 'MS:1000514')) mz = await msxDecode(bin, enc); else if (HAS(a, 'MS:1000515')) y = await msxDecode(bin, enc);
      }
      return { mz: mz || new Float64Array(0), y: y || new Float64Array(0) };
    }
    const pk = /<peaks([^>]*)>([\s\S]*?)<\/peaks>/.exec(body); if (!pk) return { mz: new Float64Array(0), y: new Float64Array(0) };
    const at = n => (new RegExp(`\\b${n}="([^"]*)"`).exec(pk[1]) || [])[1];
    const v = await msxDecode(pk[2], { bits: +(at('precision') || 32), int: false, zlib: at('compressionType') === 'zlib', numpress: null, big: (at('byteOrder') || 'network') === 'network' });
    const n = v.length >> 1, mz = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) { mz[i] = v[2 * i]; y[i] = v[2 * i + 1]; }
    return { mz, y };
  }
  const byScan = new Map(index.map(e => [e.scan, e]));
  // fill missing TIC / m/z range from the data (MS1 only)
  const miss = index.filter(e => e.ms === 1 && (!Number.isFinite(e.tic) || !Number.isFinite(e.low) || !Number.isFinite(e.high)));
  for (let k = 0; k < miss.length; k++) {
    const e = miss[k], a = await arrays(e);
    if (!Number.isFinite(e.tic)) { let s = 0; for (const v of a.y) s += v; e.tic = s; }
    if (!Number.isFinite(e.low) || !Number.isFinite(e.high)) { let lo = Infinity, hi = -Infinity; for (const v of a.mz) { if (v < lo) lo = v; if (v > hi) hi = v; } e.low = lo; e.high = hi; }
    if (k % 50 === 0) onStep && onStep(`Computing TIC ${k + 1} / ${miss.length}`);
  }
  const nCent = index.filter(e => e.ms === 1 && e.centroid).length;
  return {
    format: kind, version: kind, nScans: index.length, index, fileName: file.name, centroidR: R,
    centroided: nCent > 0, nCentroid: nCent,
    allParams: async () => index.map(e => ({ 'Master Scan Number': e.ms > 1 ? 1 : 0 })),
    params: async () => ({}), coefficients: () => true,
    async profile(scan) {
      const e = byScan.get(scan); if (!e) return null;
      const a = await arrays(e);
      if (e.centroid) { const r = msxRender(a.mz, a.y, R); return [{ mz: r.mz, y: r.y }]; }
      return [{ mz: a.mz, y: Float32Array.from(a.y) }];
    },
  };
}
// Open any supported run file: Thermo .raw (by its header bytes) or mzML / mzXML (optionally .gz)
async function openRun(file, onStep, opts) {
  const h = new Uint8Array(await file.slice(0, 4).arrayBuffer());
  if (h[0] === 0x01 && h[1] === 0xa1 && h[2] === 0x46) return openRaw(file, onStep);
  return openMsXml(file, onStep, opts);
}

if (typeof module !== 'undefined') module.exports = { openMsXml, openRun, npLinear, npPic, npSlof, msxRender };

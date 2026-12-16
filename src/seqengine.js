// ===== Sequence → expected species → peak annotation =====
// Average masses, consistent with ProMass2's residue table (RES; H2O 18.015).
const H2O_AVG = 18.015, SS_AVG = 2.016, ACETYL_AVG = 42.037, MET_RES = 131.193;
const PROTEASES = {
  none: null,
  TEV: { site: 'ENLYFQ', cut: 6, label: 'TEV (ENLYFQ↓G/S)' },
  HRV3C: { site: 'LEVLFQ', cut: 6, label: 'HRV 3C / PreScission (LEVLFQ↓GP)' },
  thrombin: { site: 'LVPRGS', cut: 4, label: 'Thrombin (LVPR↓GS)' },
  FXa: { site: 'IEGR', cut: 4, label: 'Factor Xa (IEGR↓)' },
  EK: { site: 'DDDDK', cut: 5, label: 'Enterokinase (DDDDK↓)' }
};
const METAP_SMALL = new Set(['G', 'A', 'S', 'T', 'C', 'P', 'V']); // E. coli MetAP removes Met when residue 2 is small

// Chromophore maturation of GFP-like proteins (deltas relative to the unmodified sequence).
const CHROM_STATES = {
  immature: { lab: 'immature chromophore', sh: 'immature chrom.', df: {}, d: 0 },
  dehydrated: { lab: 'chromophore cyclised + dehydrated, not oxidised (−H₂O)', sh: '−H₂O chrom.', df: { H: -2, O: -1 }, d: -18.0153 },
  green: { lab: 'mature green chromophore (−H₂O −2H)', sh: 'green chrom.', df: { H: -4, O: -1 }, d: -20.0312 },
  red: { lab: 'mature red chromophore (−H₂O −4H)', sh: 'red chrom.', df: { H: -6, O: -1 }, d: -22.0471 }
};
// first residue (0-based) of the chromophore triad: x-[Y/W/H/F/X]-G closest to GFP position 65
function findChromophore(seq) {
  let best = -1, bd = Infinity;
  for (let i = 0; i + 2 < seq.length; i++) if ('YWHFX'.includes(seq[i + 1]) && seq[i + 2] === 'G') { const d = Math.abs(i + 1 - 65); if (d < bd) { bd = d; best = i; } }
  return best;
}
function chromophoreSetup(seq, c) {
  if (!c || c.type === 'none') return null;
  const pos = c.pos > 0 ? c.pos - 1 : findChromophore(seq);
  if (pos < 0 || pos + 2 >= seq.length) return { pos: -1, states: [null], err: 'no chromophore triad (x-Y/W/H/F-G) found; enter its position' };
  let states;
  const mk = (k, dev) => ({ ...CHROM_STATES[k], state: k, dev });
  if (c.type === 'gfp') states = [mk('green', 0), mk('dehydrated', 1), mk('immature', 1)];
  else if (c.type === 'red') states = [mk('red', 0), mk('green', 1), mk('dehydrated', 1), mk('immature', 1)];
  else {
    if (!String(c.custom ?? '').trim()) return { pos, states: [null], err: 'custom shift is empty: enter it (Da or a formula such as H-4O-1), or choose GFP-type or Red' };
    let df = null, d = +c.custom;
    if (!Number.isFinite(d)) { try { df = parseFormula(String(c.custom)); d = fAvg(df); } catch { return { pos, states: [null], err: 'custom shift must be a number (Da) or a formula such as H-4O-1' }; } }
    states = [{ lab: `mature chromophore (${d >= 0 ? '+' : ''}${d.toFixed(3)} Da)`, sh: '', df, d, state: 'custom', dev: 0 }, mk('immature', 1)];
  }
  return { pos, states, frag: c.type === 'red' && c.frag !== false, triad: seq.slice(pos, pos + 3) };
}
function cleanSeq(raw) { return String(raw || '').toUpperCase().replace(/[^A-Z]/g, ''); }
function checkSeq(seq) { for (let i = 0; i < seq.length; i++) { const a = seq[i]; if (a !== 'X' && !(a in RES)) return { pos: i + 1, a }; } return null; }

// opt: { ncaa: [{name, mw}] one per X site (free amino-acid MW), mis: ['Q',...], trunc: bool,
//        met: 'auto'|'keep'|'remove'|'removeAc', ss: 'reduced'|'oxidised'|'either', protease: key }
// Known side-chain reactions of ncAAs, detected from the ncAA's SMILES. Each gives a species
// in which the ncAA was incorporated and then changed (in the cell, during purification or in the source).
function ncaaDegradations(name) {
  const smi = (typeof customNcaaSmiles === 'function' && customNcaaSmiles(name)) || ((typeof SMILES_DB !== 'undefined') && SMILES_DB[name]); if (!smi) return [];
  const out = [];
  if (/B\(O\)O|OB\(O\)/.test(smi)) out.push(
    { lab: 'protodeboronated (Ar–B(OH)₂ → Ar–H)', sh: 'protodeboron.', df: { B: -1, O: -2, H: -1 } },
    { lab: 'oxidatively deboronated (Ar–B(OH)₂ → Ar–OH)', sh: 'ox. deboron.', df: { B: -1, O: -1, H: -1 } },
    { lab: 'boronic acid dehydrated (−H₂O)', sh: 'B −H₂O', df: { H: -2, O: -1 } });
  // azide, written either way round and with or without brackets on the terminal nitrogen
  if (/N\]?=\[N\+\]=\[?N/.test(smi)) out.push({ lab: 'azide reduced to amine', sh: 'N₃→NH₂', df: { N: -2, H: 2 } });
  if (/\[N\+\]\(=O\)\[O-\]/.test(smi)) out.push({ lab: 'nitro reduced to amine', sh: 'NO₂→NH₂', df: { O: -2, H: 2 } });
  if (/I(?![a-z])/.test(smi.replace(/\[[^\]]*\]/g, ''))) out.push({ lab: 'deiodinated', sh: '−I', df: { I: -1, H: 1 } });
  if (/Br/.test(smi)) out.push({ lab: 'debrominated', sh: '−Br', df: { Br: -1, H: 1 } });
  for (const d of out) d.d = fAvg(d.df);
  return out;
}
function buildSpecies(seq, opt) {
  const sites = []; for (let i = 0; i < seq.length; i++) if (seq[i] === 'X') sites.push(i);
  if (sites.length && (!opt.ncaa || opt.ncaa.length < sites.length || opt.ncaa.some(n => !n || !(n.mw > 0)))) throw new Error('Choose an ncAA for every X in the sequence.');
  const many = sites.length > 3;
  const stateList = sites.map((_, k) => {
    const st = [{ k: 'ncaa' }];
    if (!many && opt.deg !== false && opt.ncaa && opt.ncaa[k]) for (const g of ncaaDegradations(opt.ncaa[k].name)) st.push({ k: 'deg', g });
    if (!many) for (const a of opt.mis || []) st.push({ k: 'mis', a });
    if (opt.trunc) st.push({ k: 'trunc' });
    return st;
  });
  const out = [];
  const pr = PROTEASES[opt.protease] || null;
  const chrom = chromophoreSetup(seq, opt.chrom);
  const stateOf = assign => { const t = assign.find(a => a.k === 'trunc'); if (t) return 'truncated'; const m = assign.filter(a => a.k === 'mis'); if (m.length) return 'mis:' + m.map(a => a.a).join('+'); return assign.some(a => a.k === 'deg') ? 'degraded' : 'incorporated'; };
  function emit(assign) {
    // build chain as array of {m, c} (mass, letter)
    let chain = [], label = [], short = [], dev = 0, truncAt = -1;
    for (let i = 0; i < seq.length; i++) {
      const si = sites.indexOf(i);
      if (si >= 0) {
        const a = assign[si];
        if (a.k === 'trunc') { truncAt = si; label.push(`truncated at X${si + 1} (residues 1–${i})`); short.push(`trunc@X${si + 1}`); dev += 1; break; }
        if (a.k === 'mis') { chain.push({ m: RES[a.a], c: a.a, f: RESF[a.a], i }); label.push(`${a.a} at X${si + 1}`); short.push(`${a.a}@X${si + 1}`); dev += 1; continue; }
        if (a.k === 'deg') { const ab = (/\(([^)]*)\)\s*$/.exec(opt.ncaa[si].name || '') || [])[1] || 'ncAA';
          chain.push({ m: opt.ncaa[si].mw - H2O_AVG + a.g.d, c: 'X', f: opt.ncaa[si].f ? fAdd(opt.ncaa[si].f, a.g.df) : null, i }); label.push(`${ab} at X${si + 1} ${a.g.lab}`); short.push(`${ab}@X${si + 1} ${a.g.sh}`); dev += 1; continue; }
        chain.push({ m: opt.ncaa[si].mw - H2O_AVG, c: 'X', f: opt.ncaa[si].f || null, i }); continue;
      }
      chain.push({ m: RES[seq[i]], c: seq[i], f: RESF[seq[i]], i });
    }
    if (!chain.length) return;
    const variantsCleave = [{ ch: chain, lab: null, sh: null, d: 0, ntermNative: true }];
    if (pr) {
      const str = chain.map(r => r.c).join('');
      const pos = str.indexOf(pr.site);
      if (pos >= 0) {
        const cut = pos + pr.cut, A = chain.slice(0, cut), B = chain.slice(cut);
        const strA = str.slice(0, cut), strB = str.slice(cut);
        const tagA = tagsKept(findTags(strA), 1, strA.length).kept.length > 0, tagB = tagsKept(findTags(strB), 1, strB.length).kept.length > 0;
        const prodIsB = tagA || !tagB; // product = the fragment that loses the affinity tag (default: C-terminal)
        const prod = prodIsB ? B : A;
        if (prod.length) {
          variantsCleave[0].lab = 'uncleaved'; variantsCleave[0].sh = 'uncleaved'; variantsCleave[0].d = 1;
          variantsCleave.push({ ch: prod, lab: 'cleaved', sh: null, d: 0, ntermNative: !prodIsB });
        }
      }
    }
    for (const vc of variantsCleave) {
      const ch = vc.ch, str = ch.map(r => r.c).join('');
      let sum = H2O_AVG; for (const r of ch) sum += r.m;
      let F = { ...F_H2O }; for (const r of ch) { if (!r.f) { F = null; break; } F = fAdd(F, r.f); }
      const mets = [];
      if (vc.ntermNative && str[0] === 'M') {
        const expRemove = opt.met === 'auto' ? METAP_SMALL.has(str[1]) : (opt.met === 'remove' || opt.met === 'removeAc');
        const expAc = opt.met === 'removeAc';
        mets.push({ d: 0, df: {}, lab: null, sh: null, dev: expRemove ? 1 : 0, state: 'kept' });
        mets.push({ d: -MET_RES, df: fAdd({}, RESF.M, -1), lab: '−Met', sh: '−Met', dev: expRemove && !expAc ? 0 : 1, state: 'removed' });
        mets.push({ d: -MET_RES + ACETYL_AVG, df: fAdd(fAdd({}, RESF.M, -1), { C: 2, H: 2, O: 1 }), lab: '−Met +Ac', sh: '−Met +Ac', dev: expAc ? 0 : 1, state: 'removedAc' });
      } else mets.push({ d: 0, df: {}, lab: null, sh: null, dev: 0, state: null });
      let cys = 0; for (const c of str) if (c === 'C') cys++;
      const maxSS = Math.floor(cys / 2);
      // chromophore present only if all three triad residues are in this chain
      const cp = chrom && chrom.pos >= 0 ? chrom.pos : -1;
      const tri = cp >= 0 ? ch.findIndex(r => r.i === cp) : -1;
      const hasChrom = tri >= 0 && ch[tri + 2] && ch[tri + 2].i === cp + 2;
      const cStates = hasChrom ? chrom.states : [null];
      for (const mt of mets) for (let ss = 0; ss <= maxSS; ss++) for (const cs of cStates) {
        const ssDev = opt.ss === 'either' ? 0 : opt.ss === 'oxidised' ? (ss === maxSS ? 0 : 1) : (ss === 0 ? 0 : 1);
        const parts = [...label]; const sp = [...short];
        if (vc.lab) parts.unshift(vc.lab); if (vc.sh) sp.unshift(vc.sh);
        if (mt.lab) parts.push(mt.lab); if (mt.sh) sp.push(mt.sh);
        if (maxSS) { parts.push(ss + ' S–S'); if (ss !== (opt.ss === 'oxidised' ? maxSS : 0) || opt.ss === 'either') sp.push(ss + ' S–S'); }
        if (cs) { parts.push(cs.lab); if (cs.sh) sp.push(cs.sh); }
        let sf = F ? fAdd(fAdd(F, mt.df), { H: -2 * ss }) : null;
        let avg = sum + mt.d - ss * SS_AVG;
        if (cs) { if (cs.df && sf) sf = fAdd(sf, cs.df); else if (!cs.df) sf = null; avg += cs.d; }
        // residues of the parent chain this species covers, so the tags it still carries can be worked out
        const span = ch.length ? [ch[0].i + 1, ch[ch.length - 1].i + 1] : null;
        const base = { ncaaState: sites.length ? stateOf(assign) : null, cleave: pr ? (vc.lab === 'cleaved' ? 'cleaved' : 'uncleaved') : null, met: mt.state, ss, chrom: cs ? cs.state : null, span };
        const prior = dev + vc.d + mt.dev + ssDev + (cs ? cs.dev : 0);
        out.push({ ...base, formula: sf, mono: sf ? fMono(sf) : null, mass: sf ? fAvg(sf) : avg, label: parts.length ? parts.join(', ') : 'full-length', short: sp.join(' '), prior, len: str.length, seq: str });
        // red chromophore: acylimine hydrolysis splits the chain (N-fragment ends as a C-terminal carboxamide, C-fragment starts with a ketone)
        if (cs && cs.state === 'red' && chrom.frag && ss === 0 && sf) {
          let nf = { N: 1, H: 3 }; for (let k = 0; k < tri; k++) { if (!ch[k].f) { nf = null; break; } nf = fAdd(nf, ch[k].f); }
          if (nf) { if (mt.df) nf = fAdd(nf, mt.df); const cf = fAdd(fAdd(sf, F_H2O), nf, -1);
            const nlab = `N-terminal fragment ${ch[0].i + 1}–${cp} (red-chromophore hydrolysis)`, clab = `C-terminal fragment ${cp + 1}–${ch[ch.length - 1].i + 1} (red-chromophore hydrolysis)`;
            const pre = parts.filter(p => p !== cs.lab && !/S–S/.test(p));
            out.push({ ...base, frag: 'N', formula: nf, mono: fMono(nf), mass: fAvg(nf), label: [...pre, nlab].join(', '), short: [...sp.filter(x => x !== cs.sh), 'N-frag'].join(' ').trim(), prior: prior + 1, len: tri, seq: str.slice(0, tri) });
            out.push({ ...base, frag: 'C', formula: cf, mono: fMono(cf), mass: fAvg(cf), label: [...pre, clab].join(', '), short: [...sp.filter(x => x !== cs.sh), 'C-frag'].join(' ').trim(), prior: prior + 1, len: ch.length - tri, seq: str.slice(tri) }); }
        }
      }
    }
  }
  // Ragged terminal truncations (proteolysis): the expected product (or the cleaved product, with a
  // protease) lacking 1…K residues from the N- or C-terminus, with the expected Met, disulfide and
  // chromophore states, combined with every ncAA-site outcome. Truncations never reach the chromophore.
  const K = Math.max(0, Math.min(60, opt.termTrunc | 0));
  function termTrunc(assign) {
    if (!K || assign.some(a => a.k === 'trunc')) return;
    let ch = [];
    for (let i = 0; i < seq.length; i++) {
      const si = sites.indexOf(i);
      if (si < 0) { ch.push({ c: seq[i], f: RESF[seq[i]], i, si: -1 }); continue; }
      const a = assign[si], ab = (/\(([^)]*)\)\s*$/.exec(opt.ncaa[si].name || '') || [])[1] || 'ncAA';
      if (a.k === 'mis') ch.push({ c: a.a, f: RESF[a.a], i, si, lab: `${a.a} at X${si + 1}`, sh: `${a.a}@X${si + 1}`, dev: 1, st: 'mis:' + a.a });
      else if (a.k === 'deg') ch.push({ c: 'X', f: opt.ncaa[si].f ? fAdd(opt.ncaa[si].f, a.g.df) : null, i, si, lab: `${ab} at X${si + 1} ${a.g.lab}`, sh: `${ab}@X${si + 1} ${a.g.sh}`, dev: 1, st: 'degraded' });
      else ch.push({ c: 'X', f: opt.ncaa[si].f || null, i, si, dev: 0, st: 'incorporated' });
    }
    let ntNative = true;
    if (pr) { const str = ch.map(r => r.c).join(''), pos = str.indexOf(pr.site);
      if (pos >= 0) { const cut = pos + pr.cut, A = ch.slice(0, cut), B = ch.slice(cut), tagA = tagsKept(findTags(str.slice(0, cut)), 1, cut).kept.length > 0, tagB = tagsKept(findTags(str.slice(cut)), 1, str.length - cut).kept.length > 0; const isB = tagA || !tagB; ch = isB ? B : A; ntNative = !isB; } }
    if (ch.some(r => !r.f)) return;
    const cp = chrom && chrom.pos >= 0 ? chrom.pos : -1, tri = cp >= 0 ? ch.findIndex(r => r.i === cp) : -1;
    const cs = tri >= 0 ? (chrom.states.find(x => x && x.dev === 0) || null) : null;
    const str0 = ch.map(r => r.c).join(''), metRule = ntNative && str0[0] === 'M' ? (opt.met === 'auto' ? (METAP_SMALL.has(str0[1]) ? 'removed' : 'kept') : opt.met === 'remove' ? 'removed' : opt.met === 'removeAc' ? 'removedAc' : 'kept') : null;
    const mk = (part, side, k) => {
      if (part.length < 20) return;
      let f = { ...F_H2O }; for (const r of part) f = fAdd(f, r.f);
      const str = part.map(r => r.c).join(''); let met = null;
      if (side === 'C' && metRule) { met = metRule; if (met !== 'kept') f = fAdd(f, RESF.M, -1); if (met === 'removedAc') f = fAdd(f, { C: 2, H: 2, O: 1 }); }
      let cys = 0; for (const c of str) if (c === 'C') cys++; const ss = opt.ss === 'oxidised' ? Math.floor(cys / 2) : 0; f = fAdd(f, { H: -2 * ss });
      if (cs && cs.df) f = fAdd(f, cs.df); else if (cs && !cs.df) return;
      const kept = part.filter(r => r.si >= 0), dev = 1 + kept.reduce((a, r) => a + r.dev, 0);
      const rem = side === 'N' ? ch.slice(0, k) : ch.slice(ch.length - k), remS = rem.map(r => r.si >= 0 ? 'X' : r.c).join('');
      const lo = rem[0].i + 1, hi = rem[rem.length - 1].i + 1;
      const rng = lo === hi ? `residue ${lo}` : `residues ${lo}–${hi}`, tl = `lacking ${rng} (${side === 'N' ? 'N' : 'C'}-terminal ${remS.length > 14 ? remS.slice(0, 12) + '…' : remS})`;
      const labs = [...kept.filter(r => r.lab).map(r => r.lab), tl]; if (met && met !== 'kept') labs.push(met === 'removed' ? '−Met' : '−Met +Ac'); if (ss) labs.push(ss + ' S–S'); if (cs) labs.push(cs.lab);
      const shs = [...kept.filter(r => r.sh).map(r => r.sh), lo === hi ? `Δ${lo}` : `Δ${lo}–${hi}`]; if (met && met !== 'kept') shs.push(met === 'removed' ? '−Met' : '−Met +Ac'); if (cs && cs.sh) shs.push(cs.sh);
      const ncs = kept.length ? (kept.find(r => r.st.startsWith('mis')) || kept.find(r => r.st === 'degraded') || kept[0]).st : null;
      out.push({ span: part.length ? [part[0].i + 1, part[part.length - 1].i + 1] : null, ncaaState: ncs, siteRemoved: sites.length > 0 && !kept.length, cleave: pr ? 'cleaved' : null, met, ss, chrom: cs ? cs.state : null, term: side, termLen: k, formula: f, mono: fMono(f), mass: fAvg(f), label: labs.join(', '), short: shs.join(' '), prior: dev, len: part.length, seq: str });
    };
    const maxN = tri >= 0 ? Math.min(K, tri - 1) : K, maxC = tri >= 0 ? Math.min(K, ch.length - (tri + 3) - 1) : K;
    for (let k = 1; k <= maxN; k++) mk(ch.slice(k), 'N', k);
    for (let k = 1; k <= maxC; k++) mk(ch.slice(0, ch.length - k), 'C', k);
  }
  (function rec(k, acc) {
    if (k === sites.length) { emit(acc); termTrunc(acc); return; }
    for (const s of stateList[k]) { acc.push(s); if (s.k === 'trunc') { emit(acc.concat(stateList.slice(k + 1).map(() => ({ k: 'ncaa' })))); acc.pop(); continue; } rec(k + 1, acc); acc.pop(); }
  })(0, []);
  // de-duplicate identical masses+labels, sort: prior, then mass
  const seen = new Set(), res = [];
  for (const s of out.sort((a, b) => a.prior - b.prior || b.mass - a.mass)) { const key = s.label + '|' + s.mass.toFixed(3); if (seen.has(key)) continue; seen.add(key); res.push(s); }
  if (res.length) res[0].main = true;
  return { species: res, sites: sites.map(i => i + 1), limited: many, chrom };
}

// Modification candidates (sorted by mass shift) for combination with species.
function modCandidates(mods, o) {
  const depth = Math.max(0, Math.min(3, o.depth ?? 2)), maxMult = o.maxMult || 3, m = mods.length, cand = [];
  const lab = ids => { const cnt = new Map(); for (const i of ids) cnt.set(i, (cnt.get(i) || 0) + 1); return [...cnt].map(([i, c]) => (c > 1 ? c + '× ' : '') + mods[i].n).join(' + '); };
  const sh = ids => { const cnt = new Map(); for (const i of ids) cnt.set(i, (cnt.get(i) || 0) + 1); return [...cnt].map(([i, c]) => { const md = mods[i], bare = md.s || md.n.replace(/\s*\(.*$/, ''); return (md.ns ? '' : (md.d < 0 ? '−' : '+')) + (c > 1 ? c + '×' : '') + bare; }).join(' '); };
  if (depth >= 1) for (let i = 0; i < m; i++) for (let k = 1; k <= maxMult; k++) cand.push({ ids: Array(k).fill(i), d: mods[i].d * k });
  if (depth >= 2) for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) cand.push({ ids: [i, j], d: mods[i].d + mods[j].d });
  if (depth >= 3) for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) for (let k = j + 1; k < m; k++) cand.push({ ids: [i, j, k], d: mods[i].d + mods[j].d + mods[k].d });
  // drop combinations of different modifications that (nearly) cancel each other, e.g. +NH3 and −NH3
  for (let i = cand.length - 1; i >= 0; i--) { const c = cand[i]; if (new Set(c.ids).size > 1 && Math.abs(c.d) < 0.5) cand.splice(i, 1); }
  for (const c of cand) {
    c.n = c.ids.length; c.text = lab(c.ids); c.short = sh(c.ids);
    let f = {}, dm = 0; for (const i of c.ids) { if (!mods[i].f) { f = null; break; } f = fAdd(f, mods[i].f); dm += mods[i].dm; }
    c.f = f; c.dm = f ? dm : null;
    c.pen = c.ids.reduce((a, i) => a + (mods[i].cm ? 1 : 2), 0); c.rare = c.ids.some(i => !mods[i].cm);
    // residue requirements: residues of class r (count), the N-terminal residue nt, or a sequence motif (tag)
    const need = new Map(); c.nt = []; c.tag = null;
    for (const i of c.ids) { const md = mods[i]; if (md.r) need.set(md.r, (need.get(md.r) || 0) + 1); if (md.nt) c.nt.push(md.nt); if (md.tag) c.tag = md.tag; }
    c.need = need.size ? [...need] : null;
  }
  cand.sort((a, b) => a.d - b.d);
  return cand;
}

// For each peak: species alone, or species + modification(s), within tol.
// Ranking is a penalised score: each departure from the expected product costs 1, a common
// modification (Na, K, oxidation, gluconoylation…) 1, any other modification 2, and the mass
// error (err / (tol/2))² / 2. Confidence tiers:
//   confident  – ≤ 2 departures in total, at most one (common) modification, |err| ≤ tol/2, and no
//                other hit of a different species within 1 score unit;
//   tentative  – ≤ 2 departures in total (a rare modification counts 2) and |err| ≤ tol, or a
//                confident-grade hit with a different species close behind (ambiguous);
//   unassigned – anything else (the hits are shown only as candidates).
// can the modification(s) of candidate c sit on species sp? (residue classes, N-terminus, tag motif)
function siteOK(c, sp) {
  if (!sp.seq) return true;
  if (c.tag && !sp.seq.includes(c.tag)) return false;
  if (c.nt.length) { const nt = sp.met && sp.met !== 'kept' ? sp.seq[1] : sp.seq[0]; if (c.nt.some(set => !set.includes(nt))) return false; }
  if (c.need) for (const [set, k] of c.need) { let n = 0; for (const ch of sp.seq) if (set.includes(ch)) n++; if (n < k) return false; }
  return true;
}
function scoreHit(h, tol) { const e = h.err / (tol / 2); h.dev = h.sp.prior + (h.pen || 0); h.cost = h.dev + 0.5 * e * e; return h; }
function annotateWithSpecies(peaks, species, mods, o) {
  const mono = !!o.mono, topN = o.topN || 3;
  let cand = modCandidates(mods, o);
  if (mono) { cand = cand.filter(c => c.dm !== null).sort((a, b) => a.dm - b.dm); species = species.filter(s => s.mono); }
  const key = mono ? 'dm' : 'd', ds = Float64Array.from(cand, c => c[key]);
  const lbD = v => { let lo = 0, hi = ds.length; while (lo < hi) { const mm = (lo + hi) >> 1; if (ds[mm] < v) lo = mm + 1; else hi = mm; } return lo; };
  // best (lowest) score of any species ± modification combination at mass M, without building hit objects
  const bestCost = (M, tol) => {
    let b = Infinity;
    for (const sp of species) {
      const need = M - (mono ? sp.mono : sp.mass);
      if (Math.abs(need) <= tol) { const e = need / (tol / 2), c = sp.prior + 0.5 * e * e; if (c < b) b = c; }
      for (let i = lbD(need - tol); i < ds.length && ds[i] <= need + tol; i++) {
        const cd = cand[i], pen = lrn(cd, tol) ? 1 : cd.pen; if (sp.prior + pen >= b) continue; if (!siteOK(cd, sp)) continue;
        const e = (need - cd[key]) / (tol / 2), c = sp.prior + pen + 0.5 * e * e; if (c < b) b = c;
      }
    }
    return b;
  };
  // Decoys: nDec masses spread quasi-uniformly over M ± (3·tol … span), excluding the observed mass
  // itself. p = chance that a mass with no relation to this protein, in the same neighbourhood and
  // searched the same way, scores at least as well as the best assignment.
  const nDec = o.decoys == null ? 200 : o.decoys, span = o.decoySpan || 300;
  // learned adduct steps (ladders in this spectrum or the user's library): a single modification
  // matching one is scored as common
  const learned = (o.learned || []).filter(Number.isFinite);
  const lrn = (c, tol) => c.n === 1 && learned.some(d => Math.abs(c[key] - d) <= tol);
  const out = peaks.map(q => {
    const hits = [], M = mono ? q.mono : q.avg, tol = mono ? o.ppm * 1e-6 * M : o.tol;
    for (const sp of species) {
      const need = M - (mono ? sp.mono : sp.mass);
      if (Math.abs(need) <= tol) hits.push(scoreHit({ n: 0, pen: 0, rare: false, prior: sp.prior, err: need, ppm: need / M * 1e6, sp, f: sp.formula, text: sp.label, short: sp.short || (sp.main ? 'expected' : sp.label) }, tol));
      for (let i = lbD(need - tol); i < ds.length && ds[i] <= need + tol; i++) {
        const c = cand[i]; if (!siteOK(c, sp)) continue; const L = lrn(c, tol);
        hits.push(scoreHit({ n: c.n, pen: L ? 1 : c.pen, rare: L ? false : c.rare, learned: L, prior: sp.prior, err: need - c[key], ppm: (need - c[key]) / M * 1e6, sp, f: sp.formula && c.f ? fAdd(sp.formula, c.f) : null, text: sp.label + ' + ' + c.text, short: ((sp.short ? sp.short + ' ' : '') + c.short).trim() }, tol));
      }
    }
    hits.sort((a, b) => a.cost - b.cost || Math.abs(a.err) - Math.abs(b.err));
    const seen = new Set(), uniq = [];
    for (const h of hits) { if (seen.has(h.text)) continue; seen.add(h.text); uniq.push(h); }
    for (const h of uniq) h.tier = h.dev <= 2 && h.n <= 1 && !h.rare && Math.abs(h.err) <= tol / 2 ? 'confident' : h.dev <= 2 ? 'tentative' : 'unassigned';
    const best = uniq[0];
    let alts = [], p = null;
    if (best) {
      alts = uniq.filter(h => h !== best && h.cost <= best.cost + 1).slice(0, 10);
      if (best.tier === 'confident' && alts.some(h => h.sp !== best.sp)) { best.tier = 'tentative'; best.ambiguous = true; }
      if (nDec > 0) {
        const lo = 3 * tol, w = Math.max(span, 10 * tol) - lo; let k = 0;
        for (let j = 0; j < nDec; j++) { const u = (j * 0.6180339887 + 0.5) % 1, s = (j & 1 ? 1 : -1) * (lo + u * w); if (bestCost(M + s, tol) <= best.cost + 1e-9) k++; }
        p = (k + 1) / (nDec + 1); best.p = p;
        if (best.tier === 'confident' && p > (o.pMax || 0.05)) { best.tier = 'tentative'; best.chance = true; }
      }
    }
    return { matches: uniq.slice(0, topN), alts, tier: best ? best.tier : 'unassigned', p };
  });
  // Benjamini–Hochberg q-values across the peaks that have an assignment
  const idx = out.map((r, i) => i).filter(i => out[i].p != null).sort((a, b) => out[a].p - out[b].p);
  let qm = 1;
  for (let r = idx.length - 1; r >= 0; r--) { const i = idx[r]; qm = Math.min(qm, out[i].p * idx.length / (r + 1)); out[i].q = qm; if (out[i].matches[0]) out[i].matches[0].q = qm; }
  return out;
}

if (typeof module !== 'undefined') module.exports = { ncaaDegradations, findChromophore, chromophoreSetup, CHROM_STATES, buildSpecies, modCandidates, annotateWithSpecies, cleanSeq, checkSeq, PROTEASES };

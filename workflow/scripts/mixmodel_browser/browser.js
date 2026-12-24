/* Mixture-model barplot browser. Data: [header, row, row, ...] with one row per
   sample in plot order: [id, label, facet, isSource, [meta...], [run...]],
   isSource = 0/1 for the same role in every fit, or the list of fit indices
   where the sample is a fitted source,
   run = 0 (absent) or [[p per mille...], [se per mille...], [stats...]]; with
   header enc 'sparse' the first two lists are flat [k, value, ...] pairs holding
   only the non-zero entries. */
{
'use strict';
const $ = i => document.getElementById(i);
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[c]));
const RUNCOL = ['#a8551b', '#1d6fa3', '#2e7d32', '#7b3fa0', '#b8860b', '#00838f'];
const PLOT_BW = 6.4;              // plot_mixmodel.R: 15 bars per inch, 96 px per inch
const MAX_BW = 80;
let HB = 176, SB = 92;
const MB = 20;        // horizontal label row per upper grouping level
const LB = 20, RS = 10, TG = 8;   // header, sample labels, track label, residual strip, gap

let H, N = 0, ids, labels, facet, isSrc, srcVar = false, M, RUNS, SRC, colIdx = {};
// LV[d]: groups at nesting level d ({label, s, e, parent}); LI[d][j]: group of position j at level d
let ord = new Int32Array(0), grp = new Int32Array(0), c1 = new Int32Array(0), c2 = new Int32Array(0), posOf, G = [], n = 0;
let LV = [[]], LI = [grp], KEYS = ['facet'];
let bw = PLOT_BW, x0 = 0, W = 800, Hc = 400, dpr = 1, gp = 0;
let layout = {tracks: [], diff: null, sbY: 0};
let hl = [];
const st = {gby: 'facet', sub: 'none', sub2: 'none', gord: 'plot', sby: 'plot', rev: false, srun: 0,
  qual: null, kind: {ancient: true, modern: true, target: true, source: true},
  runOn: [], runOrder: [], dif: true, difa: 0, difb: 1, th: 0};
let C = {};
const cv = $('cv'), ctx = cv.getContext('2d'), ov = $('ov'), octx = ov.getContext('2d');
const ovBuf = document.createElement('canvas');

/* ---------- loading ---------- */
async function getText() {
  const el = $('mmb-data');
  if (el) return el.textContent;
  const res = await fetch('data.json');
  if (!res.ok) throw new Error('data.json: HTTP ' + res.status);
  if (!res.body) return res.text();
  const rd = res.body.getReader(), parts = [];
  let got = 0;
  for (;;) {
    const {done, value} = await rd.read();
    if (done) break;
    parts.push(value); got += value.length;
    $('sub').textContent = `Loading data… ${(got / 1e6).toFixed(1)} MB`;
  }
  const buf = new Uint8Array(got);
  let o = 0;
  for (const p of parts) { buf.set(p, o); o += p.length; }
  return new TextDecoder().decode(buf);
}

function ingest(arr) {
  H = arr[0];
  N = arr.length - 1;
  ids = new Array(N); labels = new Array(N);
  facet = new Int32Array(N); isSrc = new Uint8Array(N);
  M = H.cols.map(() => new Array(N));
  H.cols.forEach((c, i) => { colIdx[c.key] = i; });
  SRC = H.sources.map((s, g) => ({...s, g}));
  const names = {};
  for (const s of SRC) names[s.name] = (names[s.name] || 0) + 1;
  for (const s of SRC) s.show = names[s.name] > 1 && s.cluster ? `${s.name} (${s.cluster})` : s.name;
  RUNS = H.runs.map((r, ri) => {
    const K = r.sources.length, ns = r.stats.length;
    return {label: r.label, src: r.sources, K, ns, stats: r.stats, col: RUNCOL[ri % RUNCOL.length],
      loc: new Map(r.sources.map((g, k) => [g, k])),
      P: new Uint16Array(N * K), SE: new Uint16Array(N * K), tot: new Uint16Array(N),
      has: new Uint8Array(N), S: new Uint8Array(N), ST: new Float32Array(N * ns).fill(NaN),
      ri: r.stats.indexOf('res_norm')};
  });
  const sparse = H.enc === 'sparse';
  for (let i = 0; i < N; i++) {
    const row = arr[i + 1];
    ids[i] = row[0]; labels[i] = row[1]; facet[i] = row[2];
    const sf = row[3];   // source in all fits (1), none (0), or in the listed fits
    if (Array.isArray(sf)) { srcVar = true; isSrc[i] = sf.length ? 1 : 0; for (const r of sf) RUNS[r].S[i] = 1; }
    else { isSrc[i] = sf; if (sf) for (const R of RUNS) R.S[i] = 1; }
    const mv = row[4];
    for (let c = 0; c < M.length; c++) M[c][i] = mv[c];
    const rr = row[5];
    for (let r = 0; r < RUNS.length; r++) {
      const x = rr[r];
      if (!x) continue;
      const R = RUNS[r], o = i * R.K;
      R.has[i] = 1;
      let t = 0;
      if (sparse) {  // flat [k, value, ...] pairs of non-zero entries
        const p = x[0], se = x[1];
        for (let j = 0; j < p.length; j += 2) { R.P[o + p[j]] = p[j + 1]; t += p[j + 1]; }
        for (let j = 0; j < se.length; j += 2) R.SE[o + se[j]] = se[j + 1];
      } else {
        for (let k = 0; k < R.K; k++) { R.P[o + k] = x[0][k]; R.SE[o + k] = x[1][k]; t += x[0][k]; }
      }
      R.tot[i] = t;
      for (let s = 0; s < R.ns; s++) R.ST[i * R.ns + s] = x[2][s] ?? NaN;
    }
  }
  for (const R of RUNS) {
    if (R.ri < 0) continue;
    const v = [];
    for (let i = 0; i < N; i++) { const x = R.ST[i * R.ns + R.ri]; if (Number.isFinite(x)) v.push(x); }
    v.sort((a, b) => a - b);
    R.resLo = v.length ? v[0] : 0;
    R.resHi = v.length ? v[Math.floor(0.99 * (v.length - 1))] : 1;
  }
}

/* ---------- metadata helpers ---------- */
const role = k => (H.roles && H.roles[k] != null && colIdx[H.roles[k]] != null) ? colIdx[H.roles[k]] : -1;
function val(c, i) {
  const v = M[c][i];
  if (v == null) return null;
  return H.cols[c].type === 'cat' ? H.cols[c].levels[v] : v;
}
function isModern(i) {
  const c = role('modern');
  return c >= 0 && val(c, i) === H.roles.modernValue;
}
function age(i) { const c = role('age'); return c >= 0 ? M[c][i] : null; }
function quality(i) { const c = role('quality'); return c >= 0 ? (val(c, i) ?? 'unknown') : 'unknown'; }
const facetName = i => facet[i] >= 0 ? H.facets[facet[i]] : 'unassigned';
const short = f => { const k = f.indexOf(':'); return k >= 0 ? f.slice(k + 1) : f; };
const BINS = [[1000, '0–1 ka'], [2000, '1–2 ka'], [3000, '2–3 ka'], [5000, '3–5 ka'], [8000, '5–8 ka'],
  [12000, '8–12 ka'], [20000, '12–20 ka'], [Infinity, '≥20 ka']];
function period(i) {
  if (isModern(i)) return ['Present-day', 99];
  const a = age(i);
  if (a == null) return ['Undated', 100];
  for (let b = 0; b < BINS.length; b++) if (a < BINS[b][0]) return [BINS[b][1], BINS.length - b];
  return ['Undated', 100];
}
function fmt(c, v) {
  const k = H.cols[c].key;
  if (typeof v !== 'number') return String(v);
  if (k === H.roles.age) return v.toLocaleString() + ' BP';
  if (/^gp/.test(k)) return v.toFixed(4);
  if (/^dp/.test(k)) return v.toFixed(3) + '×';
  return String(v);
}

/* ---------- options ---------- */
function setupOptions() {
  const gb = [['facet', 'Cluster (plot blocks)']];
  const sb = [['plot', 'As in plots'], ['dom', 'Main component'], ['hl', 'Highlighted share']];
  if (RUNS.some(R => R.ri >= 0)) sb.push(['res', 'Fit residual']);
  if (role('age') >= 0) { gb.push(['period', 'Period']); sb.push(['n:' + H.roles.age, 'Age, oldest first']); }
  H.cols.forEach(c => {
    if (c.type === 'cat' && c.key !== 'flag_detail') gb.push(['c:' + c.key, c.label]);
    if (c.type === 'num' && c.key !== H.roles.age) sb.push(['n:' + c.key, c.label]);
  });
  H.cols.forEach(c => { if (c.type === 'cat' && c.key !== 'flag_detail') sb.push(['c:' + c.key, c.label]); });
  gb.push(['none', 'No grouping']);
  $('gby').innerHTML = gb.map(([v, l]) => `<option value="${esc(v)}">${esc(l)}</option>`).join('');
  const subOpts = [['none', 'None'], ...gb.filter(([v]) => v !== 'none')].map(([v, l]) => `<option value="${esc(v)}">${esc(l)}</option>`).join('');
  $('subby').innerHTML = subOpts; $('subby2').innerHTML = subOpts;
  $('sby').innerHTML = sb.map(([v, l]) => `<option value="${esc(v)}">${esc(l)}</option>`).join('');
  const ro = RUNS.map((R, r) => `<option value="${r}">${esc(R.label)}</option>`).join('');
  $('srun').innerHTML = ro; $('difa').innerHTML = ro; $('difb').innerHTML = ro;

  const qc = role('quality');
  const ql = qc >= 0 ? [...H.cols[qc].levels] : [];
  if (qc >= 0 && M[qc].some(v => v == null)) ql.push('unknown');
  if (!st.qual) st.qual = Object.fromEntries(ql.map(q => [q, true]));
  $('qual').innerHTML = ql.map(q => `<button type="button" class="chip" data-q="${esc(q)}" aria-pressed="${st.qual[q] !== false}">${esc(q)}</button>`).join('');
  if (H.quality) $('qual').title = 'Quality: ' + H.quality;
  const kinds = [];
  if (role('modern') >= 0) kinds.push(['ancient', 'Ancient'], ['modern', 'Present-day']);
  if (isSrc.some(x => x)) kinds.push(['target', 'Targets'], ['source', 'Fitted sources']);
  $('kind').innerHTML = kinds.map(([k, l]) => `<button type="button" class="chip" data-k="${k}" aria-pressed="${st.kind[k]}"${k === 'source' && srcVar ? ' title="Samples that are a fitted source in at least one fit"' : k === 'target' && srcVar ? ' title="Samples that are never a fitted source"' : ''}>${l}</button>`).join('');

  if (st.runOn.length !== RUNS.length) { st.runOn = RUNS.map(() => true); st.runOrder = RUNS.map((_, r) => r); }
  if (RUNS.length < 2) { $('diffbox').hidden = true; st.dif = false; }
  renderRuns(); renderLegend(); syncControls();
}
function syncControls() {
  $('gby').value = st.gby; $('subby').value = st.sub; $('subby2').value = st.sub2; $('gord').value = st.gord; $('sby').value = st.sby;
  $('srun').value = st.srun; $('difa').value = st.difa; $('difb').value = st.difb;
  $('dif').checked = st.dif; $('sdir').textContent = st.rev ? '↑' : '↓';
  $('sdir').setAttribute('aria-pressed', st.rev);
}
function renderRuns() {
  $('runs').innerHTML = st.runOrder.map((r, i) => `<span class="chip run" aria-pressed="${st.runOn[r]}">`
    + `<span class="sw" style="background:${RUNS[r].col}"></span>`
    + `<button type="button" class="mv tg" data-r="${r}" aria-pressed="${st.runOn[r]}" title="Show or hide">${esc(RUNS[r].label)}</button>`
    + (i > 0 ? `<button type="button" class="mv" data-r="${r}" data-d="-1" aria-label="Move up">▲</button>` : '')
    + (i < st.runOrder.length - 1 ? `<button type="button" class="mv" data-r="${r}" data-d="1" aria-label="Move down">▼</button>` : '')
    + '</span>').join('');
}
function renderLegend() {
  const used = new Set(RUNS.flatMap(R => R.src));
  $('chips').innerHTML = SRC.filter(s => used.has(s.g)).map(s =>
    `<button type="button" class="chip${hl.includes(s.g) ? ' on' : ''}" data-g="${s.g}" aria-pressed="${hl.includes(s.g)}" title="${esc(s.id)}">`
    + `<span class="sw" style="background:${esc(s.color)}"></span>${esc(s.show)}</button>`).join('');
  $('clr').hidden = !hl.length;
  $('leg').classList.toggle('hl', hl.length > 0);
}

/* ---------- grouping and ordering ---------- */
function visible(i) {
  if (st.qual && st.qual[quality(i)] === false) return false;
  if (role('modern') >= 0) { if (isModern(i) ? !st.kind.modern : !st.kind.ancient) return false; }
  if (isSrc[i] ? !st.kind.source : !st.kind.target) return false;
  return true;
}
function groupKey(g) {
  if (g === 'facet') return i => [facetName(i), null];
  if (g === 'period') return period;
  if (g === 'none') return () => ['All samples', 0];
  const c = colIdx[g.slice(2)];
  const nat = H.cols[c].key === H.roles.quality;
  return i => { const v = M[c][i]; return v == null ? ['(missing)', 1e9] : [H.cols[c].levels[v], nat ? v : null]; };
}
function frac(R, i, k) { return R.tot[i] ? R.P[i * R.K + k] / R.tot[i] : 0; }
function dominant(R, i) {
  if (!R.has[i]) return [1e9, 0];
  let b = -1, bv = -1;
  for (let k = 0; k < R.K; k++) { const v = R.P[i * R.K + k]; if (v > bv) { bv = v; b = k; } }
  return [R.src[b], R.tot[i] ? bv / R.tot[i] : 0];
}
function hlShare(R, i) {
  if (!R.has[i]) return null;
  let s = 0;
  for (const g of hl) { const k = R.loc.get(g); if (k !== undefined) s += frac(R, i, k); }
  return s;
}
function sorter() {
  const R = RUNS[st.srun], s = st.sby, rv = st.rev ? -1 : 1;
  const num = f => (a, b) => {
    const va = f(a), vb = f(b), na = va == null || Number.isNaN(va), nb = vb == null || Number.isNaN(vb);
    if (na || nb) return na - nb || a - b;
    return (va - vb) * rv || a - b;
  };
  const domCmp = (a, b) => { const [ga, pa] = dominant(R, a), [gb, pb] = dominant(R, b); return ((ga - gb) || (pb - pa)) * rv || a - b; };
  if (s === 'plot') return (a, b) => (a - b) * rv;
  if (s === 'dom' || (s === 'hl' && !hl.length)) return domCmp;
  if (s === 'hl') return num(i => { const v = hlShare(R, i); return v == null ? null : -v; });
  if (s === 'res') return num(i => R.ri >= 0 && R.has[i] ? -R.ST[i * R.ns + R.ri] : null);
  const c = colIdx[s.slice(2)];
  if (s.startsWith('n:')) {
    const old = H.cols[c].key === H.roles.age;
    return num(i => {
      let v = M[c][i];
      if (v == null && old && isModern(i)) v = 0;
      if (v == null) return null;
      return old ? -v : v;
    });
  }
  const lv = H.cols[c].levels;
  return (a, b) => {
    const va = M[c][a], vb = M[c][b];
    if (va == null || vb == null) return (va == null) - (vb == null) || a - b;
    return lv[va].localeCompare(lv[vb]) * rv || a - b;
  };
}
function rebuild(keep = true) {
  const anchor = keep && n ? ord[Math.max(0, Math.min(n - 1, idxAt(W / 2)))] : -1;
  const vis = [];
  for (let i = 0; i < N; i++) if (visible(i)) vis.push(i);
  // up to three nested grouping levels; 'none' and repeats are dropped
  const ks = [st.gby, st.sub, st.sub2].filter(k => k && k !== 'none');
  KEYS = ks.filter((k, i) => ks.indexOf(k) === i);
  if (!KEYS.length) KEYS = ['none'];
  const D = KEYS.length, cmp = sorter();
  const nest = (items, d) => {
    const gs = orderGroups(split(items, groupKey(KEYS[d])));
    for (const g of gs) { if (d + 1 < D) g.kids = nest(g.items, d + 1); else g.items.sort(cmp); }
    return gs;
  };
  const tree = nest(vis, 0);
  n = vis.length;
  ord = new Int32Array(n); posOf = new Int32Array(N).fill(-1);
  LV = KEYS.map(() => []); LI = KEYS.map(() => new Int32Array(n));
  let j = 0;
  const cur = new Int32Array(D);
  const walk = (gs, d, parent) => {
    for (const g of gs) {
      const node = {label: g.label, s: j, e: j, parent};
      cur[d] = LV[d].length; LV[d].push(node);
      if (g.kids) walk(g.kids, d + 1, cur[d]);
      else for (const i of g.items) { ord[j] = i; for (let k = 0; k < D; k++) LI[k][j] = cur[k]; posOf[i] = j; j++; }
      node.e = j;
    }
  };
  walk(tree, 0, -1);
  grp = LI[0]; G = LV[0];
  c1 = new Int32Array(n); c2 = new Int32Array(n);
  for (let p = 0; p < n; p++) {
    if (D > 1) c1[p] = LI[1][p] - LI[0][p];
    if (D > 2) c2[p] = LI[2][p] - LI[1][p];
  }
  measureCache.clear();
  if (anchor >= 0 && posOf[anchor] >= 0) x0 = xAbs(posOf[anchor], bw, gap(bw)) - W / 2 + bw / 2;
  clampX();
  status(); drawOverview(); req();
  save();
}
function split(items, key) {
  const gm = new Map();
  for (const i of items) {
    const [lab, nat] = key(i);
    let g = gm.get(lab);
    if (!g) { g = {label: lab, nat, items: [], first: i}; gm.set(lab, g); }
    g.items.push(i);
  }
  return [...gm.values()];
}
function orderGroups(groups) {
  const R = RUNS[st.srun], o = st.gord;
  if (o === 'plot') groups.sort((a, b) => (a.nat ?? a.first) - (b.nat ?? b.first) || a.first - b.first);
  else if (o === 'name') groups.sort((a, b) => a.label.localeCompare(b.label));
  else if (o === 'size') groups.sort((a, b) => b.items.length - a.items.length || a.first - b.first);
  else if (o === 'age') {
    const ma = g => { let s = 0, c = 0; for (const i of g.items) { const a = isModern(i) ? 0 : age(i); if (a != null) { s += a; c++; } } return c ? s / c : -1; };
    groups.forEach(g => { g.ma = ma(g); });
    groups.sort((a, b) => b.ma - a.ma || a.first - b.first);
  } else if (o === 'dom') {
    groups.forEach(g => {
      const m = new Float64Array(R.K);
      for (const i of g.items) for (let k = 0; k < R.K; k++) m[k] += frac(R, i, k);
      let b = 0;
      for (let k = 1; k < R.K; k++) if (m[k] > m[b]) b = k;
      g.dg = R.src[b]; g.dp = m[b] / Math.max(1, g.items.length);
    });
    groups.sort((a, b) => a.dg - b.dg || b.dp - a.dp || a.first - b.first);
  }
  return groups;
}

/* ---------- geometry ---------- */
const gap = b => Math.min(5, b * 0.75);          // between main groups
const sgap = b => Math.min(2, b * 0.3);          // between subgroups
const tgap = b => Math.min(1, b * 0.15);         // between third-level groups
const xAbs = (j, b, g) => j * b + grp[j] * g + c1[j] * sgap(b) + c2[j] * tgap(b);
function totalW(b, g) {
  if (!n) return 0;
  const l0 = LV[0].length, l1 = LV.length > 1 ? LV[1].length : l0, l2 = LV.length > 2 ? LV[2].length : l1;
  return n * b + (l0 - 1) * g + (l1 - l0) * sgap(b) + (l2 - l1) * tgap(b);
}
function idxAtS(x, b, g) {      // largest j with xAbs(j) <= x
  if (!n) return -1;
  let lo = 0, hi = n - 1;
  if (x < 0) return -1;
  while (lo < hi) { const m = (lo + hi + 1) >> 1; if (xAbs(m, b, g) <= x) lo = m; else hi = m - 1; }
  return lo;
}
const idxAt = sx => idxAtS(sx + x0, bw, gap(bw));
const X = j => xAbs(j, bw, gp) - x0;
function fitBw(w) {
  if (!n) return PLOT_BW;
  let lo = 1e-5, hi = w / n;                      // total width grows with bar width
  for (let it = 0; it < 50; it++) { const m = (lo + hi) / 2; if (totalW(m, gap(m)) > w) hi = m; else lo = m; }
  return Math.max(1e-5, lo);
}
function clampX() {
  const tw = totalW(bw, gap(bw));
  x0 = tw <= W ? 0 : Math.max(0, Math.min(x0, tw - W));
}
function zoomAt(f, sx) {
  if (!n) return;
  const g0 = gap(bw);
  let j = idxAtS(sx + x0, bw, g0);
  j = Math.max(0, Math.min(n - 1, j));
  const fr = Math.max(0, Math.min(1.5, (sx + x0 - xAbs(j, bw, g0)) / bw));
  bw = Math.max(Math.min(fitBw(W), PLOT_BW), Math.min(MAX_BW, bw * f));
  x0 = xAbs(j, bw, gap(bw)) + fr * bw - sx;
  clampX(); req();
}
function centerOn(j, b) {
  if (b) bw = b;
  x0 = xAbs(j, bw, gap(bw)) + bw / 2 - W / 2;
  clampX(); req();
}

/* ---------- layout ---------- */
function visRuns() { return st.runOrder.filter(r => st.runOn[r]); }
function diffRuns() {
  if (!st.dif || RUNS.length < 2) return null;
  const a = +st.difa, b = +st.difb;
  if (a === b) return null;
  const A = RUNS[a], B = RUNS[b];
  if (A.K !== B.K || A.src.some((g, k) => B.src[k] !== g)) return {a, b, bad: true};
  return {a, b};
}
const smallMQ = matchMedia('(max-width: 700px), (max-height: 560px)');
let vhW = -1, vh = 600;
function doLayout() {
  const main = $('main'), small = smallMQ.matches;
  W = Math.max(200, main.clientWidth);
  HB = small ? 118 : 176; SB = small ? 70 : 92;
  // phones: the page scrolls, so size tracks to the screen (cached per width, since
  // the address bar changes innerHeight while scrolling)
  if (W !== vhW) { vhW = W; vh = Math.max(420, innerHeight - 40); }
  const vr = visRuns(), df = diffRuns();
  const avail = (small ? vh : main.clientHeight) - HB - SB - vr.length * (LB + RS + TG) - (df ? LB + TG : 0);
  const auto = Math.max(60, Math.floor(avail / Math.max(1, vr.length + (df ? 0.6 : 0))));
  const th = st.th || auto;
  if (!st.th) $('th').value = Math.min(400, th);
  let y = HB;
  layout.tracks = vr.map(r => { const t = {r, y, by: y + LB + RS, h: th}; y += LB + RS + th + TG; return t; });
  layout.diff = df ? {...df, y, by: y + LB, h: Math.max(40, Math.round(th * 0.6))} : null;
  if (df) y += LB + layout.diff.h + TG;
  layout.sbY = y;
  Hc = y + SB;
  dpr = window.devicePixelRatio || 1;
  cv.style.height = Hc + 'px';
  cv.width = Math.round(W * dpr); cv.height = Math.round(Hc * dpr);
  const ow = $('ovw').clientWidth - 32, oh = 32;
  ov.width = Math.round(ow * dpr); ov.height = Math.round(oh * dpr);
  ovBuf.width = ov.width; ovBuf.height = ov.height;
  clampX();
}

/* ---------- colours ---------- */
function resolveColours() {
  const p = $('probe');
  for (const k of ['ink', 'muted', 'line', 'band1', 'band2', 'rest', 'res', 'bg', 'acc']) {
    p.style.color = `var(--${k})`;
    C[k] = getComputedStyle(p).color;
  }
}

/* ---------- drawing ---------- */
let pending = false, flash = null, hOff = 0;  // hOff: header offset, keeps it pinned while scrolling
function headerOffset() {
  // top of the visible area in canvas coordinates: #main scrolls on large screens, the page on phones
  const top = smallMQ.matches ? 0 : $('main').getBoundingClientRect().top;
  return Math.max(0, Math.min(top - cv.getBoundingClientRect().top, layout.sbY - HB));
}
function req() { if (!pending) { pending = true; requestAnimationFrame(draw); } }
const measureCache = new Map();
function fitText(c, s, max) {
  const key = s + '|' + max;
  let t = measureCache.get(key);
  if (t !== undefined) return t;
  t = s;
  if (c.measureText(t).width > max) {    // shorten, keeping a recipient facet's "_r" suffix
    const suf = /_r$/.test(s) ? '…_r' : '…', body = suf === '…' ? s : s.slice(0, -2);
    let lo = 0, hi = body.length;
    while (lo < hi) { const m = (lo + hi + 1) >> 1; if (c.measureText(body.slice(0, m) + suf).width <= max) lo = m; else hi = m - 1; }
    t = lo ? body.slice(0, lo) + suf : '';
  }
  measureCache.set(key, t);
  return t;
}
function columns() {
  const xs = [], ws = [], sid = [];
  if (!n) return {xs, ws, sid, m: 0};
  if (bw >= 1) {
    const j0 = Math.max(0, idxAt(0)), j1 = Math.min(n - 1, idxAt(W) + 1);
    const bwd = bw >= 3 ? bw * 0.9 : bw;
    for (let j = j0; j <= j1; j++) {
      const x = X(j), xa = Math.round(x), xb = Math.round(x + bwd);
      if (xb < 0 || xa > W) continue;
      xs.push(xa); ws.push(Math.max(1, xb - xa)); sid.push(j);
    }
  } else {
    let last = -1;
    for (let px = 0; px < W; px++) {
      const j = idxAt(px + 0.5);
      if (j < 0 || j === last) continue;
      if (px + 0.5 > X(j) + Math.max(bw, 0.5) + 0.5) continue;  // in a group gap
      xs.push(px); ws.push(1); sid.push(j); last = j;
    }
  }
  return {xs, ws, sid, m: xs.length};
}
function stackOf(R) {   // bottom-up local indices: first colour-map level ends on top, as in ggplot
  const base = R.src.map((g, k) => [g, k]).sort((a, b) => b[0] - a[0]).map(x => x[1]);
  if (!hl.length) return {col: base, rest: []};
  const col = hl.map(g => R.loc.get(g)).filter(k => k !== undefined);
  return {col, rest: base.filter(k => !col.includes(k))};
}
function draw() {
  pending = false;
  if (!H) return;
  gp = gap(bw);
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, W, Hc);
  const cols = columns();
  for (const t of layout.tracks) drawRun(t, cols);
  if (layout.diff) drawDiff(layout.diff, cols);
  drawSampleLabels(cols);
  // group labels last, at the top of the visible area, so they stay in view
  hOff = headerOffset();
  ctx.save(); ctx.translate(0, hOff);
  ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, HB);
  if (hOff > 0) { ctx.fillStyle = C.line; ctx.fillRect(0, HB - 1, W, 1); }
  drawHeader(cols);
  ctx.restore();
  if (flash && performance.now() < flash.until && posOf[flash.i] >= 0) {
    const j = posOf[flash.i], x = X(j);
    ctx.strokeStyle = C.acc; ctx.lineWidth = 2;
    ctx.strokeRect(Math.round(x) - 2, HB - 4, Math.max(bw, 1) + 4, layout.sbY - HB + 8);
    req();
  }
  drawOverviewFrame();
}
function drawHeader(cols) {
  if (!cols.m) { ctx.fillStyle = C.muted; ctx.font = '14px Overpass, system-ui, sans-serif'; ctx.fillText('No samples match the filters.', 16, HB + 30); return; }
  const D = LV.length, j0 = cols.sid[0], j1 = cols.sid[cols.m - 1];
  const top = 4 + (D - 1) * MB;
  ctx.textBaseline = 'middle'; ctx.textAlign = 'left';
  // deepest level: rotated labels; each upper level: a horizontal row above
  const lv = D - 1, list = LV[lv], i0 = LI[lv][j0], i1 = LI[lv][j1];
  const isFacet = KEYS[lv] === 'facet';
  ctx.font = '11px Overpass, system-ui, sans-serif';
  for (let g = i0; g <= i1; g++) {
    const xa = X(list[g].s), xb = X(list[g].e - 1) + bw, w = xb - xa;
    ctx.fillStyle = g % 2 ? C.band2 : C.band1;
    ctx.fillRect(xa, top, Math.max(w, 0.5), HB - 4 - top);
    if (w >= 12) {
      const lab = fitText(ctx, isFacet ? short(list[g].label) : list[g].label, HB - top - 12);
      ctx.save();
      ctx.translate(xa + w / 2, HB - 10); ctx.rotate(-Math.PI / 2);
      ctx.fillStyle = C.ink; ctx.fillText(lab, 0, 0);
      ctx.restore();
    }
  }
  for (let d = 0; d < D - 1; d++) {
    const y0 = 4 + d * MB, L = LV[d];
    ctx.font = `${d ? '' : '600 '}12px Overpass, system-ui, sans-serif`;
    for (let g = LI[d][j0]; g <= LI[d][j1]; g++) {
      const xa = X(L[g].s), xb = X(L[g].e - 1) + bw, w = xb - xa;
      ctx.fillStyle = C.ink;
      ctx.fillRect(xa, y0 + MB - 3, Math.max(w, 0.5), d ? 1 : 1.5);
      const va = Math.max(xa, 0), vb = Math.min(xb, W);   // keep the label in the visible part of the block
      if (vb - va >= 24) {
        const lab = fitText(ctx, KEYS[d] === 'facet' ? short(L[g].label) : L[g].label, vb - va - 8);
        ctx.fillText(lab, va + 4, y0 + MB / 2 - 1);
      }
    }
  }
}
function drawRun(t, cols) {
  const R = RUNS[t.r], K = R.K, h = t.h, y = t.by, base = y + h, {xs, ws, sid, m} = cols;
  // label
  ctx.font = '600 13px Overpass, system-ui, sans-serif'; ctx.textBaseline = 'middle'; ctx.textAlign = 'left';
  ctx.fillStyle = R.col; ctx.fillRect(4, t.y + 5, 10, 10);
  ctx.fillStyle = C.ink; ctx.fillText(R.label, 20, t.y + 10);
  if (!m) return;
  const S = stackOf(R), cum = new Float32Array(m);
  // missing samples
  ctx.fillStyle = C.band1;
  for (let i = 0; i < m; i++) { const s = ord[sid[i]]; if (!R.has[s]) ctx.fillRect(xs[i], y, ws[i], h); }
  for (const k of S.col) {
    ctx.fillStyle = SRC[R.src[k]].color;
    for (let i = 0; i < m; i++) {
      const s = ord[sid[i]];
      if (!R.has[s] || !R.tot[s]) continue;
      const v = R.P[s * K + k];
      if (!v) continue;
      const f = v / R.tot[s], ya = Math.round(base - (cum[i] + f) * h), yb = Math.round(base - cum[i] * h);
      if (yb > ya) ctx.fillRect(xs[i], ya, ws[i], yb - ya);
      cum[i] += f;
    }
  }
  if (S.rest.length) {
    ctx.fillStyle = C.rest;
    for (let i = 0; i < m; i++) {
      const s = ord[sid[i]];
      if (!R.has[s]) continue;
      const yb = Math.round(base - cum[i] * h);
      if (yb > y) ctx.fillRect(xs[i], y, ws[i], yb - y);
    }
  }
  // 0 and 1 rules
  ctx.fillStyle = C.ink; ctx.globalAlpha = 0.5;
  ctx.fillRect(0, y - 0.5, W, 0.5); ctx.fillRect(0, base, W, 0.5);
  ctx.globalAlpha = 1;
  // SE bars at the top edge of each coloured segment (as plot_mixmodel.R)
  if (bw >= 5) {
    ctx.strokeStyle = C.ink; ctx.lineWidth = 1; ctx.globalAlpha = 0.7; ctx.beginPath();
    cum.fill(0);
    for (const k of S.col) {
      for (let i = 0; i < m; i++) {
        const s = ord[sid[i]];
        if (!R.has[s] || !R.tot[s]) continue;
        const f = R.P[s * K + k] / R.tot[s];
        cum[i] += f;
        const se = R.SE[s * K + k] / 1000;
        if (!f || !se) continue;
        const cx = Math.round(xs[i] + ws[i] / 2) + 0.5, yt = base - cum[i] * h, yb = Math.min(base, yt + se * h), cw = Math.min(ws[i] * 0.15, 3);
        ctx.moveTo(cx, yt); ctx.lineTo(cx, yb);
        ctx.moveTo(cx - cw, yt); ctx.lineTo(cx + cw, yt);
        ctx.moveTo(cx - cw, yb); ctx.lineTo(cx + cw, yb);
      }
    }
    ctx.stroke(); ctx.globalAlpha = 1;
  }
  // fitted source samples
  ctx.fillStyle = C.ink;
  if (bw >= 7) { ctx.font = '600 11px Overpass, system-ui, sans-serif'; ctx.textAlign = 'center'; }
  for (let i = 0; i < m; i++) {
    const s = ord[sid[i]];
    if (!R.S[s]) continue;
    if (bw >= 7) {
      const cx = xs[i] + ws[i] / 2;
      ctx.fillStyle = C.bg; ctx.globalAlpha = 0.75; ctx.fillRect(cx - 5, y + h / 2 - 7, 10, 14);
      ctx.globalAlpha = 1; ctx.fillStyle = C.ink; ctx.fillText('S', cx, y + h / 2 + 1);
    } else ctx.fillRect(xs[i], base + 2, ws[i], 3);
  }
  ctx.textAlign = 'left';
  // residual strip
  if (R.ri >= 0) {
    const ry = t.y + LB, span = (R.resHi - R.resLo) || 1;
    ctx.fillStyle = C.res;
    for (let i = 0; i < m; i++) {
      const s = ord[sid[i]];
      if (!R.has[s]) continue;
      const v = R.ST[s * R.ns + R.ri];
      if (!Number.isFinite(v)) continue;
      const q = Math.max(0, Math.min(1, (v - R.resLo) / span));
      ctx.globalAlpha = 0.15 + 0.85 * q;
      if (bw >= 2) {
        const side = 1.5 + (Math.min(ws[i], 8) - 1.5) * q;
        ctx.fillRect(xs[i] + ws[i] / 2 - side / 2, ry + RS / 2 - side / 2, side, side);
      } else ctx.fillRect(xs[i], ry + 1, ws[i], RS - 2);
    }
    ctx.globalAlpha = 1;
  }
}
function drawDiff(d, cols) {
  const A = RUNS[d.a], B = RUNS[d.b], h = d.h, y = d.by, {xs, ws, sid, m} = cols;
  ctx.font = '600 13px Overpass, system-ui, sans-serif'; ctx.textBaseline = 'middle'; ctx.fillStyle = C.ink;
  const what = d.bad ? 'not available: the two fits use different sources'
    : hl.length ? 'highlighted share, up where the first is higher' : 'total variation distance';
  ctx.fillText(`${A.label} − ${B.label}: ${what}`, 4, d.y + 10);
  if (d.bad || !m) return;
  ctx.fillStyle = C.ink; ctx.globalAlpha = 0.5;
  ctx.fillRect(0, y - 0.5, W, 0.5); ctx.fillRect(0, y + h, W, 0.5);
  if (hl.length) ctx.fillRect(0, y + h / 2, W, 0.5);
  ctx.globalAlpha = 1;
  const ks = hl.map(g => A.loc.get(g)).filter(k => k !== undefined);
  for (let i = 0; i < m; i++) {
    const s = ord[sid[i]];
    if (!A.has[s] || !B.has[s] || !A.tot[s] || !B.tot[s]) continue;
    if (!hl.length) {
      let tv = 0;
      for (let k = 0; k < A.K; k++) tv += Math.abs(A.P[s * A.K + k] / A.tot[s] - B.P[s * B.K + k] / B.tot[s]);
      tv /= 2;
      const hh = Math.round(tv * h);
      ctx.fillStyle = C.res;
      if (hh) ctx.fillRect(xs[i], y + h - hh, ws[i], hh);
    } else {
      let dv = 0;
      for (const k of ks) dv += A.P[s * A.K + k] / A.tot[s] - B.P[s * B.K + k] / B.tot[s];
      const hh = Math.round(Math.abs(dv) * h / 2);
      if (!hh) continue;
      ctx.fillStyle = dv > 0 ? A.col : B.col;
      ctx.fillRect(xs[i], dv > 0 ? y + h / 2 - hh : y + h / 2, ws[i], hh);
    }
  }
}
function drawSampleLabels(cols) {
  const y = layout.sbY + 4;
  ctx.textBaseline = 'middle';
  if (bw < 10) {
    ctx.font = '13px Overpass, system-ui, sans-serif'; ctx.fillStyle = C.muted; ctx.textAlign = 'left';
    ctx.fillText('Zoom in to see sample labels', 16, y + 14);
    return;
  }
  ctx.font = `${bw >= 13 ? 11 : 10}px Overpass, system-ui, sans-serif`; ctx.textAlign = 'right'; ctx.fillStyle = C.ink;
  for (let i = 0; i < cols.m; i++) {
    const s = ord[cols.sid[i]];
    const lab = fitText(ctx, `${ids[s].split('.')[0]} | ${labels[s]}`, SB - 10);
    ctx.save(); ctx.translate(cols.xs[i] + cols.ws[i] / 2, y); ctx.rotate(-Math.PI / 2);
    ctx.fillText(lab, 0, 0); ctx.restore();
  }
  ctx.textAlign = 'left';
}

/* ---------- overview ---------- */
let ob = 1, og = 0;
function drawOverview() {
  const w = ovBuf.width / dpr, h = ovBuf.height / dpr, c = ovBuf.getContext('2d');
  c.setTransform(dpr, 0, 0, dpr, 0, 0);
  c.clearRect(0, 0, w, h);
  c.fillStyle = C.band1; c.fillRect(0, 0, w, h);
  const r = visRuns()[0];
  if (!n || r == null) return;
  ob = fitBw(w); og = gap(ob);
  const R = RUNS[r], S = stackOf(R);
  for (let px = 0; px < w; px++) {
    const j = idxAtS(px + 0.5, ob, og);
    if (j < 0) continue;
    const s = ord[j];
    if (!R.has[s] || !R.tot[s]) continue;
    let cum = 0;
    for (const k of S.col) {
      const f = R.P[s * R.K + k] / R.tot[s];
      if (!f) continue;
      c.fillStyle = SRC[R.src[k]].color;
      c.fillRect(px, h - (cum + f) * h, 1, f * h + 0.5);
      cum += f;
    }
    if (S.rest.length) { c.fillStyle = C.rest; c.fillRect(px, 0, 1, h - cum * h); }
  }
}
function drawOverviewFrame() {
  const w = ov.width / dpr, h = ov.height / dpr;
  octx.setTransform(1, 0, 0, 1, 0, 0);
  octx.clearRect(0, 0, ov.width, ov.height);
  octx.drawImage(ovBuf, 0, 0);
  octx.setTransform(dpr, 0, 0, dpr, 0, 0);
  if (!n) return;
  const ja = Math.max(0, idxAt(0)), jb = Math.max(0, Math.min(n - 1, idxAt(W)));
  const xa = xAbs(ja, ob, og), xb = xAbs(jb, ob, og) + ob;
  octx.fillStyle = 'rgb(0 0 0 / .35)';
  octx.fillRect(0, 0, xa, h); octx.fillRect(xb, 0, w - xb, h);
  octx.strokeStyle = C.acc; octx.lineWidth = 2;
  octx.strokeRect(xa, 1, Math.max(2, xb - xa), h - 2);
}

/* ---------- hit testing and tooltip ---------- */
function hit(sx, sy) {
  const out = {zone: null, j: -1, s: -1, g: -1, k: null, run: -1};
  if (!n) return out;
  let j = idxAt(sx);
  if (j < 0) return out;
  out.g = grp[j];
  const inBar = sx <= X(j) + Math.max(bw, 1) + 0.5;
  if (sy >= hOff && sy < hOff + HB) {
    out.zone = 'head';
    const D = LV.length;
    sy -= hOff;
    out.lv = sy < 4 + (D - 1) * MB ? Math.max(0, Math.min(D - 2, Math.floor((sy - 4) / MB))) : D - 1;
    out.node = LI[out.lv][j];
    return out;
  }
  if (!inBar) return out;
  out.j = j; out.s = ord[j];
  for (const t of layout.tracks) {
    if (sy >= t.y && sy < t.by + t.h + TG) {
      out.zone = 'run'; out.run = t.r;
      const R = RUNS[t.r], s = out.s;
      if (sy < t.by || sy > t.by + t.h || !R.has[s] || !R.tot[s]) return out;
      const f = (t.by + t.h - sy) / t.h, S = stackOf(R);
      let cum = 0;
      for (const k of [...S.col, ...S.rest]) {
        cum += R.P[s * R.K + k] / R.tot[s];
        if (f <= cum) { out.k = R.src[k]; break; }
      }
      return out;
    }
  }
  if (layout.diff && sy >= layout.diff.y && sy < layout.diff.by + layout.diff.h + TG) out.zone = 'diff';
  else if (sy >= layout.sbY) out.zone = 'labels';
  return out;
}
function tipHTML(o) {
  if (o.zone === 'head') {
    const g = LV[o.lv][o.node], path = [];
    for (let d = o.lv - 1, p = g.parent; d >= 0; p = LV[d][p].parent, d--) path.unshift(esc(LV[d][p].label));
    path.push(`<b>${esc(g.label)}</b>`);
    const kids = o.lv + 1 < LV.length ? LV[o.lv + 1].filter(x => x.parent === o.node).length : 0;
    return `<div class="h">${path.join(' › ')}</div><div>${(g.e - g.s).toLocaleString()} samples${kids ? ` in ${kids} subgroups` : ''}. Click to zoom.</div>`;
  }
  const s = o.s;
  let srcTxt = '';
  if (isSrc[s]) {
    const k = RUNS.filter(R => R.S[s] && R.has[s]).length, n = RUNS.filter(R => R.has[s]).length;
    srcTxt = k === n ? ' · fitted source' : ` · fitted source in ${k} of ${n} fits`;
  }
  let h = `<div class="h"><b>${esc(ids[s])}</b>${labels[s] ? ' · ' + esc(labels[s]) : ''}${srcTxt}</div><dl>`;
  h += `<dt>Cluster</dt><dd>${esc(facetName(s))}</dd>`;
  const lat = role('lat'), lon = role('lon');
  H.cols.forEach((c, ci) => {
    if (c.key === H.roles.label || ci === lon) return;
    const v = val(ci, s);
    if (v == null || v === '') return;
    if (c.key === 'flag_detail' && colIdx.flag != null && val(colIdx.flag, s) === 'pass') return;
    if (ci === lat) { const b = val(lon, s); h += `<dt>Location</dt><dd>${v}, ${b ?? ''}</dd>`; return; }
    h += `<dt>${esc(c.label)}</dt><dd>${esc(fmt(ci, v))}</dd>`;
  });
  h += '</dl>';
  // proportions only for the fit under the pointer (both fits on the difference track)
  const show = o.zone === 'run' ? [o.run]
    : o.zone === 'diff' && layout.diff ? [layout.diff.a, layout.diff.b] : [];
  if (!show.length) h += '<div class="run st">Point at a track to see its proportions.</div>';
  for (const r of show) {
    const R = RUNS[r];
    h += `<div class="run"><span class="rn" style="color:${R.col}">${esc(R.label)}</span> `;
    if (!R.has[s]) { h += '<span class="st">not in this fit</span></div>'; continue; }
    const sts = R.stats.map((k, i) => { const v = R.ST[s * R.ns + i]; return Number.isFinite(v) ? `${k} ${v}` : ''; }).filter(Boolean);
    if (R.S[s] && srcVar) sts.unshift('source in this fit');
    h += `<span class="st">${esc(sts.join(' · '))}</span>`;
    const comp = [];
    for (let k = 0; k < R.K; k++) { const f = frac(R, s, k); if (f >= 0.01 || hl.includes(R.src[k])) comp.push([k, f]); }
    comp.sort((a, b) => b[1] - a[1]);
    for (const [k, f] of comp) {
      const g = R.src[k], se = R.SE[s * R.K + k] / 10;
      h += `<div class="c${g === o.k ? ' hv' : ''}"><span class="sw" style="background:${esc(SRC[g].color)}"></span>`
        + `<span>${esc(SRC[g].show)}</span><span class="v">${(f * 100).toFixed(1)}%${se ? ' ± ' + se.toFixed(1) : ''}</span></div>`;
    }
    h += '</div>';
  }
  return h;
}
const tip = $('tip');
function showTip(o, cx, cy) {
  if (!o.zone || (o.zone !== 'head' && o.s < 0)) { tip.hidden = true; return; }
  tip.innerHTML = tipHTML(o);
  tip.hidden = false;
  const r = tip.getBoundingClientRect();
  let l = cx + 16, t = cy + 16;
  if (l + r.width > innerWidth - 4) l = cx - r.width - 16;
  if (t + r.height > innerHeight - 4) t = Math.max(4, innerHeight - r.height - 4);
  tip.style.left = Math.max(4, l) + 'px'; tip.style.top = t + 'px';
}

/* ---------- highlight ---------- */
function toggleHl(g) {
  const i = hl.indexOf(g);
  if (i >= 0) hl.splice(i, 1); else hl.push(g);
  renderLegend();
  if (st.sby === 'hl') rebuild(); else { drawOverview(); req(); save(); }
}
function clearHl() { hl = []; renderLegend(); if (st.sby === 'hl') rebuild(); else { drawOverview(); req(); save(); } }

/* ---------- status, search, persistence ---------- */
function status() {
  const full = RUNS.map(R => `${R.label} ${R.src.length} sources`).join(', ');
  const ks = RUNS.map(R => R.src.length);
  const vr = RUNS.length > 3 ? `${RUNS.length} fits (${Math.min(...ks)}–${Math.max(...ks)} sources)` : full;
  $('sub').textContent = `${n.toLocaleString()} of ${N.toLocaleString()} samples in ${LV.map((L, d) => `${L.length.toLocaleString()} ${['group', 'subgroup', 'third-level group'][d]}${L.length === 1 ? '' : 's'}`).join(', ')} · ${vr} · built ${H.generated}`;
  $('sub').title = full + '\n' + (H.files || []).join(', ');
}
let found = [], fi = -1, lastQ = '';
function find() {
  const q = $('q').value.trim().toLowerCase();
  if (!q) { $('qn').textContent = ''; return; }
  if (q !== lastQ) {
    lastQ = q; fi = -1; found = [];
    const sc = colIdx.site;
    for (let j = 0; j < n; j++) {
      const s = ord[j];
      if (ids[s].toLowerCase().includes(q) || labels[s].toLowerCase().includes(q)
        || facetName(s).toLowerCase().includes(q) || LV.some((L, d) => L[LI[d][j]].label.toLowerCase().includes(q))
        || (sc != null && String(val(sc, s) ?? '').toLowerCase().includes(q))) found.push(j);
    }
  }
  if (!found.length) { $('qn').textContent = 'no match among shown samples'; return; }
  fi = (fi + 1) % found.length;
  const j = found[fi];
  centerOn(j, Math.max(bw, PLOT_BW * 1.5));
  flash = {i: ord[j], until: performance.now() + 2500};
  $('qn').textContent = `${fi + 1} of ${found.length}, Enter for next`;
  req();
}
const KEY = () => 'mmb:' + (H ? H.title : '');
function save() {
  try {
    localStorage.setItem(KEY(), JSON.stringify({...st, hl: hl.map(g => SRC[g].id)}));
  } catch (e) { /* storage unavailable */ }
}
function restore() {
  try {
    const o = JSON.parse(localStorage.getItem(KEY()) || 'null');
    if (!o) return;
    for (const k of ['gby', 'sub', 'sub2', 'gord', 'sby', 'rev', 'dif', 'th', 'hideCtl']) if (k in o) st[k] = o[k];
    if (o.qual) st.qual = o.qual;
    if (o.kind) Object.assign(st.kind, o.kind);
    if (o.srun < RUNS.length) st.srun = o.srun;
    if (o.difa < RUNS.length) st.difa = o.difa;
    if (o.difb < RUNS.length) st.difb = o.difb;
    if (o.runOn && o.runOn.length === RUNS.length) { st.runOn = o.runOn; st.runOrder = o.runOrder; }
    if (o.hl) hl = o.hl.map(id => SRC.findIndex(s => s.id === id)).filter(g => g >= 0);
    if (![...$('gby').options].some(x => x.value === st.gby)) st.gby = 'facet';
    if (![...$('subby').options].some(x => x.value === st.sub)) st.sub = 'none';
    if (![...$('subby2').options].some(x => x.value === st.sub2)) st.sub2 = 'none';
    if (![...$('sby').options].some(x => x.value === st.sby)) st.sby = 'plot';
  } catch (e) { /* ignore bad saved state */ }
}

/* ---------- events ---------- */
function bind() {
  const re = () => { doLayout(); rebuild(); };
  $('gby').addEventListener('change', e => { st.gby = e.target.value; rebuild(); });
  $('subby').addEventListener('change', e => { st.sub = e.target.value; rebuild(); });
  $('subby2').addEventListener('change', e => { st.sub2 = e.target.value; rebuild(); });
  $('gord').addEventListener('change', e => { st.gord = e.target.value; rebuild(); });
  $('sby').addEventListener('change', e => { st.sby = e.target.value; st.rev = false; syncControls(); rebuild(); });
  $('sdir').addEventListener('click', () => { st.rev = !st.rev; syncControls(); rebuild(); });
  $('srun').addEventListener('change', e => { st.srun = +e.target.value; rebuild(); });
  $('qual').addEventListener('click', e => {
    const b = e.target.closest('[data-q]'); if (!b) return;
    st.qual[b.dataset.q] = !(st.qual[b.dataset.q] !== false);
    b.setAttribute('aria-pressed', st.qual[b.dataset.q]); rebuild();
  });
  $('kind').addEventListener('click', e => {
    const b = e.target.closest('[data-k]'); if (!b) return;
    st.kind[b.dataset.k] = !st.kind[b.dataset.k];
    b.setAttribute('aria-pressed', st.kind[b.dataset.k]); rebuild();
  });
  $('runs').addEventListener('click', e => {
    const b = e.target.closest('button'); if (!b) return;
    const r = +b.dataset.r;
    if (b.dataset.d) {
      const i = st.runOrder.indexOf(r), k = i + +b.dataset.d;
      [st.runOrder[i], st.runOrder[k]] = [st.runOrder[k], st.runOrder[i]];
    } else st.runOn[r] = !st.runOn[r];
    renderRuns(); re();
  });
  $('dif').addEventListener('change', e => { st.dif = e.target.checked; re(); });
  $('difa').addEventListener('change', e => { st.difa = +e.target.value; re(); });
  $('difb').addEventListener('change', e => { st.difb = +e.target.value; re(); });
  $('th').addEventListener('input', e => { st.th = +e.target.value; doLayout(); req(); save(); });
  $('chips').addEventListener('click', e => { const b = e.target.closest('[data-g]'); if (b) toggleHl(+b.dataset.g); });
  $('clr').addEventListener('click', clearHl);
  // phones: controls start hidden (body.ctl shows them); larger screens: they start
  // shown and the choice is remembered (body.ctlhide hides them)
  const ctlLabel = () => {
    const open = smallMQ.matches ? document.body.classList.contains('ctl') : !st.hideCtl;
    document.body.classList.toggle('ctlhide', !!st.hideCtl);
    $('ctlb').setAttribute('aria-expanded', open);
    $('ctlb').textContent = open ? 'Hide controls' : (smallMQ.matches ? 'Controls' : 'Show controls');
  };
  $('ctlb').addEventListener('click', () => {
    if (smallMQ.matches) document.body.classList.toggle('ctl');
    else { st.hideCtl = !st.hideCtl; save(); }
    ctlLabel(); doLayout(); drawOverview(); req();
  });
  ctlLabel();
  smallMQ.addEventListener('change', () => { ctlLabel(); doLayout(); drawOverview(); req(); });
  $('main').addEventListener('scroll', () => { tip.hidden = true; req(); }, {passive: true});
  addEventListener('scroll', () => { if (smallMQ.matches) req(); }, {passive: true});
  document.addEventListener('pointerdown', e => { if (e.target !== cv) tip.hidden = true; });
  $('zin').addEventListener('click', () => zoomAt(1.6, W / 2));
  $('zout').addEventListener('click', () => zoomAt(1 / 1.6, W / 2));
  $('zfit').addEventListener('click', () => { bw = fitBw(W); x0 = 0; req(); });
  $('zplot').addEventListener('click', () => zoomAt(PLOT_BW / bw, W / 2));
  $('q').addEventListener('keydown', e => { if (e.key === 'Enter') { e.preventDefault(); find(); } });
  $('q').addEventListener('input', () => { if (!$('q').value) $('qn').textContent = ''; });

  const pos = e => { const r = cv.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
  // Plain vertical wheel is left to the browser, so the tracks scroll like a page.
  // Ctrl/Cmd + wheel (and trackpad pinch, which arrives as ctrl + wheel) zooms at
  // the pointer; horizontal swipes and Shift + wheel pan.
  cv.addEventListener('wheel', e => {
    tip.hidden = true;
    const [sx] = pos(e);
    let dx = e.deltaX, dy = e.deltaY;
    if (e.deltaMode === 1) { dx *= 16; dy *= 16; }
    if (e.ctrlKey || e.metaKey) {
      e.preventDefault();
      // pinch sends small deltas, a mouse notch about 100
      zoomAt(Math.exp(-dy * (Math.abs(dy) < 40 ? 0.01 : 0.0025)), sx);
      return;
    }
    if (e.shiftKey && !dx) { dx = dy; dy = 0; }
    if (Math.abs(dx) > Math.abs(dy)) { e.preventDefault(); x0 += dx; clampX(); req(); }
  }, {passive: false});
  let drag = null, pinch = null;
  const pts = new Map();
  const spread = () => { const [a, b] = [...pts.values()]; return Math.max(10, Math.abs(a.x - b.x)); };
  const midX = () => { const [a, b] = [...pts.values()]; return (a.x + b.x) / 2 - cv.getBoundingClientRect().left; };
  cv.addEventListener('pointerdown', e => {
    if (e.button !== 0) return;
    pts.set(e.pointerId, {x: e.clientX});
    cv.setPointerCapture(e.pointerId);
    if (pts.size === 2) { pinch = {d: spread(), bw}; drag = null; tip.hidden = true; return; }
    drag = {x: e.clientX, x0, moved: false, touch: e.pointerType === 'touch'};
  });
  const lift = e => {
    pts.delete(e.pointerId);
    if (pts.size < 2) pinch = null;
  };
  cv.addEventListener('pointercancel', e => { lift(e); drag = null; cv.classList.remove('drag'); tip.hidden = true; });
  cv.addEventListener('pointermove', e => {
    if (pts.has(e.pointerId)) pts.get(e.pointerId).x = e.clientX;
    if (pinch && pts.size === 2) { zoomAt(pinch.bw * spread() / pinch.d / bw, midX()); return; }
    if (drag) {
      const dx = e.clientX - drag.x;
      if (Math.abs(dx) > 3) { drag.moved = true; cv.classList.add('drag'); }
      if (drag.moved) { x0 = drag.x0 - dx; clampX(); req(); tip.hidden = true; return; }
    }
    const [sx, sy] = pos(e);
    showTip(hit(sx, sy), e.clientX, e.clientY);
  });
  cv.addEventListener('pointerup', e => {
    const wasPinch = !!pinch;
    lift(e);
    const d = drag; drag = null; cv.classList.remove('drag');
    if (!d || d.moved || wasPinch) return;
    const [sx, sy] = pos(e), o = hit(sx, sy);
    if (o.zone === 'head' && o.g >= 0) {
      const g = LV[o.lv][o.node], cnt = g.e - g.s;
      bw = Math.max(fitBw(W), Math.min(MAX_BW, (W * 0.9) / cnt));
      x0 = xAbs(g.s, bw, gap(bw)) - W * 0.05; clampX(); req();
    } else if (o.zone === 'run' && o.k != null && !d.touch) toggleHl(o.k);  // touch: tap only inspects
    showTip(hit(sx, sy), e.clientX, e.clientY);
  });
  // touch pointers 'leave' right after every lift: only a mouse leaving closes the details
  cv.addEventListener('pointerleave', e => { if (e.pointerType === 'mouse') tip.hidden = true; });
  ov.addEventListener('pointerdown', e => {
    const go = ev => {
      const r = ov.getBoundingClientRect(), j = idxAtS(ev.clientX - r.left, ob, og);
      if (j >= 0) centerOn(j);
    };
    go(e); ov.setPointerCapture(e.pointerId);
    const mv = ev => go(ev), up = () => {
      ov.removeEventListener('pointermove', mv); ov.removeEventListener('pointerup', up); ov.removeEventListener('pointercancel', up);
    };
    ov.addEventListener('pointermove', mv); ov.addEventListener('pointerup', up); ov.addEventListener('pointercancel', up);
  });
  document.addEventListener('keydown', e => {
    if (/INPUT|SELECT|TEXTAREA/.test(document.activeElement?.tagName || '')) return;
    if (e.key === 'ArrowRight') { x0 += W * 0.25; clampX(); req(); }
    else if (e.key === 'ArrowLeft') { x0 -= W * 0.25; clampX(); req(); }
    else if (e.key === '+' || e.key === '=') zoomAt(1.6, W / 2);
    else if (e.key === '-') zoomAt(1 / 1.6, W / 2);
    else if (e.key === '0') { bw = fitBw(W); x0 = 0; req(); }
    else if (e.key === 'Escape') clearHl();
    else return;
    e.preventDefault();
  });
  const ro = new ResizeObserver(() => { doLayout(); drawOverview(); req(); });
  ro.observe($('main'));
  const recolour = () => { resolveColours(); drawOverview(); req(); };
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change', recolour);
  const mo = new MutationObserver(recolour);
  mo.observe(document.documentElement, {attributes: true, attributeFilter: ['data-theme']});
}

/* ---------- start ---------- */
async function start() {
  try {
    const txt = await getText();
    $('sub').textContent = 'Preparing…';
    await new Promise(r => setTimeout(r, 0));
    ingest(JSON.parse(txt));
    document.title = H.title;
    $('ttl').textContent = H.title;
    setupOptions();
    restore();
    syncControls(); renderRuns(); renderLegend();
    $('qual').querySelectorAll('[data-q]').forEach(b => b.setAttribute('aria-pressed', st.qual[b.dataset.q] !== false));
    $('kind').querySelectorAll('[data-k]').forEach(b => b.setAttribute('aria-pressed', st.kind[b.dataset.k]));
    resolveColours();
    doLayout();
    bind();
    rebuild(false);
    bw = PLOT_BW; x0 = 0; clampX(); req();
  } catch (e) {
    $('sub').textContent = 'Could not load the data: ' + e.message;
    throw e;
  }
}
start();
}

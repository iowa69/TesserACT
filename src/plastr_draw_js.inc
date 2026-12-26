// Made by scripts/update-plastr-draw.sh from Plastr 9894b17 (MIT licence). Do not edit.
R"PLASTR(/* Plastr (https://github.com/iowa69/plaster), MIT licence: layout and painter of assembly graphs. Made by draw/bundle.mjs. */
var PlastrDraw = (() => {
"use strict";
let STUB = {};
const window = { devicePixelRatio: 1, addEventListener() {} }, getComputedStyle = () => STUB.getComputedStyle(), document = { documentElement: {}, createElement: () => STUB.document.createElement() }, requestAnimationFrame = () => 0, cancelAnimationFrame = () => {};
const m0 = (() => {
function clamp(v, lo, hi) { return v < lo ? lo : (v > hi ? hi : v); }
const END_START = 0;
const END_END = 1;
const CONTIGUITY = Object.freeze({
 STARTING: 0,
 CONTIGUOUS: 1,
 MAYBE_CONTIGUOUS: 2,
 NOT_CONTIGUOUS: 3,
});
const CONTIGUITY_LABELS = Object.freeze([
 'Starting', 'Contiguous', 'Maybe contiguous', 'Not contiguous',
]);
const ST_STARTING = 0;
const ST_CONTIG_STRAND = 1;
const ST_CONTIG_EITHER = 2;
const ST_MAYBE = 3;
const ST_NOT = 4;
const DEFAULT_GEOM = Object.freeze({
 minLen: 5,           // shortest polyline in world units; short nodes are stubs
 maxLen: 40000,       // a sanity ceiling, not a working limit
 unitsPerMegabase: 1000,
 meanNodeLength: 40,
 minTotalGraphLength: 500,
 autoLength: true,    // false pins the scale to `unitsPerMegabase`
 lengthScale: 1,      // user multiplier from the "node length" slider
 particleSpacing: 20,
 minParticles: 2,
 maxParticles: 400,
});
const RING_MIN_PARTICLES = 16;
const RING_VERTEX_BUDGET = 48;
const DEFAULT_DRAG = Object.freeze({
 strength: 100,
 falloffPower: 1.8,
 passes: 6,
 anchorEnds: false,
});
function calibrateScale(nSegments, totalBases, geom = DEFAULT_GEOM) {
 const n = Number(nSegments) || 0;
 const total = Number(totalBases) || 0;
 const target = Math.max(n * (geom.meanNodeLength || 40), geom.minTotalGraphLength || 500);
 const megabases = total / 1e6;
 const perMegabase = megabases > 0 ? target / megabases : 10000;
 return perMegabase / 1e6;
}
function drawLengthFor(bp, geom = DEFAULT_GEOM, perBase = null) {
 const L = Number(bp);
 const safe = Number.isFinite(L) && L > 0 ? L : 1;
 const scale = perBase === null ? perBaseScaleFor(geom) : perBase;
 return clamp(safe * scale * (geom.lengthScale || 1), geom.minLen, geom.maxLen);
}
function perBaseScaleFor(geom = DEFAULT_GEOM) {
 return (geom.unitsPerMegabase || 1000) / 1e6;
}
function particleCountFor(drawLen, geom = DEFAULT_GEOM) {
 const k = Math.round(drawLen / (geom.particleSpacing || 25));
 return clamp(k, geom.minParticles, geom.maxParticles);
}
function fromEndOf(fromOrient) {
 return fromOrient === '-' ? END_START : END_END;
}
function toEndOf(toOrient) {
 return toOrient === '-' ? END_END : END_START;
}
function linkKey(a, aEnd, b, bEnd) {
 return (a * 2 + aEnd) * 2147483 + (b * 2 + bEnd);
}
function endParticle(seg, whichEnd) {
 return whichEnd === END_END ? seg.p0 + seg.k - 1 : seg.p0;
}
function innerParticle(seg, whichEnd) {
 if (seg.k < 2) return endParticle(seg, whichEnd);
 return whichEnd === END_END ? seg.p0 + seg.k - 2 : seg.p0 + 1;
}
function relaxChain(px, py, p0, k, rest, fixed, passes) {
 if (k < 2 || !(rest > 0)) return;
 for (let pass = 0; pass < passes; pass++) {
  for (let i = 0; i + 1 < k; i++) {
   const a = p0 + i, b = a + 1;
   const fa = fixed ? fixed[i] : 0;
   const fb = fixed ? fixed[i + 1] : 0;
   if (fa && fb) continue;
   let dx = px[b] - px[a];
   let dy = py[b] - py[a];
   let d = Math.sqrt(dx * dx + dy * dy);
   if (d < 1e-4) { dx = rest; dy = 0; d = rest; }
   const corr = (d - rest) / d;
   if (!fa && !fb) {
    const hx = dx * corr * 0.5, hy = dy * corr * 0.5;
    px[a] += hx; py[a] += hy;
    px[b] -= hx; py[b] -= hy;
   } else if (fb) {
    px[a] += dx * corr; py[a] += dy * corr;
   } else {
    px[b] -= dx * corr; py[b] -= dy * corr;
   }
  }
 }
}
function fmtBp(n) {
 const v = Number(n);
 if (!Number.isFinite(v)) return '\u2014';
 if (Math.abs(v) >= 1e9) return (v / 1e9).toFixed(2) + ' Gb';
 if (Math.abs(v) >= 1e6) return (v / 1e6).toFixed(2) + ' Mb';
 if (Math.abs(v) >= 1e3) return (v / 1e3).toFixed(1) + ' kb';
 return v.toFixed(0) + ' bp';
}
function fmtInt(n) {
 const v = Number(n);
 return Number.isFinite(v) ? v.toLocaleString('en-US', { maximumFractionDigits: 0 }) : '\u2014';
}
function fmtNum(n, dp = 2) {
 const v = Number(n);
 return Number.isFinite(v) ? v.toFixed(dp) : '\u2014';
}
class GraphModel {
 constructor() {
  this.geom = { ...DEFAULT_GEOM };
  this.clear();
 }
 clear() {
  this.segments = [];
  this.byName = new Map();
  this.links = [];
  this.paths = [];
  this.pathsByName = new Map();
  this.pathsBySegment = new Map();
  this.droppedPathMembers = 0;
  this.linkAt = new Map();
  this.contiguity = null;
  this.references = [];
  this.perBase = null;
  this.nParticles = 0;
  this.px = new Float32Array(0);
  this.py = new Float32Array(0);
  this.particleSeg = new Int32Array(0);
  this.bbox = new Float32Array(0);
  this.components = [];
  this.componentIndex = new Map(); // component id -> index into this.components
  this.adj = [];
  this.truncated = false;
  this.shown = 0;
  this.total = 0;
  this.stats = {
   depth: { min: 0, max: 0, has: false },
   gc: { min: 0, max: 1, has: false },
   length: { min: 1, max: 1 },
   totalLength: 0,
   hasSequences: false,
  };
  this.searchHits = new Map();
  this.droppedLinks = 0;
  this.revision = 0;
 }
 get isEmpty() { return this.segments.length === 0; }
 calibrate(nSegments, totalBases) {
  this.perBase = this.geom.autoLength === false
   ? perBaseScaleFor(this.geom)
   : calibrateScale(nSegments, totalBases, this.geom);
  return this.perBase;
 }
 rescale(lengthScale) {
  this.geom.lengthScale = Number(lengthScale) || 1;
  const oldPx = this.px;
  const oldPy = this.py;
  const old = this.segments.map(seg => ({ p0: seg.p0, k: seg.k, drawLen: seg.drawLen }));
  let p = 0;
  for (const seg of this.segments) {
   seg.drawLen = drawLengthFor(seg.length, this.geom, this.perBase);
   seg.k = seg.closed
    ? Math.max(particleCountFor(seg.drawLen, this.geom), RING_MIN_PARTICLES)
    : particleCountFor(seg.drawLen, this.geom);
   seg.p0 = p;
   p += seg.k;
  }
  this._reallocParticles(p);
  for (let s = 0; s < this.segments.length; s++) {
   this._resamplePolyline(this.segments[s], old[s], oldPx, oldPy);
  }
  for (const l of this.links) {
   const a = this.segments[l.a];
   const b = this.segments[l.b];
   l.pa = endParticle(a, l.aEnd);
   l.pb = endParticle(b, l.bEnd);
   l.paIn = innerParticle(a, l.aEnd);
   l.pbIn = innerParticle(b, l.bEnd);
  }
  this.revision++;
 }
 _resamplePolyline(seg, old, oldPx, oldPy) {
  const k = seg.k;
  if (!old || old.k < 1 || old.p0 + old.k > oldPx.length) return;
  const cum = new Float64Array(old.k);
  for (let i = 1; i < old.k; i++) {
   const dx = oldPx[old.p0 + i] - oldPx[old.p0 + i - 1];
   const dy = oldPy[old.p0 + i] - oldPy[old.p0 + i - 1];
   cum[i] = cum[i - 1] + Math.hypot(dx, dy);
  }
  const total = cum[old.k - 1];
  let cx = 0;
  let cy = 0;
  for (let i = 0; i < k; i++) {
   const t = k > 1 ? (i / (k - 1)) * total : 0;
   let x;
   let y;
   if (total <= 0) {
    x = oldPx[old.p0];
    y = oldPy[old.p0];
   } else {
    let j = 1;
    while (j < old.k - 1 && cum[j] < t) j++;
    const span = cum[j] - cum[j - 1];
    const f = span > 0 ? (t - cum[j - 1]) / span : 0;
    x = oldPx[old.p0 + j - 1] + (oldPx[old.p0 + j] - oldPx[old.p0 + j - 1]) * f;
    y = oldPy[old.p0 + j - 1] + (oldPy[old.p0 + j] - oldPy[old.p0 + j - 1]) * f;
   }
   this.px[seg.p0 + i] = x;
   this.py[seg.p0 + i] = y;
   cx += x;
   cy += y;
  }
  const ratio = old.drawLen > 0 ? seg.drawLen / old.drawLen : 1;
  if (!(ratio > 0) || Math.abs(ratio - 1) < 1e-6 || k < 2) return;
  cx /= k;
  cy /= k;
  for (let i = 0; i < k; i++) {
   this.px[seg.p0 + i] = cx + (this.px[seg.p0 + i] - cx) * ratio;
   this.py[seg.p0 + i] = cy + (this.py[seg.p0 + i] - cy) * ratio;
  }
 }
 _reallocParticles(p) {
  this.nParticles = p;
  this.px = new Float32Array(p);
  this.py = new Float32Array(p);
  this.particleSeg = new Int32Array(p);
  for (const seg of this.segments) {
   for (let i = 0; i < seg.k; i++) this.particleSeg[seg.p0 + i] = seg.idx;
  }
 }
 setData(payload, { keepPositions = true } = {}) {
  const prev = keepPositions ? this._snapshotPositions() : null;
  const geom = this.geom;
  const rawSegs = (payload && Array.isArray(payload.segments)) ? payload.segments : [];
  const rawLinks = (payload && Array.isArray(payload.links)) ? payload.links : [];
  {
   const seen = new Set();
   let n = 0;
   let totalBases = 0;
   for (let i = 0; i < rawSegs.length; i++) {
    const s = rawSegs[i] || {};
    const name = String(s.name !== undefined && s.name !== null ? s.name : 'seg_' + i);
    if (seen.has(name)) continue;
    seen.add(name);
    n++;
    const L = Number(s.length);
    if (Number.isFinite(L) && L > 0) totalBases += L;
   }
   this.calibrate(n, totalBases);
  }
  this.segments = [];
  this.byName = new Map();
  let p = 0;
  const closedNames = new Set();
  for (let i = 0; i < rawLinks.length; i++) {
   const l = rawLinks[i] || {};
   if (l.from !== undefined && String(l.from) === String(l.to)) closedNames.add(String(l.from));
  }
  for (let i = 0; i < rawSegs.length; i++) {
   const s = rawSegs[i] || {};
   const name = String(s.name !== undefined && s.name !== null ? s.name : 'seg_' + i);
   if (this.byName.has(name)) continue; // duplicate names would break lookups
   const length = Number.isFinite(Number(s.length)) ? Number(s.length) : 0;
   const drawLen = drawLengthFor(length * (Number(s.draw_scale) > 0 ? Number(s.draw_scale) : 1), geom, this.perBase);
   const closed = closedNames.has(name);
   const k = closed
    ? Math.max(particleCountFor(drawLen, geom), RING_MIN_PARTICLES)
    : particleCountFor(drawLen, geom);
   const depth = (s.depth === null || s.depth === undefined) ? null : Number(s.depth);
   const gc = (s.gc === null || s.gc === undefined) ? null : Number(s.gc);
   const rec = {
    idx: this.segments.length,
    name,
    length,
    depth: Number.isFinite(depth) ? depth : null,
    gc: Number.isFinite(gc) ? gc : null,
    component: (s.component === null || s.component === undefined) ? 0 : s.component,
    degStart: Number(s.deg_start) || 0,
    degEnd: Number(s.deg_end) || 0,
    circular: !!s.circular,
    closed,
    diff: s.diff || null,
    refHits: Array.isArray(s.ref_hits) ? s.ref_hits : [],
    contiguity: null,
    drawLen,
    k,
    p0: p,
   };
   rec.bestHit = bestRefHit(rec.refHits);
   p += k;
   this.byName.set(name, rec);
   this.segments.push(rec);
  }
  this.nParticles = p;
  this.px = new Float32Array(p);
  this.py = new Float32Array(p);
  this.particleSeg = new Int32Array(p);
  this.bbox = new Float32Array(this.segments.length * 4);
  for (const seg of this.segments) {
   for (let i = 0; i < seg.k; i++) this.particleSeg[seg.p0 + i] = seg.idx;
  }
  this.links = [];
  this.linkAt = new Map();
  this.droppedLinks = 0;
  for (let i = 0; i < rawLinks.length; i++) {
   const l = rawLinks[i] || {};
   const a = this.byName.get(String(l.from));
   const b = this.byName.get(String(l.to));
   if (!a || !b) { this.droppedLinks++; continue; } // truncated graph
   const fEnd = fromEndOf(l.from_orient);
   const tEnd = toEndOf(l.to_orient);
   this.links.push({
    idx: this.links.length,
    from: a.name, to: b.name,
    fromOrient: l.from_orient === '-' ? '-' : '+',
    toOrient: l.to_orient === '-' ? '-' : '+',
    overlap: Number(l.overlap) || 0,
    a: a.idx, b: b.idx,
    aEnd: fEnd, bEnd: tEnd,
    pa: endParticle(a, fEnd),
    pb: endParticle(b, tEnd),
    paIn: innerParticle(a, fEnd),
    pbIn: innerParticle(b, tEnd),
    selfLoop: a.idx === b.idx,
   });
   const li = this.links.length - 1;
   this.linkAt.set(linkKey(a.idx, fEnd, b.idx, tEnd), li);
   this.linkAt.set(linkKey(b.idx, tEnd, a.idx, fEnd), li);
  }
  this._resolvePaths(payload && payload.paths);
  this.contiguity = null; // a new payload invalidates any search
  this.truncated = !!(payload && payload.truncated);
)PLASTR",
R"PLASTR(  this.shown = Number(payload && payload.shown) || this.segments.length;
  this.total = Number(payload && payload.total) || this.segments.length;
  const refSet = new Set();
  if (payload && Array.isArray(payload.references)) {
   for (const r of payload.references) if (r) refSet.add(String(r));
  }
  for (const seg of this.segments) {
   for (const h of seg.refHits) if (h && h.ref) refSet.add(String(h.ref));
  }
  this.references = [...refSet].sort();
  this._buildAdjacency();
  this._buildComponents();
  this._refineRingResolution();
  this._computeStats();
  this._restorePositions(prev);
  this.updateBounds();
  this.revision++;
  return this;
 }
 _refineRingResolution() {
  let changed = false;
  for (const comp of this.components) {
   const walk = this._walkComponent(comp);
   if (!walk.ring || walk.selfLooped) continue;
   let total = 0;
   for (const si of comp.segs) total += this.segments[si].drawLen;
   if (!(total > 0)) continue;
   for (const si of comp.segs) {
    const seg = this.segments[si];
    const share = Math.round(RING_VERTEX_BUDGET * (seg.drawLen / total));
    const want = Math.max(seg.k, Math.min(RING_MIN_PARTICLES, Math.max(3, share)));
    if (want !== seg.k) { seg.k = want; changed = true; }
   }
  }
  if (!changed) return;
  let p = 0;
  for (const seg of this.segments) { seg.p0 = p; p += seg.k; }
  this._reallocParticles(p);
  for (const l of this.links) {
   const a = this.segments[l.a];
   const b = this.segments[l.b];
   l.pa = endParticle(a, l.aEnd);
   l.pb = endParticle(b, l.bEnd);
   l.paIn = innerParticle(a, l.aEnd);
   l.pbIn = innerParticle(b, l.bEnd);
  }
 }
 _snapshotPositions() {
  if (!this.segments.length) return null;
  const m = new Map();
  for (const seg of this.segments) {
   const xs = new Float32Array(seg.k);
   const ys = new Float32Array(seg.k);
   for (let i = 0; i < seg.k; i++) { xs[i] = this.px[seg.p0 + i]; ys[i] = this.py[seg.p0 + i]; }
   m.set(seg.name, { xs, ys });
  }
  return m;
 }
 _restorePositions(prev) {
  this.seedPositions();
  if (!prev || !prev.size) return;
  const restored = new Uint8Array(this.segments.length);
  for (const seg of this.segments) {
   const old = prev.get(seg.name);
   if (!old) continue;
   if (old.xs.length === seg.k) {
    for (let i = 0; i < seg.k; i++) { this.px[seg.p0 + i] = old.xs[i]; this.py[seg.p0 + i] = old.ys[i]; }
   } else {
    const n = old.xs.length;
    for (let i = 0; i < seg.k; i++) {
     const t = seg.k === 1 ? 0 : (i / (seg.k - 1)) * (n - 1);
     const j = Math.min(n - 1, Math.floor(t));
     const f = t - j;
     const j2 = Math.min(n - 1, j + 1);
     this.px[seg.p0 + i] = old.xs[j] * (1 - f) + old.xs[j2] * f;
     this.py[seg.p0 + i] = old.ys[j] * (1 - f) + old.ys[j2] * f;
    }
   }
   restored[seg.idx] = 1;
  }
  for (const seg of this.segments) {
   if (restored[seg.idx]) continue;
   const nb = (this.adj[seg.idx] || []).find((e) => restored[e.seg]);
   if (!nb) continue;
   const other = this.segments[nb.seg];
   const ox = this.px[endParticle(other, nb.otherEnd)];
   const oy = this.py[endParticle(other, nb.otherEnd)];
   const ang = Math.random() * Math.PI * 2;
   this._placeSegment(seg, ox + Math.cos(ang) * 24, oy + Math.sin(ang) * 24, ang);
  }
 }
 _resolvePaths(rawPaths) {
  this.paths = [];
  this.pathsByName = new Map();
  this.pathsBySegment = new Map();
  this.droppedPathMembers = 0;
  if (!Array.isArray(rawPaths)) return;
  for (const raw of rawPaths) {
   if (!raw) continue;
   const rawSteps = Array.isArray(raw.steps) ? raw.steps : [];
   const gapSet = new Set((Array.isArray(raw.gaps) ? raw.gaps : []).map(Number));
   const segs = [];
   const orients = [];
   const gapAfter = [];
   let dropped = 0;
   let bases = 0;
   let broken = false;
   for (let i = 0; i < rawSteps.length; i++) {
    const step = String(rawSteps[i]);
    const last = step.charAt(step.length - 1);
    const signed = last === '+' || last === '-';
    const seg = this.byName.get(signed ? step.slice(0, -1) : step);
    if (!seg) { dropped++; broken = true; continue; }
    if (segs.length) gapAfter[segs.length - 1] = broken ? 1 : 0;
    segs.push(seg.idx);
    orients.push(last === '-' ? '-' : '+');
    bases += seg.length;
    broken = gapSet.has(i);
   }
   if (segs.length) gapAfter[segs.length - 1] = 0;
   const links = new Int32Array(Math.max(0, segs.length - 1)).fill(-1);
   let brokenJoins = 0;
   for (let j = 0; j + 1 < segs.length; j++) {
    if (gapAfter[j]) { brokenJoins++; continue; }
    const key = linkKey(segs[j], fromEndOf(orients[j]),
              segs[j + 1], toEndOf(orients[j + 1]));
    const li = this.linkAt.get(key);
    if (li === undefined) { brokenJoins++; continue; }
    links[j] = li;
   }
   const rec = {
    idx: this.paths.length,
    name: String(raw.name === undefined || raw.name === null
     ? 'path_' + this.paths.length : raw.name),
    segs: Int32Array.from(segs),
    orients: orients.join(''),
    links,
    gapAfter: Uint8Array.from(gapAfter),
    segSet: new Set(segs),
    linkSet: new Set([...links].filter((l) => l >= 0)),
    dropped,
    total: rawSteps.length,
    broken: brokenJoins,
    bases,
   };
   this.droppedPathMembers += dropped;
   this.paths.push(rec);
   this.pathsByName.set(rec.name, rec);
   for (const si of rec.segSet) {
    let list = this.pathsBySegment.get(si);
    if (!list) { list = []; this.pathsBySegment.set(si, list); }
    list.push(rec);
   }
  }
 }
 pathByName(name) { return this.pathsByName.get(String(name)) || null; }
 pathsForSegment(segIdx) { return this.pathsBySegment.get(segIdx) || []; }
 _buildAdjacency() {
  this.adj = this.segments.map(() => []);
  for (const l of this.links) {
   this.adj[l.a].push({ seg: l.b, link: l.idx, selfEnd: l.aEnd, otherEnd: l.bEnd });
   if (l.a !== l.b) {
    this.adj[l.b].push({ seg: l.a, link: l.idx, selfEnd: l.bEnd, otherEnd: l.aEnd });
   }
  }
 }
 _buildComponents() {
  const n = this.segments.length;
  const groups = new Map();
  let usable = false;
  for (const seg of this.segments) {
   if (seg.component !== null && seg.component !== undefined) { usable = true; break; }
  }
  if (!usable && this.links.length) {
   const parent = new Int32Array(n);
   for (let i = 0; i < n; i++) parent[i] = i;
   const find = (x) => { while (parent[x] !== x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; };
   for (const l of this.links) {
    const ra = find(l.a), rb = find(l.b);
    if (ra !== rb) parent[ra] = rb;
   }
   for (const seg of this.segments) seg.component = find(seg.idx);
  }
  for (const seg of this.segments) {
   const key = seg.component;
   let g = groups.get(key);
   if (!g) { g = { id: key, segs: [], length: 0 }; groups.set(key, g); }
   g.segs.push(seg.idx);
   g.length += seg.length;
  }
  this.components = [...groups.values()].sort((a, b) => b.length - a.length || b.segs.length - a.segs.length);
  this.componentIndex = new Map();
  this.components.forEach((c, i) => {
   this.componentIndex.set(c.id, i);
   for (const s of c.segs) this.segments[s].compIndex = i;
  });
 }
 _computeStats() {
  let dMin = Infinity, dMax = -Infinity, hasD = false;
  let gMin = Infinity, gMax = -Infinity, hasG = false;
  let lMin = Infinity, lMax = 1, total = 0;
  for (const s of this.segments) {
   if (s.depth !== null && Number.isFinite(s.depth)) {
    hasD = true;
    if (s.depth < dMin) dMin = s.depth;
    if (s.depth > dMax) dMax = s.depth;
   }
   if (s.gc !== null && Number.isFinite(s.gc)) {
    hasG = true;
    if (s.gc < gMin) gMin = s.gc;
    if (s.gc > gMax) gMax = s.gc;
   }
   if (s.length < lMin) lMin = s.length;
   if (s.length > lMax) lMax = s.length;
   total += s.length;
  }
  if (!hasD) { dMin = 0; dMax = 1; }
  if (!hasG) { gMin = 0; gMax = 1; }
  if (!Number.isFinite(lMin)) lMin = 1;
  if (dMax <= dMin) dMax = dMin + 1;
  if (gMax <= gMin) { gMin = Math.max(0, gMin - 0.01); gMax = gMin + 0.02; }
  this.stats = {
   depth: { min: dMin, max: dMax, has: hasD },
   gc: { min: gMin, max: gMax, has: hasG },
   length: { min: Math.max(1, lMin), max: Math.max(1, lMax) },
   totalLength: total,
   hasSequences: this.stats ? this.stats.hasSequences : false,
  };
 }
 _placeSegment(seg, cx, cy, angle) {
  const half = seg.drawLen / 2;
  const dx = Math.cos(angle), dy = Math.sin(angle);
  const x0 = cx - dx * half, y0 = cy - dy * half;
  const step = seg.k > 1 ? seg.drawLen / (seg.k - 1) : 0;
  for (let i = 0; i < seg.k; i++) {
   this.px[seg.p0 + i] = x0 + dx * step * i;
   this.py[seg.p0 + i] = y0 + dy * step * i;
  }
 }
 _walkComponent(comp) {
  const segs = comp.segs;
  const inComp = new Set(segs);
  const links = new Set();
  for (const si of segs) {
   for (const e of this.adj[si] || []) {
    if (inComp.has(e.seg)) links.add(e.link);
   }
  }
  let root = segs[0];
  let bestDeg = Infinity;
  for (const si of segs) {
   const deg = (this.adj[si] || []).length;
   const better = deg < bestDeg
    || (deg === bestDeg && this.segments[si].drawLen > this.segments[root].drawLen);
   if (better) { root = si; bestDeg = deg; }
  }
  const order = [];
  const seen = new Set([root]);
  const stack = [root];
  while (stack.length) {
   const u = stack.pop();
   order.push(u);
   const next = (this.adj[u] || [])
    .filter((e) => inComp.has(e.seg) && !seen.has(e.seg))
    .sort((a, b) => this.segments[a.seg].drawLen - this.segments[b.seg].drawLen);
   for (const e of next) { seen.add(e.seg); stack.push(e.seg); }
  }
  for (const si of segs) if (!seen.has(si)) order.push(si);
  const excess = links.size - segs.length + 1;
  const selfLooped = segs.length === 1
   && (this.adj[segs[0]] || []).some((e) => e.seg === segs[0]);
  const closedWalk = excess === 1
   && segs.every((si) => (this.adj[si] || []).filter((e) => inComp.has(e.seg)).length === 2);
  return {
   order,
   ring: selfLooped || closedWalk,
   cyclic: excess >= 1,
   selfLooped,
   excess,
  };
 }
 seedPositions() {
  const comps = this.components;
  if (!comps.length) return;
  const cols = Math.max(1, Math.ceil(Math.sqrt(comps.length)));
  const gap = (this.geom.particleSpacing || 20) * 0.25;
  const plans = comps.map((comp) => {
   const walk = this._walkComponent(comp);
   let perimeter = 0;
   for (const si of walk.order) perimeter += this.segments[si].drawLen + gap;
   if (walk.ring) perimeter -= walk.selfLooped ? gap : 0;
   const extent = walk.cyclic ? perimeter / Math.PI : perimeter;
   return { ...walk, perimeter, extent };
  });
  let cell = 0;
  for (const p of plans) cell = Math.max(cell, p.extent * 1.25 + 40);
  plans.forEach((plan, ci) => {
   if (!(plan.perimeter > 0)) return;
   const gx = (ci % cols) * cell;
   const gy = Math.floor(ci / cols) * cell;
   if (plan.cyclic) {
    const R = plan.perimeter / (2 * Math.PI);
    let s = 0;
    for (const si of plan.order) {
     const seg = this.segments[si];
     this._placeSegmentOnRing(seg, gx, gy, R, s, plan.perimeter);
     s += seg.drawLen + gap;
    }
   } else {
    let s = -plan.perimeter / 2;
    for (const si of plan.order) {
     const seg = this.segments[si];
     this._placeSegment(seg, gx + s + seg.drawLen / 2, gy, 0);
     s += seg.drawLen + gap;
    }
   }
  });
  this.updateBounds();
 }
 _placeSegmentOnRing(seg, cx, cy, R, sStart, perimeter) {
  const spans = seg.closed ? seg.k : Math.max(1, seg.k - 1);
  const step = seg.drawLen / spans;
  for (let i = 0; i < seg.k; i++) {
   const a = ((sStart + step * i) / perimeter) * Math.PI * 2;
   this.px[seg.p0 + i] = cx + Math.cos(a) * R;
   this.py[seg.p0 + i] = cy + Math.sin(a) * R;
  }
 }
 updateBounds() {
  for (const seg of this.segments) this._updateSegBounds(seg);
 }
 _updateSegBounds(seg) {
  const { px, py, bbox } = this;
  let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
  for (let i = 0; i < seg.k; i++) {
   const x = px[seg.p0 + i], y = py[seg.p0 + i];
   if (x < minX) minX = x;
   if (x > maxX) maxX = x;
   if (y < minY) minY = y;
   if (y > maxY) maxY = y;
  }
  if (!Number.isFinite(minX)) { minX = maxX = minY = maxY = 0; }
)PLASTR",
R"PLASTR(  const o = seg.idx * 4;
  bbox[o] = minX; bbox[o + 1] = minY; bbox[o + 2] = maxX; bbox[o + 3] = maxY;
 }
 boundsOf(indices) {
  const list = indices && indices.length ? indices : this.segments.map((s) => s.idx);
  let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
  for (const i of list) {
   const o = i * 4;
   if (this.bbox[o] < minX) minX = this.bbox[o];
   if (this.bbox[o + 1] < minY) minY = this.bbox[o + 1];
   if (this.bbox[o + 2] > maxX) maxX = this.bbox[o + 2];
   if (this.bbox[o + 3] > maxY) maxY = this.bbox[o + 3];
  }
  if (!Number.isFinite(minX)) return [-100, -100, 100, 100];
  if (maxX - minX < 1) { minX -= 50; maxX += 50; }
  if (maxY - minY < 1) { minY -= 50; maxY += 50; }
  return [minX, minY, maxX, maxY];
 }
 translateSegments(indices, dx, dy) {
  for (const i of indices) {
   const seg = this.segments[i];
   if (!seg) continue;
   for (let j = 0; j < seg.k; j++) { this.px[seg.p0 + j] += dx; this.py[seg.p0 + j] += dy; }
   const o = i * 4;
   this.bbox[o] += dx; this.bbox[o + 1] += dy; this.bbox[o + 2] += dx; this.bbox[o + 3] += dy;
  }
 }
 _orientedAdjacency() {
  const n = this.segments.length * 2;
  const out = Array.from({ length: n }, () => new Set());
  const inn = Array.from({ length: n }, () => new Set());
  for (const l of this.links) {
   const u = l.a * 2 + (l.aEnd === END_END ? 0 : 1);
   const v = l.b * 2 + (l.bEnd === END_START ? 0 : 1);
   out[u].add(v); inn[v].add(u);
   out[v ^ 1].add(u ^ 1); inn[u ^ 1].add(v ^ 1);
  }
  return {
   out: out.map((s) => [...s]),
   inn: inn.map((s) => [...s]),
  };
 }
 _resolveSegmentList(list) {
  const out = [];
  const seen = new Set();
  for (const item of (Array.isArray(list) ? list : [list])) {
   let seg = null;
   if (item === null || item === undefined) continue;
   if (typeof item === 'object') seg = this.segments[item.idx] || null;
   else if (typeof item === 'number') seg = this.segments[item] || null;
   else seg = this.byName.get(String(item)) || null;
   if (seg && !seen.has(seg.idx)) { seen.add(seg.idx); out.push(seg.idx); }
  }
  return out;
 }
 determineContiguity(starts, opts = {}) {
  const startIdx = this._resolveSegmentList(starts);
  if (!startIdx.length) { this.clearContiguity(); return null; }
  const steps = Math.max(1, Math.round(Number(opts.steps) || 15));
  const budget = Math.max(1000, Math.round(Number(opts.budget) || 2e6));
  const { out, inn } = this._orientedAdjacency();
  const status = new Uint8Array(this.segments.length * 2).fill(ST_NOT);
  let spent = 0;
  let truncated = false;
  const upgrade = (nd, s) => { if (s < status[nd]) status[nd] = s; };
  const timesIn = (path, nd) => {
   let c = 0;
   for (let i = 0; i < path.length; i++) if (path[i] === nd) c++;
   return c;
  };
  const trace = (node, forward, left, soFar, startOn, allPaths) => {
   if (++spent > budget) { truncated = true; return; }
   const path = soFar.concat(node);
   if (--left === 0) { allPaths.push(path); return; }
   const nexts = forward ? out[node] : inn[node];
   if (!nexts.length) { allPaths.push(path); return; }
   for (const nn of nexts) {
    if (nn === startOn) { allPaths.push(path); continue; }
    if (timesIn(path, nn) < 2) trace(nn, forward, left, path, startOn, allPaths);
    if (truncated) return;
   }
  };
  const commonToAll = (allPaths, withRC) => {
   if (!allPaths.length) return [];
   let common = new Set(allPaths[0]);
   for (let i = 1; i < allPaths.length && common.size; i++) {
    const other = new Set();
    for (const nd of allPaths[i]) { other.add(nd); if (withRC) other.add(nd ^ 1); }
    const next = new Set();
    for (const nd of common) if (other.has(nd)) next.add(nd);
    common = next;
   }
   return common;
  };
  const leadsOnlyTo = (node, forward, left, target, soFar, withRC) => {
   if (++spent > budget) { truncated = true; return false; }
   const path = soFar.concat(node);
   if (node === path[0]) return false;
   if (node === target) return true;
   if (withRC && (node ^ 1) === target) return true;
   if (--left === 0) return false;
   const nexts = forward ? out[node] : inn[node];
   if (!nexts.length) return false;
   for (const nn of nexts) {
    if (timesIn(path, nn) < 2
      && !leadsOnlyTo(nn, forward, left, target, path, withRC)) return false;
   }
   return true;
  };
  const leadsBack = (node, target, withRC) => {
   for (const nn of out[node]) {
    if (leadsOnlyTo(nn, true, steps, target, [node], withRC)) return true;
   }
   for (const nn of inn[node]) {
    if (leadsOnlyTo(nn, false, steps, target, [node], withRC)) return true;
   }
   return false;
  };
  for (const si of startIdx) {
   const startOn = si * 2;
   upgrade(startOn, ST_STARTING);
   const checked = new Set();
   const edges = out[startOn].map((nd) => [nd, true])
    .concat(inn[startOn].map((nd) => [nd, false]));
   for (const [first, forward] of edges) {
    const allPaths = [];
    const wasTruncated = truncated;
    trace(first, forward, steps, [], startOn, allPaths);
    for (const path of allPaths) {
     for (const nd of path) { upgrade(nd, ST_MAYBE); checked.add(nd); }
    }
    if (truncated && !wasTruncated) continue;
    for (const nd of commonToAll(allPaths, false)) upgrade(nd, ST_CONTIG_STRAND);
    for (const nd of commonToAll(allPaths, true)) {
     upgrade(nd, ST_CONTIG_EITHER);
     upgrade(nd ^ 1, ST_CONTIG_EITHER);
    }
   }
   for (const nd of checked) {
    if (truncated) break;
    const was = status[nd];
    if (was !== ST_CONTIG_STRAND && leadsBack(nd, startOn, false)) {
     upgrade(nd, ST_CONTIG_STRAND);
    }
    if (was !== ST_CONTIG_STRAND && was !== ST_CONTIG_EITHER
      && leadsBack(nd, startOn, true)) {
     upgrade(nd, ST_CONTIG_EITHER);
     upgrade(nd ^ 1, ST_CONTIG_EITHER);
    }
   }
  }
  const counts = [0, 0, 0, 0];
  for (const seg of this.segments) {
   const s = Math.min(status[seg.idx * 2], status[seg.idx * 2 + 1]);
   seg.contiguity = s === ST_STARTING ? CONTIGUITY.STARTING
    : (s === ST_CONTIG_STRAND || s === ST_CONTIG_EITHER) ? CONTIGUITY.CONTIGUOUS
     : s === ST_MAYBE ? CONTIGUITY.MAYBE_CONTIGUOUS : CONTIGUITY.NOT_CONTIGUOUS;
   counts[seg.contiguity]++;
  }
  this.contiguity = {
   starts: startIdx.map((i) => this.segments[i].name),
   steps,
   truncated,
   visits: spent,
   counts: {
    starting: counts[CONTIGUITY.STARTING],
    contiguous: counts[CONTIGUITY.CONTIGUOUS],
    maybe: counts[CONTIGUITY.MAYBE_CONTIGUOUS],
    not: counts[CONTIGUITY.NOT_CONTIGUOUS],
   },
  };
  return this.contiguity;
 }
 clearContiguity() {
  for (const seg of this.segments) seg.contiguity = null;
  this.contiguity = null;
 }
 nearestVertex(segIdx, wx, wy) {
  const seg = this.segments[segIdx];
  if (!seg) return -1;
  let best = 0;
  let bestD = Infinity;
  for (let i = 0; i < seg.k; i++) {
   const dx = this.px[seg.p0 + i] - wx;
   const dy = this.py[seg.p0 + i] - wy;
   const d = dx * dx + dy * dy;
   if (d < bestD) { bestD = d; best = i; }
  }
  return best;
 }
 deformSegment(segIdx, vertex, dx, dy, opts = {}) {
  const seg = this.segments[segIdx];
  if (!seg || !(dx || dy)) return;
  const v = clamp(vertex | 0, 0, seg.k - 1);
  const o = { ...DEFAULT_DRAG, ...opts };
  const strength = o.strength > 0 ? o.strength : DEFAULT_DRAG.strength;
  const anchored = !!o.anchorEnds && seg.k > 2;
  for (let i = 0; i < seg.k; i++) {
   if (i !== v && anchored && (i === 0 || i === seg.k - 1)) continue;
   const w = i === v ? 1
    : Math.pow(2, -Math.pow(Math.abs(i - v), o.falloffPower) / strength);
   this.px[seg.p0 + i] += dx * w;
   this.py[seg.p0 + i] += dy * w;
  }
  if (seg.k > 1 && o.passes > 0) {
   const fixed = new Uint8Array(seg.k);
   if (anchored) { fixed[0] = 1; fixed[seg.k - 1] = 1; }
   fixed[v] = 1;
   relaxChain(this.px, this.py, seg.p0, seg.k,
        seg.drawLen / (seg.k - 1), fixed, o.passes | 0);
  }
  this._updateSegBounds(seg);
 }
 beginVertexDrag(segIdx, wx, wy, opts = {}) {
  const seg = this.segments[segIdx];
  if (!seg) return null;
  const vertex = this.nearestVertex(segIdx, wx, wy);
  const self = this;
  return {
   seg: segIdx,
   vertex,
   particle: seg.p0 + vertex,
   moveBy(dx, dy) { self.deformSegment(segIdx, vertex, dx, dy, opts); },
   moveTo(x, y) {
    self.deformSegment(segIdx, vertex,
     x - self.px[seg.p0 + vertex], y - self.py[seg.p0 + vertex], opts);
   },
   end() { self._updateSegBounds(seg); },
  };
 }
 segmentByName(name) { return this.byName.get(String(name)) || null; }
 segmentsInComponent(compId) {
  const i = this.componentIndex.get(compId);
  if (i === undefined) return [];
  return this.components[i].segs.slice();
 }
 degree(seg) { return (seg.degStart || 0) + (seg.degEnd || 0); }
 neighbourNames(seg) {
  const out = [];
  for (const e of (this.adj[seg.idx] || [])) out.push(this.segments[e.seg].name);
  return [...new Set(out)];
 }
 setSearchHits(hits) {
  this.searchHits = new Map();
  if (!Array.isArray(hits)) return;
  for (const h of hits) {
   if (!h || h.segment === undefined || h.segment === null) continue;
   const key = String(h.segment);
   const cur = this.searchHits.get(key);
   const score = Number(h.bitscore);
   const curScore = cur ? Number(cur.bitscore) : -Infinity;
   if (!cur || (Number.isFinite(score) && score > curScore) ||
     (!Number.isFinite(curScore) && Number(h.identity) > Number(cur.identity))) {
    this.searchHits.set(key, h);
   }
  }
 }
 clearSearchHits() { this.searchHits = new Map(); }
 ringComponents() {
  const segRing = new Uint8Array(this.segments.length);
  const segRingRadius = new Float32Array(this.segments.length);
  const gap = (this.geom.particleSpacing || 20) * 0.25;
  for (const comp of this.components) {
   const walk = this._walkComponent(comp);
   if (!walk.ring) continue;
   let perimeter = 0;
   for (const si of comp.segs) perimeter += this.segments[si].drawLen + gap;
   if (walk.selfLooped) perimeter -= gap;
   if (!(perimeter > 0)) continue;
   const radius = perimeter / (2 * Math.PI);
   for (const si of comp.segs) { segRing[si] = 1; segRingRadius[si] = radius; }
  }
  return { segRing, segRingRadius };
 }
 toLayoutArrays() {
  const n = this.segments.length;
  const segP0 = new Int32Array(n);
  const segK = new Int32Array(n);
  const segRest = new Float32Array(n);
  const segLen = new Float32Array(n);
  const segComp = new Int32Array(n);
  const segClosed = new Uint8Array(n);
  for (const s of this.segments) {
   segP0[s.idx] = s.p0;
   segK[s.idx] = s.k;
   segRest[s.idx] = s.closed
    ? s.drawLen / Math.max(1, s.k)
    : (s.k > 1 ? s.drawLen / (s.k - 1) : s.drawLen);
   segLen[s.idx] = s.drawLen;
   segComp[s.idx] = s.compIndex === undefined ? 0 : s.compIndex;
   segClosed[s.idx] = s.closed ? 1 : 0;
  }
  const m = this.links.length;
  const linkFrom = new Int32Array(m);
  const linkTo = new Int32Array(m);
  const linkFromEnd = new Uint8Array(m);
  const linkToEnd = new Uint8Array(m);
  for (let i = 0; i < m; i++) {
   const l = this.links[i];
   linkFrom[i] = l.a; linkTo[i] = l.b;
   linkFromEnd[i] = l.aEnd; linkToEnd[i] = l.bEnd;
  }
  return {
   nParticles: this.nParticles,
   nSegments: n,
   px: Float32Array.from(this.px),
   py: Float32Array.from(this.py),
   segP0, segK, segRest, segLen, segComp, segClosed,
   linkFrom, linkTo, linkFromEnd, linkToEnd,
   ...this.ringComponents(),
  };
 }
 exportLayout() {
  const positions = {};
  for (const seg of this.segments) {
   const xs = new Array(seg.k), ys = new Array(seg.k);
   for (let i = 0; i < seg.k; i++) {
    xs[i] = Math.round(this.px[seg.p0 + i] * 10) / 10;
    ys[i] = Math.round(this.py[seg.p0 + i] * 10) / 10;
   }
   positions[seg.name] = { x: xs, y: ys };
  }
  return { version: 1, positions };
 }
 importLayout(layout) {
  if (!layout || !layout.positions) return 0;
  let n = 0;
  for (const [name, p] of Object.entries(layout.positions)) {
   const seg = this.byName.get(name);
   if (!seg || !p || !Array.isArray(p.x) || !Array.isArray(p.y)) continue;
   const count = Math.min(seg.k, p.x.length, p.y.length);
   for (let i = 0; i < count; i++) {
)PLASTR",
R"PLASTR(    this.px[seg.p0 + i] = Number(p.x[i]) || 0;
    this.py[seg.p0 + i] = Number(p.y[i]) || 0;
   }
   for (let i = count; i < seg.k; i++) {
    this.px[seg.p0 + i] = this.px[seg.p0 + count - 1] + (i - count + 1);
    this.py[seg.p0 + i] = this.py[seg.p0 + count - 1];
   }
   n++;
  }
  this.updateBounds();
  return n;
 }
}
function bestRefHit(hits) {
 if (!Array.isArray(hits) || !hits.length) return null;
 let best = null, bestScore = -Infinity;
 for (const h of hits) {
  if (!h) continue;
  const len = Number(h.block_len);
  const span = Number.isFinite(len) ? len
   : Math.abs((Number(h.q_en) || 0) - (Number(h.q_st) || 0));
  const score = span * (h.is_primary ? 1.5 : 1) * (Number(h.identity) || 1);
  if (score > bestScore) { bestScore = score; best = h; }
 }
 return best;
}
function referenceLengths(graph) {
 const out = new Map();
 for (const seg of graph.segments) {
  for (const h of seg.refHits) {
   if (!h || !h.ref) continue;
   const len = Number(h.r_len);
   if (Number.isFinite(len) && len > 0) {
    const cur = out.get(String(h.ref)) || 0;
    if (len > cur) out.set(String(h.ref), len);
   }
  }
 }
 return out;
}
return { clamp, END_START, END_END, CONTIGUITY, CONTIGUITY_LABELS, DEFAULT_GEOM, RING_MIN_PARTICLES, RING_VERTEX_BUDGET, DEFAULT_DRAG, calibrateScale, drawLengthFor, perBaseScaleFor, particleCountFor, fromEndOf, toEndOf, linkKey, endParticle, innerParticle, relaxChain, fmtBp, fmtInt, fmtNum, GraphModel, bestRefHit, referenceLengths };
})();
const m1 = (() => {
const { END_START, END_END } = m0;
const MAX_TREE_DEPTH = 30;
class QuadTree {
 constructor() {
  this.cap = 0;
  this.n = 0;
  this._grow(4096);
  this.stack = new Int32Array(8192);
 }
 _grow(cap) {
  const old = this.cap;
  this.cap = cap;
  const cx = new Float32Array(cap); const cy = new Float32Array(cap);
  const mass = new Float32Array(cap); const size = new Float32Array(cap);
  const bx = new Float32Array(cap); const by = new Float32Array(cap);
  const body = new Int32Array(cap); const child = new Int32Array(cap * 4);
  if (old) {
   cx.set(this.cx); cy.set(this.cy); mass.set(this.mass); size.set(this.size);
   bx.set(this.bx); by.set(this.by); body.set(this.body); child.set(this.child);
  }
  this.cx = cx; this.cy = cy; this.mass = mass; this.size = size;
  this.bx = bx; this.by = by; this.body = body; this.child = child;
 }
 _alloc(bx, by, size) {
  if (this.n >= this.cap) this._grow(this.cap * 2);
  const i = this.n++;
  this.mass[i] = 0; this.cx[i] = 0; this.cy[i] = 0; this.body[i] = -1;
  this.bx[i] = bx; this.by[i] = by; this.size[i] = size;
  const c = i * 4;
  this.child[c] = -1; this.child[c + 1] = -1; this.child[c + 2] = -1; this.child[c + 3] = -1;
  return i;
 }
 _childIndex(node, x, y) {
  const h = this.size[node] * 0.5;
  const mx = this.bx[node] + h;
  const my = this.by[node] + h;
  const q = (x >= mx ? 1 : 0) + (y >= my ? 2 : 0);
  let c = this.child[node * 4 + q];
  if (c < 0) {
   c = this._alloc((q & 1) ? mx : this.bx[node], (q & 2) ? my : this.by[node], h);
   this.child[node * 4 + q] = c; // re-read: _alloc may have reallocated
  }
  return c;
 }
 build(px, py, count) {
  let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
  for (let i = 0; i < count; i++) {
   const x = px[i], y = py[i];
   if (x < minX) minX = x;
   if (x > maxX) maxX = x;
   if (y < minY) minY = y;
   if (y > maxY) maxY = y;
  }
  if (!Number.isFinite(minX)) { minX = minY = -1; maxX = maxY = 1; }
  const span = Math.max(maxX - minX, maxY - minY, 1) * 1.02 + 2;
  this.n = 0;
  this._alloc(minX - 1, minY - 1, span);
  for (let i = 0; i < count; i++) this._insert(i, px[i], py[i], px, py);
 }
 _insert(i, x, y, px, py) {
  let node = 0, depth = 0;
  for (;;) {
   const m = this.mass[node];
   if (m === 0) { // empty node: becomes a leaf holding this body
    this.mass[node] = 1; this.cx[node] = x; this.cy[node] = y; this.body[node] = i;
    return;
   }
   if (this.body[node] >= 0) { // occupied leaf: push the sitting body down
    const j = this.body[node];
    this.body[node] = -1;
    if (depth < MAX_TREE_DEPTH) {
     const c = this._childIndex(node, px[j], py[j]);
     this.mass[c] = 1; this.cx[c] = px[j]; this.cy[c] = py[j]; this.body[c] = j;
    }
   }
   const inv = 1 / (m + 1);
   this.cx[node] = (this.cx[node] * m + x) * inv;
   this.cy[node] = (this.cy[node] * m + y) * inv;
   this.mass[node] = m + 1;
   if (depth >= MAX_TREE_DEPTH) return; // coincident points: stop here
   node = this._childIndex(node, x, y);
   depth++;
  }
 }
 force(i, x, y, theta2, rep, out) {
  const stack = this.stack;
  let sp = 0;
  stack[sp++] = 0;
  let fx = 0, fy = 0;
  const limit = stack.length - 5;
  while (sp > 0) {
   const node = stack[--sp];
   const m = this.mass[node];
   if (m === 0) continue;
   const b = this.body[node];
   if (b === i) continue;
   let dx = x - this.cx[node];
   let dy = y - this.cy[node];
   let d2 = dx * dx + dy * dy;
   const s = this.size[node];
   if (b >= 0 || s * s < theta2 * d2 || sp >= limit) {
    if (d2 < 0.25) { // coincident: nudge apart deterministically enough
     dx = (i % 7) - 3 + 0.5;
     dy = (i % 5) - 2 + 0.5;
     d2 = dx * dx + dy * dy + 0.5;
    }
    const f = rep * m / d2;
    fx += f * dx; fy += f * dy;
   } else {
    const c = node * 4;
    const c0 = this.child[c], c1 = this.child[c + 1];
    const c2 = this.child[c + 2], c3 = this.child[c + 3];
    if (c0 >= 0) stack[sp++] = c0;
    if (c1 >= 0) stack[sp++] = c1;
    if (c2 >= 0) stack[sp++] = c2;
    if (c3 >= 0) stack[sp++] = c3;
   }
  }
  out[0] = fx; out[1] = fy;
 }
}
function shelfPack(boxes, aspect) {
 if (!boxes.length) return { w: 0, h: 0 };
 boxes.sort((a, b) => (b.w * b.h) - (a.w * a.h));
 let area = 0;
 for (const b of boxes) area += b.w * b.h;
 let rowWidth = Math.sqrt(area * (aspect || 1.4));
 for (const b of boxes) if (b.w > rowWidth) rowWidth = b.w;
 let cx = 0, cy = 0, rowH = 0, maxX = 0;
 for (const b of boxes) {
  if (cx > 0 && cx + b.w > rowWidth) { cx = 0; cy += rowH; rowH = 0; }
  b.x = cx;
  b.y = cy;
  cx += b.w;
  if (cx > maxX) maxX = cx;
  if (b.h > rowH) rowH = b.h;
 }
 return { w: maxX, h: cy + rowH };
}
const REFERENCE_SEGMENTS = 10;
function repulsionScaleFor(n) {
 if (!n || n <= REFERENCE_SEGMENTS) return 1;
 return Math.max(1e-3, Math.pow(REFERENCE_SEGMENTS / n, 0.5));
}
const DEFAULT_PARAMS = Object.freeze({
 repulsion: 0.12,
 linkStrength: 1.80,
 linkRestFrac: 0.25,
 linkStiffness: 0.5,
 bendStrength: 0.90,
 ringStrength: 0.35,
 jointStrength: 0.35,
 jointRelaxAbove: 55,
 curvature: 0.55,
 gravity: 0,
 damping: 0.82,
 theta: 0.75,
 maxIter: 600,
 packAspect: 1.4,
 constraintPasses: 8,
 animFrames: 42,
 componentPad: 50,
 rankGap: 20,
 rowGap: 36,
});
const LAYOUT_MODES = ['force', 'linear', 'circular', 'grid'];
class LayoutEngine {
 constructor() {
  this.ready = false;
  this.tree = new QuadTree();
  this._acc = new Float64Array(2);
  this.mode = 'force';
  this.iter = 0;
  this.alpha = 0;
  this.running = false;
 }
 init(d) {
  this.nParticles = d.nParticles | 0;
  this.nSegments = d.nSegments | 0;
  this.px = d.px instanceof Float32Array ? d.px : Float32Array.from(d.px || []);
  this.py = d.py instanceof Float32Array ? d.py : Float32Array.from(d.py || []);
  this.vx = new Float32Array(this.nParticles);
  this.vy = new Float32Array(this.nParticles);
  this.fx = new Float32Array(this.nParticles);
  this.fy = new Float32Array(this.nParticles);
  this.mobile = new Uint8Array(this.nParticles);
  this._preX = new Float32Array(this.nParticles);
  this._preY = new Float32Array(this.nParticles);
  this.segP0 = d.segP0; this.segK = d.segK;
  this.segRest = d.segRest; this.segLen = d.segLen; this.segComp = d.segComp;
  this.segClosed = d.segClosed || new Uint8Array(this.nSegments);
  this.segRing = d.segRing || null;
  this.segRingRadius = d.segRingRadius || null;
  this.linkFrom = d.linkFrom; this.linkTo = d.linkTo;
  this.linkFromEnd = d.linkFromEnd; this.linkToEnd = d.linkToEnd;
  this.nLinks = this.linkFrom ? this.linkFrom.length : 0;
  let sum = 0;
  for (let i = 0; i < this.nSegments; i++) sum += this.segRest[i];
  this.unit = this.nSegments ? Math.max(4, sum / this.nSegments) : 25;
  this.repulsionScale = repulsionScaleFor(this.nSegments);
  this._buildComponentMap();
  this.ready = this.nParticles > 0;
  this.running = false;
  return this.ready;
 }
 setPositions(px, py) {
  if (!this.ready) return;
  const n = Math.min(this.nParticles, px.length, py.length);
  for (let i = 0; i < n; i++) { this.px[i] = px[i]; this.py[i] = py[i]; }
  this.vx.fill(0); this.vy.fill(0);
 }
 particleOf(seg, whichEnd) {
  return whichEnd === END_END ? this.segP0[seg] + this.segK[seg] - 1 : this.segP0[seg];
 }
 innerOf(seg, whichEnd) {
  const k = this.segK[seg];
  if (k < 2) return this.segP0[seg];
  return whichEnd === END_END ? this.segP0[seg] + k - 2 : this.segP0[seg] + 1;
 }
 _buildComponentMap() {
  const dense = new Map();
  this._particleComp = new Int32Array(this.nParticles);
  for (let s = 0; s < this.nSegments; s++) {
   const raw = this.segComp ? this.segComp[s] : 0;
   let c = dense.get(raw);
   if (c === undefined) { c = dense.size; dense.set(raw, c); }
   const p0 = this.segP0[s], k = this.segK[s];
   for (let i = 0; i < k; i++) this._particleComp[p0 + i] = c;
  }
  this._nComp = Math.max(1, dense.size);
  this._gcx = new Float64Array(this._nComp);
  this._gcy = new Float64Array(this._nComp);
  this._gcn = new Int32Array(this._nComp);
  this.compRing = new Uint8Array(this._nComp);
  this.compRadius = new Float64Array(this._nComp);
  if (this.segRing && this.segRingRadius) {
   for (let s = 0; s < this.nSegments; s++) {
    if (!this.segRing[s]) continue;
    const c = this._particleComp[this.segP0[s]];
    this.compRing[c] = 1;
    this.compRadius[c] = this.segRingRadius[s];
   }
  }
 }
 _componentCount() { return this._nComp || 1; }
 _compOfParticle(i) { return this._particleComp ? this._particleComp[i] : 0; }
 _packComponents() {
  const nComp = this._componentCount();
  if (nComp < 2) return;
  const { px, py, nParticles } = this;
  const minX = new Float64Array(nComp).fill(Infinity);
  const minY = new Float64Array(nComp).fill(Infinity);
  const maxX = new Float64Array(nComp).fill(-Infinity);
  const maxY = new Float64Array(nComp).fill(-Infinity);
  for (let i = 0; i < nParticles; i++) {
   const c = this._compOfParticle(i);
   const x = px[i], y = py[i];
   if (x < minX[c]) minX[c] = x;
   if (x > maxX[c]) maxX[c] = x;
   if (y < minY[c]) minY[c] = y;
   if (y > maxY[c]) maxY[c] = y;
  }
  const pad = Math.max(this.unit * 2.5, this.params.componentPad || 0);
  const boxes = [];
  for (let c = 0; c < nComp; c++) {
   if (!Number.isFinite(minX[c])) continue;
   boxes.push({ c, w: maxX[c] - minX[c] + pad, h: maxY[c] - minY[c] + pad });
  }
  if (boxes.length < 2) return;
  shelfPack(boxes, this.params.packAspect);
  const dx = new Float64Array(nComp);
  const dy = new Float64Array(nComp);
  for (const b of boxes) {
   dx[b.c] = b.x - minX[b.c] + pad / 2;
   dy[b.c] = b.y - minY[b.c] + pad / 2;
  }
  for (let i = 0; i < nParticles; i++) {
   const c = this._compOfParticle(i);
   px[i] += dx[c];
   py[i] += dy[c];
  }
 }
 begin(mode, subset, params) {
  if (!this.ready) return false;
  this.params = { ...DEFAULT_PARAMS, ...(params || {}) };
  this.mode = LAYOUT_MODES.includes(mode) ? mode : 'force';
  this.iter = 0;
  this.settledFor = 0;
  this.mobile.fill(0);
  let segList;
  if (subset && subset.length) {
   segList = Array.from(subset).filter((s) => s >= 0 && s < this.nSegments);
  } else {
   segList = new Array(this.nSegments);
   for (let i = 0; i < this.nSegments; i++) segList[i] = i;
  }
  if (!segList.length) return false;
  for (const s of segList) {
   const p0 = this.segP0[s], k = this.segK[s];
   for (let i = 0; i < k; i++) this.mobile[p0 + i] = 1;
  }
  const pinned = this.params.pinned;
  this.packing = !(pinned && pinned.length);
  if (!this.packing) {
   for (let i = 0; i < pinned.length; i++) {
    const p = Number(pinned[i]);
)PLASTR",
R"PLASTR(    if (Number.isInteger(p) && p >= 0 && p < this.nParticles) this.mobile[p] = 0;
   }
  }
  this.segList = segList;
  if (this.mode === 'force') {
   this.vx.fill(0); this.vy.fill(0);
   this.alpha = 1;
   this.maxIter = Math.max(20, this.params.maxIter | 0);
  } else {
   const targets = this._computeTargets(this.mode, segList);
   if (!targets) return false;
   this.tx = targets.x; this.ty = targets.y;
   this.fromX = Float32Array.from(this.px);
   this.fromY = Float32Array.from(this.py);
   this.frames = Math.max(1, this.params.animFrames | 0);
   this.alpha = 1;
  }
  this.running = true;
  return true;
 }
 stop() { this.running = false; }
 step() {
  if (!this.running || !this.ready) return { done: true, iter: this.iter, alpha: 0 };
  if (this.mode === 'force') return this._stepForce();
  return this._stepAnimate();
 }
 _stepForce() {
  const {
   px, py, vx, vy, fx, fy, mobile, nParticles,
   segP0, segK, segRest, nSegments,
  } = this;
  const P = this.params;
  const unit = this.unit;
  const alpha = this.alpha;
  fx.fill(0); fy.fill(0);
  const rep = P.repulsion * (1.8 * unit) * (1.8 * unit) * this.repulsionScale;
  const theta2 = P.theta * P.theta;
  this.tree.build(px, py, nParticles);
  const acc = this._acc;
  for (let i = 0; i < nParticles; i++) {
   if (!mobile[i]) continue;
   this.tree.force(i, px[i], py[i], theta2, rep, acc);
   fx[i] += acc[0]; fy[i] += acc[1];
  }
  const ks = P.linkStrength;
  const rest = unit * (P.linkRestFrac !== undefined ? P.linkRestFrac : 0.25);
  for (let l = 0; l < this.nLinks; l++) {
   if (this.linkFrom[l] === this.linkTo[l]) continue;
   const a = this.particleOf(this.linkFrom[l], this.linkFromEnd[l]);
   const b = this.particleOf(this.linkTo[l], this.linkToEnd[l]);
   if (a === b) continue;
   const dx = px[b] - px[a];
   const dy = py[b] - py[a];
   const d = Math.sqrt(dx * dx + dy * dy) || 1e-3;
   const f = ks * (d - rest) / d;
   const ux = dx * f, uy = dy * f;
   if (mobile[a]) { fx[a] += ux; fy[a] += uy; }
   if (mobile[b]) { fx[b] -= ux; fy[b] -= uy; }
  }
  const kb = P.bendStrength;
  if (kb > 0) {
   for (let s = 0; s < nSegments; s++) {
    const p0 = segP0[s], k = segK[s];
    if (k < 3) continue;
    const r2 = segRest[s] * 2;
    for (let i = 0; i + 2 < k; i++) {
     const a = p0 + i, b = p0 + i + 2;
     const dx = px[b] - px[a];
     const dy = py[b] - py[a];
     const d = Math.sqrt(dx * dx + dy * dy) || 1e-3;
     const f = kb * (d - r2) / d;
     const ux = dx * f, uy = dy * f;
     if (mobile[a]) { fx[a] += ux; fy[a] += uy; }
     if (mobile[b]) { fx[b] -= ux; fy[b] -= uy; }
    }
   }
  }
  const smoothTriple = (a, b, c, k) => {
   const mx = (px[a] + px[c]) * 0.5;
   const my = (py[a] + py[c]) * 0.5;
   const ux = (mx - px[b]) * k;
   const uy = (my - py[b]) * k;
   if (mobile[b]) { fx[b] += ux * 2; fy[b] += uy * 2; }
   if (mobile[a]) { fx[a] -= ux; fy[a] -= uy; }
   if (mobile[c]) { fx[c] -= ux; fy[c] -= uy; }
  };
  const kc = P.curvature || 0;
  if (kc > 0) {
   for (let s = 0; s < nSegments; s++) {
    const p0 = segP0[s], k = segK[s];
    if (k < 3) continue;
    const closed = this.segClosed[s];
    const first = closed ? 0 : 1;
    const last = closed ? k - 1 : k - 2;
    for (let i = first; i <= last; i++) {
     smoothTriple(p0 + (i - 1 + k) % k, p0 + i, p0 + (i + 1) % k, kc);
    }
   }
  }
  const kj = P.jointStrength || 0;
  if (kj > 0) {
   const cosLimit = Math.cos((P.jointRelaxAbove || 50) * Math.PI / 180);
   const relax = (a, b, c) => {
    const ux = px[b] - px[a], uy = py[b] - py[a];
    const vx2 = px[c] - px[b], vy2 = py[c] - py[b];
    const lu = Math.hypot(ux, uy), lv = Math.hypot(vx2, vy2);
    if (lu < 1e-6 || lv < 1e-6) return;
    const cos = (ux * vx2 + uy * vy2) / (lu * lv);
    if (cos >= cosLimit) return; // already gentle enough to leave alone
    smoothTriple(a, b, c, kj * Math.min(1, (cosLimit - cos) / 1.2));
   };
   for (let l = 0; l < this.nLinks; l++) {
    if (this.linkFrom[l] === this.linkTo[l]) continue;
    const a = this.particleOf(this.linkFrom[l], this.linkFromEnd[l]);
    const b = this.particleOf(this.linkTo[l], this.linkToEnd[l]);
    const ai = this.innerOf(this.linkFrom[l], this.linkFromEnd[l]);
    const bi = this.innerOf(this.linkTo[l], this.linkToEnd[l]);
    if (ai === a || bi === b) continue;
    relax(ai, a, b);
    relax(a, b, bi);
   }
  }
  const kr = P.ringStrength || 0;
  if (kr > 0 && this.compRing && this.compRadius) {
   const nComp = this._componentCount();
   const cxs = this._gcx, cys = this._gcy, cns = this._gcn;
   cxs.fill(0); cys.fill(0); cns.fill(0);
   for (let i = 0; i < nParticles; i++) {
    const c = this._compOfParticle(i);
    cxs[c] += px[i]; cys[c] += py[i]; cns[c]++;
   }
   for (let c = 0; c < nComp; c++) if (cns[c]) { cxs[c] /= cns[c]; cys[c] /= cns[c]; }
   for (let i = 0; i < nParticles; i++) {
    if (!mobile[i]) continue;
    const c = this._compOfParticle(i);
    if (!this.compRing[c]) continue;
    const target = this.compRadius[c];
    if (!(target > 0)) continue;
    const dx = px[i] - cxs[c];
    const dy = py[i] - cys[c];
    const r = Math.hypot(dx, dy);
    if (r < 1e-6) continue;
    const f = kr * (target - r) / r;
    fx[i] += dx * f;
    fy[i] += dy * f;
   }
  }
  const g = P.gravity;
  if (g > 0) {
   const nComp = this._componentCount();
   const cxs = this._gcx, cys = this._gcy, cns = this._gcn;
   cxs.fill(0); cys.fill(0); cns.fill(0);
   for (let i = 0; i < nParticles; i++) {
    if (!mobile[i]) continue;
    const c = this._compOfParticle(i);
    cxs[c] += px[i]; cys[c] += py[i]; cns[c]++;
   }
   for (let c = 0; c < nComp; c++) {
    if (cns[c]) { cxs[c] /= cns[c]; cys[c] /= cns[c]; }
   }
   for (let i = 0; i < nParticles; i++) {
    if (!mobile[i]) continue;
    const c = this._compOfParticle(i);
    if (!cns[c]) continue;
    fx[i] += (cxs[c] - px[i]) * g;
    fy[i] += (cys[c] - py[i]) * g;
   }
  }
  const damp = P.damping;
  const maxStep = unit * 0.6 * alpha + 0.35;
  const maxForce = unit * 20;
  let moved = 0;
  for (let i = 0; i < nParticles; i++) {
   if (!mobile[i]) continue;
   let ax = fx[i], ay = fy[i];
   if (ax > maxForce) ax = maxForce; else if (ax < -maxForce) ax = -maxForce;
   if (ay > maxForce) ay = maxForce; else if (ay < -maxForce) ay = -maxForce;
   let nvx = (vx[i] + ax) * damp;
   let nvy = (vy[i] + ay) * damp;
   if (nvx > maxStep) nvx = maxStep; else if (nvx < -maxStep) nvx = -maxStep;
   if (nvy > maxStep) nvy = maxStep; else if (nvy < -maxStep) nvy = -maxStep;
   vx[i] = nvx; vy[i] = nvy;
   px[i] += nvx; py[i] += nvy;
   const m = Math.abs(nvx) + Math.abs(nvy);
   if (m > moved) moved = m;
  }
  const passes = Math.max(0, P.constraintPasses | 0);
  const preX = passes > 0 ? this._preX : null;
  const preY = passes > 0 ? this._preY : null;
  if (preX) {
   for (let i = 0; i < nParticles; i++) { preX[i] = px[i]; preY[i] = py[i]; }
  }
  const linkRest = unit * (P.linkRestFrac !== undefined ? P.linkRestFrac : 0.25);
  const linkStiff = Math.max(0, Math.min(1, P.linkStiffness === undefined ? 0.5 : P.linkStiffness));
  for (let pass = 0; pass < passes; pass++) {
   if (linkStiff > 0) {
    for (let l = 0; l < this.nLinks; l++) {
     if (this.linkFrom[l] === this.linkTo[l]) continue;
     const a = this.particleOf(this.linkFrom[l], this.linkFromEnd[l]);
     const b = this.particleOf(this.linkTo[l], this.linkToEnd[l]);
     if (a === b) continue;
     const ma = mobile[a], mb = mobile[b];
     if (!ma && !mb) continue;
     let dx = px[b] - px[a];
     let dy = py[b] - py[a];
     let d = Math.sqrt(dx * dx + dy * dy);
     if (d < 1e-4) continue;
     const corr = ((d - linkRest) / d) * linkStiff;
     if (ma && mb) {
      const hx = dx * corr * 0.5, hy = dy * corr * 0.5;
      px[a] += hx; py[a] += hy;
      px[b] -= hx; py[b] -= hy;
     } else if (ma) {
      px[a] += dx * corr; py[a] += dy * corr;
     } else {
      px[b] -= dx * corr; py[b] -= dy * corr;
     }
    }
   }
   for (let s = 0; s < nSegments; s++) {
    const p0 = segP0[s], k = segK[s];
    if (k < 2) continue;
    const r = segRest[s];
    const bonds = this.segClosed[s] ? k : k - 1;
    for (let i = 0; i < bonds; i++) {
     const a = p0 + i, b = p0 + ((i + 1) % k);
     const ma = mobile[a], mb = mobile[b];
     if (!ma && !mb) continue;
     let dx = px[b] - px[a];
     let dy = py[b] - py[a];
     let d = Math.sqrt(dx * dx + dy * dy);
     if (d < 1e-4) { dx = r; dy = 0; d = r; }
     const corr = (d - r) / d;
     if (ma && mb) {
      const hx = dx * corr * 0.5, hy = dy * corr * 0.5;
      px[a] += hx; py[a] += hy;
      px[b] -= hx; py[b] -= hy;
     } else if (ma) {
      px[a] += dx * corr; py[a] += dy * corr;
     } else {
      px[b] -= dx * corr; py[b] -= dy * corr;
     }
    }
   }
  }
  if (preX) {
   moved = 0;
   for (let i = 0; i < nParticles; i++) {
    if (!mobile[i]) continue;
    const cx = px[i] - preX[i];
    const cy = py[i] - preY[i];
    vx[i] += cx;
    vy[i] += cy;
    const m = Math.abs(vx[i]) + Math.abs(vy[i]);
    if (m > moved) moved = m;
   }
  }
  if (this.packing && this._nComp > 1 && (this.iter % 4) === 0) this._packComponents();
  this.iter++;
  const t = this.iter / this.maxIter;
  this.alpha = t >= 1 ? 0 : Math.pow(1 - t, 1.4);
  if (moved < unit * 0.0025) this.settledFor++; else this.settledFor = 0;
  const done = this.iter >= this.maxIter || this.settledFor > 24;
  if (done) {
   if (this.packing && this._nComp > 1) this._packComponents();
   this.running = false;
  }
  return { done, iter: this.iter, alpha: this.alpha };
 }
 _stepAnimate() {
  this.iter++;
  const t = Math.min(1, this.iter / this.frames);
  const e = t * t * (3 - 2 * t);
  const { px, py, tx, ty, fromX, fromY, mobile, nParticles } = this;
  for (let i = 0; i < nParticles; i++) {
   if (!mobile[i]) continue;
   px[i] = fromX[i] + (tx[i] - fromX[i]) * e;
   py[i] = fromY[i] + (ty[i] - fromY[i]) * e;
  }
  this.alpha = 1 - e;
  const done = t >= 1;
  if (done) this.running = false;
  return { done, iter: this.iter, alpha: this.alpha };
 }
 _inducedAdjacency(segList) {
  const pos = new Int32Array(this.nSegments).fill(-1);
  segList.forEach((s, i) => { pos[s] = i; });
  const adj = segList.map(() => []);
  for (let l = 0; l < this.nLinks; l++) {
   const a = pos[this.linkFrom[l]];
   const b = pos[this.linkTo[l]];
   if (a < 0 || b < 0) continue;
   adj[a].push({ o: b, selfEnd: this.linkFromEnd[l], otherEnd: this.linkToEnd[l] });
   if (a !== b) adj[b].push({ o: a, selfEnd: this.linkToEnd[l], otherEnd: this.linkFromEnd[l] });
  }
  return adj;
 }
 _inducedComponents(segList, adj) {
  const seen = new Uint8Array(segList.length);
  const comps = [];
  const queue = new Int32Array(segList.length);
  for (let s = 0; s < segList.length; s++) {
   if (seen[s]) continue;
   let head = 0, tail = 0;
   queue[tail++] = s; seen[s] = 1;
   const comp = [];
   while (head < tail) {
    const u = queue[head++];
    comp.push(u);
    for (const e of adj[u]) {
     if (!seen[e.o]) { seen[e.o] = 1; queue[tail++] = e.o; }
    }
   }
   comps.push(comp);
  }
  comps.sort((a, b) => {
   let la = 0, lb = 0;
   for (const i of a) la += this.segLen[segList[i]];
   for (const i of b) lb += this.segLen[segList[i]];
   return lb - la;
  });
  return comps;
 }
 _traverse(comp, adj, segList) {
  let root = comp[0];
  for (const u of comp) {
   const du = adj[u].length, dr = adj[root].length;
   if (du < dr || (du === dr && this.segLen[segList[u]] > this.segLen[segList[root]])) root = u;
  }
  const rank = new Map();
  const flip = new Map();
  const order = [];
  const seen = new Set([root]);
  rank.set(root, 0); flip.set(root, false);
  const queue = [root];
  while (queue.length) {
   const u = queue.shift();
   order.push(u);
   for (const e of adj[u]) {
    if (seen.has(e.o)) continue;
    seen.add(e.o);
    const uFlip = flip.get(u);
    const leavesLeft = uFlip ? (e.selfEnd === END_END) : (e.selfEnd === END_START);
    const placedRight = !leavesLeft;
    rank.set(e.o, rank.get(u) + (placedRight ? 1 : -1));
)PLASTR",
R"PLASTR(    flip.set(e.o, placedRight ? (e.otherEnd === END_END) : (e.otherEnd === END_START));
    queue.push(e.o);
   }
  }
  for (const u of comp) {
   if (!rank.has(u)) { rank.set(u, 0); flip.set(u, false); order.push(u); }
  }
  return { rank, flip, order };
 }
 _emitLine(seg, x, y, flip, tx, ty) {
  const p0 = this.segP0[seg], k = this.segK[seg], L = this.segLen[seg];
  const step = k > 1 ? L / (k - 1) : 0;
  for (let i = 0; i < k; i++) {
   tx[p0 + i] = flip ? (x + L - step * i) : (x + step * i);
   ty[p0 + i] = y;
  }
 }
 _computeTargets(mode, segList) {
  const tx = Float32Array.from(this.px);
  const ty = Float32Array.from(this.py);
  const adj = this._inducedAdjacency(segList);
  const comps = this._inducedComponents(segList, adj);
  if (!comps.length) return null;
  if (mode === 'linear') this._layoutLinear(segList, adj, comps, tx, ty);
  else if (mode === 'circular') this._layoutCircular(segList, adj, comps, tx, ty);
  else this._layoutGrid(segList, comps, tx, ty);
  this._recentre(segList, tx, ty);
  return { x: tx, y: ty };
 }
 _recentre(segList, tx, ty) {
  let ox = 0, oy = 0, nx = 0, ny = 0, n = 0;
  for (const s of segList) {
   const p0 = this.segP0[s], k = this.segK[s];
   for (let i = 0; i < k; i++) {
    ox += this.px[p0 + i]; oy += this.py[p0 + i];
    nx += tx[p0 + i]; ny += ty[p0 + i];
    n++;
   }
  }
  if (!n) return;
  const dx = (ox - nx) / n, dy = (oy - ny) / n;
  if (!dx && !dy) return;
  for (const s of segList) {
   const p0 = this.segP0[s], k = this.segK[s];
   for (let i = 0; i < k; i++) { tx[p0 + i] += dx; ty[p0 + i] += dy; }
  }
 }
 _layoutLinear(segList, adj, comps, tx, ty) {
  const P = this.params;
  let yCursor = 0;
  let prevHalf = null;
  for (const comp of comps) {
   const { rank, flip } = this._traverse(comp, adj, segList);
   let minRank = Infinity, maxRank = -Infinity;
   for (const u of comp) {
    const r = rank.get(u);
    if (r < minRank) minRank = r;
    if (r > maxRank) maxRank = r;
   }
   const nRanks = maxRank - minRank + 1;
   const rows = Array.from({ length: nRanks }, () => []);
   for (const u of comp) rows[rank.get(u) - minRank].push(u);
   const colX = new Float64Array(nRanks);
   const colW = new Float64Array(nRanks);
   let x = 0;
   for (let r = 0; r < nRanks; r++) {
    let w = 0;
    for (const u of rows[r]) w = Math.max(w, this.segLen[segList[u]]);
    colW[r] = w;
    colX[r] = x;
    x += w + P.rankGap;
   }
   let height = 0;
   for (let r = 0; r < nRanks; r++) height = Math.max(height, rows[r].length * P.rowGap);
   yCursor += (prevHalf === null ? 0 : prevHalf + P.componentPad) + height / 2;
   for (let r = 0; r < nRanks; r++) {
    const list = rows[r];
    list.sort((a, b) => this.segLen[segList[b]] - this.segLen[segList[a]]);
    for (let i = 0; i < list.length; i++) {
     const u = list[i];
     const seg = segList[u];
     const L = this.segLen[seg];
     const px0 = colX[r] + (colW[r] - L) / 2;
     const py0 = yCursor + (i - (list.length - 1) / 2) * P.rowGap;
     this._emitLine(seg, px0, py0, flip.get(u), tx, ty);
    }
   }
   prevHalf = height / 2;
  }
 }
 _layoutCircular(segList, adj, comps, tx, ty) {
  const P = this.params;
  const gap = this.unit * (P.linkRestFrac !== undefined ? P.linkRestFrac : 0.25);
  const circles = comps.map((comp) => {
   const { order, flip } = this._traverse(comp, adj, segList);
   let circumference = 0;
   for (const u of order) circumference += this.segLen[segList[u]] + gap;
   const R = Math.max(this.unit, circumference / (2 * Math.PI));
   const d = R * 2 + P.componentPad;
   return { order, flip, R, w: d, h: d };
  });
  shelfPack(circles, P.packAspect);
  circles.forEach((c) => {
   const ox = c.x + c.w / 2;
   const oy = c.y + c.h / 2;
   let angle = 0;
   const R = c.R;
   for (const u of c.order) {
    const seg = segList[u];
    const p0 = this.segP0[seg], k = this.segK[seg], L = this.segLen[seg];
    const da = L / R;
    const isFlipped = c.flip.get(u);
    for (let i = 0; i < k; i++) {
     const t = k > 1 ? i / (k - 1) : 0;
     const a = angle + (isFlipped ? (1 - t) : t) * da;
     tx[p0 + i] = ox + Math.cos(a) * R;
     ty[p0 + i] = oy + Math.sin(a) * R;
    }
    angle += da + gap / R;
   }
  });
 }
 _layoutGrid(segList, comps, tx, ty) {
  const P = this.params;
  const boxes = comps.map((comp) => {
   let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
   for (const u of comp) {
    const seg = segList[u];
    const p0 = this.segP0[seg], k = this.segK[seg];
    for (let i = 0; i < k; i++) {
     const x = this.px[p0 + i], y = this.py[p0 + i];
     if (x < minX) minX = x;
     if (x > maxX) maxX = x;
     if (y < minY) minY = y;
     if (y > maxY) maxY = y;
    }
   }
   if (!Number.isFinite(minX)) { minX = minY = 0; maxX = maxY = 1; }
   return { comp, minX, minY, maxX, maxY, w: maxX - minX, h: maxY - minY };
  });
  const pad = P.componentPad;
  for (const b of boxes) { b.w += pad; b.h += pad; }
  shelfPack(boxes, P.packAspect);
  boxes.forEach((b) => {
   const dx = b.x + b.w / 2 - (b.minX + b.maxX) / 2;
   const dy = b.y + b.h / 2 - (b.minY + b.maxY) / 2;
   for (const u of b.comp) {
    const seg = segList[u];
    const p0 = this.segP0[seg], k = this.segK[seg];
    for (let i2 = 0; i2 < k; i2++) {
     tx[p0 + i2] = this.px[p0 + i2] + dx;
     ty[p0 + i2] = this.py[p0 + i2] + dy;
    }
   }
  });
 }
}
class LayoutController {
 constructor(graph, handlers = {}) {
  this.graph = graph;
  this.onTick = handlers.onTick || (() => {});
  this.onDone = handlers.onDone || (() => {});
  this.onError = handlers.onError || (() => {});
  this.onState = handlers.onState || (() => {});
  this.worker = null;
  this.fallback = null;
  this.dirty = true;
  this.running = false;
  this.lastMode = 'force';
  this._fallbackTimer = 0;
 }
 markDirty() { this.dirty = true; }
 get usingWorker() { return !!this.worker; }
 _ensure() {
  if (this.worker || this.fallback) return;
  try {
   const url = new URL('./layout-worker.js', 'about:blank');
   this.worker = new Worker(url, { type: 'module' });
   this.worker.onmessage = (ev) => this._handle(ev.data);
   this.worker.onerror = (ev) => {
    const msg = (ev && ev.message) || 'layout worker failed';
    this.worker = null;
    this.fallback = new LayoutEngine();
    this.dirty = true;
    this.onError(msg + ' \u2014 falling back to main-thread layout');
   };
  } catch (e) {
   this.worker = null;
   this.fallback = new LayoutEngine();
   this.dirty = true;
   this.onError('Web Worker unavailable (' + ((e && e.message) || e) + '); layout runs on the main thread');
  }
 }
 _post(msg, transfer) {
  if (this.worker) this.worker.postMessage(msg, transfer || []);
 }
 _handle(msg) {
  if (!msg || !msg.type) return;
  if (msg.runId !== undefined && this._runId !== undefined && msg.runId !== this._runId) return;
  if (msg.type === 'tick' || msg.type === 'done') {
   const g = this.graph;
   if (msg.px && msg.py && msg.px.length === g.px.length) {
    g.px.set(msg.px);
    g.py.set(msg.py);
    g.updateBounds();
   }
   if (msg.type === 'tick') {
    this.onTick(msg);
   } else {
    this.running = false;
    this.onState(false);
    this.onDone(msg);
   }
  } else if (msg.type === 'error') {
   this.running = false;
   this.onState(false);
   this.onError(msg.message || 'layout error');
  }
 }
 start(o = {}) {
  const g = this.graph;
  if (!g || g.isEmpty) { this.onError('Nothing to lay out \u2014 no graph is loaded'); return false; }
  this._ensure();
  this.stop();
  this._runId = (this._runId || 0) + 1;
  if (this.dirty) {
   const data = g.toLayoutArrays();
   if (this.worker) {
    this._post({ cmd: 'init', data }, [
     data.px.buffer, data.py.buffer, data.segP0.buffer, data.segK.buffer,
     data.segRest.buffer, data.segLen.buffer, data.segComp.buffer,
     data.linkFrom.buffer, data.linkTo.buffer,
     data.linkFromEnd.buffer, data.linkToEnd.buffer,
    ]);
   } else if (this.fallback) {
    this.fallback.init(data);
   }
   this.dirty = false;
  } else {
   const px = Float32Array.from(g.px);
   const py = Float32Array.from(g.py);
   if (this.worker) this._post({ cmd: 'positions', px, py }, [px.buffer, py.buffer]);
   else if (this.fallback) this.fallback.setPositions(px, py);
  }
  const subset = o.subset && o.subset.length
   ? (o.subset instanceof Int32Array ? o.subset : Int32Array.from(o.subset))
   : null;
  const mode = o.mode || 'force';
  this.lastMode = mode;
  this.running = true;
  this.onState(true);
  if (this.worker) {
   const msg = { cmd: 'run', mode, subset, params: o.params || {}, runId: this._runId };
   this._post(msg, subset ? [subset.buffer] : []);
  } else if (this.fallback) {
   const ok = this.fallback.begin(mode, subset, o.params || {});
   if (!ok) {
    this.running = false;
    this.onState(false);
    this.onError('Layout could not start (empty selection?)');
    return false;
   }
   this._runFallback();
  }
  return true;
 }
 _runFallback() {
  const engine = this.fallback;
  const tick = () => {
   if (!this.running || !engine) return;
   const t0 = (typeof performance !== 'undefined' ? performance.now() : Date.now());
   let res = { done: false, iter: engine.iter, alpha: engine.alpha };
   do {
    res = engine.step();
   } while (!res.done && ((typeof performance !== 'undefined' ? performance.now() : Date.now()) - t0) < 10);
   this._handle({
    type: res.done ? 'done' : 'tick',
    px: engine.px, py: engine.py,
    iter: res.iter, alpha: res.alpha, mode: engine.mode,
   });
   if (!res.done && this.running) {
    this._fallbackTimer = setTimeout(tick, 0);
   }
  };
  this._fallbackTimer = setTimeout(tick, 0);
 }
 stop() {
  if (!this.running) return;
  this.running = false;
  if (this._fallbackTimer) { clearTimeout(this._fallbackTimer); this._fallbackTimer = 0; }
  if (this.fallback) this.fallback.stop();
  this._post({ cmd: 'stop', runId: this._runId });
  this.onState(false);
 }
 syncPositions() {
  const g = this.graph;
  if (!g || g.isEmpty) return;
  if (this.worker) {
   const px = Float32Array.from(g.px);
   const py = Float32Array.from(g.py);
   this._post({ cmd: 'positions', px, py }, [px.buffer, py.buffer]);
  } else if (this.fallback && this.fallback.ready) {
   this.fallback.setPositions(g.px, g.py);
  }
 }
 destroy() {
  this.stop();
  if (this.worker) { this.worker.terminate(); this.worker = null; }
  this.fallback = null;
 }
}
return { REFERENCE_SEGMENTS, repulsionScaleFor, DEFAULT_PARAMS, LAYOUT_MODES, LayoutEngine, LayoutController };
})();
const m2 = (() => {
const { fmtBp, fmtNum, perBaseScaleFor, END_START, END_END } = m0;
const VIRIDIS = ['#440154', '#482878', '#3e4989', '#31688e', '#26828e',
 '#1f9e89', '#35b779', '#6ece58', '#b5de2b', '#fde725'];
const MAGMA = ['#000c24', '#1c1044', '#4f127b', '#812581', '#b5367a',
 '#e55964', '#fb8761', '#fec287', '#fcfdbf'];
const COOLWARM = ['#3b4cc0', '#6f91f2', '#a9c6fd', '#cfd4d8', '#f5c0a6',
 '#ee8468', '#b40426'];
const HEAT = ['#ffe08a', '#ffb14e', '#fa8775', '#ea5f94', '#cd34b5'];
const CATEGORICAL = [
 '#4f9cf9', '#f2994a', '#27ae60', '#eb5757', '#bb6bd9', '#f2c94c',
 '#56ccf2', '#6fcf97', '#ff8fab', '#9b9bff', '#00c2a8', '#c98b3a',
 '#7ec8e3', '#d68fd6', '#8ecf6f', '#ff6b6b', '#a0d8b3', '#e8a5c4',
];
const RAMP_STEPS = 32;
const HUE_STEPS = 256;
const HUE_PALETTE = [];
for (let i = 0; i < HUE_STEPS; i++) {
 HUE_PALETTE.push(`hsl(${Math.round((i * 360) / HUE_STEPS)} 58% 62%)`);
}
const WIDTH_BUCKETS = 48;
const EDGE_EXTENSION_WORLD = 5;
const SPLINE_TENSION = 0.155;
const EDGE_WIDTH_WORLD = 1.5;
const MAX_NODE_BODY_PX = 44;
const TEXT_ZOOM_FACTOR = 0.7;
const LABEL_BASE_PX = 11;
const LABEL_MIN_PX = 8;
const LABEL_MAX_PX = 26;
const RAINBOW_PARTS_PER_QUERY = 100;
const LINK_SAMPLES = 16;
function hexToRgb(h) {
 const s = h.replace('#', '');
 const v = s.length === 3
  ? [s[0] + s[0], s[1] + s[1], s[2] + s[2]]
  : [s.slice(0, 2), s.slice(2, 4), s.slice(4, 6)];
 return [parseInt(v[0], 16) || 0, parseInt(v[1], 16) || 0, parseInt(v[2], 16) || 0];
}
)PLASTR",
R"PLASTR(function rgbStr(c) { return 'rgb(' + (c[0] | 0) + ',' + (c[1] | 0) + ',' + (c[2] | 0) + ')'; }
function hsvColour(h, s, v) {
 const i = Math.floor(((h % 1) + 1) % 1 * 6);
 const f = ((h % 1) + 1) % 1 * 6 - i;
 const p = v * (1 - s), q = v * (1 - f * s), t = v * (1 - (1 - f) * s);
 const rgb = [[v, t, p], [q, v, p], [p, v, t], [p, q, v], [t, p, v], [v, p, q]][i % 6];
 return rgbStr([rgb[0] * 255, rgb[1] * 255, rgb[2] * 255]);
}
function identityFraction(identity) {
 const id = Number(identity);
 return Number.isFinite(id) ? Math.max(0, Math.min(1, (id - 0.7) / 0.3)) : 1;
}
function sampleRamp(stops, t) {
 const n = stops.length;
 if (n === 0) return '#888888';
 if (n === 1) return stops[0];
 const x = Math.max(0, Math.min(1, Number.isFinite(t) ? t : 0)) * (n - 1);
 const i = Math.min(n - 2, Math.floor(x));
 const f = x - i;
 const a = hexToRgb(stops[i]);
 const b = hexToRgb(stops[i + 1]);
 return rgbStr([a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f]);
}
function buildRamp(stops, steps = RAMP_STEPS) {
 const out = new Array(steps);
 for (let i = 0; i < steps; i++) out[i] = sampleRamp(stops, steps === 1 ? 0 : i / (steps - 1));
 return out;
}
function hashKey(key) {
 const s = String(key);
 let h = 2166136261;
 for (let i = 0; i < s.length; i++) {
  h ^= s.charCodeAt(i);
  h = Math.imul(h, 16777619);
 }
 return Math.abs(h);
}
function hashColour(key, sat = 62, light = 58) {
 return `hsl(${hashKey(key) % 360} ${sat}% ${light}%)`;
}
function fractionalIndex(sorted, index) {
 const n = sorted.length;
 if (!n) return 0;
 if (n === 1) return sorted[0];
 const whole = Math.floor(index);
 if (whole < 0) return sorted[0];
 if (whole >= n - 1) return sorted[n - 1];
 const f = index - whole;
 return sorted[whole] * (1 - f) + sorted[whole + 1] * f;
}
function depthQuartiles(graph) {
 const ds = [];
 for (const s of graph.segments) {
  if (s.depth !== null && Number.isFinite(s.depth)) ds.push(s.depth);
 }
 if (!ds.length) return null;
 ds.sort((a, b) => a - b);
 return [
  fractionalIndex(ds, (ds.length - 1) / 4),
  fractionalIndex(ds, ((ds.length - 1) * 3) / 4),
 ];
}
function readTheme() {
 const fallback = {
  canvasBg: '#0b0e13', grid: '#161c25', node: '#7f8ea3', link: '#5c6b82',
  sel: '#ffd166', text: '#dbe3ee', dim: '#8b97a8', faint: '#5f6b7c', accent: '#4f9cf9',
  outline: 'rgba(28,36,48,0.85)',
 };
 try {
  const cs = getComputedStyle(document.documentElement);
  const g = (n, fb) => ((cs.getPropertyValue(n) || '').trim() || fb);
  return {
   canvasBg: g('--canvas-bg', fallback.canvasBg),
   grid: g('--canvas-grid', fallback.grid),
   node: g('--node-default', fallback.node),
   link: g('--link-strong', fallback.link),
   sel: g('--sel', fallback.sel),
   text: g('--text', fallback.text),
   dim: g('--text-dim', fallback.dim),
   faint: g('--text-faint', fallback.faint),
   accent: g('--accent', fallback.accent),
   outline: g('--node-outline', fallback.outline),
  };
 } catch {
  return fallback;
 }
}
class ColourMapper {
 constructor() {
  this.mode = 'uniform';
  this.palette = ['#7f8ea3'];
  this.segPal = new Int32Array(0);
  this.legend = { type: 'none' };
  this.depthRange = null;
  this.refIndex = new Map();
  this.searchRamp = [];
 }
 refColour(ref) {
  const i = this.refIndex.get(String(ref));
  return this.palette[i === undefined ? 0 : i] || this.palette[0];
 }
 identityColour(identity) {
  const ramp = this.searchRamp;
  if (!ramp.length) return this.palette[this.palette.length - 1];
  return ramp[Math.round(identityFraction(identity) * (ramp.length - 1))];
 }
 setMode(mode) { this.mode = mode || 'uniform'; }
 update(graph, theme) {
  const n = graph.segments.length;
  this.segPal = new Int32Array(n);
  const grey = theme.faint;
  switch (this.mode) {
   case 'depth': {
    let [lo, hi] = this.depthRange || depthQuartiles(graph)
     || [graph.stats.depth.min, graph.stats.depth.max];
    if (!(hi > lo)) { lo = graph.stats.depth.min; hi = graph.stats.depth.max; }
    return this._continuous(graph, theme, {
     ramp: VIRIDIS,
     label: 'depth (x)',
     log: true,
     value: (s) => (s.depth === null ? null : s.depth),
     lo,
     hi,
     available: graph.stats.depth.has,
     missingMsg: 'no depth in this graph',
     format: (v) => (v >= 100 ? v.toFixed(0) : v.toFixed(1)) + '\u00d7',
     note: this.depthRange ? '' : 'auto range: 1st to 3rd quartile; outside it colours clamp',
    });
   }
   case 'gc': return this._continuous(graph, theme, {
    ramp: COOLWARM,
    label: 'GC fraction',
    log: false,
    value: (s) => (s.gc === null ? null : s.gc),
    lo: graph.stats.gc.min,
    hi: graph.stats.gc.max,
    available: graph.stats.gc.has,
    missingMsg: 'no GC content in this graph',
    format: (v) => (v * 100).toFixed(1) + '%',
   });
   case 'length': return this._continuous(graph, theme, {
    ramp: MAGMA,
    label: 'segment length',
    log: true,
    value: (s) => s.length,
    lo: graph.stats.length.min,
    hi: graph.stats.length.max,
    available: n > 0,
    missingMsg: 'no segments',
    format: (v) => fmtBp(v),
   });
   case 'component': {
    const comps = graph.components;
    this.palette = comps.map((_, i) => CATEGORICAL[i % CATEGORICAL.length]);
    if (!this.palette.length) this.palette = [theme.node];
    for (const s of graph.segments) this.segPal[s.idx] = (s.compIndex || 0) % this.palette.length;
    this.legend = {
     type: 'cat',
     label: 'connected component',
     items: comps.slice(0, 14).map((c, i) => ({
      colour: this.palette[i % this.palette.length],
      label: `#${i + 1} \u00b7 ${c.segs.length} seg \u00b7 ${fmtBp(c.length)}`,
     })),
     more: Math.max(0, comps.length - 14),
    };
    return this;
   }
   case 'diff': {
    const ORDER = ['shared', 'partial', 'missing'];
    const COLOURS = ['#3d8f5b', '#d99a2b', '#c4553d'];
    this.palette = [grey].concat(COLOURS);
    const counts = [0, 0, 0];
    let compared = 0;
    for (const s of graph.segments) {
     const at = ORDER.indexOf(s.diff);
     this.segPal[s.idx] = at < 0 ? 0 : at + 1;
     if (at >= 0) { counts[at]++; compared++; }
    }
    this.legend = compared ? {
     type: 'cat',
     label: 'compared with another assembly',
     items: ORDER.map((name, i) => ({
      colour: COLOURS[i],
      label: `${name} \u00b7 ${counts[i]} contig${counts[i] === 1 ? '' : 's'}`,
     })).filter((it, i) => counts[i] > 0).concat(
      compared < graph.segments.length
       ? [{ colour: grey, label: `${graph.segments.length - compared} not compared` }]
       : []),
    } : { type: 'note', label: 'load a comparison to use this', text: 'plastr view A.gfa --diff B.gfa' };
    return this;
   }
   case 'path': {
    const paths = graph.paths || [];
    this.palette = [grey].concat(paths.map((_, i) => CATEGORICAL[i % CATEGORICAL.length]));
    for (const s of graph.segments) {
     const inPaths = graph.pathsForSegment(s.idx);
     this.segPal[s.idx] = inPaths.length ? (inPaths[0].idx % (this.palette.length - 1)) + 1 : 0;
    }
    const placed = graph.segments.filter((s) => this.segPal[s.idx] > 0).length;
    this.legend = {
     type: 'cat',
     label: paths.length ? 'scaffold (GFA path)' : 'no paths in this graph',
     items: paths.slice(0, 14).map((pth, i) => ({
      colour: this.palette[(i % (this.palette.length - 1)) + 1],
      label: `${pth.name} \u00b7 ${pth.segs.length} contig${pth.segs.length === 1 ? '' : 's'}`,
     })).concat(placed < graph.segments.length
      ? [{ colour: grey, label: `${graph.segments.length - placed} not in any path` }]
      : []),
     more: Math.max(0, paths.length - 14),
    };
    return this;
   }
   case 'random': {
    this.palette = HUE_PALETTE;
    for (const s of graph.segments) this.segPal[s.idx] = hashKey('seg:' + s.name) % HUE_STEPS;
    this.legend = {
     type: 'none',
     label: 'random per segment',
     note: 'each contig gets its own colour, stable across reloads',
    };
    return this;
   }
   case 'randomComponent': {
    const comps = graph.components;
    this.palette = comps.map((c) => hashColour('comp:' + c.id));
    if (!this.palette.length) this.palette = [theme.node];
    for (const s of graph.segments) this.segPal[s.idx] = (s.compIndex || 0) % this.palette.length;
    this.legend = {
     type: 'cat',
     label: 'random per component',
     items: comps.slice(0, 10).map((c, i) => ({
      colour: this.palette[i % this.palette.length],
      label: `#${i + 1} \u00b7 ${c.segs.length} seg`,
     })),
     more: Math.max(0, comps.length - 10),
    };
    return this;
   }
   case 'reference': {
    const refs = graph.references;
    this.palette = [grey].concat(refs.map((r, i) => CATEGORICAL[i % CATEGORICAL.length]));
    const idx = new Map();
    refs.forEach((r, i) => idx.set(r, i + 1));
    this.refIndex = idx;
    let unaligned = 0;
    for (const s of graph.segments) {
     const hit = s.bestHit;
     const p = hit && hit.ref !== undefined ? idx.get(String(hit.ref)) : undefined;
     this.segPal[s.idx] = p === undefined ? 0 : p;
     if (p === undefined) unaligned++;
    }
    this.legend = {
     type: 'cat',
     label: refs.length ? 'reference sequence' : 'reference (none loaded)',
     items: [{ colour: grey, label: `unaligned (${unaligned})` }].concat(
      refs.slice(0, 13).map((r, i) => ({ colour: this.palette[i + 1], label: r })),
     ),
     more: Math.max(0, refs.length - 13),
     note: refs.length ? '' : 'Insert a reference to colour by chromosome.',
    };
    return this;
   }
   case 'search': {
    const ramp = buildRamp(HEAT, 8);
    this.palette = [grey].concat(ramp);
    this.searchRamp = ramp;
    const hits = graph.searchHits;
    let nHit = 0;
    for (const s of graph.segments) {
     const h = hits.get(s.name);
     if (!h) { this.segPal[s.idx] = 0; continue; }
     nHit++;
     this.segPal[s.idx] = 1 + Math.round(identityFraction(h.identity) * (ramp.length - 1));
    }
    this.legend = {
     type: 'scale',
     label: `search hits (${nHit})`,
     ramp,
     ticks: ['70%', '85%', '100%'],
     note: nHit ? '' : 'Run a sequence search to highlight hits.',
    };
    return this;
   }
   case 'uniform':
   default:
    this.palette = [theme.node];
    this.segPal.fill(0);
    this.legend = { type: 'none', label: 'uniform' };
    return this;
  }
 }
 _continuous(graph, theme, cfg) {
  const ramp = buildRamp(cfg.ramp);
  this.palette = [theme.faint].concat(ramp);
  if (!cfg.available) {
   this.segPal.fill(0);
   this.legend = { type: 'none', label: cfg.label, note: cfg.missingMsg };
   return this;
  }
  let lo = Number(cfg.lo), hi = Number(cfg.hi);
  if (!Number.isFinite(lo)) lo = 0;
  if (!Number.isFinite(hi) || hi <= lo) hi = lo + 1;
  const tf = cfg.log
   ? (v) => (Math.log(Math.max(v, 1e-6)) - Math.log(Math.max(lo, 1e-6))) /
       (Math.log(Math.max(hi, 1e-6)) - Math.log(Math.max(lo, 1e-6)) || 1)
   : (v) => (v - lo) / (hi - lo);
  for (const s of graph.segments) {
   const v = cfg.value(s);
   if (v === null || !Number.isFinite(v)) { this.segPal[s.idx] = 0; continue; }
   const t = Math.max(0, Math.min(1, tf(v)));
   this.segPal[s.idx] = 1 + Math.round(t * (ramp.length - 1));
  }
  const mid = cfg.log ? Math.sqrt(Math.max(lo, 1e-6) * hi) : (lo + hi) / 2;
  this.legend = {
   type: 'scale',
   label: cfg.label + (cfg.log ? ' (log)' : ''),
   ramp,
   ticks: [cfg.format(lo), cfg.format(mid), cfg.format(hi)],
   note: cfg.note || '',
   missingColour: theme.faint,
  };
  return this;
 }
}
function distPtSeg(px, py, x1, y1, x2, y2) {
 const dx = x2 - x1, dy = y2 - y1;
 const l2 = dx * dx + dy * dy;
 let t = l2 ? ((px - x1) * dx + (py - y1) * dy) / l2 : 0;
 if (t < 0) t = 0; else if (t > 1) t = 1;
 const cx = x1 + t * dx, cy = y1 + t * dy;
 return Math.hypot(px - cx, py - cy);
}
function segHitsRect(x1, y1, x2, y2, rx0, ry0, rx1, ry1) {
 if ((x1 >= rx0 && x1 <= rx1 && y1 >= ry0 && y1 <= ry1) ||
   (x2 >= rx0 && x2 <= rx1 && y2 >= ry0 && y2 <= ry1)) return true;
 const dx = x2 - x1, dy = y2 - y1;
 const p = [-dx, dx, -dy, dy];
)PLASTR",
R"PLASTR( const q = [x1 - rx0, rx1 - x1, y1 - ry0, ry1 - y1];
 let t0 = 0, t1 = 1;
 for (let i = 0; i < 4; i++) {
  if (p[i] === 0) { if (q[i] < 0) return false; continue; }
  const r = q[i] / p[i];
  if (p[i] < 0) { if (r > t1) return false; if (r > t0) t0 = r; }
  else { if (r < t0) return false; if (r < t1) t1 = r; }
 }
 return true;
}
class SvgPen {
 constructor(num) { this.d = []; this.num = num; }
 moveTo(x, y) { this.d.push('M' + this.num(x) + ' ' + this.num(y)); }
 lineTo(x, y) { this.d.push('L' + this.num(x) + ' ' + this.num(y)); }
 closePath() { this.d.push('Z'); }
 toString() { return this.d.join(''); }
}
class Renderer {
 constructor(canvas, graph) {
  this.canvas = canvas;
  this.graph = graph;
  this.ctx = canvas.getContext('2d', { alpha: false });
  this.theme = readTheme();
  this.colour = new ColourMapper();
  this.view = { cx: 0, cy: 0, scale: 1 };
  this.opts = {
   showLinks: true,
   showArrows: false,
   showLabels: false,
   labelName: false,
   labelLength: false,
   labelDepth: false,
   labelCustom: false,
   labelHalo: true,
   labelTextSize: LABEL_BASE_PX,
   showGrid: false,
   showHitSpans: true,
   rainbowHits: false,
   showScaleBar: true,
   depthWidth: true,
   widthScale: 1,
   baseWidth: 5,
   depthPower: 0.5,
   depthEffectOnWidth: 0.5,
  };
  this.selected = new Set();   // segment indices
  this.selectedLinks = new Set();
  this.hoverIdx = -1;
  this.hoverLink = -1;
  this._hoverPt = null;        // last cursor position, for the link readout
  this.boxRect = null;         // screen-space rectangle while box selecting
  this.pathRuns = new Map();
  this.pathLinks = new Set();
  this.pathName = '';
  this.searchHitsBySeg = new Map();
  this._queryExtent = new Map();
  this._cumBuf = new Float64Array(64);
  this.segWidth = new Float32Array(0);
  this.segBucket = new Int32Array(0);
  this.bucketWidth = new Float32Array(WIDTH_BUCKETS);
  this._arrowBuf = new Float64Array(6);
  this._buckets = [];
  this._usedKeys = [];
  this._visible = [];
  this._visibleLinks = [];
  this._unselected = [];
  this._dpr = 1;
  this.width = 1;
  this.height = 1;
  this.handlers = {};
  this._frame = 0;
  this._needsDraw = false;
  this._spaceDown = false;
  this._drag = null;
  this._pointerId = null;
  this.resize();
 }
 resize() {
  const rect = this.canvas.getBoundingClientRect();
  const w = Math.max(1, Math.round(rect.width));
  const h = Math.max(1, Math.round(rect.height));
  const dpr = Math.min(3, window.devicePixelRatio || 1);
  this.width = w; this.height = h; this._dpr = dpr;
  this.canvas.width = Math.round(w * dpr);
  this.canvas.height = Math.round(h * dpr);
  this.requestDraw();
 }
 refreshTheme() {
  this.theme = readTheme();
  this.updateStyle();
  this.requestDraw();
 }
 worldToScreenX(x) { return (x - this.view.cx) * this.view.scale + this.width / 2; }
 worldToScreenY(y) { return (y - this.view.cy) * this.view.scale + this.height / 2; }
 screenToWorld(sx, sy) {
  return [
   (sx - this.width / 2) / this.view.scale + this.view.cx,
   (sy - this.height / 2) / this.view.scale + this.view.cy,
  ];
 }
 zoomAt(sx, sy, factor) {
  const [wx, wy] = this.screenToWorld(sx, sy);
  const s = Math.max(1e-4, Math.min(80, this.view.scale * factor));
  this.view.scale = s;
  this.view.cx = wx - (sx - this.width / 2) / s;
  this.view.cy = wy - (sy - this.height / 2) / s;
  this._emit('viewchange');
  this.requestDraw();
 }
 panBy(dxScreen, dyScreen) {
  this.view.cx -= dxScreen / this.view.scale;
  this.view.cy -= dyScreen / this.view.scale;
  this._emit('viewchange');
  this.requestDraw();
 }
 _maxUsefulScale() {
  let widest = 0;
  for (let i = 0; i < this.segWidth.length; i++) {
   if (this.segWidth[i] > widest) widest = this.segWidth[i];
  }
  if (!(widest > 0)) return 20;
  return Math.min(20, Math.max(1, MAX_NODE_BODY_PX / widest));
 }
 fitToView(indices, padding = 0.08) {
  const g = this.graph;
  if (g.isEmpty) { this.view = { cx: 0, cy: 0, scale: 1 }; this.requestDraw(); return; }
  const [minX, minY, maxX, maxY] = g.boundsOf(indices && indices.length ? indices : null);
  const w = Math.max(1, maxX - minX);
  const h = Math.max(1, maxY - minY);
  const s = Math.min(this.width / (w * (1 + padding * 2)), this.height / (h * (1 + padding * 2)));
  this.view.scale = Math.max(1e-4, Math.min(this._maxUsefulScale(), s));
  this.view.cx = (minX + maxX) / 2;
  this.view.cy = (minY + maxY) / 2;
  this._emit('viewchange');
  this.requestDraw();
 }
 centreOn(segIdx) {
  const g = this.graph;
  const seg = g.segments[segIdx];
  if (!seg) return;
  const o = segIdx * 4;
  this.view.cx = (g.bbox[o] + g.bbox[o + 2]) / 2;
  this.view.cy = (g.bbox[o + 1] + g.bbox[o + 3]) / 2;
  this._emit('viewchange');
  this.requestDraw();
 }
 updateStyle() {
  const g = this.graph;
  this.colour.update(g, this.theme);
  const n = g.segments.length;
  this.segWidth = new Float32Array(n);
  this.segBucket = new Int32Array(n);
  if (!n) return;
  let mean = 0;
  if (this.opts.depthWidth && g.stats.depth.has) {
   let sum = 0, bases = 0, plain = 0, count = 0;
   for (const s of g.segments) {
    if (s.depth === null || !Number.isFinite(s.depth)) continue;
    const len = s.length > 0 ? s.length : 0;
    sum += s.depth * len;
    bases += len;
    plain += s.depth;
    count++;
   }
   mean = bases > 0 ? sum / bases : (count ? plain / count : 0);
  }
  const base = this.opts.baseWidth * this.opts.widthScale;
  const power = this.opts.depthPower;
  const effect = this.opts.depthEffectOnWidth;
  let minW = Infinity, maxW = -Infinity;
  for (const s of g.segments) {
   let rel = 1;
   if (mean > 0 && s.depth !== null && Number.isFinite(s.depth)) {
    rel = Math.max(0, s.depth / mean);
   }
   let w = Math.max(0, base * ((Math.pow(rel, power) - 1) * effect + 1));
   if (this.opts.widthWithinLength) w = Math.min(w, Math.max(base, s.drawLen));
   this.segWidth[s.idx] = w;
   if (w < minW) minW = w;
   if (w > maxW) maxW = w;
  }
  if (!Number.isFinite(minW)) { minW = base; maxW = base; }
  if (maxW <= minW) maxW = minW + 1e-6;
  for (let b = 0; b < WIDTH_BUCKETS; b++) {
   this.bucketWidth[b] = minW + (maxW - minW) * (b / (WIDTH_BUCKETS - 1));
  }
  const span = maxW - minW;
  for (let i = 0; i < n; i++) {
   const t = span > 0 ? (this.segWidth[i] - minW) / span : 0;
   this.segBucket[i] = Math.max(0, Math.min(WIDTH_BUCKETS - 1, Math.round(t * (WIDTH_BUCKETS - 1))));
  }
 }
 setOption(key, value) {
  this.opts[key] = value;
  if (key === 'depthWidth' || key === 'widthScale' || key === 'baseWidth'
    || key === 'depthPower' || key === 'depthEffectOnWidth') this.updateStyle();
  this.requestDraw();
 }
 setColourMode(mode) {
  this.colour.setMode(mode);
  this.updateStyle();
  this.requestDraw();
  return this.colour.legend;
 }
 setSelection(indices) {
  this.selected = new Set(indices);
  this.requestDraw();
  this._emit('selection');
 }
 selectNames(names, add = false) {
  const g = this.graph;
  const set = add ? new Set(this.selected) : new Set();
  for (const n of names || []) {
   const s = g.segmentByName(n);
   if (s) set.add(s.idx);
  }
  this.selected = set;
  this.requestDraw();
  this._emit('selection');
 }
 selectedNames() {
  const out = [];
  for (const i of this.selected) {
   const s = this.graph.segments[i];
   if (s) out.push(s.name);
  }
  return out;
 }
 clearSelection() {
  if (!this.selected.size && !this.selectedLinks.size) return;
  this.selected = new Set();
  this.selectedLinks = new Set();
  this.requestDraw();
  this._emit('selection');
 }
 setLinkSelection(indices) {
  this.selectedLinks = new Set(indices);
  this.requestDraw();
  this._emit('selection');
 }
 selectedLinkList() {
  const out = [];
  for (const i of this.selectedLinks) {
   const l = this.graph.links[i];
   if (l) out.push(l);
  }
  return out;
 }
 setHighlightPath(path) {
  this.pathRuns = new Map();
  this.pathLinks = new Set();
  this.pathName = '';
  let p = path;
  if (typeof p === 'string') {
   p = (this.graph.pathByName ? this.graph.pathByName(path) : null)
    || (this.graph.paths || []).find((q) => q && String(q.name) === path) || null;
  }
  if (!p) { this.requestDraw(); return this; }
  if (p.segs && p.segs.length !== undefined && typeof p.segs[0] === 'number') {
   this.pathName = String(p.name || '');
   for (const si of p.segs) if (this.graph.segments[si]) this.pathRuns.set(si, [0, 1]);
   for (const li of (p.linkSet || p.links || [])) if (li >= 0) this.pathLinks.add(li);
   this.requestDraw();
   return this;
  }
  const steps = Array.isArray(p) ? p : (p.segments || p.steps || p.nodes || []);
  if (!Array.isArray(p)) this.pathName = String(p.name || '');
  const order = [];
  for (const step of steps) {
   const raw = typeof step === 'string' ? step : (step && (step.name ?? step.segment));
   if (raw === undefined || raw === null) continue;
   const name = String(raw);
   let seg = this.graph.segmentByName(name);
   if (!seg && /[+-]$/.test(name)) seg = this.graph.segmentByName(name.slice(0, -1));
   if (!seg) continue;
   let s = 0, e = 1;
   if (step && typeof step === 'object') {
    const a = Number(step.start ?? step.startFraction);
    const b = Number(step.end ?? step.endFraction);
    if (Number.isFinite(a) && Number.isFinite(b) && b > a) {
     const denom = (a > 1 || b > 1) ? (seg.length || 1) : 1;
     s = Math.max(0, a / denom);
     e = Math.min(1, b / denom);
    }
   }
   this.pathRuns.set(seg.idx, [s, e]);
   order.push(seg.idx);
  }
  if (order.length > 1) {
   const want = new Set();
   for (let i = 0; i + 1 < order.length; i++) {
    want.add(order[i] + ':' + order[i + 1]);
    want.add(order[i + 1] + ':' + order[i]);
   }
   for (const l of this.graph.links) {
    if (want.has(l.a + ':' + l.b)) this.pathLinks.add(l.idx);
   }
  }
  this.requestDraw();
  return this;
 }
 clearHighlightPath() { this.setHighlightPath(null); }
 setSearchHits(hits) {
  this.searchHitsBySeg = new Map();
  this._queryExtent = new Map();
  for (const h of Array.isArray(hits) ? hits : []) {
   if (!h || h.segment === undefined || h.segment === null) continue;
   const key = String(h.segment);
   const arr = this.searchHitsBySeg.get(key);
   if (arr) arr.push(h); else this.searchHitsBySeg.set(key, [h]);
   const q = String(h.query);
   if ((Number(h.q_en) || 0) > (this._queryExtent.get(q) || 0)) {
    this._queryExtent.set(q, Number(h.q_en) || 0);
   }
  }
  this.requestDraw();
  return this;
 }
 selectAllVisible() {
  this.selected = new Set(this._visible.length ? this._visible : this.graph.segments.map((s) => s.idx));
  this.requestDraw();
  this._emit('selection');
 }
 _scene(W, H) {
  const g = this.graph;
  const s = this.view.scale;
  const halfW = W / (2 * s), halfH = H / (2 * s);
  const margin = 40 / s;
  const x0 = this.view.cx - halfW - margin;
  const x1 = this.view.cx + halfW + margin;
  const y0 = this.view.cy - halfH - margin;
  const y1 = this.view.cy + halfH + margin;
  const vis = this._visible;
  vis.length = 0;
  const bb = g.bbox;
  for (let i = 0; i < g.segments.length; i++) {
   const o = i * 4;
   if (bb[o + 2] < x0 || bb[o] > x1 || bb[o + 3] < y0 || bb[o + 1] > y1) continue;
   vis.push(i);
  }
  const visSet = vis.length === g.segments.length ? null : new Set(vis);
  const vlinks = this._visibleLinks;
  vlinks.length = 0;
  if (this.opts.showLinks) {
   for (let i = 0; i < g.links.length; i++) {
    const l = g.links[i];
    if (visSet && !visSet.has(l.a) && !visSet.has(l.b)) continue;
    vlinks.push(i);
   }
  }
  return { vis, vlinks, rect: [x0, y0, x1, y1] };
 }
 _neighbourVertices() {
  const g = this.graph;
  if (this._ghostRev === g.revision && this._ghostStart) {
   return { start: this._ghostStart, end: this._ghostEnd };
  }
  const n = g.segments.length;
  const start = new Int32Array(n).fill(-1);
  const end = new Int32Array(n).fill(-1);
  for (const seg of g.segments) {
   for (const e of g.adj[seg.idx] || []) {
    if (e.seg === seg.idx) continue; // a self-link has no far side
    const other = g.segments[e.seg];
    if (!other) continue;
)PLASTR",
R"PLASTR(    const ghost = e.otherEnd === END_END
     ? other.p0 + Math.max(0, other.k - 2)
     : other.p0 + Math.min(other.k - 1, 1);
    const slot = e.selfEnd === END_START ? start : end;
    if (slot[seg.idx] < 0) slot[seg.idx] = ghost;
   }
  }
  this._ghostRev = g.revision;
  this._ghostStart = start;
  this._ghostEnd = end;
  return { start, end };
 }
 _segPath(ctx, si, smooth, trimPx = 0) {
  const g = this.graph;
  const seg = g.segments[si];
  const p0 = seg.p0, k = seg.k;
  const s = this.view.scale;
  const ox = this.width / 2 - this.view.cx * s;
  const oy = this.height / 2 - this.view.cy * s;
  const px = g.px, py = g.py;
  if (k < 2) {
   const x = px[p0] * s + ox, y = py[p0] * s + oy;
   ctx.moveTo(x, y);
   ctx.lineTo(x + 0.01, y);
   return;
  }
  if (seg.closed && k >= 3) {
   const X = (i) => px[p0 + (i % k)] * s + ox;
   const Y = (i) => py[p0 + (i % k)] * s + oy;
   ctx.moveTo((X(0) + X(1)) / 2, (Y(0) + Y(1)) / 2);
   for (let i = 1; i <= k; i++) {
    ctx.quadraticCurveTo(X(i), Y(i), (X(i) + X(i + 1)) / 2, (Y(i) + Y(i + 1)) / 2);
   }
   ctx.closePath();
   return;
  }
  let ex = px[p0 + k - 1] * s + ox, ey = py[p0 + k - 1] * s + oy;
  if (trimPx > 0) {
   const bx = px[p0 + k - 2] * s + ox, by = py[p0 + k - 2] * s + oy;
   const dx = ex - bx, dy = ey - by;
   const d = Math.hypot(dx, dy);
   if (d > 0) {
    const t = Math.min(trimPx, d) / d;
    ex -= dx * t; ey -= dy * t;
   }
  }
  if (!smooth) {
   ctx.moveTo(px[p0] * s + ox, py[p0] * s + oy);
   for (let i = 1; i < k - 1; i++) ctx.lineTo(px[p0 + i] * s + ox, py[p0 + i] * s + oy);
   ctx.lineTo(ex, ey);
   return;
  }
  const ghosts = this._neighbourVertices();
  const gs = ghosts.start[si];
  const ge = ghosts.end[si];
  const X = (i) => px[p0 + i] * s + ox;
  const Y = (i) => py[p0 + i] * s + oy;
  let bx, by;
  if (gs >= 0) { bx = px[gs] * s + ox; by = py[gs] * s + oy; }
  else { bx = 2 * X(0) - X(1); by = 2 * Y(0) - Y(1); }   // mirror: straight out
  let axx, ayy;
  if (ge >= 0 && trimPx <= 0) { axx = px[ge] * s + ox; ayy = py[ge] * s + oy; }
  else { axx = 2 * ex - X(k - 2); ayy = 2 * ey - Y(k - 2); }
  const pt = (i) => {
   if (i < 0) return [bx, by];
   if (i > k - 1) return [axx, ayy];
   if (i === k - 1) return [ex, ey];
   return [X(i), Y(i)];
  };
  ctx.moveTo(X(0), Y(0));
  for (let i = 0; i < k - 1; i++) {
   const [x0, y0] = pt(i - 1);
   const [x1, y1] = pt(i);
   const [x2, y2] = pt(i + 1);
   const [x3, y3] = pt(i + 2);
   ctx.bezierCurveTo(
    x1 + (x2 - x0) * SPLINE_TENSION, y1 + (y2 - y0) * SPLINE_TENSION,
    x2 - (x3 - x1) * SPLINE_TENSION, y2 - (y3 - y1) * SPLINE_TENSION,
    x2, y2,
   );
  }
 }
 _linkPath(ctx, l, scale) {
  const q = this._linkGeom(l, scale);
  if (q.skip) return;
  ctx.moveTo(q.ax, q.ay);
  if (q.straight) ctx.lineTo(q.bx, q.by);
  else ctx.bezierCurveTo(q.c1x, q.c1y, q.c2x, q.c2y, q.bx, q.by);
 }
 _linkWidth(scale) {
  const w = Number(this.opts.edgeWidth) > 0 ? Number(this.opts.edgeWidth) : EDGE_WIDTH_WORLD;
  return Math.max(0.8, Math.min(14, w * scale));
 }
 _linkGeom(l, scale) {
  const g = this.graph;
  const ax = this.worldToScreenX(g.px[l.pa]);
  const ay = this.worldToScreenY(g.py[l.pa]);
  const bx = this.worldToScreenX(g.px[l.pb]);
  const by = this.worldToScreenY(g.py[l.pb]);
  if (l.paIn === undefined || l.pbIn === undefined) {
   return { ax, ay, bx, by, straight: true };
  }
  const aix = this.worldToScreenX(g.px[l.paIn]);
  const aiy = this.worldToScreenY(g.py[l.paIn]);
  const bix = this.worldToScreenX(g.px[l.pbIn]);
  const biy = this.worldToScreenY(g.py[l.pbIn]);
  let adx = ax - aix, ady = ay - aiy;
  const adl = Math.hypot(adx, ady) || 1;
  adx /= adl; ady /= adl;
  let bdx = bx - bix, bdy = by - biy;
  const bdl = Math.hypot(bdx, bdy) || 1;
  bdx /= bdl; bdy /= bdl;
  const ext = EDGE_EXTENSION_WORLD * scale;
  if (l.selfLoop && g.segments[l.a] && g.segments[l.a].closed) {
   return { ax, ay, bx, by, straight: true, skip: true };
  }
  if (l.selfLoop) {
   const nx = -ady, ny = adx;
   const r = Math.max(ext * 3, 10);
   return {
    ax, ay, bx, by, straight: false,
    c1x: ax + adx * r + nx * r, c1y: ay + ady * r + ny * r,
    c2x: bx + bdx * r + nx * r, c2y: by + bdy * r + ny * r,
   };
  }
  const dist = Math.hypot(bx - ax, by - ay);
  const e = Math.min(ext, dist / 2);
  return {
   ax, ay, bx, by, straight: false,
   c1x: ax + adx * e, c1y: ay + ady * e,
   c2x: bx + bdx * e, c2y: by + bdy * e,
  };
 }
 _widthPx(si) {
  return Math.max(1, Math.min(90, this.bucketWidth[this.segBucket[si]] * this.view.scale));
 }
 _arrowPoints(si, bodyPx, out) {
  const g = this.graph;
  const seg = g.segments[si];
  if (seg.k < 2) return false;
  const pEnd = seg.p0 + seg.k - 1;
  const x2 = this.worldToScreenX(g.px[pEnd]);
  const y2 = this.worldToScreenY(g.py[pEnd]);
  let dx = x2 - this.worldToScreenX(g.px[pEnd - 1]);
  let dy = y2 - this.worldToScreenY(g.py[pEnd - 1]);
  const d = Math.hypot(dx, dy);
  if (!d) return false;
  dx /= d; dy /= d;
  const half = bodyPx / 2;
  const back = Math.min(half, d);
  const bx = x2 - dx * back, by = y2 - dy * back;
  out[0] = x2; out[1] = y2;
  out[2] = bx - dy * half; out[3] = by + dx * half;
  out[4] = bx + dy * half; out[5] = by - dx * half;
  return true;
 }
 _arrowPath(ctx, si, bodyPx) {
  const a = this._arrowBuf;
  if (!this._arrowPoints(si, bodyPx, a)) return;
  ctx.moveTo(a[0], a[1]);
  ctx.lineTo(a[2], a[3]);
  ctx.lineTo(a[4], a[5]);
  ctx.closePath();
 }
 _segPoints(si) {
  const g = this.graph;
  const seg = g.segments[si];
  const pts = [];
  for (let i = 0; i < seg.k; i++) {
   pts.push([this.worldToScreenX(g.px[seg.p0 + i]), this.worldToScreenY(g.py[seg.p0 + i])]);
  }
  return pts;
 }
 _arc(si) {
  const g = this.graph;
  const seg = g.segments[si];
  if (this._cumBuf.length < seg.k) this._cumBuf = new Float64Array(seg.k * 2);
  const cum = this._cumBuf;
  cum[0] = 0;
  for (let i = 1; i < seg.k; i++) {
   const a = seg.p0 + i;
   cum[i] = cum[i - 1] + Math.hypot(g.px[a] - g.px[a - 1], g.py[a] - g.py[a - 1]);
  }
  return cum[seg.k - 1];
 }
 _pointAtFraction(si, f) {
  const g = this.graph;
  const seg = g.segments[si];
  if (seg.k < 2) {
   return [this.worldToScreenX(g.px[seg.p0]), this.worldToScreenY(g.py[seg.p0])];
  }
  const total = this._arc(si);
  const cum = this._cumBuf;
  const target = Math.max(0, Math.min(1, f)) * total;
  let i = 1;
  while (i < seg.k - 1 && cum[i] < target) i++;
  const d = cum[i] - cum[i - 1];
  const t = d > 0 ? Math.max(0, Math.min(1, (target - cum[i - 1]) / d)) : 0;
  const a = seg.p0 + i - 1;
  return [
   this.worldToScreenX(g.px[a] + (g.px[a + 1] - g.px[a]) * t),
   this.worldToScreenY(g.py[a] + (g.py[a + 1] - g.py[a]) * t),
  ];
 }
 _partialPath(ctx, si, f0, f1) {
  if (f1 < f0) { const t = f0; f0 = f1; f1 = t; }
  const g = this.graph;
  const seg = g.segments[si];
  if (!seg || seg.k < 2 || !(f1 > f0)) return false;
  const total = this._arc(si);
  const cum = this._cumBuf;
  const a = Math.max(0, f0) * total;
  const b = Math.min(1, f1) * total;
  let started = false;
  for (let i = 1; i < seg.k; i++) {
   if (cum[i] < a) continue;
   const p = seg.p0 + i - 1;
   const dx = g.px[p + 1] - g.px[p], dy = g.py[p + 1] - g.py[p];
   const d = cum[i] - cum[i - 1];
   if (!started) {
    started = true;
    const t = d > 0 ? (a - cum[i - 1]) / d : 0;
    ctx.moveTo(this.worldToScreenX(g.px[p] + dx * t), this.worldToScreenY(g.py[p] + dy * t));
   }
   if (cum[i] >= b) {
    const t = d > 0 ? Math.max(0, (b - cum[i - 1]) / d) : 1;
    ctx.lineTo(this.worldToScreenX(g.px[p] + dx * t), this.worldToScreenY(g.py[p] + dy * t));
    return true;
   }
   ctx.lineTo(this.worldToScreenX(g.px[p + 1]), this.worldToScreenY(g.py[p + 1]));
  }
  return started;
 }
 _segColour(si) {
  const pal = this.colour.palette;
  return pal[this.colour.segPal[si] % pal.length] || this.theme.node;
 }
 _hitSpans(seg, lenPx) {
  if (!this.opts.showHitSpans) return null;
  const rainbow = !!this.opts.rainbowHits;
  const out = [];
  if (this.colour.mode === 'reference') {
   const hits = seg.refHits;
   if (!hits || !hits.length) return null;
   for (const h of hits) {
    const qlen = Number(h.q_len) > 0 ? Number(h.q_len) : seg.length;
    const s = Number(h.q_st) / qlen, e = Number(h.q_en) / qlen;
    if (!(qlen > 0) || !Number.isFinite(s) || !Number.isFinite(e) || e <= s) continue;
    const rlen = Number(h.r_len);
    const q0 = Number(h.r_st) / rlen, q1 = Number(h.r_en) / rlen;
    if (rainbow && rlen > 0 && Number.isFinite(q0) && Number.isFinite(q1)) {
     const back = Number(h.strand) === -1;
     this._rainbowParts(out, s, e, back ? q1 : q0, back ? q0 : q1, lenPx);
    } else {
     out.push({ colour: this.colour.refColour(h.ref), s, e });
    }
   }
   return out.length ? out : null;
  }
  if (this.colour.mode === 'search') {
   let hits = this.searchHitsBySeg.get(seg.name);
   if (!hits) {
    const best = this.graph.searchHits.get(seg.name);
    if (!best) return null;
    hits = [best];
   }
   const len = seg.length;
   if (!(len > 0)) return null;
   for (const h of hits) {
    const s = Number(h.s_st) / len, e = Number(h.s_en) / len;
    if (!Number.isFinite(s) || !Number.isFinite(e) || e <= s) continue;
    const qlen = this._queryExtent.get(String(h.query)) || 0;
    const q0 = Number(h.q_st) / qlen, q1 = Number(h.q_en) / qlen;
    if (rainbow && qlen > 0 && Number.isFinite(q0) && Number.isFinite(q1)) {
     const back = Number(h.strand) === -1;
     this._rainbowParts(out, s, e, back ? q1 : q0, back ? q0 : q1, lenPx);
    } else {
     out.push({ colour: this.colour.identityColour(h.identity), s, e });
    }
   }
   return out.length ? out : null;
  }
  return null;
 }
 _rainbowParts(out, s, e, qFrom, qTo, lenPx) {
  let parts = Math.ceil(RAINBOW_PARTS_PER_QUERY * Math.abs(qTo - qFrom));
  const room = Math.floor((e - s) * lenPx * 2);
  if (parts > room) parts = room;
  if (parts < 1) parts = 1;
  const ns = (e - s) / parts;
  const qs = (qTo - qFrom) / parts;
  for (let i = 0; i < parts; i++) {
   const q = Math.max(0, Math.min(1, qFrom + qs * i));
   out.push({ colour: hsvColour(q * 0.9, 1, 1), s: s + ns * i, e: s + ns * (i + 1) });
  }
 }
 _strokeSegment(ctx, si, colour, widthPx, arrows) {
  const tip = arrows && widthPx >= 2.5 ? widthPx / 2 : 0;
  ctx.strokeStyle = colour;
  ctx.lineWidth = widthPx;
  ctx.beginPath();
  this._segPath(ctx, si, this.graph.segments[si].drawLen * this.view.scale > 30, tip);
  ctx.stroke();
  if (!tip) return;
  ctx.fillStyle = colour;
  ctx.beginPath();
  this._arrowPath(ctx, si, widthPx);
  ctx.fill();
 }
 _labelLines(seg) {
  const o = this.opts;
  const lines = [];
  const custom = seg.label ?? seg.customLabel;
  if (o.labelCustom && custom) lines.push(String(custom));
  if (o.labelName || !(o.labelLength || o.labelDepth || (o.labelCustom && custom))) {
   lines.push(seg.name);
  }
  if (o.labelLength) lines.push(fmtBp(seg.length));
  if (o.labelDepth && seg.depth !== null) lines.push(fmtNum(seg.depth, 1) + '\u00d7');
  return lines;
 }
 _labelPx() {
  const z = Math.max(0.05, this.view.scale);
  const base = Number(this.opts.labelTextSize) > 0 ? Number(this.opts.labelTextSize) : LABEL_BASE_PX;
  const px = (base * z) / (1 + (z - 1) * TEXT_ZOOM_FACTOR);
  return Math.max(LABEL_MIN_PX, Math.min(LABEL_MAX_PX, px));
 }
 _labelFont(px) {
  return `${px.toFixed(1)}px system-ui, -apple-system, "Segoe UI", Roboto, sans-serif`;
 }
 _scaleBarMetrics(W) {
  const g = this.graph;
  const perBase = (g.perBase === null || g.perBase === undefined
   ? perBaseScaleFor(g.geom) : g.perBase) * (g.geom.lengthScale || 1);
  const pxPerBase = perBase * this.view.scale;
  if (!Number.isFinite(pxPerBase) || pxPerBase <= 0) return null;
  const target = 150 / pxPerBase;
  const mag = Math.pow(10, Math.floor(Math.log10(target)));
  let bp = mag;
  for (const m of [2, 5, 10]) if (mag * m <= target) bp = mag * m;
  const len = bp * pxPerBase;
  if (!(len >= 24) || len > W * 0.6) return null;
  return { bp, len };
 }
 _paintScaleBar(ctx, W, H) {
)PLASTR",
R"PLASTR(  const m = this._scaleBarMetrics(W);
  if (!m) return;
  const th = this.theme;
  const x = 16, y = H - 20;
  ctx.strokeStyle = th.dim;
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(x + 0.5, y - 4); ctx.lineTo(x + 0.5, y + 4);
  ctx.moveTo(x + 0.5, y); ctx.lineTo(x + m.len + 0.5, y);
  ctx.moveTo(x + m.len + 0.5, y - 4); ctx.lineTo(x + m.len + 0.5, y + 4);
  ctx.stroke();
  ctx.fillStyle = th.dim;
  ctx.font = '11px system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';
  ctx.textAlign = 'center';
  ctx.textBaseline = 'alphabetic';
  ctx.fillText(fmtBp(m.bp), x + m.len / 2, y - 7);
 }
 _paintLinkAccents(ctx, scene, scale, interactive) {
  const g = this.graph;
  const th = this.theme;
  const base = this._linkWidth(scale);
  const groups = [
   [this.pathLinks, th.accent, base * 3 + 1, 0.85],
   [this.selectedLinks, th.sel, base * 2.4 + 1, 0.95],
  ];
  for (const [set, colour, w, alpha] of groups) {
   if (!set.size) continue;
   ctx.strokeStyle = colour;
   ctx.lineWidth = w;
   ctx.globalAlpha = alpha;
   ctx.beginPath();
   for (const li of scene.vlinks) if (set.has(li)) this._linkPath(ctx, g.links[li], scale);
   ctx.stroke();
  }
  if (interactive && this.hoverLink >= 0 && this.hoverLink < g.links.length) {
   ctx.strokeStyle = th.accent;
   ctx.lineWidth = base * 2.6 + 1.5;
   ctx.globalAlpha = 1;
   ctx.beginPath();
   this._linkPath(ctx, g.links[this.hoverLink], scale);
   ctx.stroke();
  }
  ctx.globalAlpha = 1;
 }
 linkDescription(l) {
  if (!l) return '';
  return `${l.from}${l.fromOrient} \u2192 ${l.to}${l.toOrient}`
   + (l.overlap ? ` \u00b7 ${fmtBp(l.overlap)} overlap` : ' \u00b7 blunt join')
   + (l.selfLoop ? ' \u00b7 self loop' : '');
 }
 _paintLinkReadout(ctx, W, H) {
  if (this.handlers && typeof this.handlers.linkhover === 'function') return;
  const l = this.graph.links[this.hoverLink];
  const pt = this._hoverPt;
  if (!l || !pt) return;
  const th = this.theme;
  const text = this.linkDescription(l);
  ctx.font = '11px system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';
  ctx.textAlign = 'left';
  ctx.textBaseline = 'middle';
  const w = ctx.measureText(text).width + 16;
  const h = 22;
  const x = Math.max(4, Math.min(pt[0] + 14, W - w - 4));
  const y = Math.max(4, Math.min(pt[1] + 14, H - h - 4));
  ctx.fillStyle = th.canvasBg;
  ctx.globalAlpha = 0.92;
  ctx.fillRect(x, y, w, h);
  ctx.globalAlpha = 1;
  ctx.strokeStyle = th.outline || th.faint;
  ctx.lineWidth = 1;
  ctx.strokeRect(x + 0.5, y + 0.5, w - 1, h - 1);
  ctx.fillStyle = th.text;
  ctx.fillText(text, x + 8, y + h / 2);
 }
 requestDraw() {
  if (this._needsDraw) return;
  this._needsDraw = true;
  this._frame = requestAnimationFrame(() => {
   this._needsDraw = false;
   this.draw();
  });
 }
 draw() {
  this.paint(this.ctx, this.width, this.height, this._dpr, { interactive: true });
 }
 paint(ctx, W, H, ratio, o = {}) {
  const g = this.graph;
  const th = this.theme;
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  ctx.fillStyle = th.canvasBg;
  ctx.fillRect(0, 0, W, H);
  if (g.isEmpty) return;
  const scene = this._scene(W, H);
  const scale = this.view.scale;
  const arrows = this.opts.showArrows && scale > 0.08;
  if (this.opts.showGrid) this._paintGrid(ctx, W, H);
  if (this.opts.showLinks && scene.vlinks.length) {
   ctx.strokeStyle = th.link;
   ctx.lineCap = 'round';
   ctx.lineJoin = 'round';
   ctx.lineWidth = this._linkWidth(scale);
   ctx.beginPath();
   for (const li of scene.vlinks) {
    if (this.pathLinks.has(li) || this.selectedLinks.has(li)) continue;
    this._linkPath(ctx, g.links[li], scale);
   }
   ctx.stroke();
   this._paintLinkAccents(ctx, scene, scale, o.interactive !== false);
  }
  this._paintPathRuns(ctx, scene, arrows, true);
  const unsel = this._unselected;
  unsel.length = 0;
  for (const si of scene.vis) if (!this.selected.has(si)) unsel.push(si);
  const pal = this.colour.palette;
  const nPal = pal.length;
  const keys = this._usedKeys;
  keys.length = 0;
  const buckets = this._buckets;
  const needed = nPal * WIDTH_BUCKETS;
  while (buckets.length < needed) buckets.push([]);
  for (const si of unsel) {
   const key = (this.colour.segPal[si] % nPal) * WIDTH_BUCKETS + this.segBucket[si];
   const arr = buckets[key];
   if (arr.length === 0) keys.push(key);
   arr.push(si);
  }
  ctx.lineCap = 'butt';
  ctx.lineJoin = 'round';
  const outline = o.outline !== false && this.opts.outlineNodes !== false;
  for (const pass of outline ? [0, 1] : [1]) {
   for (const key of keys) {
    const arr = buckets[key];
    const colIdx = Math.floor(key / WIDTH_BUCKETS);
    const wIdx = key % WIDTH_BUCKETS;
    const body = Math.max(1, Math.min(90, this.bucketWidth[wIdx] * scale));
    const rim = Math.min(2.6, Math.max(1, body * 0.28));
    const tip = arrows && body >= 2.5 ? body / 2 : 0;
    if (pass === 0) {
     if (body < 2.2) continue;
     ctx.strokeStyle = th.outline || 'rgba(20,26,34,0.85)';
     ctx.lineWidth = body + rim;
    } else {
     ctx.strokeStyle = pal[colIdx] || th.node;
     ctx.lineWidth = body;
    }
    ctx.beginPath();
    for (const si of arr) {
     this._segPath(ctx, si, g.segments[si].drawLen * scale > 30, tip);
    }
    ctx.stroke();
    if (!tip) continue;
    ctx.beginPath();
    for (const si of arr) this._arrowPath(ctx, si, body);
    if (pass === 0) {
     ctx.lineWidth = rim;
     ctx.stroke();
    } else {
     ctx.fillStyle = ctx.strokeStyle;
     ctx.fill();
    }
   }
  }
  for (const key of keys) buckets[key].length = 0;
  this._paintHitSpans(ctx, unsel, scale, arrows);
  if (this.selected.size) {
   ctx.lineCap = 'butt';
   ctx.lineJoin = 'round';
   const sel = [];
   for (const si of scene.vis) if (this.selected.has(si)) sel.push(si);
   ctx.globalAlpha = 0.55;
   for (const si of sel) {
    ctx.strokeStyle = th.sel;
    ctx.lineWidth = this._widthPx(si) + 6;
    ctx.beginPath();
    this._segPath(ctx, si, g.segments[si].drawLen * scale > 30);
    ctx.stroke();
   }
   ctx.globalAlpha = 1;
   for (const si of sel) this._strokeSegment(ctx, si, this._segColour(si), this._widthPx(si), arrows);
   this._paintHitSpans(ctx, sel, scale, arrows);
  }
  this._paintPathRuns(ctx, scene, arrows, false);
  if (o.interactive && this.hoverIdx >= 0 && this.hoverIdx < g.segments.length) {
   const hw = this._widthPx(this.hoverIdx);
   this._strokeSegment(ctx, this.hoverIdx, this._segColour(this.hoverIdx), hw, arrows);
   this._paintHitSpans(ctx, [this.hoverIdx], scale, arrows);
   ctx.globalAlpha = 0.28;
   this._strokeSegment(ctx, this.hoverIdx, '#ffffff', hw, arrows);
   ctx.globalAlpha = 1;
  }
  this._paintLabels(ctx, scene);
  if (o.interactive && this.boxRect) {
   const r = this.boxRect;
   ctx.strokeStyle = th.accent;
   ctx.fillStyle = th.accent;
   ctx.globalAlpha = 0.12;
   ctx.fillRect(r.x, r.y, r.w, r.h);
   ctx.globalAlpha = 0.9;
   ctx.lineWidth = 1;
   ctx.setLineDash([4, 3]);
   ctx.strokeRect(r.x + 0.5, r.y + 0.5, r.w, r.h);
   ctx.setLineDash([]);
   ctx.globalAlpha = 1;
  }
  if (o.interactive && this.hoverLink >= 0) this._paintLinkReadout(ctx, W, H);
  if (this.opts.showScaleBar) this._paintScaleBar(ctx, W, H);
 }
 _paintHitSpans(ctx, list, scale, arrows) {
  if (!this.opts.showHitSpans) return;
  const g = this.graph;
  const mode = this.colour.mode;
  if (mode !== 'reference' && mode !== 'search') return;
  ctx.lineCap = 'butt';
  ctx.lineJoin = 'round';
  for (const si of list) {
   const seg = g.segments[si];
   const lenPx = seg.drawLen * scale;
   const parts = this._hitSpans(seg, lenPx);
   if (!parts) continue;
   const body = this._widthPx(si);
   const tip = arrows && body >= 2.5 ? body / 2 : 0;
   const cut = tip && lenPx > 0 ? 1 - Math.min(tip, lenPx) / lenPx : 1;
   ctx.lineWidth = body;
   for (const p of parts) {
    ctx.strokeStyle = p.colour;
    ctx.lineCap = 'butt';
    if (p.s < cut) {
     ctx.beginPath();
     if (this._partialPath(ctx, si, p.s, Math.min(p.e, cut))) ctx.stroke();
    }
    if (tip && p.e >= cut - 1e-9) {
     ctx.fillStyle = p.colour;
     ctx.beginPath();
     this._arrowPath(ctx, si, body);
     ctx.fill();
    }
   }
  }
  ctx.lineCap = 'butt';
 }
 _paintPathRuns(ctx, scene, arrows, under) {
  if (!this.pathRuns.size) return;
  const g = this.graph;
  const r = scene.rect;
  ctx.lineCap = 'butt';
  ctx.lineJoin = 'round';
  ctx.strokeStyle = under ? this.theme.accent : '#ffffff';
  ctx.globalAlpha = under ? 0.95 : 0.2;
  for (const [si, run] of this.pathRuns) {
   const o = si * 4;
   if (g.bbox[o + 2] < r[0] || g.bbox[o] > r[2] || g.bbox[o + 3] < r[1] || g.bbox[o + 1] > r[3]) continue;
   const body = this._widthPx(si);
   ctx.lineWidth = under ? body + 6 : body;
   ctx.beginPath();
   if (this._partialPath(ctx, si, run[0], run[1])) ctx.stroke();
  }
  ctx.globalAlpha = 1;
  ctx.lineCap = 'butt';
 }
 _paintLabels(ctx, scene) {
  const g = this.graph;
  const th = this.theme;
  if (!this.opts.showLabels || scene.vis.length > 600) return;
  const px = this._labelPx();
  const halo = this.opts.labelHalo !== false;
  ctx.font = this._labelFont(px);
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  ctx.lineJoin = 'round';
  ctx.lineWidth = Math.max(2, px * 0.34);
  ctx.strokeStyle = halo ? 'rgba(255,255,255,0.92)' : th.canvasBg;
  ctx.fillStyle = halo ? '#10141b' : th.text;
  const lh = px * 1.15;
  for (const si of scene.vis) {
   const seg = g.segments[si];
   const lines = this._labelLines(seg);
   if (!lines.length) continue;
   if (seg.drawLen * this.view.scale < 30) continue;
   const c = this._pointAtFraction(si, 0.5);
   const top = c[1] - ((lines.length - 1) * lh) / 2;
   for (let i = 0; i < lines.length; i++) {
    ctx.strokeText(lines[i], c[0], top + i * lh);
    ctx.fillText(lines[i], c[0], top + i * lh);
   }
  }
 }
 _paintGrid(ctx, W, H) {
  const s = this.view.scale;
  let spacing = Math.pow(10, Math.ceil(Math.log10(80 / s)));
  if (spacing * s > 600) spacing /= 2;
  if (spacing * s < 40) spacing *= 2;
  const [wx0, wy0] = this.screenToWorld(0, 0);
  const [wx1, wy1] = this.screenToWorld(W, H);
  const startX = Math.floor(wx0 / spacing) * spacing;
  const startY = Math.floor(wy0 / spacing) * spacing;
  const cols = Math.ceil((wx1 - wx0) / spacing) + 1;
  const rows = Math.ceil((wy1 - wy0) / spacing) + 1;
  if (cols > 400 || rows > 400 || !Number.isFinite(cols) || !Number.isFinite(rows)) return;
  ctx.strokeStyle = this.theme.grid;
  ctx.lineWidth = 1;
  ctx.beginPath();
  for (let i = 0; i <= cols; i++) {
   const x = Math.round(this.worldToScreenX(startX + i * spacing)) + 0.5;
   ctx.moveTo(x, 0); ctx.lineTo(x, H);
  }
  for (let j = 0; j <= rows; j++) {
   const y = Math.round(this.worldToScreenY(startY + j * spacing)) + 0.5;
   ctx.moveTo(0, y); ctx.lineTo(W, y);
  }
  ctx.stroke();
 }
 hitTest(sx, sy, tolPx = 7) {
  const g = this.graph;
  if (g.isEmpty) return -1;
  const [wx, wy] = this.screenToWorld(sx, sy);
  const tol = tolPx / this.view.scale;
  const candidates = this._visible.length ? this._visible : g.segments.map((s) => s.idx);
  let best = -1, bestD = Infinity;
  for (const si of candidates) {
   const halfW = this._widthPx(si) / (2 * this.view.scale);
   const reach = tol + halfW;
   const o = si * 4;
   if (wx < g.bbox[o] - reach || wx > g.bbox[o + 2] + reach ||
     wy < g.bbox[o + 1] - reach || wy > g.bbox[o + 3] + reach) continue;
   const seg = g.segments[si];
   let d = Infinity;
   if (seg.k === 1) {
    d = Math.hypot(wx - g.px[seg.p0], wy - g.py[seg.p0]);
   } else {
    for (let i = 0; i + 1 < seg.k; i++) {
     const a = seg.p0 + i;
     const dd = distPtSeg(wx, wy, g.px[a], g.py[a], g.px[a + 1], g.py[a + 1]);
     if (dd < d) d = dd;
    }
   }
   d -= halfW;
   if (d < tol && d < bestD) { bestD = d; best = si; }
  }
  return best;
 }
 hitTestLink(sx, sy, tolPx = 6) {
  if (!this.opts.showLinks || this.graph.isEmpty) return -1;
  const g = this.graph;
  const scale = this.view.scale;
  let best = -1, bestD = Infinity;
  for (const li of this._visibleLinks) {
)PLASTR",
R"PLASTR(   const q = this._linkGeom(g.links[li], scale);
   const x1 = q.straight ? q.ax : Math.min(q.ax, q.c1x, q.c2x, q.bx);
   const x2 = q.straight ? q.bx : Math.max(q.ax, q.c1x, q.c2x, q.bx);
   const y1 = q.straight ? q.ay : Math.min(q.ay, q.c1y, q.c2y, q.by);
   const y2 = q.straight ? q.by : Math.max(q.ay, q.c1y, q.c2y, q.by);
   if (sx < Math.min(x1, x2) - tolPx || sx > Math.max(x1, x2) + tolPx ||
     sy < Math.min(y1, y2) - tolPx || sy > Math.max(y1, y2) + tolPx) continue;
   let d;
   if (q.straight) {
    d = distPtSeg(sx, sy, q.ax, q.ay, q.bx, q.by);
   } else {
    d = Infinity;
    let px = q.ax, py = q.ay;
    for (let i = 1; i <= LINK_SAMPLES; i++) {
     const t = i / LINK_SAMPLES;
     const u = 1 - t;
     const nx = u * u * u * q.ax + 3 * u * u * t * q.c1x + 3 * u * t * t * q.c2x + t * t * t * q.bx;
     const ny = u * u * u * q.ay + 3 * u * u * t * q.c1y + 3 * u * t * t * q.c2y + t * t * t * q.by;
     const dd = distPtSeg(sx, sy, px, py, nx, ny);
     if (dd < d) d = dd;
     px = nx; py = ny;
    }
   }
   if (d < tolPx && d < bestD) { bestD = d; best = li; }
  }
  return best;
 }
 boxSelect(rect) {
  const g = this.graph;
  const [x0, y0] = this.screenToWorld(rect.x, rect.y);
  const [x1, y1] = this.screenToWorld(rect.x + rect.w, rect.y + rect.h);
  const rx0 = Math.min(x0, x1), rx1 = Math.max(x0, x1);
  const ry0 = Math.min(y0, y1), ry1 = Math.max(y0, y1);
  const out = [];
  for (let si = 0; si < g.segments.length; si++) {
   const o = si * 4;
   if (g.bbox[o + 2] < rx0 || g.bbox[o] > rx1 || g.bbox[o + 3] < ry0 || g.bbox[o + 1] > ry1) continue;
   const seg = g.segments[si];
   let hit = false;
   if (seg.k === 1) {
    const x = g.px[seg.p0], y = g.py[seg.p0];
    hit = x >= rx0 && x <= rx1 && y >= ry0 && y <= ry1;
   } else {
    for (let i = 0; i + 1 < seg.k && !hit; i++) {
     const a = seg.p0 + i;
     hit = segHitsRect(g.px[a], g.py[a], g.px[a + 1], g.py[a + 1], rx0, ry0, rx1, ry1);
    }
   }
   if (hit) out.push(si);
  }
  return out;
 }
 attach(handlers = {}) {
  this.handlers = handlers;
  const c = this.canvas;
  c.addEventListener('wheel', (e) => {
   e.preventDefault();
   const r = c.getBoundingClientRect();
   const f = Math.exp(-e.deltaY * (e.deltaMode === 1 ? 0.03 : 0.0015));
   this.zoomAt(e.clientX - r.left, e.clientY - r.top, f);
  }, { passive: false });
  c.addEventListener('pointerdown', (e) => this._onDown(e));
  c.addEventListener('pointermove', (e) => this._onMove(e));
  c.addEventListener('pointerup', (e) => this._onUp(e));
  c.addEventListener('pointercancel', (e) => this._onUp(e));
  c.addEventListener('pointerleave', () => {
   if (this.hoverIdx !== -1 || this.hoverLink !== -1) {
    this.hoverIdx = -1;
    this.hoverLink = -1;
    this.requestDraw();
   }
   this._hoverPt = null;
   this._emit('hover', -1, null, null);
   this._emit('linkhover', null, null);
  });
  c.addEventListener('dblclick', (e) => {
   const r = c.getBoundingClientRect();
   const si = this.hitTest(e.clientX - r.left, e.clientY - r.top);
   if (si >= 0) { this.centreOn(si); this._emit('dblclick', si); }
   else this.fitToView();
  });
  c.addEventListener('contextmenu', (e) => e.preventDefault());
  window.addEventListener('keydown', (e) => {
   if (e.code === 'Space' && !this._isTypingTarget(e.target)) {
    this._spaceDown = true;
    c.classList.add('pannable');
    e.preventDefault();
   }
  });
  window.addEventListener('keyup', (e) => {
   if (e.code === 'Space') { this._spaceDown = false; c.classList.remove('pannable'); }
  });
  window.addEventListener('blur', () => { this._spaceDown = false; c.classList.remove('pannable'); });
 }
 hoverInfo() {
  if (this.hoverIdx >= 0) {
   return { kind: 'segment', segment: this.graph.segments[this.hoverIdx], link: null };
  }
  if (this.hoverLink >= 0) {
   const link = this.graph.links[this.hoverLink];
   return { kind: 'link', segment: null, link, text: this.linkDescription(link) };
  }
  return null;
 }
 _isTypingTarget(t) {
  if (!t || !t.tagName) return false;
  const tag = t.tagName.toLowerCase();
  return tag === 'input' || tag === 'textarea' || tag === 'select' || t.isContentEditable;
 }
 _localPoint(e) {
  const r = this.canvas.getBoundingClientRect();
  return [e.clientX - r.left, e.clientY - r.top];
 }
 _onDown(e) {
  if (this.graph.isEmpty) return;
  const [sx, sy] = this._localPoint(e);
  const si = this.hitTest(sx, sy);
  const li = si < 0 ? this.hitTestLink(sx, sy) : -1;
  this._pointerId = e.pointerId;
  try { this.canvas.setPointerCapture(e.pointerId); } catch { /* not fatal */ }
  this.canvas.focus({ preventScroll: true });
  const wantPan = e.button === 1 || this._spaceDown
   || (e.button === 0 && si < 0 && li < 0 && !e.shiftKey);
  const wantBox = e.button === 0 && si < 0 && li < 0 && e.shiftKey;
  if (e.button === 0 && si < 0 && li >= 0 && !this._spaceDown) {
   if (e.shiftKey) {
    if (this.selectedLinks.has(li)) this.selectedLinks.delete(li);
    else this.selectedLinks.add(li);
   } else {
    this.selected = new Set();
    this.selectedLinks = new Set([li]);
   }
   this._drag = { mode: 'pan', sx, sy };
   this._emit('selection');
   this.requestDraw();
   return;
  }
  if (wantPan) {
   this._drag = { mode: 'pan', sx, sy };
   this.canvas.classList.add('panning');
  } else if (wantBox) {
   this._drag = { mode: 'box', sx, sy, additive: true };
   this.boxRect = { x: sx, y: sy, w: 0, h: 0 };
  } else if (si >= 0) {
   if (e.shiftKey) {
    if (this.selected.has(si)) this.selected.delete(si); else this.selected.add(si);
    this._emit('selection');
   } else if (!this.selected.has(si)) {
    this.selected = new Set([si]);
    this._emit('selection');
   }
   const [wx, wy] = this.screenToWorld(sx, sy);
   this._drag = { mode: 'node', wx, wy, moved: false, si };
   this.requestDraw();
  } else {
   this._drag = { mode: 'pan', sx, sy };
   this.canvas.classList.add('panning');
  }
 }
 _onMove(e) {
  if (this.graph.isEmpty) return;
  const [sx, sy] = this._localPoint(e);
  const d = this._drag;
  if (!d) {
   const si = this.hitTest(sx, sy);
   const li = si >= 0 ? -1 : this.hitTestLink(sx, sy);
   const moved = !this._hoverPt || this._hoverPt[0] !== sx || this._hoverPt[1] !== sy;
   this._hoverPt = [sx, sy];
   if (si !== this.hoverIdx || li !== this.hoverLink || (li >= 0 && moved)) {
    this.hoverIdx = si;
    this.hoverLink = li;
    this.canvas.classList.toggle('overnode', si >= 0 || li >= 0);
    this.requestDraw();
   }
   this._emit('hover', si, e, this.hoverInfo());
   this._emit('linkhover', li >= 0 ? this.graph.links[li] : null, e);
   return;
  }
  if (d.mode === 'pan') {
   this.panBy(sx - d.sx, sy - d.sy);
   d.sx = sx; d.sy = sy;
  } else if (d.mode === 'box') {
   this.boxRect = {
    x: Math.min(d.sx, sx), y: Math.min(d.sy, sy),
    w: Math.abs(sx - d.sx), h: Math.abs(sy - d.sy),
   };
   this.requestDraw();
  } else if (d.mode === 'node') {
   const [wx, wy] = this.screenToWorld(sx, sy);
   const dx = wx - d.wx, dy = wy - d.wy;
   if (dx || dy) {
    d.moved = true;
    this.graph.translateSegments([...this.selected], dx, dy);
    d.wx = wx; d.wy = wy;
    this.requestDraw();
   }
  }
 }
 _onUp(e) {
  const d = this._drag;
  this._drag = null;
  this.canvas.classList.remove('panning');
  if (this._pointerId !== null) {
   try { this.canvas.releasePointerCapture(this._pointerId); } catch { /* fine */ }
   this._pointerId = null;
  }
  if (!d) return;
  if (d.mode === 'box') {
   const r = this.boxRect;
   this.boxRect = null;
   if (r && (r.w > 2 || r.h > 2)) {
    const hits = this.boxSelect(r);
    if (e && e.shiftKey) for (const h of hits) this.selected.add(h);
    else this.selected = new Set(hits);
    this._emit('selection');
   }
   this.requestDraw();
  } else if (d.mode === 'node' && d.moved) {
   this.graph.updateBounds();
   this._emit('dragend', [...this.selected]);
   this.requestDraw();
  }
 }
 _emit(name, ...args) {
  const h = this.handlers && this.handlers[name];
  if (typeof h === 'function') {
   try { h(...args); } catch (err) { console.error('renderer handler', name, err); }
  }
 }
 toPNG(mult = 2) {
  const W = this.width, H = this.height;
  const c = document.createElement('canvas');
  c.width = Math.max(1, Math.round(W * mult));
  c.height = Math.max(1, Math.round(H * mult));
  const ctx = c.getContext('2d');
  if (!ctx) return Promise.resolve(null);
  this.paint(ctx, W, H, mult, { interactive: false });
  return new Promise((resolve) => {
   if (c.toBlob) c.toBlob((b) => resolve(b), 'image/png');
   else resolve(null);
  });
 }
 toSVG(o = {}) {
  const g = this.graph;
  const th = this.theme;
  const W = this.width, H = this.height;
  const scale = this.view.scale;
  const esc = (s) => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;')
   .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  const num = (v) => (Math.round(v * 100) / 100);
  const parts = [];
  parts.push(`<?xml version="1.0" encoding="UTF-8"?>`);
  parts.push(`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">`);
  parts.push(`<title>Plastr graph view</title>`);
  parts.push(`<rect x="0" y="0" width="${W}" height="${H}" fill="${esc(th.canvasBg)}"/>`);
  if (g.isEmpty) { parts.push('</svg>'); return parts.join('\n'); }
  const scene = this._scene(W, H);
  if (this.opts.showLinks && scene.vlinks.length) {
   const lw = this._linkWidth(scale);
   const d = [];
   for (const li of scene.vlinks) {
    const q = this._linkGeom(g.links[li], scale);
    if (q.skip) continue;
    d.push(`M${num(q.ax)} ${num(q.ay)}` + (q.straight
     ? `L${num(q.bx)} ${num(q.by)}`
     : `C${num(q.c1x)} ${num(q.c1y)} ${num(q.c2x)} ${num(q.c2y)} ${num(q.bx)} ${num(q.by)}`));
   }
   parts.push(`<path d="${d.join('')}" fill="none" stroke="${esc(th.link)}" stroke-width="${num(lw)}" stroke-linecap="round"/>`);
  }
  if (this.opts.showLinks && (this.pathLinks.size || this.selectedLinks.size)) {
   const lw = this._linkWidth(scale);
   for (const [set, colour, w] of [[this.pathLinks, th.accent, lw * 3 + 1],
    [this.selectedLinks, th.sel, lw * 2.4 + 1]]) {
    const d = [];
    for (const li of scene.vlinks) {
     if (!set.has(li)) continue;
     const q = this._linkGeom(g.links[li], scale);
     d.push(`M${num(q.ax)} ${num(q.ay)}` + (q.straight
      ? `L${num(q.bx)} ${num(q.by)}`
      : `C${num(q.c1x)} ${num(q.c1y)} ${num(q.c2x)} ${num(q.c2y)} ${num(q.bx)} ${num(q.by)}`));
    }
    if (d.length) {
     parts.push(`<path d="${d.join('')}" fill="none" stroke="${esc(colour)}" stroke-width="${num(w)}"/>`);
    }
   }
  }
  if (this.pathRuns.size) {
   parts.push(`<g fill="none" stroke="${esc(th.accent)}" stroke-opacity="0.95" stroke-linecap="butt">`);
   for (const [si, run] of this.pathRuns) {
    const pen = new SvgPen(num);
    if (this._partialPath(pen, si, run[0], run[1])) {
     parts.push(`<path d="${pen}" stroke-width="${num(this._widthPx(si) + 6)}"/>`);
    }
   }
   parts.push('</g>');
  }
  if (this.selected.size) {
   parts.push(`<g fill="none" stroke="${esc(th.sel)}" stroke-opacity="0.55" stroke-linecap="round" stroke-linejoin="round">`);
   for (const si of scene.vis) {
    if (!this.selected.has(si)) continue;
    parts.push(`<path d="${this._svgPathData(si, num)}" stroke-width="${num(this._widthPx(si) + 6)}"/>`);
   }
   parts.push('</g>');
  }
  const arrows = this.opts.showArrows && scale > 0.08;
  const pal = this.colour.palette;
  const nPal = pal.length;
  const wedges = [];
  const pts = this._arrowBuf;
  const order = scene.vis.filter((si) => !this.selected.has(si))
   .concat(scene.vis.filter((si) => this.selected.has(si)));
  parts.push(`<g fill="none" stroke-linecap="${arrows ? 'butt' : 'round'}" stroke-linejoin="round">`);
  for (const si of order) {
   const col = pal[this.colour.segPal[si] % nPal] || th.node;
   const lw = this._widthPx(si);
   const tip = arrows && lw >= 2.5 ? lw / 2 : 0;
   const seg = g.segments[si];
   parts.push(`<path d="${this._svgPathData(si, num, tip)}" stroke="${esc(col)}" stroke-width="${num(lw)}">`
)PLASTR",
R"PLASTR(    + `<title>${esc(seg.name)} \u00b7 ${esc(fmtBp(seg.length))}</title></path>`);
   if (tip && this._arrowPoints(si, lw, pts)) {
    wedges.push(`<polygon fill="${esc(col)}" points="${num(pts[0])},${num(pts[1])} `
     + `${num(pts[2])},${num(pts[3])} ${num(pts[4])},${num(pts[5])}"/>`);
   }
   const lenPx = seg.drawLen * scale;
   const spans = this._hitSpans(seg, lenPx) || [];
   const cut = tip && lenPx > 0 ? 1 - Math.min(tip, lenPx) / lenPx : 1;
   for (const p of spans) {
    if (p.s < cut) {
     const pen = new SvgPen(num);
     if (this._partialPath(pen, si, p.s, Math.min(p.e, cut))) {
      parts.push(`<path d="${pen}" stroke="${esc(p.colour)}" stroke-width="${num(lw)}" stroke-linecap="butt"/>`);
     }
    }
    if (tip && p.e >= cut - 1e-9 && this._arrowPoints(si, lw, pts)) {
     wedges.push(`<polygon fill="${esc(p.colour)}" points="${num(pts[0])},${num(pts[1])} `
      + `${num(pts[2])},${num(pts[3])} ${num(pts[4])},${num(pts[5])}"/>`);
    }
   }
   const run = this.pathRuns.get(si);
   if (run) {
    const pen = new SvgPen(num);
    if (this._partialPath(pen, si, run[0], run[1])) {
     parts.push(`<path d="${pen}" stroke="#ffffff" stroke-width="${num(lw)}" `
      + `stroke-opacity="0.2" stroke-linecap="butt"/>`);
    }
   }
  }
  parts.push('</g>');
  if (wedges.length) parts.push('<g>' + wedges.join('') + '</g>');
  if (this.opts.showLabels && scene.vis.length <= 600) {
   const px = this._labelPx();
   const lh = px * 1.15;
   const halo = this.opts.labelHalo !== false;
   parts.push(`<g font-family="system-ui, sans-serif" font-size="${num(px)}" text-anchor="middle" `
    + `fill="${esc(halo ? '#10141b' : th.text)}" stroke="${esc(halo ? '#ffffff' : th.canvasBg)}" `
    + `stroke-width="${num(Math.max(2, px * 0.34))}" stroke-linejoin="round" paint-order="stroke">`);
   for (const si of scene.vis) {
    const lines = this._labelLines(g.segments[si]);
    if (!lines.length || g.segments[si].drawLen * scale < 30) continue;
    const c = this._pointAtFraction(si, 0.5);
    const top = c[1] - ((lines.length - 1) * lh) / 2 + px * 0.35;
    for (let i = 0; i < lines.length; i++) {
     parts.push(`<text x="${num(c[0])}" y="${num(top + i * lh)}">${esc(lines[i])}</text>`);
    }
   }
   parts.push('</g>');
  }
  if (this.opts.showScaleBar) {
   const m = this._scaleBarMetrics(W);
   if (m) {
    const x = 16, y = H - 20;
    parts.push(`<path d="M${x} ${y - 4}V${y + 4}M${x} ${y}H${num(x + m.len)}M${num(x + m.len)} ${y - 4}V${y + 4}" `
     + `fill="none" stroke="${esc(th.dim)}" stroke-width="1"/>`);
    parts.push(`<text x="${num(x + m.len / 2)}" y="${y - 7}" font-family="system-ui, sans-serif" `
     + `font-size="11" text-anchor="middle" fill="${esc(th.dim)}">${esc(fmtBp(m.bp))}</text>`);
   }
  }
  if (o.caption) {
   parts.push(`<text x="10" y="${H - 10}" font-family="system-ui, sans-serif" font-size="11" `
    + `fill="${esc(th.dim)}">${esc(o.caption)}</text>`);
  }
  parts.push('</svg>');
  return parts.join('\n');
 }
 _svgPathData(si, num, trimPx = 0) {
  const pts = this._segPoints(si);
  if (!pts.length) return '';
  if (trimPx > 0 && pts.length > 1) {
   const a = pts[pts.length - 2], b = pts[pts.length - 1];
   const dx = b[0] - a[0], dy = b[1] - a[1];
   const d = Math.hypot(dx, dy);
   if (d > 0) {
    const t = Math.min(trimPx, d) / d;
    pts[pts.length - 1] = [b[0] - dx * t, b[1] - dy * t];
   }
  }
  if (pts.length < 3) {
   return pts.map((p, i) => (i ? 'L' : 'M') + num(p[0]) + ' ' + num(p[1])).join(' ');
  }
  const d = ['M' + num(pts[0][0]) + ' ' + num(pts[0][1])];
  for (let i = 1; i < pts.length - 1; i++) {
   const mx = (pts[i][0] + pts[i + 1][0]) / 2;
   const my = (pts[i][1] + pts[i + 1][1]) / 2;
   d.push('Q' + num(pts[i][0]) + ' ' + num(pts[i][1]) + ' ' + num(mx) + ' ' + num(my));
  }
  const last = pts[pts.length - 1];
  d.push('L' + num(last[0]) + ' ' + num(last[1]));
  return d.join(' ');
 }
}
return { CATEGORICAL, sampleRamp, hashColour, readTheme, ColourMapper, Renderer };
})();
const m3 = (() => {
const K = 31;
const rc = (s) => { let o = ''; for (let i = s.length - 1; i >= 0; i--) o += { A: 'T', C: 'G', G: 'C', T: 'A' }[s[i]] || 'N'; return o; };
function parseFasta(text) {
 const out = [];
 for (const part of text.split('\n>')) {
  const nl = part.indexOf('\n');
  if (nl < 0) continue;
  const name = part.slice(0, nl).replace(/^>/, '').trim().split(/\s+/)[0];
  if (name) out.push({ name, seq: part.slice(nl + 1).replace(/\s+/g, '').toUpperCase() });
 }
 return out;
}
const lengthOf = (c) => (c.seq ? c.seq.length : c.length);
const isPlasmidName = (n) => /(^|_)(plas|plasmid)(_|\d|$)/i.test(n);
const isCircularName = (n) => /(^|_)circular(_|$)/i.test(n);
const gcOf = (s) => { let n = 0, a = 0; for (const c of s) { if (c === 'G' || c === 'C') n++; if (c !== 'N') a++; } return a ? n / a : null; };
function share(seq, words) {
 let all = 0, hit = 0;
 for (let i = 0; i + K <= seq.length; i++) {
  const w = seq.slice(i, i + K);
  if (w.includes('N')) continue;
  all++;
  if (words.has(w)) hit++;
 }
 return all ? hit / all : 0;
}
function componentsOf(segments, links) {
 const parent = new Map(segments.map((s) => [s.name, s.name]));
 const find = (x) => { while (parent.get(x) !== x) { parent.set(x, parent.get(parent.get(x))); x = parent.get(x); } return x; };
 for (const l of links) if (parent.has(l.from) && parent.has(l.to)) { const a = find(l.from), b = find(l.to); if (a !== b) parent.set(a, b); }
 const groups = new Map();
 for (const s of segments) { const r = find(s.name); if (!groups.has(r)) groups.set(r, []); groups.get(r).push(s); }
 return groups;
}
function markPlasmids(data, contigs = []) {
 let { segments, links } = data;
 const paths = new Map((data.paths || []).map((p) => [p.name, p.steps.map((s) => s.slice(0, -1))]));
 const plasmids = [];
 const comp = componentsOf(segments, links);
 const compOf = new Map();
 for (const g of comp.values()) for (const s of g) compOf.set(s.name, g);
 const gone = new Set(), taken = new Map(), rings = [];
 const said = contigs.filter((c) => isPlasmidName(c.name) || isCircularName(c.name))
  .sort((a, b) => (isCircularName(b.name) - isCircularName(a.name)) || (lengthOf(b) - lengthOf(a)) || (a.name < b.name ? -1 : 1));
 for (const c of said) {
  const closed = isCircularName(c.name);
  let on = c.segments || paths.get(c.name) || null;
  if (!on && c.seq) {
   const words = new Set();
   const text = closed ? c.seq + c.seq.slice(0, K - 1) : c.seq;
   for (const t of [text, rc(text)]) for (let i = 0; i + K <= t.length; i++) words.add(t.slice(i, i + K));
   on = segments.filter((s) => s.seq && s.length <= 2 * lengthOf(c) + 1000 && share(s.seq, words) > 0.5).map((s) => s.name);
  }
  on = [...new Set(on || [])].filter((n) => compOf.has(n) && !gone.has(n));
  const p = { name: c.name, length: lengthOf(c), closed, plasmid: isPlasmidName(c.name), depth: null, gc: c.seq ? gcOf(c.seq) : c.gc ?? null, segments: on, pieces: 1 };
  const m = /_cov_([\d.]+)/.exec(c.name);
  if (m) p.depth = +m[1];
  if (closed) {
   const groups = new Set(on.map((n) => compOf.get(n)));
   for (const g of groups) {
    const other = g.filter((s) => !on.includes(s.name)).reduce((x, s) => x + s.length, 0);
    if (other < lengthOf(c)) for (const s of g) { gone.add(s.name); if (p.depth === null && s.depth !== null) p.depth = s.depth; }
   }
   rings.push(p);
  } else {
   const num = /_(?:plas|plasmid)_?(\d+)(?:_|$)/i.exec(c.name);
   const same = num && plasmids.find((q) => q.number === num[1]);
   if (num) p.number = num[1];
   if (same) {
    same.depth = same.depth !== null && p.depth !== null ? (same.depth * same.length + p.depth * p.length) / (same.length + p.length) : same.depth;
    same.length += p.length; same.pieces++; same.segments.push(...on);
   }
   for (const n of on) if (!taken.has(n)) taken.set(n, same || p);
   if (same) continue;
  }
  plasmids.push(p);
 }
 for (const l of links) {
  if (l.from !== l.to || l.from_orient !== l.to_orient || gone.has(l.from)) continue;
  const g = compOf.get(l.from);
  if (!g || g.length !== 1 || taken.has(l.from)) continue;
  const unit = g[0].length - l.overlap;
  if (unit <= l.overlap || plasmids.some((p) => p.segments.includes(l.from))) continue;
  gone.add(l.from);
  const p = { name: g[0].name, length: unit, closed: true, plasmid: false, depth: g[0].depth, segments: [g[0].name] };
  plasmids.push(p); rings.push(p);
 }
 segments = segments.filter((s) => !gone.has(s.name));
 links = links.filter((l) => !gone.has(l.from) && !gone.has(l.to));
 plasmids.sort((a, b) => (b.closed - a.closed) || (b.length - a.length) || (a.name < b.name ? -1 : 1));
 plasmids.forEach((p, i) => { p.index = i; });
 const names = new Set(segments.map((s) => s.name));
 segments = segments.map((s) => (taken.has(s.name) ? { ...s, plasmid: taken.get(s.name).index } : s));
 for (const p of rings) {
  let id = p.name; while (names.has(id)) id += "'";
  names.add(id); p.ring = id;
  segments.push({ name: id, length: p.length, depth: p.depth, gc: p.gc ?? null, component: 0, ref_hits: [], tags: {}, plasmid: p.index, ring: true });
  links = links.concat([{ from: id, from_orient: '+', to: id, to_orient: '+', overlap: 0 }]);
 }
 return { segments, links, plasmids, paths: data.paths || [] };
}
const ringScale = (length, total) => (length > 0 && total > length ? Math.sqrt(total / length) : 1);
return { parseFasta, isPlasmidName, isCircularName, markPlasmids, ringScale };
})();
const m4 = (() => {
function boxOf(g, segs) {
 let a = Infinity, b = Infinity, c = -Infinity, d = -Infinity;
 for (const si of segs) {
  const s = g.segments[si];
  for (let i = s.p0; i < s.p0 + s.k; i++) {
   if (g.px[i] < a) a = g.px[i]; if (g.px[i] > c) c = g.px[i];
   if (g.py[i] < b) b = g.py[i]; if (g.py[i] > d) d = g.py[i];
  }
 }
 return { x: a, y: b, w: c - a, h: d - b };
}
function turn(g, segs, angle) {
 const co = Math.cos(angle), si = Math.sin(angle);
 for (const n of segs) {
  const s = g.segments[n];
  for (let i = s.p0; i < s.p0 + s.k; i++) {
   const x = g.px[i], y = g.py[i];
   g.px[i] = x * co - y * si; g.py[i] = x * si + y * co;
  }
 }
}
function rows(parts, width, gap) {
 let x = 0, y = 0, h = 0, w = 0;
 for (const p of parts) {
  if (x > 0 && x + p.bw > width) { x = 0; y += h + gap; h = 0; }
  p.bx = x; p.by = y; x += p.bw + gap; w = Math.max(w, x - gap); h = Math.max(h, p.bh);
 }
 return { w, h: y + h };
}
function arrange(g, { W, H, isRing, pad = 28, label = 40, labelWidth = 150 }) {
 const parts = g.components.map((c) => ({ segs: [...c.segs], ring: c.segs.length === 1 && isRing(g.segments[c.segs[0]]) }));
 for (const p of parts) if (p.ring) {
  const s = g.segments[p.segs[0]], r = s.drawLen / (2 * Math.PI);
  for (let i = 0; i < s.k; i++) { const a = (i / s.k) * 2 * Math.PI; g.px[s.p0 + i] = r * Math.cos(a); g.py[s.p0 + i] = r * Math.sin(a); }
 }
 for (const p of parts) Object.assign(p, boxOf(g, p.segs));
 const free = parts.filter((p) => !p.ring).sort((a, b) => (b.w * b.w + b.h * b.h) - (a.w * a.w + a.h * a.h));
 const main = free.shift() || null;
 if (main) {
  let best = null;
  const step = Math.PI / 36;
  for (let k = 0; k < 36; k++) {
   const b = boxOf(g, main.segs), fit = Math.min(W / Math.max(1e-9, b.w), H / Math.max(1e-9, b.h));
   if (!best || fit > best.fit * 1.0001) best = { fit, k };
   turn(g, main.segs, step);
  }
  turn(g, main.segs, best.k * step - Math.PI);
  Object.assign(main, boxOf(g, main.segs));
 }
 const rings = parts.filter((p) => p.ring).sort((a, b) => b.w - a.w || a.segs[0] - b.segs[0]);
 let scale = 1, plan = null;
 for (let round = 0; round < 6; round++) {
  const gap = 26 / scale;
  for (const p of rings) { p.bw = Math.max(p.w + 26 / scale, labelWidth / scale); p.bh = p.h + 26 / scale + label / scale; }
  for (const p of free) { p.bw = p.w + 6 / scale; p.bh = p.h + 6 / scale; }
  plan = null;
  const mw = main ? main.w : 0, mh = main ? main.h : 0;
  const wide = Math.max(1, ...rings.map((p) => p.bw), ...free.map((p) => p.bw));
  const all = rings.concat(free);
)PLASTR",
R"PLASTR(  const try_ = (width, beside) => {
   const a = rows(rings, width, gap * 0.6), b = rows(free, width, gap * 0.4);
   const w = Math.max(a.w, b.w), h = a.h + (a.h && b.h ? gap : 0) + b.h;
   const tw = !all.length ? mw : beside ? mw + (mw ? gap : 0) + w : Math.max(mw, w), th = !all.length ? mh : beside ? Math.max(mh, h) : mh + (mh ? gap : 0) + h;
   const s = Math.min((W - 2 * pad) / Math.max(tw, 1e-9), (H - 2 * pad) / Math.max(th, 1e-9));
   if (!plan || s > plan.s * 1.0001) plan = { s, width, beside, tw, th, ah: a.h, h };
  };
  for (let f = 1; f <= 12; f++) { try_(Math.max(wide, (mw || wide) * f / 8), true); try_(Math.max(wide, (mw || wide) * f / 8), false); }
  if (Math.abs(plan.s / scale - 1) < 0.005) { scale = plan.s; break; }
  scale = plan.s;
 }
 const gap = 26 / scale;
 rows(rings, plan.width, gap * 0.6); rows(free, plan.width, gap * 0.4);
 const move = (p, x, y) => { for (const n of p.segs) { const s = g.segments[n]; for (let i = s.p0; i < s.p0 + s.k; i++) { g.px[i] += x - p.x; g.py[i] += y - p.y; } } };
 let X = 0, Y = 0;
 if (main) {
  move(main, 0, plan.beside ? (plan.th - main.h) / 2 : 0);
  if (plan.beside) X = main.w + gap; else Y = main.h + gap;
 }
 if (plan.beside && main) Y = (plan.th - plan.h) / 2;
 for (const p of rings) move(p, X + p.bx + (p.bw - p.w) / 2, Y + p.by + 13 / scale);
 for (const p of free) move(p, X + p.bx, Y + plan.ah + (plan.ah ? gap : 0) + p.by);
 return { cx: plan.tw / 2, cy: plan.th / 2, scale };
}
return { arrange };
})();
const m5 = (() => {
const { GraphModel } = m0;
const { LayoutEngine, DEFAULT_PARAMS } = m1;
const { Renderer } = m2;
const { markPlasmids, ringScale } = m3;
const { arrange } = m4;
const STUBS = {
 window: { devicePixelRatio: 1, addEventListener() {} },
 getComputedStyle: () => { throw new Error('no css'); }, // readTheme falls back
 document: { documentElement: {}, createElement: () => ({ getContext: () => ({}) }) },
 requestAnimationFrame: () => 0,
 cancelAnimationFrame: () => {},
};
const COLOUR_MODES = ['depth', 'gc', 'contigs', 'contig', 'uniform'];
const HEADER_PX = 58;
const FOOTER_PX = 22;
function seededRandom(seed) {
 let a = (Number(seed) >>> 0) || 0x9e3779b9;
 return () => {
  a = (a + 0x6d2b79f5) >>> 0;
  let t = a;
  t = Math.imul(t ^ (t >>> 15), t | 1);
  t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
 };
}
function parseGfa(text) {
 const segments = [];
 const links = [];
 const paths = [];
 for (const line of text.split('\n')) {
  if (!line) continue;
  const c = line.charCodeAt(0);
  if (c !== 83 && c !== 76 && c !== 80) continue; // S, L, P
  const f = line.replace(/\r$/, '').split('\t');
  if (f[0] === 'S' && f.length >= 3) {
   const seq = f[2];
   let len = seq === '*' ? 0 : seq.length;
   let dp = null, kc = null;
   for (let i = 3; i < f.length; i++) {
    const t = f[i];
    if (t.startsWith('LN:i:')) len = +t.slice(5);
    else if (t.startsWith('dp:f:') || t.startsWith('DP:f:')) dp = +t.slice(5);
    else if (t.startsWith('KC:i:') || t.startsWith('RC:i:')) kc = +t.slice(5);
   }
   if (dp === null && kc !== null && len > 0) dp = kc / len;
   let gc = null;
   if (seq !== '*' && seq.length) {
    let n = 0;
    for (let i = 0; i < seq.length; i++) {
     const ch = seq.charCodeAt(i) | 32;
     if (ch === 103 || ch === 99) n++;
    }
    gc = n / seq.length;
   }
   segments.push({ name: f[1], length: len, depth: Number.isFinite(dp) ? dp : null, gc,
    component: 0, ref_hits: [], tags: {}, seq: seq === '*' ? '' : seq.toUpperCase() });
  } else if (f[0] === 'L' && f.length >= 5) {
   const ov = parseInt(f[5], 10);
   links.push({ from: f[1], from_orient: f[2], to: f[3], to_orient: f[4],
    overlap: Number.isFinite(ov) ? ov : 0 });
  } else if (f[0] === 'P' && f.length >= 3) {
   paths.push({ name: f[1], steps: f[2].split(/[,;]/).filter(Boolean) });
  }
 }
 return { segments, links, paths };
}
function parseIds(text) {
 const out = new Set();
 for (const line of text.split('\n')) {
  const body = line.replace(/#.*/, '');
  for (const tok of body.split(/[\s,;]+/)) if (tok) out.add(tok);
 }
 return out;
}
function selectSegments(data, { minLength = 0, maxNodes = 5000, highlight = new Set(), always = new Set() } = {}) {
 const segs = data.segments;
 const hl = (s) => highlight.has(s.name) || always.has(s.name);
 const long = segs.filter((s) => s.length >= minLength || hl(s));
 const nShort = segs.length - long.length;
 let keep = long;
 let nCapped = 0;
 if (long.length > maxNodes) {
  const ranked = long.slice().sort((a, b) =>
   (hl(b) - hl(a)) || (b.length - a.length) || (a.name < b.name ? -1 : a.name > b.name ? 1 : 0));
  const kept = new Set(ranked.slice(0, maxNodes).map((s) => s.name));
  keep = long.filter((s) => kept.has(s.name));
  nCapped = long.length - keep.length;
 }
 const names = new Set(keep.map((s) => s.name));
 const links = data.links.filter((l) => names.has(l.from) && names.has(l.to));
 const lengths = new Map(segs.map((x) => [x.name, x.length]));
 const bridged = bridgeLinks(data.links, names, links, { lengths });
 return { segments: keep, links: links.concat(bridged), nShort, nCapped, nBridged: bridged.length, nTangle: bridged.filter((l) => l.kind === 'tangle').length,
  nTotal: segs.length };
}
const flip = (o) => (o === '+' ? '-' : '+');
function bridgeLinks(allLinks, kept, direct, { maxVisit = 20000, maxFan = 3, maxReach = 64, lengths = null } = {}) {
 const adj = new Map(); // "name\0orient" -> [[name, orient], ...] (in walking direction)
 const add = (a, ao, b, bo) => {
  const k = a + '\0' + ao;
  if (!adj.has(k)) adj.set(k, []);
  adj.get(k).push([b, bo]);
 };
 for (const l of allLinks) {
  add(l.from, l.from_orient, l.to, l.to_orient);
  add(l.to, flip(l.to_orient), l.from, flip(l.from_orient));
 }
 const key = (a, ao, b, bo) => {
  const x = `${a}${ao}\0${b}${bo}`;
  const y = `${b}${flip(bo)}\0${a}${flip(ao)}`;
  return x < y ? x : y;
 };
 const seen = new Set(direct.map((l) => key(l.from, l.from_orient, l.to, l.to_orient)));
 const out = [];
 const reachedBy = new Map(); // "name\0orient" -> kept ends reached through hidden segments
 const starts = [...kept].sort();
 for (const name of starts) {
  for (const o of ['+', '-']) {
   const visited = new Set();
   const reached = [];
   const queue = [];
   for (const nb of adj.get(name + '\0' + o) || []) {
    const nk = nb[0] + '\0' + nb[1];
    if (!visited.has(nk)) { visited.add(nk); queue.push([nb[0], nb[1], 0]); }
   }
   let steps = 0;
   for (let h = 0; h < queue.length && steps < maxVisit && reached.length < maxReach; h++) {
    const [b, bo, len] = queue[h];
    const vk = b + '\0' + bo;
    steps++;
    if (kept.has(b)) {
     reached.push([b, bo, len]);
     continue; // do not walk through a kept segment
    }
    const here = len + (lengths ? lengths.get(b) || 0 : 0);
    for (const nb of adj.get(vk) || []) {
     const nk = nb[0] + '\0' + nb[1];
     if (!visited.has(nk)) { visited.add(nk); queue.push([nb[0], nb[1], here]); }
    }
   }
   reachedBy.set(name + '\0' + o, reached);
  }
 }
 const tangled = [];
 for (const name of starts) {
  for (const o of ['+', '-']) {
   const reached = reachedBy.get(name + '\0' + o);
   for (const [b, bo, len] of reached) {
    const k = key(name, o, b, bo);
    if (seen.has(k)) continue;
    const back = reachedBy.get(b + '\0' + flip(bo));
    if (reached.length > maxFan || (back && back.length > maxFan)) {
     tangled.push({ from: name, from_orient: o, to: b, to_orient: bo, overlap: 0, k, len });
     continue;
    }
    seen.add(k);
    out.push({ from: name, from_orient: o, to: b, to_orient: bo, overlap: 0, kind: 'bridge', hidden: len });
   }
  }
 }
 const parent = new Map(starts.map((n) => [n, n]));
 const find = (x) => { while (parent.get(x) !== x) { parent.set(x, parent.get(parent.get(x))); x = parent.get(x); } return x; };
 const join = (l) => {
  const ra = find(l.from), rb = find(l.to);
  if (ra === rb) return false;
  if (ra < rb) parent.set(rb, ra); else parent.set(ra, rb);
  return true;
 };
 for (const l of direct) if (parent.has(l.from) && parent.has(l.to)) join(l);
 for (const l of out) join(l);
 tangled.sort((x, y) => (x.len - y.len) || (x.k < y.k ? -1 : x.k > y.k ? 1 : 0));
 for (const t of tangled) {
  if (seen.has(t.k) || !join(t)) continue;
  seen.add(t.k);
  out.push({ from: t.from, from_orient: t.from_orient, to: t.to, to_orient: t.to_orient, overlap: 0,
   kind: 'tangle', hidden: t.len });
 }
 return out;
}
function assignComponents(segments, links) {
 const idx = new Map(segments.map((s, i) => [s.name, i]));
 const parent = segments.map((_, i) => i);
 const find = (x) => { while (parent[x] !== x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; };
 for (const l of links) {
  const a = idx.get(l.from), b = idx.get(l.to);
  if (a === undefined || b === undefined) continue;
  const ra = find(a), rb = find(b);
  if (ra !== rb) parent[Math.max(ra, rb)] = Math.min(ra, rb);
 }
 segments.forEach((s, i) => { s.component = find(i); });
}
function hslToHex(h, s, l) {
 s /= 100; l /= 100;
 const a = s * Math.min(l, 1 - l);
 const f = (n) => {
  const k = (n + h / 30) % 12;
  const c = l - a * Math.max(-1, Math.min(k - 3, 9 - k, 1));
  return Math.round(255 * c).toString(16).padStart(2, '0');
 };
 return `#${f(0)}${f(8)}${f(4)}`;
}
const legacyColours = (svg) => svg.replace(/hsl\((\d+(?:\.\d+)?)(?:deg)?[ ,]+(\d+(?:\.\d+)?)%[ ,]+(\d+(?:\.\d+)?)%\)/g,
 (_, h, s, l) => hslToHex(+h, +s, +l));
function clampGc(segments) {
 const v = segments.map((s) => s.gc).filter((x) => x !== null).sort((a, b) => a - b);
 if (v.length < 20) return;
 const lo = v[Math.floor(0.02 * (v.length - 1))], hi = v[Math.ceil(0.98 * (v.length - 1))];
 for (const s of segments) if (s.gc !== null) s.gc = Math.min(hi, Math.max(lo, s.gc));
}
const num2 = (v) => Math.round(v * 100) / 100;
const esc = (s) => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;')
 .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
function legendSvg(legend, th, W, highlightInfo) {
 const x0 = Math.max(W - 250, W * 0.5);
 const o = [];
 let y = 18;
 if (legend && legend.type === 'scale') {
  const stops = [];
  const n = 12;
  for (let i = 0; i <= n; i++) {
   const c = legend.ramp[Math.round((i / n) * (legend.ramp.length - 1))];
   stops.push(`<stop offset="${(i / n).toFixed(3)}" stop-color="${esc(c)}"/>`);
  }
  o.push(`<defs><linearGradient id="ramp" x1="0" x2="1" y1="0" y2="0">${stops.join('')}</linearGradient></defs>`);
  o.push(`<text x="${x0}" y="${y}" font-size="11" fill="${esc(th.text)}">${esc(legend.label)}</text>`);
  o.push(`<rect x="${x0}" y="${y + 5}" width="180" height="10" fill="url(#ramp)" stroke="${esc(th.dim)}" stroke-width="0.5"/>`);
  const [a, b, c] = legend.ticks;
  o.push(`<text x="${x0}" y="${y + 28}" font-size="10" fill="${esc(th.dim)}">${esc(a)}</text>`);
  o.push(`<text x="${x0 + 90}" y="${y + 28}" font-size="10" text-anchor="middle" fill="${esc(th.dim)}">${esc(b)}</text>`);
  o.push(`<text x="${x0 + 180}" y="${y + 28}" font-size="10" text-anchor="end" fill="${esc(th.dim)}">${esc(c)}</text>`);
  if (legend.missingColour && legend.hasMissing) {
   o.push(`<rect x="${x0 + 192}" y="${y + 5}" width="10" height="10" fill="${esc(legend.missingColour)}"/>`);
   o.push(`<text x="${x0 + 206}" y="${y + 14}" font-size="10" fill="${esc(th.dim)}">n/a</text>`);
  }
  y += 40;
 } else {
  const label = legend && legend.label === 'uniform' ? 'uniform' : legend && legend.label === 'contigs' ? 'one colour per final contig' : 'one colour per segment';
  o.push(`<text x="${x0}" y="${y}" font-size="11" fill="${esc(th.text)}">colour: ${esc(label)}</text>`);
  y += 16;
  if (legend && legend.label === 'contigs') {
   let x = x0;
   for (const [c, t, w] of [[legend.shared, 'in several contigs', 122], [legend.none, 'in none', 0]]) {
    o.push(`<rect x="${x}" y="${y - 7}" width="14" height="6" rx="3" fill="${c}"/><text x="${x + 19}" y="${y - 1}" font-size="10" fill="${esc(th.dim)}">${t}</text>`);
    x += w;
   }
   y += 16;
  }
 }
)PLASTR",
R"PLASTR( if (legend && legend.type === 'scale' && legend.note) {
 }
 if (highlightInfo) {
  o.push(`<rect x="${x0}" y="${y - 9}" width="22" height="9" rx="4" fill="none" stroke="${esc(th.sel)}" stroke-width="3" stroke-opacity="0.85"/>`);
  o.push(`<text x="${x0 + 28}" y="${y - 1}" font-size="10" fill="${esc(th.text)}">${esc(highlightInfo)}</text>`);
 }
 return o.join('');
}
const HALO = { fill: '#fcf1f5', line: '#d6336c', band: 0.15, width: 13, text: '#8a2846' };
function genomeDepth(segments) {
 const v = segments.filter((s) => s.depth !== null && !s.ring && s.length > 0).sort((a, b) => a.depth - b.depth);
 const half = v.reduce((x, s) => x + s.length, 0) / 2;
 let sum = 0;
 for (const s of v) { sum += s.length; if (sum >= half) return s.depth; }
 return null;
}
function plasmidHalo(g, R, plasmids, plasmidOf, ringOf, W, H, normal) {
 const s = R.view.scale, ox = W / 2 - R.view.cx * s, oy = H / 2 - R.view.cy * s;
 const under = [], over = [], at = new Map(), names = [];
 for (const seg of g.segments) {
  const pi = plasmidOf.get(seg.name);
  if (pi === undefined) continue;
  const pts = [];
  for (let i = 0; i < seg.k; i++) pts.push([g.px[seg.p0 + i] * s + ox, g.py[seg.p0 + i] * s + oy]);
  if (ringOf.has(seg.name)) {
   const cx = pts.reduce((x, q) => x + q[0], 0) / pts.length, cy = pts.reduce((x, q) => x + q[1], 0) / pts.length;
   const r = Math.hypot(pts[0][0] - cx, pts[0][1] - cy);
   under.push(`<circle cx="${num2(cx)}" cy="${num2(cy)}" r="${num2(r + 8)}" fill="${HALO.fill}"/>`);
   at.set(pi, { x: cx, y: cy, r });
   over.push(`<circle cx="${num2(cx)}" cy="${num2(cy)}" r="${num2(r)}" fill="none" stroke="${esc(R._segColour(seg.idx))}" stroke-width="${num2(R._widthPx(seg.idx))}"/>`);
  } else {
   under.push(`<path d="M${pts.map((q) => `${num2(q[0])} ${num2(q[1])}`).join('L')}" fill="none" stroke="${HALO.line}" stroke-opacity="${HALO.band}" stroke-width="${HALO.width}" stroke-linecap="round" stroke-linejoin="round"/>`);
   const old = at.get(pi);
   if (!old || seg.drawLen > old.len) at.set(pi, { x: pts[pts.length >> 1][0], y: pts[pts.length >> 1][1], r: 0, len: seg.drawLen });
  }
 }
 for (const p of [...plasmids].sort((x, y) => (y.closed - x.closed) || (y.length - x.length))) {
  const a = at.get(p.index);
  if (!a) continue;
  const kb = p.length >= 10000 ? `${(p.length / 1000).toFixed(1)} kb` : `${p.length.toLocaleString('en-US')} bp`;
  const times = p.depth && normal ? `, ${(p.depth / normal).toFixed(p.depth / normal < 10 ? 1 : 0)}x the genome's depth` : '';
  const head = `${p.plasmid ? 'plasmid' : 'ring'}${p.closed ? ', closed' : p.pieces > 1 ? ` in ${p.pieces} pieces` : ', open'}`;
  const w = Math.max(6.2 * kb.length, 5.1 * (head + times).length) / 2 + 4;
  const spot = (a.r ? [a.y + a.r + 26, a.y - a.r - 28] : [a.y - 16, a.y + 26])
   .map((y) => ({ l: a.x - w, r: a.x + w, t: y - 12, b: y + 18, y }))
   .find((q) => q.t > 0 && q.b < H && !names.some((n) => q.l < n.r && n.l < q.r && q.t < n.b && n.t < q.b));
  if (!spot) continue;
  names.push(spot);
  const y = spot.y;
  over.push(`<text x="${num2(a.x)}" y="${num2(y)}" font-size="12" font-weight="600" text-anchor="middle" fill="${HALO.text}" paint-order="stroke" stroke="#ffffff" stroke-width="3">${esc(kb)}</text>`);
  over.push(`<text x="${num2(a.x)}" y="${num2(y + 14)}" font-size="10" text-anchor="middle" fill="${esc(R.theme.dim)}" paint-order="stroke" stroke="#ffffff" stroke-width="3">${esc(head + times)}</text>`);
 }
 return { under: under.join('\n'), over: over.join('\n') };
}
function colourByContig(R, g, sel, known) {
 const shared = '#6b7480', none = '#c3cad3';
 const user = new Map(); // segment -> contig, or null when several use it
 const paths = known.paths || [];
 for (const p of paths) for (const st of p.steps) {
  const n = st.slice(0, -1);
  user.set(n, user.has(n) && user.get(n) !== p.name ? null : p.name);
 }
 for (const s of sel.segments) if (s.ring) user.set(s.name, s.name);
 const size = new Map();
 for (const s of sel.segments) { const c = user.get(s.name); if (c) size.set(c, (size.get(c) || 0) + s.length); }
 const order = [...size.keys()].sort((a, b) => size.get(b) - size.get(a) || (a < b ? -1 : 1));
 const at = new Map(order.map((c, i) => [c, i + 2]));
 R.setColourMode('uniform');
 R.colour.palette = [none, shared].concat(order.map((c, i) => hslToHex((i * 137.508 + 210) % 360, 62, [44, 58, 36][i % 3])));
 for (const s of g.segments) R.colour.segPal[s.idx] = !user.has(s.name) ? 0 : user.get(s.name) === null ? 1 : at.get(user.get(s.name));
 return { type: 'none', label: 'contigs', shared, none };
}
async function drawGfa(text, opts = {}) {
 const parsed = parseGfa(text);
 if (!parsed.segments.length) throw new Error('no S (segment) lines found; is this a GFA file?');
 return drawData(parsed, opts);
}
function drawData(data, opts = {}) {
 const o = { minLength: 0, maxNodes: 5000, colour: 'depth', highlight: new Set(), title: '',
  width: 1600, seed: 1, bridgeLabels: false, contigs: [], plasmids: true, ...opts };
 if (!COLOUR_MODES.includes(o.colour)) throw new Error(`unknown colour mode: ${o.colour}`);
 const realRandom = Math.random;
 Math.random = seededRandom(o.seed);
 try {
  const parsed = { ...data, segments: data.segments.map((x) => ({ component: 0, ref_hits: [], tags: {}, ...x })) };
  const total = parsed.segments.reduce((x, y) => x + y.length, 0);
  const known = o.plasmids ? markPlasmids(parsed, o.contigs) : { ...parsed, plasmids: [] };
  for (const x of known.segments) if (x.plasmid !== undefined) x.draw_scale = ringScale(known.plasmids[x.plasmid].length, total);
  const sel = selectSegments(known, { ...o, always: new Set(known.segments.filter((x) => x.plasmid !== undefined).map((x) => x.name)) });
  const stats = { segments_total: parsed.segments.length, segments_drawn: sel.segments.length,
   short_hidden: sel.nShort, capped_hidden: sel.nCapped, links_drawn: sel.links.length, links_bridged: sel.nBridged, links_tangle: sel.nTangle,
   highlighted_found: 0, highlighted_requested: o.highlight.size };
  const W = Math.max(400, Math.round(o.width));
  const Hg = Math.round(W * 0.625);
  const H = Hg + HEADER_PX + FOOTER_PX;
  assignComponents(sel.segments, sel.links);
  if (o.colour === 'gc') clampGc(sel.segments);
  const g = new GraphModel();
  g.setData({ segments: sel.segments, links: sel.links }, { keepPositions: false });
  g.seedPositions();
  g.updateBounds();
  const kept = o.keep && o.keep.px && o.keep.px.length === g.px.length ? o.keep : null;
  if (kept) {
   g.px.set(kept.px); g.py.set(kept.py);
   stats.layout_iterations = kept.iter;
  } else {
   const eng = new LayoutEngine();
   eng.init(g.toLayoutArrays());
   eng.begin('force', null, { ...DEFAULT_PARAMS });
   let r;
   do { r = eng.step(); } while (!r.done);
   g.px.set(eng.px);
   g.py.set(eng.py);
   stats.layout_iterations = eng.iter;
   if (o.keep) { o.keep.px = eng.px.slice(); o.keep.py = eng.py.slice(); o.keep.iter = eng.iter; }
  }
  const plasmidOf = new Map(sel.segments.filter((x) => x.plasmid !== undefined).map((x) => [x.name, x.plasmid]));
  const ringOf = new Set(sel.segments.filter((x) => x.ring).map((x) => x.name));
  const placed = arrange(g, { W, H: Hg, isRing: (x) => ringOf.has(x.name) });
  g.updateBounds();
  stats.components = g.components.length;
  stats.plasmids = known.plasmids.length;
  const canvas = { getContext: () => ({}), width: 0, height: 0,
   getBoundingClientRect: () => ({ width: W, height: Hg }) };
  const R = new Renderer(canvas, g);
  R.theme = { ...R.theme, canvasBg: '#ffffff', link: '#8a94a3', text: '#1b1f23', dim: '#5a636e',
   sel: '#e8590c', faint: '#b8c0cc' };
  R.opts.showScaleBar = true;
  R.opts.baseWidth = 8; // a little heavier than the screen default: static figures get shrunk
  R.opts.showArrows = false;
  R.opts.widthWithinLength = true;
  R.updateStyle();
  const mode = { depth: 'depth', gc: 'gc', contig: 'random', contigs: 'uniform', uniform: 'uniform' }[o.colour];
  const legend = { ...(o.colour === 'contigs' ? colourByContig(R, g, sel, known) : R.setColourMode(mode)),
   hasMissing: sel.segments.some((x) => (mode === 'gc' ? x.gc : x.depth) === null) };
  const found = [];
  for (const n of o.highlight) { const s = g.segmentByName(n); if (s) found.push(s.idx); }
  stats.highlighted_found = found.length;
  if (found.length) R.setSelection(found);
  R.view.cx = placed.cx; R.view.cy = placed.cy; R.view.scale = placed.scale;
  R.width = W; R.height = Hg;
  const strip = (x) => x.replace(/^<\?xml[^\n]*\n/, '')
   .replace(/^<svg[^\n]*\n/, '').replace(/<title>Plastr graph view<\/title>\n?/, '')
   .replace(/\n?<\/svg>\s*$/, '');
  const kinds = sel.links.map((l) => l.kind || 'real');
  let inner;
  if (g.links.length === kinds.length && kinds.some((k) => k !== 'real')) {
   const all = g.links;
   const lw = R._linkWidth(R.view.scale);
   const bridged = [];
   g.links = all.filter((_, i) => kinds[i] === 'real');
   inner = strip(R.toSVG({}));
   const styles = { bridge: { dash: `${num2(lw * 3)} ${num2(lw * 2.5)}`, op: 1 },
    tangle: { dash: `${num2(lw)} ${num2(lw * 2.5)}`, op: 0.7 } };
   for (const kind of ['bridge', 'tangle']) {
    const idx = all.map((l, i) => i).filter((i) => kinds[i] === kind);
    if (!idx.length) continue;
    g.links = idx.map((i) => all[i]);
    const m = /<path d="([^"]*)" fill="none" stroke="[^"]*" stroke-width="[^"]*" stroke-linecap="round"\/>/
     .exec(strip(R.toSVG({})));
    if (m) {
     const st = styles[kind];
     bridged.push(`<path d="${m[1]}" fill="none" stroke="${esc(R.theme.dim)}" stroke-width="${num2(Math.max(1.1, lw * 0.8))}" `
      + `stroke-dasharray="${st.dash}" stroke-opacity="${st.op}" stroke-linecap="butt"/>`);
    }
    if (o.bridgeLabels) {
     for (const i of idx) {
      const hid = sel.links[i].hidden;
      const q = R._linkGeom(all[i], R.view.scale);
      if (q.skip || !(hid > 0)) continue;
      bridged.push(`<text x="${num2((q.ax + q.bx) / 2)}" y="${num2((q.ay + q.by) / 2 - 2)}" font-size="8" `
       + `text-anchor="middle" fill="${esc(R.theme.dim)}">${hid >= 1000 ? (hid / 1000).toFixed(1) + ' kb' : hid + ' bp'}</text>`);
     }
    }
   }
   g.links = all;
   if (bridged.length) {
    const nl = inner.indexOf('\n');
    inner = nl < 0 ? inner + bridged.join('\n') : inner.slice(0, nl + 1) + bridged.join('\n') + '\n' + inner.slice(nl + 1);
   }
  } else {
   inner = strip(R.toSVG({}));
  }
  const halo = plasmidHalo(g, R, known.plasmids, plasmidOf, ringOf, W, Hg, genomeDepth(known.segments));
  const nlh = inner.indexOf('\n');
  if (halo.under) inner = nlh < 0 ? halo.under + inner : inner.slice(0, nlh + 1) + halo.under + '\n' + inner.slice(nlh + 1);
  inner += '\n' + halo.over;
  const notes = [`${stats.segments_drawn} segments, ${stats.links_drawn} links, ${stats.components} components`];
  if (stats.short_hidden) notes.push(`${stats.short_hidden} short segments hidden (< ${o.minLength} bp)`);
  if (stats.links_bridged) {
   const nb = stats.links_bridged - stats.links_tangle;
   notes.push(`${nb} dashed links run through hidden segments`
    + (stats.links_tangle ? `; ${stats.links_tangle} dotted links cross repeat tangles (shortest chains that keep the graph connected)` : ''));
  }
  if (stats.capped_hidden) notes.push(`the ${stats.segments_drawn.toLocaleString('en-US')} longest of ${(stats.segments_total + (o.leftOut || 0)).toLocaleString('en-US')} segments are drawn`);
  const th = R.theme;
  if (known.plasmids.length) notes.push('the highlighted molecules are drawn larger than to scale');
  const hlInfo = o.highlight.size
   ? `highlighted: ${stats.highlighted_found} of ${stats.highlighted_requested} ids` : '';
  const svg = [
   '<?xml version="1.0" encoding="UTF-8"?>',
   `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="system-ui, sans-serif">`,
   `<title>${esc(o.title || 'Assembly graph')}</title>`,
   `<rect x="0" y="0" width="${W}" height="${H}" fill="#ffffff"/>`,
)PLASTR",
R"PLASTR(   `<text x="12" y="24" font-size="16" font-weight="600" fill="${esc(th.text)}">${esc(o.title || 'Assembly graph')}</text>`,
   `<text x="12" y="44" font-size="11" fill="${esc(th.dim)}">${esc(notes.join('; '))}</text>`,
   legendSvg(legend, th, W, hlInfo),
   known.plasmids.length ? `<rect x="${Math.max(W - 250, W * 0.5) - 140}" y="14" width="22" height="10" rx="5" fill="${HALO.line}" fill-opacity="${HALO.band}"/><text x="${Math.max(W - 250, W * 0.5) - 112}" y="23" font-size="11" fill="${esc(th.text)}">${known.plasmids.every((p) => p.plasmid) ? 'plasmid' : known.plasmids.some((p) => p.plasmid) ? 'plasmid or closed ring' : 'closed ring'}</text>` : '',
   `<clipPath id="plot"><rect x="0" y="0" width="${W}" height="${Hg}"/></clipPath>`,
   `<g transform="translate(0,${HEADER_PX})" clip-path="url(#plot)">`,
   inner,
   '</g>',
   `<text x="${W - 10}" y="${H - 7}" font-size="10" text-anchor="end" fill="${esc(th.dim)}">drawn with Plastr; layout seed ${o.seed}</text>`,
   '</svg>', '',
  ].join('\n');
  return { svg: legacyColours(svg), stats };
 } finally {
  Math.random = realRandom;
 }
}
return { STUBS, COLOUR_MODES, seededRandom, parseGfa, parseIds, selectSegments, bridgeLinks, assignComponents, hslToHex, clampGc, HALO, genomeDepth, drawGfa, drawData };
})();
STUB = m5.STUBS;
return { drawData: m5.drawData, drawGfa: m5.drawGfa, COLOUR_MODES: m5.COLOUR_MODES };
})();
)PLASTR",

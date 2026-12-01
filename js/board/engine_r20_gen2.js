/* engine_r20_gen2.js: mechanism builders, part 2 of 5 (see engine_r20_gen.js). */
(function (root) {
'use strict';
const G = root.R20G; if (!G) return;
const { C, E, R7, BL, el, Mech, wrap, key, deprot, M, put, fin, allArrowed, raw, addSp, AR, addW, addOH, addMetal, hydrolyseCN } = G;
/* ---------- Kornblum needs DMSO as the oxidant: with NaCN / NaN3 / NaI / alkoxides DMSO is only the solvent (SN2 wins) ---------- */
(() => { const r = E.REC.find(x => x.id === 'kornblum41'); if (!r) return; const t0 = r.test; r.test = function (c, all, k) { if (/NaCN|KCN|CN⁻|CN-|NaN3|N₃⁻|NaI\b|KI\b|NaSH|NaOEt|NaOMe|NaSR|RS⁻/i.test(String((c && c.raw) || ''))) return false; return t0.call(this, c, all, k); }; })();
/* ================= generic post-pass ================= */
const heavy = m => [...m.atoms.values()].filter(a => a.el !== 'H').map(a => a.id);
function sdiff(L, R) {
  const hl = heavy(L), hr = new Set(heavy(R)); if (hl.length !== hr.size) return null;
  for (const id of hl) if (!hr.has(id) || el(L, id) !== el(R, id)) return null;
  const dH = new Map(), dQ = new Map(), dB = [];
  for (const id of hl) { const a = L.atoms.get(id), b = R.atoms.get(id); if ((a.rad || 0) !== (b.rad || 0)) return null; const h = E.hTot(R, id) - E.hTot(L, id); if (h) dH.set(id, h); const q = (b.chg || 0) - (a.chg || 0); if (q) dQ.set(id, q); }
  const seen = new Set();
  for (const b of L.bonds.values()) { if (el(L, b.a) === 'H' || el(L, b.b) === 'H') continue; seen.add(C.key(b.a, b.b)); const r = R.bondBetween(b.a, b.b); const d = (r ? r.o : 0) - b.o; if (d) dB.push({ a: b.a, b: b.b, d }); }
  for (const b of R.bonds.values()) { if (el(R, b.a) === 'H' || el(R, b.b) === 'H') continue; if (!seen.has(C.key(b.a, b.b))) dB.push({ a: b.a, b: b.b, d: b.o }); }
  if (dB.some(x => Math.abs(x.d) !== 1) || dB.length > 8) return null;
  /* only pi changes (1<->2, 2<->3): a sigma bond made or broken is a real reaction step, not a tautomer / resonance / proton shift */
  for (const x of dB) { const l = L.bondBetween(x.a, x.b), r = R.bondBetween(x.a, x.b); if (!l || !r) return null; }
  return { dH, dQ, dB };
}
/* alternating path s..t using every changed bond once, first bond sign `first` */
function altPath(dB, s, t, first) {
  const adj = new Map(); for (const x of dB) for (const [u, v] of [[x.a, x.b], [x.b, x.a]]) { if (!adj.has(u)) adj.set(u, []); adj.get(u).push({ v, d: x.d, x }); }
  const used = new Set(), path = [s];
  const dfs = (u, sg) => { if (used.size === dB.length) return u === t; for (const e of adj.get(u) || []) { if (used.has(e.x) || Math.sign(e.d) !== sg) continue; used.add(e.x); path.push(e.v); if (dfs(e.v, -sg)) return true; used.delete(e.x); path.pop(); } return false; };
  return dfs(s, first) ? path.slice() : null;
}
/* arrows pushing electrons from `src` into bond p0-p1, then each decreasing bond into the next increasing bond / last atom */
function flow(path, src) { const ar = [[src, [path[0], path[1]]]]; for (let i = 1; i + 1 < path.length; i += 2) ar.push([[path[i], path[i + 1]], i + 2 < path.length ? [path[i + 1], path[i + 2]] : [path[i + 1]]]); return ar; }
const kSub = (m, R) => { const want = new Set(heavy(R)); const ids = []; for (const a of m.atoms.values()) { if (a.el !== 'H') { if (want.has(a.id)) ids.push(a.id); } else { const n = m.nbrs(a.id); if (n.length === 1 && want.has(n[0])) ids.push(a.id); } } try { return key(m.sub(ids)); } catch (e) { return null; } };
const valid = steps => steps.every(s => { try { return C.isValid(s.L) && C.isValid(s.R); } catch (e) { return false; } });
function medium(st, c) { const t = (st.text || '') + ' ' + (st.cond || []).join(' ') + ' ' + raw(c); if (/OH⁻|OH-|NaOH|KOH|alkali|base|NaOEt|OEt⁻|NaNH2|NH₂⁻|phenoxide|enolate/i.test(t) && !/H₃O⁺|H3O\+|acid|H₂SO₄|H2SO4|HCl/i.test(t)) return 'base'; if (/H⁺|H\+|H₃O⁺|H3O\+|acid|H₂SO₄|H2SO4|HCl|HBr/i.test(t)) return 'acid'; return 'neutral'; }
const HX = new Set(['O', 'N', 'S']);
/* candidate re-drawings of one arrowless step; each returns steps or null */
function tryTautomer(st, d, med) {
  const lost = [...d.dH].filter(([, v]) => v === -1).map(([k]) => k), gain = [...d.dH].filter(([, v]) => v === 1).map(([k]) => k);
  if (d.dH.size !== 2 || lost.length !== 1 || gain.length !== 1 || d.dQ.size) return null;
  const a = lost[0], c = gain[0]; const path = altPath(d.dB, a, c, 1); if (!path || (path.length - 1) % 2) return null;
  const routes = med === 'acid' ? ['acid', 'base'] : ['base', 'acid'];
  for (const rt of routes) { try {
    const mech = new Mech(st.L); const ce = el(mech.m, c);
    if (rt === 'base') {
      const ha = mech.H(a); if (ha == null) continue; const b = put(mech, med === 'base' ? '[OH-]' : 'O', ha, x => x.el === 'O'); if (!b) continue;
      mech.step([[[b.at], [b.at, ha]]].concat(flow(path, [ha, a])), `${med === 'base' ? 'OH⁻' : 'A base (water)'} removes the H⁺ from ${el(mech.m, a)}; the electrons move along the conjugated chain onto ${ce} (anion).`, st.cond || []);
      mech.dropFrag(b.at);
      const pr = addSp(mech, med === 'base' ? '[H]O' : '[H][OH2+]', c); if (!pr) continue; const po = pr.O;
      mech.step([[[c], [c, pr.at]], [[pr.at, po], [po]]], `${ce} picks up H⁺ from ${med === 'base' ? 'water' : 'H₃O⁺'}: the tautomer.`, st.cond || []); mech.dropFrag(po);
    } else {
      if (HX.has(ce)) { const pr = addSp(mech, '[H][OH2+]', c); if (!pr) continue; const po = pr.O; mech.step([[[c], [c, pr.at]], [[pr.at, po], [po]]], `H⁺ adds to the ${ce} lone pair first.`, st.cond || []); mech.dropFrag(po);
        const ha = mech.H(a); if (ha == null) continue; const b = put(mech, 'O', ha, x => x.el === 'O'); mech.step([[[b.at], [b.at, ha]]].concat(flow(path, [ha, a])), `Water removes the H⁺ from ${el(mech.m, a)}; the electrons flow along the chain and neutralise ${ce}⁺.`, st.cond || []); mech.dropFrag(b.at);
      } else { const p1 = path[path.length - 2]; const pr = addSp(mech, '[H][OH2+]', c); if (!pr) continue; const po = pr.O; mech.step([[[p1, c], [c, pr.at]], [[pr.at, po], [po]]], 'The C=C π bond takes H⁺ (cation on the next atom).', st.cond || []); mech.dropFrag(po);
        const ha = mech.H(a); if (ha == null) continue; const b = put(mech, 'O', ha, x => x.el === 'O'); mech.step([[[b.at], [b.at, ha]]].concat(flow(path.slice(0, -1), [ha, a])), `Water removes the H⁺ from ${el(mech.m, a)}; its electrons cancel the positive charge.`, st.cond || []); mech.dropFrag(b.at); }
    }
    if (root.__convDbg) console.log('TAUT', rt, kSub(mech.m, st.R), key(st.R), valid(mech.steps));
    if (kSub(mech.m, st.R) === key(st.R) && valid(mech.steps)) return mech.steps;
  } catch (e) { if (root.__convDbg) console.log('TAUT threw', rt, e.message, String(e.stack).split('\n')[1]); } }
  return null;
}
function tryResonance(st, d) {
  if (d.dH.size || !d.dB.length) return null; const ids = [...new Set(d.dB.flatMap(x => [x.a, x.b]))];
  for (const s of ids) for (const t of ids) { if (s === t) continue; for (const first of [1, -1]) { try {
    const path = altPath(d.dB, s, t, first); if (!path) continue;
    const ar = first === 1 ? flow(path, [s]) : (() => { const r = []; for (let i = 0; i + 1 < path.length; i += 2) r.push([[path[i], path[i + 1]], i + 2 < path.length ? [path[i + 1], path[i + 2]] : [path[i + 1]]]); return r; })();
    const mech = new Mech(st.L); mech.step(ar, st.text || 'Electrons move along the conjugated system (resonance).', st.cond || []);
    if (kSub(mech.m, st.R) === key(st.R) && valid(mech.steps)) return mech.steps; } catch (e) { } } }
  return null;
}
function tryProton(st, d, med) {
  if (d.dB.length || !d.dH.size || d.dH.size > 3) return null;
  for (const [id, v] of d.dH) if (Math.abs(v) !== 1 || (d.dQ.get(id) || 0) !== v) return null;
  if ([...d.dQ.keys()].some(id => !d.dH.has(id))) return null;
  try { const mech = new Mech(st.L);
    for (const [id, v] of [...d.dH].sort((p, q) => p[1] - q[1])) { const xe = el(mech.m, id);
      if (v === -1) { const ok = deprot(mech, id, `${med === 'acid' ? 'Water' : 'The base'} removes the H⁺ from ${xe}.`, med === 'base' ? '[OH-]' : 'O', null, st.cond || []); if (!ok) return null; }
      else { const pr = addSp(mech, med === 'base' ? '[H]O' : '[H][OH2+]', id); if (!pr) return null; const po = pr.O; mech.step([[[id], [id, pr.at]], [[pr.at, po], [po]]], `${xe} picks up H⁺ from ${med === 'base' ? 'water' : 'H₃O⁺'}.`, st.cond || []); mech.dropFrag(po); } }
    if (kSub(mech.m, st.R) === key(st.R) && valid(mech.steps)) return mech.steps; } catch (e) { }
  return null;
}
function convert(st, c) {
  if ((st.arrows || []).length || !st.R || !st.L || /^Work-up/.test(st.text || '')) return null;
  const d = sdiff(st.L, st.R); if (!d) return null; const med = medium(st, c);
  const out = tryTautomer(st, d, med) || tryResonance(st, d) || tryProton(st, d, med);
  if (out && st.text) out[out.length - 1].text = out[out.length - 1].text + ' ' + st.text.replace(/^(Tautomerism|Keto–enol tautomerism)[^:]*:\s*/i, '');
  return out;
}
/* ---------- specific step converters (used by the post-pass when the generic ones fail) ----------
   middle steps may only add spectators (dropped again); the LAST step of a recipe may add atoms and returns its own product */
const fragKey = (m, id) => { try { return key(E.cleanProduct(m, E.fragIds(m, id))); } catch (e) { return null; } };
function mainKeyR(R, id) { return fragKey(R, id); }
const SPEC = [];
/* ArN2+ + Cu(I): single electron transfer to the terminal N (fishhook), the N≡N π pair moves to the inner N */
SPEC.push({ last: false, run(st) { const L = st.L, R = st.R; const q = M(L, '[NX1]#[N+]c')[0]; if (!q) return null; const [nt, na] = q; if (!R.atoms.has(nt) || !(R.atoms.get(nt).rad)) return null;
  const mech = new Mech(L); const cu = addMetal(mech, '[Cu+]', nt); mech.step([[[cu], [nt], 1], [[na, nt], [na]]], 'Cu(I) gives one electron to the terminal N (fishhook; Cu⁺ → Cu²⁺); one N≡N π pair moves onto the inner N: the diazenyl radical Ar–N=N•.', st.cond || []); mech.dropFrag(cu);
  return kSub(mech.m, R) === key(R) ? { steps: mech.steps } : null; } });
/* imine (or iminium) -> carbonyl in water/acid */
SPEC.push({ last: true, run(st) { const L = st.L, R = st.R; for (const [cc, nn] of M(L, '[CX3]=[NX2]')) { if ((R.atoms.has(nn) && el(R, nn) === 'N') || !R.atoms.has(cc) || !R.nbrs(cc).some(n => el(R, n) === 'O' && R.bondBetween(cc, n).o === 2)) continue;
  const mech = new Mech(L); if (!hydrolyseCN(mech, cc, nn)) return null; const k = fragKey(mech.m, cc); if (k !== mainKeyR(R, cc)) return null; return { steps: mech.steps, product: E.cleanProduct(mech.m, E.fragIds(mech.m, cc)) }; } return null; } });
/* hydroboration follow-ups: R–B + AcOH (protonolysis), + X2/base (halide), + NH2Cl (amine) */
SPEC.push({ last: true, run(st, c) { const L = st.L, R = st.R; const cb = M(L, '[CX4][BX3]')[0]; if (!cb) return null; const [cc, bb] = cb; if ((R.atoms.has(bb) && el(R, bb) === 'B') || !R.atoms.has(cc)) return null;
  const t = (st.text || '') + ' ' + raw(c); const mech = new Mech(L); const nX = R.nbrs(cc).find(n => el(R, n) !== 'H' && (!L.atoms.has(n) || el(L, n) !== el(R, n))); const xe = nX != null ? el(R, nX) : 'H';
  if (xe === 'H' && /AcOH|CH3COOH|CH₃COOH|acetic|carboxylic|RCOOH/i.test(t)) {
    const map = mech.add('CC(=O)O', bb, { att: 3, dist: 1.8 * BL }); const c1 = map.get(2), o2 = map.get(3), o1 = map.get(4); const h = mech.H(o1); if (h == null) return null;
    mech.step([[[o2], [o2, bb]], [[cc, bb], [cc, h]], [[h, o1], [o1, c1]], [[c1, o2], [o2]]], 'Six-membered cyclic TS: the C=O oxygen of CH₃COOH binds boron while the C–B bond takes the O–H proton: C–H forms with retention (protonolysis).', ['CH₃COOH']); mech.dropFrag(bb);
  } else if (['Cl', 'Br', 'I'].includes(xe)) {
    const ob = addOH(mech, bb); mech.step([[[ob], [ob, bb]]], 'The base (OH⁻/MeO⁻) adds to boron: a borate "ate" complex, which makes the C–B bond more nucleophilic.', ['base']);
    const map = mech.add(xe + xe, cc, { att: 1, dist: 1.8 * BL }); const x1 = map.get(1), x2 = map.get(2);
    mech.step([[[cc, bb], [cc, x1]], [[x1, x2], [x2]]], `The C–B bond electrons attack ${xe}₂ and ${xe}⁻ leaves: R–${xe}.`, [xe + '₂']); mech.dropFrag(bb); mech.dropFrag(x2);
  } else if (xe === 'N') {
    const map = mech.add('NCl', bb, { att: 1, dist: 1.8 * BL }); const n = map.get(1), cl = map.get(2);
    mech.step([[[n], [n, bb]]], 'The N lone pair of NH₂Cl adds to boron.', ['NH₂Cl']);
    mech.step([[[cc, bb], [cc, n]], [[n, cl], [cl]]], 'The alkyl group shifts from B to N (retention) as Cl⁻ leaves.'); mech.dropFrag(cl);
    const w = addW(mech, bb); mech.step([[[w], [w, bb]], [[bb, n], [n]]], 'Water attacks boron and the B–N bond breaks: the free amine R–NH₂.', ['H₂O']); mech.dropFrag(bb);
  } else return null;
  const k = fragKey(mech.m, cc); if (k !== mainKeyR(R, cc)) return null; return { steps: mech.steps, product: E.cleanProduct(mech.m, E.fragIds(mech.m, cc)) }; } });
/* carboxylic acid (or its ammonium salt) + NH3 on heating -> amide / cyclic imide */
function amideStep(mech, n, cc, od, os) {
  mech.step([[[n], [n, cc]], [[cc, od], [od]]], 'The N lone pair attacks the acyl carbon: tetrahedral intermediate.', ['Δ']);
  const hn = mech.H(n); if (hn == null) return false; mech.step([[[od], [od, hn]], [[hn, n], [n]]], 'Proton transfer from N⁺–H to O⁻.');
  const s = addSp(mech, '[H][NH3+]', os); const sn = s.ids.find(i => el(mech.m, i) === 'N'); mech.step([[[os], [os, s.H]], [[s.H, sn], [sn]]], 'NH₄⁺ protonates the OH: it can leave as water.'); mech.dropFrag(sn);
  mech.step([[[od], [od, cc]], [[cc, os], [os]]], 'The C=O re-forms and water leaves.'); mech.dropFrag(os);
  return deprot(mech, od, 'NH₃ takes the proton off the O: the amide.', 'N');
}
SPEC.push({ last: true, run(st) { const L = st.L, R = st.R; const sites = M(L, '[CX3](=[OX1])[OX1-,OX2H1]').filter(([cc]) => R.atoms.has(cc) && R.nbrs(cc).some(n => el(R, n) === 'N')); if (!sites.length) return null;
  const mech = new Mech(L); let n = null;
  for (const [cc, od, os] of sites.sort((p, q) => (L.atoms.get(q[2]).chg || 0) - (L.atoms.get(p[2]).chg || 0))) {
    const odd = mech.m.bondBetween(cc, od) && mech.m.bondBetween(cc, od).o === 2 ? od : os, oss = odd === od ? os : od;
    if ((mech.m.atoms.get(oss).chg || 0) < 0) { const s = addSp(mech, '[H][NH3+]', oss); const sn = s.ids.find(i => el(mech.m, i) === 'N'); mech.step([[[oss], [oss, s.H]], [[s.H, sn], [sn]]], 'On strong heating NH₄⁺ gives its proton back: free acid + NH₃.', ['Δ']); n = n == null ? sn : n; }
    if (n == null) { const s = addSp(mech, '[H][NH3+]', cc); n = s.ids.find(i => el(mech.m, i) === 'N'); mech.step([[[oss], [oss, s.H]], [[s.H, n], [n]]], 'Proton exchange: the acid and NH₃.', ['Δ']); }
    if (!amideStep(mech, n, cc, odd, oss)) return null;
  }
  const c0 = sites[0][0]; const k = fragKey(mech.m, c0); if (k !== mainKeyR(R, c0)) return null; return { steps: mech.steps, product: E.cleanProduct(mech.m, E.fragIds(mech.m, c0)) }; } });
/* "the same substitution again" on an aromatic ring: each extra Br / Cl / NO2 gets its own attack + loss of H+ */
SPEC.push({ last: true, run(st) { const L = st.L, R = st.R; const ar = AR(L); const sites = [];
  for (const c0 of ar) { if (!R.atoms.has(c0)) continue; const g = R.nbrs(c0).find(n => el(R, n) !== 'H' && (!L.atoms.has(n) || !L.bondBetween(c0, n))); if (g == null) continue; const ge = el(R, g); const nO = R.nbrs(g).filter(n => el(R, n) === 'O').length; const kind = ge === 'N' && nO === 2 ? 'NO2' : ['Br', 'Cl', 'I'].includes(ge) ? ge : null; if (!kind) return null; sites.push([c0, kind]); }
  if (!sites.length) return null; const mech = new Mech(L);
  for (const [c0, kind] of sites) { const nb = mech.m.nbrs(c0).find(n => ar.has(n) && mech.m.bondBetween(c0, n).o === 2); if (nb == null) return null;
    if (kind === 'NO2') { const map = mech.add('O=[N+]=O', c0, { att: 2, dist: 1.8 * BL }); const nN = map.get(2), o1 = map.get(1); mech.step([[[c0, nb], [c0, nN]], [[nN, o1], [o1]]], 'The ring π bond attacks NO₂⁺ (nitronium ion): arenium ion.', ['HNO₃']); }
    else { const map = mech.add(kind + kind, c0, { att: 1, dist: 1.8 * BL }); const x1 = map.get(1), x2 = map.get(2); mech.step([[[c0, nb], [c0, x1]], [[x1, x2], [x2]]], `The activated ring attacks ${kind}₂ at the next free ortho/para carbon; ${kind}⁻ leaves (arenium ion).`, [kind + '₂']); mech.dropFrag(x2); }
    const h = mech.H(c0); if (h == null) return null; const w = addW(mech, h); mech.step([[[w], [w, h]], [[h, c0], [c0, nb]]], 'Water removes the H⁺ from that carbon: the ring is aromatic again.'); mech.dropFrag(w); }
  const k = fragKey(mech.m, sites[0][0]); if (k !== mainKeyR(R, sites[0][0])) return null; return { steps: mech.steps, product: E.cleanProduct(mech.m, E.fragIds(mech.m, sites[0][0])) }; } });

/* ---------- run 42c builders ---------- */
const endsOn = o => { const st = (o.steps || []).filter(x => x.R); const last = st[st.length - 1]; if (!last) return false; const want = key(o.product); return last.R.frags().some(f => { try { return key(E.cleanProduct(last.R, f)) === want; } catch (e) { return false; } }); };
const WX = (id, build) => wrap(id, (m, o, c, all, k) => (allArrowed(o) && endsOn(o)) ? null : build(m, o, c, all, k));
const pickFrag = (m, P) => { const want = key(P); for (const f of m.frags()) { try { const p = E.cleanProduct(m, f); if (key(p) === want) return p; } catch (e) { } } return null; };
const mkDbl = (m, a, b) => { try { return R7.makeDouble(m, a, b); } catch (e) { return false; } };
/* conjugated diene + X2 / HX: 1,2 or 1,4 exactly as the reported product says */
WX('diene_add', (m, o, c) => {
  const P = o.product; const hx = c.has('HBr') || c.has('HCl') || c.has('HI'); const X = c.has('Br2') || c.has('HBr') ? 'Br' : c.has('Cl2') || c.has('HCl') ? 'Cl' : c.has('HI') ? 'I' : null; if (!X) return null;
  const xOn = id => P.atoms.has(id) && P.nbrs(id).some(n => el(P, n) === X);
  const ds = M(m, '[CX3]=[CX3][CX3]=[CX3]'); for (const [a, b, cc, d] of ds.concat(ds.map(q => q.slice().reverse()))) {
    if (!P.atoms.has(a) || !P.atoms.has(b) || !P.atoms.has(cc) || !P.atoms.has(d)) continue; const pb = P.bondBetween(b, cc); const p14 = !!(pb && pb.o === 2); const mech = new Mech(m);
    if (!hx) { if (!xOn(a) || !(p14 ? xOn(d) : xOn(b))) continue; const g = mech.add(X + X, a, { dist: 1.7 * BL }); const x1 = g.get(1), x2 = g.get(2);
      mech.step([[[a, b], [a, x1]], [[x1, x2], [x2]]], `The end C=C attacks ${X}₂: ${X}⁻ leaves and the cation sits on C2, where it is allylic (shared with C4).`, [X + '₂']);
      if (p14) { mech.step([[[cc, d], [b, cc]]], 'Resonance: the C3=C4 π pair shifts to C2–C3, so the positive charge is now on C4.'); mech.step([[[x2], [x2, d]]], `${X}⁻ attacks C4: the 1,4-adduct (thermodynamic product, more substituted internal C=C).`); }
      else mech.step([[[x2], [x2, b]]], `${X}⁻ attacks C2: the 1,2-adduct (kinetic product, low temperature).`);
    } else { if (!(E.hTot(P, a) > E.hTot(m, a))) continue; const xs = p14 ? d : b; if (!xOn(xs)) continue; const s = addSp(mech, '[H]' + X, a); const xx = s.ids.find(i => el(mech.m, i) === X);
      mech.step([[[a, b], [a, s.H]], [[s.H, xx], [xx]]], 'H⁺ adds to the end carbon so the cation is allylic (on C2, shared with C4).', ['H' + X]);
      if (p14) { mech.step([[[cc, d], [b, cc]]], 'Resonance: the positive charge moves to C4.'); mech.step([[[xx], [xx, d]]], `${X}⁻ attacks C4: the 1,4-adduct (thermodynamic).`); }
      else mech.step([[[xx], [xx, b]]], `${X}⁻ attacks C2: the 1,2-adduct (kinetic).`); }
    const f = fin(mech, o); if (key(f.product) === key(P)) return f; }
  return null;
});
Object.assign(G, { heavy, sdiff, altPath, flow, kSub, valid, medium, HX, tryTautomer, tryResonance, tryProton, convert, fragKey, mainKeyR, SPEC, amideStep, endsOn, WX, pickFrag, mkDbl });
})(typeof window !== 'undefined' ? window : globalThis);

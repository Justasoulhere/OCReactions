/* engine_r20_gen3.js: mechanism builders, part 3 of 5 (see engine_r20_gen.js). */
(function (root) {
'use strict';
const G = root.R20G; if (!G) return;
const { C, E, BL, el, Mech, key, M, fin, W, raw, addSp, AR, addW, addOH, addMetal, pX, dW, dOH, SPEC, WX, pickFrag, mkDbl } = G;
/* benzyne: elimination, then NH2- adds to the carbon that carries N in the reported product */
WX('benzyne', (m, o) => {
  const P = o.product; const nOn = id => P.atoms.has(id) && P.nbrs(id).some(n => el(P, n) === 'N' && !(m.atoms.has(n) && el(m, n) === 'N'));
  for (const [cx, xx] of M(m, '[c][Cl,Br,I]')) for (const ch of m.nbrs(cx).filter(n => AR(m).has(n) && E.hTot(m, n) > 0)) {
    for (const cn of [ch, cx]) { const cc = cn === ch ? cx : ch;
    const t = m.clone(); if (!mkDbl(t, cx, ch)) continue; const mech = new Mech(t); const h = mech.H(ch); if (h == null) continue; const b1 = mech.add('[NH2-]', h, { dist: 1.45 * BL }).get(1);
    mech.step([[[b1], [b1, h]], [[h, ch], [ch, cx]], [[cx, xx], [xx]]], 'NH₂⁻ removes the H next to the halogen; those C–H electrons make a second π bond as X⁻ leaves: benzyne.', ['NaNH₂']); mech.dropFrag(b1); mech.dropFrag(xx);
    const b2 = mech.add('[NH2-]', cn, { dist: 1.6 * BL }).get(1);
    mech.step([[[b2], [b2, cn]], [[cn, cc], [cc]]], 'NH₂⁻ adds to the benzyne carbon that leaves the new carbanion best placed (next to a –I group, away from an alkyl group).', ['NH₃']);
    const s = addSp(mech, '[H][NH2]', cc); const nn = s.ids.find(i => el(mech.m, i) === 'N'); mech.step([[[cc], [cc, s.H]], [[s.H, nn], [nn]]], 'The aryl anion takes H⁺ from NH₃ (NH₂⁻ is regenerated).', ['NH₃']); mech.dropFrag(nn);
    const f = fin(mech, o); if (key(f.product) === key(P)) return f; } }
  return null;
});
/* alkyne + Na / liq. NH3: SET, protonation, SET (pairing), protonation -> trans alkene */
W('h2', (m, o, c) => {
  if (!c.has('Na/NH3')) return null; const q = M(m, '[CX2]#[CX2]')[0]; if (!q) return null; const [a, b] = q; const mech = new Mech(m);
  const na1 = addMetal(mech, '[Na]', a, 1); mech.step([[[na1], [a], 1], [[a, b], [b]]], 'Na gives one electron (fishhook) to the C≡C: a radical anion (radical on one carbon, carbanion on the other).', ['Na', 'liq. NH₃']); mech.dropFrag(na1);
  const s1 = addSp(mech, '[H][NH2]', b); const n1 = s1.ids.find(i => el(mech.m, i) === 'N'); mech.step([[[b], [b, s1.H]], [[s1.H, n1], [n1]]], 'The carbanion takes H⁺ from NH₃: a vinyl radical, which settles in the trans shape (the R groups far apart).', ['NH₃']); mech.dropFrag(n1);
  const na2 = addMetal(mech, '[Na]', a, 1); mech.step([[[na2], [a], 2]], 'A second Na gives its electron to the radical carbon, pairing it: the trans vinyl anion.', ['Na']); mech.dropFrag(na2);
  const s2 = addSp(mech, '[H][NH2]', a); const n2 = s2.ids.find(i => el(mech.m, i) === 'N'); mech.step([[[a], [a, s2.H]], [[s2.H, n2], [n2]]], 'The vinyl anion takes H⁺ from NH₃: the trans (E) alkene.', ['NH₃']); mech.dropFrag(n2);
  return fin(mech, o);
});
/* Birch: SET, protonation by EtOH, radical shift, SET (pairing), protonation -> 1,4-diene */
W('birch', (m, o) => {
  const P = o.product; const ar = [...AR(m)]; const gain = ar.filter(id => P.atoms.has(id) && E.hTot(P, id) > E.hTot(m, id)); if (gain.length !== 2) return null;
  for (const [c1, c4] of [gain, gain.slice().reverse()]) { const ring = C.rings(m, 6).find(r => r.includes(c1) && r.includes(c4)); if (!ring) continue; const i = ring.indexOf(c1); const R6 = [0, 1, 2, 3, 4, 5].map(k => ring[(i + k) % 6]); if (R6[3] !== c4) continue;
    for (const dir of [R6, [R6[0], R6[5], R6[4], R6[3], R6[2], R6[1]]]) { const [a1, a2, a3, a4] = dir; const t = m.clone(); if (!mkDbl(t, a1, a2)) continue; if (!(t.bondBetween(a3, a4) && t.bondBetween(a3, a4).o === 2)) continue;
      const mech = new Mech(t); const na = addMetal(mech, '[Na]', a2, 1); mech.step([[[na], [a2], 1], [[a1, a2], [a1]]], 'Na gives one electron to the ring (fishhook): the radical anion.', ['Na', 'liq. NH₃']); mech.dropFrag(na);
      const e1 = addSp(mech, '[H]OCC', a1); mech.step([[[a1], [a1, e1.H]], [[e1.H, e1.O], [e1.O]]], 'Ethanol protonates the carbanion carbon.', ['EtOH']); mech.dropFrag(e1.O);
      mech.step([[[a2], [a2, a3], 1], [[a3, a4], [a2, a3], 1], [[a3, a4], [a4], 1]], 'The radical is delocalised: drawn here on the carbon para to the new CH₂.');
      const na2 = addMetal(mech, '[Na]', a4, 1); mech.step([[[na2], [a4], 2]], 'A second electron pairs with the radical: a carbanion para to the CH₂.', ['Na']); mech.dropFrag(na2);
      const e2 = addSp(mech, '[H]OCC', a4); mech.step([[[a4], [a4, e2.H]], [[e2.H, e2.O], [e2.O]]], 'Ethanol protonates it: the non-conjugated 1,4-cyclohexadiene.', ['EtOH']); mech.dropFrag(e2.O);
      const f = fin(mech, o); if (key(f.product) === key(P)) return f; } }
  return null;
});
/* Clemmensen (Zn-Hg, conc. HCl): surface organozinc picture */
W('wolff', (m, o, c) => {
  if (!/Zn|Clemmensen/i.test(raw(c))) return null; const P = o.product; const q = M(m, '[CX3]=[OX1]').find(([cc]) => P.atoms.has(cc) && !P.nbrs(cc).some(n => el(P, n) === 'O')); if (!q) return null; const [cc, oo] = q;
  const mech = new Mech(m); pX(mech, oo, 'Conc. HCl protonates the C=O oxygen.', ['HCl']);
  const z1 = addMetal(mech, '[Zn]', cc, 0); mech.step([[[z1], [z1, cc]], [[cc, oo], [oo]]], 'The zinc surface gives an electron pair to the carbonyl carbon: a C–Zn bond (C=O⁺H becomes C–OH).', ['Zn(Hg)']);
  pX(mech, oo, 'The OH is protonated: it can leave as water.', ['HCl']);
  const z2 = addMetal(mech, '[Zn]', cc, 0); mech.step([[[z2], [z2, cc]], [[cc, oo], [oo]]], 'A second zinc gives a pair to carbon as water leaves (organozinc / zinc carbenoid).', ['Zn(Hg)']); mech.dropFrag(oo);
  const s1 = addSp(mech, '[H][OH2+]', cc); mech.step([[[cc, z1], [cc, s1.H]], [[s1.H, s1.O], [s1.O]]], 'H⁺ cleaves one C–Zn bond (Zn²⁺ goes into solution).', ['HCl']); mech.dropFrag(z1); mech.dropFrag(s1.O);
  const s2 = addSp(mech, '[H][OH2+]', cc); mech.step([[[cc, z2], [cc, s2.H]], [[s2.H, s2.O], [s2.O]]], 'H⁺ cleaves the second C–Zn bond: C=O has become CH₂. (JEE never asks this surface mechanism; it shows where the electrons go.)', ['HCl']); mech.dropFrag(z2); mech.dropFrag(s2.O);
  return fin(mech, o);
});
/* Wolff–Kishner from the carbonyl: hydrazone formation drawn out, then the base steps */
W('wolff', (m, o, c) => {
  if (!/N2H4|N₂H₄|NH2NH2|NH₂NH₂|hydrazine|Kishner/i.test(raw(c))) return null; const P = o.product; const q = M(m, '[CX3]=[OX1]').find(([cc]) => P.atoms.has(cc) && !P.nbrs(cc).some(n => el(P, n) === 'O')); if (!q) return null; const [cc, oo] = q;
  const mech = new Mech(m); const map = mech.add('NN', cc, { att: 1, dist: 1.75 * BL }); const n1 = map.get(1), n2 = map.get(2);
  mech.step([[[n1], [n1, cc]], [[cc, oo], [oo]]], 'A hydrazine N attacks the C=O carbon.', ['NH₂NH₂']);
  const h1 = mech.H(n1); if (h1 == null) return null; mech.step([[[oo], [oo, h1]], [[h1, n1], [n1]]], 'Proton transfer from N⁺–H to O⁻: the carbinolamine.');
  mech.step([[[n1], [n1, cc]], [[cc, oo], [oo]]], 'The N lone pair pushes out OH⁻ (loss of water): C=N⁺.'); mech.dropFrag(oo);
  if (!dOH(mech, n1, 'OH⁻ removes the N–H proton: the hydrazone C=N–NH₂.', ['KOH'])) return null;
  const h2 = mech.H(n2); const b = addOH(mech, h2); mech.step([[[b], [b, h2]], [[h2, n2], [n2, n1]], [[n1, cc], [cc]]], 'Strong base (KOH, hot glycol) removes an N–H; the electrons make N=N and push the C=N π pair onto carbon.', ['KOH', 'Δ']); mech.dropFrag(b);
  const w = addSp(mech, '[H]O', cc); mech.step([[[cc], [cc, w.H]], [[w.H, w.O], [w.O]]], 'The carbanion takes H⁺ from water: R₂CH–N=NH.'); mech.dropFrag(w.O);
  const h3 = mech.H(n2); const b2 = addOH(mech, h3); mech.step([[[b2], [b2, h3]], [[h3, n2], [n2, n1]], [[n1, cc], [cc]]], 'OH⁻ removes the last N–H; the C–N bond breaks and N₂ gas leaves (the driving force): a carbanion again.', ['KOH', 'Δ']); mech.dropFrag(b2); mech.dropFrag(n1);
  const w2 = addSp(mech, '[H]O', cc); mech.step([[[cc], [cc, w2.H]], [[w2.H, w2.O], [w2.O]]], 'Water protonates it: C=O has become CH₂.'); mech.dropFrag(w2.O);
  return fin(mech, o);
});
/* tetrahedral intermediate -> C=O + water (anhydrides, lactones on heating) */
SPEC.push({ last: true, run(st, c, o) { const L = st.L, R = st.R;
  for (const [cc, om] of M(L, '[CX4][OX1-]')) { if (!R.atoms.has(cc)) continue; const lg = L.nbrs(cc).find(n => el(L, n) === 'O' && n !== om && E.hTot(L, n) >= 1 && (L.atoms.get(n).chg || 0) === 0 && !(R.atoms.has(n) && R.bondBetween(cc, n))); if (lg == null) continue;
    const mech = new Mech(L); const src = [...mech.m.atoms.values()].find(a => a.el === 'O' && (a.chg || 0) === 1 && E.hTot(mech.m, a.id) > 0);
    if (src) { const h = mech.H(src.id); mech.step([[[lg], [lg, h]], [[h, src.id], [src.id]]], 'Proton transfer from O⁺–H to the OH: it becomes –OH₂⁺, a good leaving group.', st.cond || []); }
    else pX(mech, lg, 'H⁺ protonates the OH: a good leaving group.', ['H⁺']);
    mech.step([[[om], [om, cc]], [[cc, lg], [lg]]], 'The O⁻ re-forms C=O and water leaves.', st.cond || []); mech.dropFrag(lg);
    const p = pickFrag(mech.m, o.product); if (p) return { steps: mech.steps, product: p }; }
  return null; } });
/* oxymercuration: NaBH4 demercuration */
SPEC.push({ last: true, run(st, c, o) { const L = st.L, R = st.R; const q = M(L, '[CX4][Hg]')[0]; if (!q) return null; const [cc, hg] = q; if (R.atoms.has(hg) && el(R, hg) === 'Hg') return null;
  const mech = new Mech(L); const lg = mech.m.nbrs(hg).find(n => n !== cc && el(mech.m, n) !== 'H'); if (lg == null) return null;
  const B = mech.add('[BH4-]', hg, { dist: 1.8 * BL }).get(1); const hb = mech.H(B); if (hb == null) return null;
  mech.step([[[B, hb], [hb, hg]], [[hg, lg], [lg]]], 'BH₄⁻ delivers a hydride to mercury; acetate leaves (R–Hg–H).', ['NaBH₄']); mech.dropFrag(B); mech.dropFrag(lg);
  mech.step([[[cc, hg], [cc, hb]], [[hg, hb], [hg]]], 'The C–Hg bond takes the H and mercury leaves as Hg(0): demercuration (no rearrangement because no free carbocation ever forms).', ['NaBH₄']); mech.dropFrag(hg);
  const p = pickFrag(mech.m, o.product); return p ? { steps: mech.steps, product: p } : null; } });
/* ozonide + Zn/H2O (reductive work-up) -> two carbonyls */
SPEC.push({ last: true, run(st, c, o) { const L = st.L; const q = M(L, '[CX4]1[OX2][OX2][CX4][OX2]1')[0]; if (!q) return null; const [c1, o1, o2, c2, o3] = q;
  const mech = new Mech(L); const zn = addMetal(mech, '[Zn]', o1, 0);
  mech.step([[[zn], [zn, o1]], [[o1, o2], [o2]]], 'Zn (reductive work-up) gives an electron pair to the weak O–O bond of the ozonide.', ['Zn', 'H₂O']);
  mech.step([[[o2], [o2, c2]], [[c2, o3], [o3]]], 'The O⁻ re-forms a C=O: the first carbonyl compound breaks away.');
  mech.step([[[o3], [o3, c1]], [[c1, o1], [o1]]], 'The other O⁻ forms the second C=O and the O–Zn part leaves (ZnO): the second carbonyl compound.'); mech.dropFrag(zn);
  const p = pickFrag(mech.m, o.product); return p ? { steps: mech.steps, product: p } : null; } });
/* carbamate (Hofmann) loses CO2 -> amine */
SPEC.push({ last: true, run(st, c, o) { const L = st.L; for (const [nn, cc, od, om] of M(L, '[NX3][CX3](=[OX1])[OX1-,OX2H1]')) { const mech = new Mech(L); let ox = om;
  if ((mech.m.atoms.get(om).chg || 0) === 0) { if (!dOH(mech, om, 'OH⁻ takes the carbamic acid proton: the carbamate anion.', ['OH⁻'])) continue; }
  mech.step([[[ox], [ox, cc]], [[cc, nn], [nn]]], 'The carbamate loses CO₂: O⁻ forms a second C=O as the C–N bond breaks (amide anion R–NH⁻; CO₂ ends as CO₃²⁻ in the alkali).', st.cond || []); mech.dropFrag(cc);
  const w = addSp(mech, '[H]O', nn); mech.step([[[nn], [nn, w.H]], [[w.H, w.O], [w.O]]], 'Water protonates N: the 1° amine, one carbon shorter.'); mech.dropFrag(w.O);
  const p = pickFrag(mech.m, o.product); if (p) return { steps: mech.steps, product: p }; } return null; } });

/* ---------- run 42c batch 2: metal couplings, Schmidt, Sn/HCl nitro reduction, cumene, aldol-type condensations ---------- */
function couple(m, o, c) {
  const P = o.product; const r = raw(c); const metal = /\bNa\b|sodium/i.test(r) ? 'Na' : /\bCu\b|copper/i.test(r) ? 'Cu' : /\bZn\b|zinc/i.test(r) ? 'Zn' : /\bMg\b/i.test(r) ? 'Mg' : /\bAg\b/i.test(r) ? 'Ag' : 'Na';
  const X = M(m, '[#6][Cl,Br,I]'); if (!X.length) return null;
  const plans = []; for (let i = 0; i < X.length; i++) { for (let j = i + 1; j < X.length; j++) plans.push([i, j, false]); plans.push([i, i, true]); }
  for (const [i, j, copy] of plans) {
    const mech = new Mech(m); let p1 = [X[i][0], X[i][1]], p2 = [X[j][0], X[j][1]];
    if (copy) { const map = mech.add(m.sub(E.fragIds(m, X[i][0])), X[i][0], { dist: 3.0 * BL }); p2 = [map.get(X[i][0]), map.get(X[i][1])]; }
    if (p1[0] == null || p2[0] == null) continue;
    for (const [cc, xx] of [p1, p2]) { const mt = addMetal(mech, '[' + metal + ']', cc, 1); mech.step([[[mt], [cc], 1], [[cc, xx], [xx]]], `${metal} gives one electron (fishhook) to the carbon as X⁻ leaves: a carbon radical (and ${metal}⁺ X⁻).`, [metal]); mech.dropFrag(mt); mech.dropFrag(xx); }
    mech.step([[[p1[0]], [p1[0], p2[0]], 1], [[p2[0]], [p1[0], p2[0]], 1]], 'The two carbon radicals pair up: the new C–C bond.', [metal]);
    const f = pickFrag(mech.m, P); if (f) return { steps: mech.steps, product: f }; }
  return null;
}
for (const id of ['zn_cu_coupling', 'wurtz2', 'wurtz', 'wurtz_fittig', 'fittig', 'ullmann']) if (E.REC.some(x => x.id === id)) W(id, couple);

/* Schmidt: RCOOH + HN3 / conc. H2SO4 -> R-NH2 (+ CO2 + N2) via the acylium ion and an acyl azide */
W('schmidt', (m, o) => {
  const P = o.product; const q = M(m, '[CX3](=[OX1])[OX2H1]')[0]; if (!q) return null; const [cc, od, oh] = q; const r = m.nbrs(cc).find(n => n !== od && n !== oh && el(m, n) === 'C'); if (r == null) return null;
  const mech = new Mech(m); pX(mech, oh, 'Conc. H₂SO₄ protonates the –OH of the acid.', ['H₂SO₄']);
  mech.step([[[od], [od, cc]], [[cc, oh], [oh]]], 'Water leaves; the C=O oxygen lone pair makes the acylium ion R–C≡O⁺.'); mech.dropFrag(oh);
  const az = mech.add('[H]N=[N+]=[N-]', cc, { dist: 1.75 * BL }); const ids = [...az.values()]; const hN = ids.find(i => el(mech.m, i) === 'H'); const nA = ids.find(i => el(mech.m, i) === 'N' && mech.m.nbrs(i).includes(hN)); if (nA == null) return null;
  const nB = mech.m.nbrs(nA).find(i => el(mech.m, i) === 'N'); const nC = mech.m.nbrs(nB).find(i => i !== nA && el(mech.m, i) === 'N');
  mech.step([[[nA], [nA, cc]], [[cc, od], [od]]], 'HN₃ attacks the acylium carbon with its N–H nitrogen.', ['HN₃']);
  if (!dW(mech, nA, 'Loss of H⁺: the acyl azide R–CO–N₃.')) return null;
  mech.step([[[cc, r], [r, nA]], [[nA, nB], [nA, cc]], [[nA, nB], [nB]], [[nC], [nB, nC]]], 'R migrates from C to N as N₂ leaves (same shift as in Hofmann and Curtius): the isocyanate R–N=C=O.', ['Δ']); mech.dropFrag(nB);
  const w = addW(mech, cc); mech.step([[[w], [w, cc]], [[cc, nA], [nA]]], 'Water adds to the isocyanate carbon.');
  const hw = mech.H(w); mech.step([[[nA], [nA, hw]], [[hw, w], [w]]], 'Proton transfer to N: the carbamic acid R–NH–COOH.');
  if (!dW(mech, w, 'Loss of the O–H proton: the carbamate.')) return null;
  mech.step([[[w], [w, cc]], [[cc, nA], [nA]]], 'CO₂ leaves (decarboxylation): R–NH⁻.'); mech.dropFrag(cc);
  pX(mech, nA, 'N picks up H⁺: the amine R–NH₂ (one carbon shorter; as its salt in the acid, freed by base).', ['H₃O⁺']);
  const f = pickFrag(mech.m, P); return f ? { steps: mech.steps, product: f } : null;
});

/* Schmidt on ketones (-> amides, lactams by ring expansion) and aldehydes (-> nitriles) */
W('schmidt', (m, o) => {
  const P = o.product; const q = M(m, '[CX3;!$(C[OX2H1])](=[OX1])').find(([cc]) => true); if (!q) return null; const [cc, oo] = q;
  const subs = m.nbrs(cc).filter(n => n !== oo && el(m, n) !== 'H'); const groups = subs.concat(E.hTot(m, cc) > 0 ? ['H'] : []);
  for (const g of groups) { try {
    const mech = new Mech(m); pX(mech, oo, 'H⁺ (conc. H₂SO₄) protonates the C=O.', ['H₂SO₄']);
    const az = mech.add('[H]N=[N+]=[N-]', cc, { dist: 1.75 * BL }); const ids = [...az.values()]; const hN = ids.find(i => el(mech.m, i) === 'H'); const nA = ids.find(i => el(mech.m, i) === 'N' && mech.m.nbrs(i).includes(hN)); const nB = mech.m.nbrs(nA).find(i => el(mech.m, i) === 'N'); const nC = mech.m.nbrs(nB).find(i => i !== nA && el(mech.m, i) === 'N');
    mech.step([[[nA], [nA, cc]], [[cc, oo], [oo]]], 'HN₃ adds to the protonated C=O.', ['HN₃']); if (!dW(mech, nA, 'Loss of H⁺: the azidohydrin.')) continue;
    pX(mech, oo, 'H⁺ on the OH.', ['H₂SO₄']); mech.step([[[nC], [nB, nC]], [[nA, nB], [nA, cc]], [[cc, oo], [oo]]], 'Water leaves: the iminodiazonium ion R₂C=N–N₂⁺.'); mech.dropFrag(oo);
    if (g === 'H') { const h = mech.H(cc); const w = addW(mech, h); mech.step([[[w], [w, h]], [[h, cc], [cc, nA]], [[nA, nB], [nB]]], 'With an aldehyde, water takes the C–H proton as N₂ leaves: the nitrile R–C≡N.'); mech.dropFrag(w); mech.dropFrag(nB); }
    else { mech.step([[[cc, g], [g, nA]], [[nA], [nA, cc]], [[nA, nB], [nB]]], 'The group anti to N₂ migrates from C to N as N₂ leaves: a nitrilium ion.'); mech.dropFrag(nB);
      const w = addW(mech, cc); mech.step([[[w], [w, cc]], [[cc, nA], [nA]]], 'Water attacks the nitrilium carbon.'); if (!dW(mech, w, 'Loss of H⁺: the imidic acid.')) continue;
      pX(mech, nA, 'H⁺ on N.', ['H₃O⁺']); const hw = mech.H(w); const w2 = addW(mech, hw); mech.step([[[w2], [w2, hw]], [[hw, w], [w, cc]], [[cc, nA], [nA]]], 'Water takes the O–H proton and C=O forms: the amide (tautomer of the imidic acid).'); mech.dropFrag(w2); }
    const f = pickFrag(mech.m, P); if (f) return { steps: mech.steps, product: f }; } catch (e) { } }
  return null;
});
Object.assign(G, { couple });
})(typeof window !== 'undefined' ? window : globalThis);

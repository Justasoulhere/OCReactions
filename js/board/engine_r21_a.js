/* engine_r21_a.js (run 43, Dec 1): more step-by-step mechanisms, part a. Loaded after engine_r20_gen5.js and before engine_r20_post.js.
   Every step is made with mech.step (electron bookkeeping); a builder that cannot reach the reported product returns null. */
(function (root) {
'use strict';
const G = root.R20G; if (!G) return;
const { C, E, BL, el, Mech, key, M, W, WX, raw, addSp, addW, addMetal, spec, metalId, pickFrag } = G;
const hT = (m, id) => E.hTot(m, id);
/* the product may be several fragments (a salt): every fragment of P must be present in the last frame */
function pickAll(m, P) { const one = pickFrag(m, P); if (one) return one; const k1 = x => { try { return key(x); } catch (e) { return null; } };
  const want = P.frags().map(f => k1(E.cleanProduct(P, f))); const have = m.frags().map(f => ({ f, k: k1(E.cleanProduct(m, f)) })); const ids = [];
  for (const w of want) { const i = have.findIndex(x => x.k === w); if (i < 0) return null; ids.push(...have[i].f); have.splice(i, 1); }
  const p = E.cleanProduct(m, ids); return k1(p) === k1(P) ? p : null; }
const done = (mech, P) => { const f = pickAll(mech.m, P); if (f) return { steps: mech.steps, product: f };
  /* a salt (several fragments): accept the reported product itself when every one of its fragments is in the last frame */
  const k1 = x => { try { return key(x); } catch (e) { return null; } }; const pf = P.frags(); if (pf.length < 2) return null;
  const have = mech.m.frags().map(fr => k1(E.cleanProduct(mech.m, fr)));
  for (const fr of pf) { const w = k1(E.cleanProduct(P, fr)); const i = w == null ? -1 : have.indexOf(w); if (i < 0) return null; have.splice(i, 1); }
  return { steps: mech.steps, product: P }; };
const copyMol = (mech, m, site, dist) => mech.add(m.sub(E.fragIds(m, site)), site, { dist: (dist || 3) * BL });
/* fishhook steps */
const homo = (mech, a, b, text, cond) => mech.step([[[a, b], [a], 1], [[a, b], [b], 1]], text, cond);
const abst = (mech, x, h, c, text, cond) => mech.step([[[x], [x, h], 1], [[h, c], [x, h], 1], [[h, c], [c], 1]], text, cond);
const join = (mech, a, b, text, cond) => mech.step([[[a], [a, b], 1], [[b], [a, b], 1]], text, cond);
/* H–X gives its proton to atom x (X⁻ is dropped) */
const pHX = (mech, x, X, text, cond) => { const s = addSp(mech, '[H]' + X, x); const xx = s.ids.find(i => el(mech.m, i) === X); mech.step([[[x], [x, s.H]], [[s.H, xx], [xx]]], text, cond); mech.dropFrag(xx); return s.H; };
const one = v => Array.isArray(v) ? v[0] : v;
Object.assign(G, { hT, pickAll, done, copyMol, homo, abst, join, pHX, one });

/* R–X + PPh3: SN2 by phosphorus -> phosphonium salt */
WX('pph3_rx41', (m, o, c) => { const P = o.product; const mech = new Mech(m); let q = M(mech.m, '[CX4][Cl,Br,I]')[0];
  let pp = [...mech.m.atoms.values()].find(a => a.el === 'P'); pp = pp ? pp.id : null;
  if (!q) { const rx = one(c.get('RX')); if (!rx || !rx.smi || pp == null) return null; const g = mech.add((rx.X || 'Br') + rx.smi, pp, { att: 2, dist: 1.9 * BL }); q = [g.get(2), g.get(1)]; }
  const [cc, xx] = q;
  if (pp == null) { const g = spec('c1ccccc1P(c1ccccc1)c1ccccc1'); const P0 = metalId(g, 'P'); pp = mech.add(g, cc, { att: P0, dist: 1.9 * BL }).get(P0); }
  mech.step([[[pp], [pp, cc]], [[cc, xx], [xx]]], 'The P lone pair of PPh₃ attacks the carbon from the back (SN2) and the halide leaves: an alkyltriphenylphosphonium salt. (A strong base then removes the H next to P⁺ to give the Wittig ylide.)', ['PPh₃']);
  return done(mech, P); });

/* Étard (CrO2Cl2) and CrO3 / Ac2O: benzylic CH3 -> CHO. Each Cr=O takes an H atom, the radical rebounds onto the other oxo O;
   two rounds give the Étard complex ArCH(O–Cr)2, which water breaks down to the aldehyde */
WX('etard', (m, o, c) => { const P = o.product; const cro3 = /CrO3|CrO₃/.test(raw(c)) && !/CrO2Cl2|CrO₂Cl₂/.test(raw(c)); const nm = cro3 ? 'CrO₃' : 'CrO₂Cl₂';
  for (const [cc] of M(m, '[CH3]c')) { try { const mech = new Mech(m); const os = [];
    for (let k = 0; k < 2; k++) { const g = spec(cro3 ? 'O=[Cr](=O)=O' : 'O=[Cr](=O)(Cl)Cl'); const C0 = metalId(g, 'Cr'); const cr = mech.add(g, cc, { att: C0, dist: 2.1 * BL }).get(C0);
      const [oa, ob] = mech.m.nbrs(cr).filter(n => el(mech.m, n) === 'O' && mech.m.bondBetween(cr, n).o === 2); const h = mech.H(cc); if (h == null || ob == null) throw 0;
      mech.step([[[cr, oa], [oa, h], 1], [[cc, h], [oa, h], 1], [[cc, h], [cc], 1], [[cr, oa], [cr], 1]], k ? `A second ${nm} takes another benzylic H atom in the same way.` : `A Cr=O oxygen of ${nm} takes a benzylic H atom (one-electron arrows): a benzylic radical, stabilised by the ring, and Cr–OH.`, [nm]);
      mech.step([[[cc], [cc, ob], 1], [[cr, ob], [cc, ob], 1], [[cr, ob], [cr], 1]], k ? 'The radical bonds to its other oxygen: ArCH(O–Cr)₂, the brown Étard complex. Because the carbon is tied up as this complex it cannot be oxidised on to the acid.' : 'The radical at once bonds to the other Cr=O oxygen: a C–O–Cr link (chromium is reduced).');
      os.push([ob, cr]); }
    const [[o1, cr1], [o2, cr2]] = os; const w = addW(mech, cr1);
    mech.step([[[w], [w, cr1]], [[cr1, o1], [o1]]], cro3 ? 'In acetic anhydride the aldehyde stage is held as the diacetate ArCH(OAc)₂. On work-up water attacks chromium and a Cr–O bond breaks: O⁻ on the benzylic carbon.' : 'Work-up: water attacks chromium and a Cr–O bond breaks: O⁻ on the benzylic carbon.', ['H₃O⁺']);
    mech.step([[[o1], [o1, cc]], [[cc, o2], [o2]]], 'That O⁻ forms the C=O and the second O–Cr group leaves: the aldehyde Ar–CHO (oxidation stops here).'); mech.dropFrag(cr1); mech.dropFrag(cr2);
    const r = done(mech, P); if (r) return r; } catch (e) { } }
  return null; });

/* n-alkane -> branched alkane (AlCl3 / HCl): hydride loss, 1,2-alkyl shift, 1,2-hydride shift, hydride transfer (chain) */
WX('alkane_isom', (m, o) => { const P = o.product; let g = null, x = null, y = null;
  for (const b of m.bonds.values()) { if (P.bondBetween(b.a, b.b)) continue; for (const bb of P.bonds.values()) { if (m.bondBetween(bb.a, bb.b)) continue; const sh = [b.a, b.b].find(i => i === bb.a || i === bb.b); if (sh != null) { g = sh; x = b.a === sh ? b.b : b.a; y = bb.a === sh ? bb.b : bb.a; } } }
  if (g == null || !m.bondBetween(x, y)) return null;
  const mech = new Mech(m); const hy = mech.H(y); if (hy == null) return null; const hp = mech.add('[H+]', hy, { dist: 1.2 * BL }).get(1);
  mech.step([[[y, hy], [hy, hp]]], 'AlCl₃ + HCl is a very strong acid (H⁺ AlCl₄⁻). It pulls a hydride (H⁻) off a CH₂ of the chain: H₂ and a 2° carbocation.', ['AlCl₃', 'HCl']); mech.dropFrag(hp);
  mech.step([[[x, g], [g, y]]], '1,2-Alkyl shift: the CH₃ group moves with its bonding pair to the positive carbon. The chain is now branched and the + sits on the carbon it left.');
  const hx = mech.H(y); if (hx == null) return null; mech.step([[[y, hx], [hx, x]]], '1,2-Hydride shift: the 1° cation becomes the far more stable 3° carbocation.');
  const cp = copyMol(mech, m, y, 3); const y2 = cp.get(y); const h2 = mech.H(y2); if (h2 == null) return null;
  mech.step([[[y2, h2], [h2, y]]], 'The 3° cation takes a hydride from another alkane molecule: the branched alkane, plus a new carbocation that keeps the chain going.'); mech.dropFrag(y2);
  return done(mech, P); });

/* vapour-phase nitration of alkanes: HO–NO2 homolysis, H abstraction, radical coupling */
WX('alkane_nitration', (m, o) => { const P = o.product; const onN = id => P.atoms.has(id) && P.nbrs(id).some(n => el(P, n) === 'N') ? 1 : 0;
  const cands = [...m.atoms.values()].filter(a => a.el === 'C' && hT(m, a.id) > 0).map(a => a.id).sort((a, b) => onN(b) - onN(a));
  for (const cc of cands) { try { const mech = new Mech(m); const g = mech.add('O[N+](=O)[O-]', cc, { dist: 2 * BL }); const oh = g.get(1), nn = g.get(2);
    homo(mech, oh, nn, 'At about 700 K the HO–NO₂ bond breaks homolytically: HO• and •NO₂.', ['HNO₃', 'Δ']);
    const h = mech.H(cc); if (h == null) continue; abst(mech, oh, h, cc, 'HO• takes an H atom from the alkane: water and an alkyl radical (3° > 2° > 1° C–H).'); mech.dropFrag(oh);
    join(mech, cc, nn, 'The alkyl radical pairs with •NO₂: the nitroalkane R–NO₂. (At this temperature C–C bonds also break, so smaller nitroalkanes form too.)');
    const r = done(mech, P); if (r) return r; } catch (e) { } }
  return null; });

/* alkene dimerisation in conc. H2SO4: protonation, attack by a second alkene, loss of H+ */
WX('alkene_dimer', (m, o) => { const P = o.product;
  for (const [a, b] of M(m, '[CX3]=[CX3]').flatMap(q => [q, [q[1], q[0]]])) { if (hT(m, a) < hT(m, b)) continue;
    for (let pick = 0; pick < 4; pick++) { try { const mech = new Mech(m); const s = addSp(mech, '[H][OH2+]', a);
      mech.step([[[a, b], [a, s.H]], [[s.H, s.O], [s.O]]], 'H⁺ (from conc. H₂SO₄) adds to the CH₂ end of the C=C: the more stable 3° carbocation.', ['H₂SO₄']); mech.dropFrag(s.O);
      const cp = copyMol(mech, m, b, 3.2); const a2 = cp.get(a), b2 = cp.get(b);
      mech.step([[[a2, b2], [a2, b]]], 'The C=C of a second alkene molecule attacks the cation with its CH₂ end: a new C–C bond and a new 3° carbocation.');
      const cb = mech.m.nbrs(b2).filter(n => el(mech.m, n) === 'C' && hT(mech.m, n) > 0)[pick]; if (cb == null) break;
      const h = mech.H(cb); const w = addW(mech, h); mech.step([[[w], [w, h]], [[h, cb], [cb, b2]]], 'A base (HSO₄⁻ / water) removes an H⁺ next to the cation: the dimer alkene, and H⁺ is given back (it is a catalyst).'); mech.dropFrag(w);
      const r = done(mech, P); if (r) return r; } catch (e) { } } }
  return null; });

/* Chugaev: ROH -> RO– -> xanthate -> S-alkyl xanthate -> syn elimination through a six-membered ring */
WX('chugaev41', (m, o, c) => { const P = o.product; const et = /EtI|C2H5I|C₂H₅I|ethyl iodide/i.test(raw(c));
  for (const [oo, ca] of M(m, '[OX2H1][CX4]')) for (const cb of m.nbrs(ca).filter(n => el(m, n) === 'C' && hT(m, n) > 0)) { try { const mech = new Mech(m);
    const h = mech.H(oo); const na = addMetal(mech, '[Na]', h, 1);
    mech.step([[[h, oo], [oo]], [[na], [h], 1]], 'Na gives its outer electron as the O–H bond breaks: the alkoxide RO⁻ (and H₂).', ['Na']); mech.dropFrag(na); mech.dropFrag(h);
    const g = mech.add('S=C=S', oo, { att: 2, dist: 1.8 * BL }); const s1 = g.get(1), cs = g.get(2), s2 = g.get(3);
    mech.step([[[oo], [oo, cs]], [[cs, s1], [s1]]], 'The alkoxide attacks the carbon of CS₂; a C=S π pair moves onto sulfur: the xanthate anion RO–C(=S)–S⁻.', ['CS₂']);
    const ri = mech.add(et ? 'ICC' : 'IC', s1, { att: 2, dist: 1.8 * BL }); const ci = ri.get(2), ii = ri.get(1);
    mech.step([[[s1], [s1, ci]], [[ci, ii], [ii]]], `S⁻ attacks ${et ? 'C₂H₅I' : 'CH₃I'} (SN2) and I⁻ leaves: the S-alkyl xanthate ester.`, [et ? 'C₂H₅I' : 'CH₃I']); mech.dropFrag(ii);
    const hb = mech.H(cb); if (hb == null) continue;
    mech.step([[[cs, s2], [s2, hb]], [[cb, hb], [cb, ca]], [[ca, oo], [oo, cs]]], 'On heating, a six-membered cyclic transition state: the C=S sulfur takes a β-H from the same side as the C–O bond leaves (syn elimination, no carbocation, so no rearrangement): the alkene.', ['Δ']); mech.dropFrag(cs);
    const r = done(mech, P); if (r) return r; } catch (e) { } }
  return null; });

/* ArN2+ with copper: one electron from Cu, loss of N2, then the aryl radical takes a group from copper */
function diazoRad(mech, nt, na, ca, text) { const cu = addMetal(mech, '[Cu]', nt, 1); mech.step([[[cu], [nt], 1], [[na, nt], [na]]], text, ['Cu']);
  mech.step([[[ca, na], [ca], 1], [[ca, na], [na, nt], 1], [[nt], [na, nt], 1]], 'The C–N bond breaks homolytically: N₂ gas leaves and an aryl radical Ar• is formed.'); mech.dropFrag(nt); return cu; }
const CU1 = 'Copper powder gives one electron to the terminal N (fishhook; Cu → Cu⁺); one N≡N π pair moves onto the inner N: the diazenyl radical Ar–N=N•.';
WX('diazo_gattermann', (m, o, c) => { const P = o.product; const q = M(m, '[NX1]#[N+]c')[0]; if (!q) return null; const [nt, na, ca] = q; const X = /HBr|Br₂|Br2/.test(raw(c)) ? 'Br' : 'Cl';
  const mech = new Mech(m); const cu = diazoRad(mech, nt, na, ca, CU1);
  const x = mech.add('[' + X + '-]', cu, { dist: 1.6 * BL }).get(1); mech.step([[[x], [x, cu]]], `${X}⁻ (from H${X}) joins Cu⁺: Cu–${X}.`, ['H' + X]);
  mech.step([[[ca], [ca, x], 1], [[x, cu], [ca, x], 1], [[x, cu], [cu], 1]], `The aryl radical takes the ${X} atom from copper: Ar–${X}. Copper is set free again (Gattermann: Cu powder + H${X} does the job of Cu${X} in Sandmeyer).`); mech.dropFrag(cu);
  return done(mech, P); });
WX('diazo_nitro', (m, o) => { const P = o.product; const q = M(m, '[NX1]#[N+]c')[0]; if (!q) return null; const [nt, na, ca] = q;
  const mech = new Mech(m); const cu = diazoRad(mech, nt, na, ca, CU1);
  const g = mech.add('[O-]N=O', cu, { att: 2, dist: 1.7 * BL }); const nn = g.get(2); mech.step([[[nn], [nn, cu]]], 'Nitrite ion (from NaNO₂) binds Cu⁺ through its N lone pair.', ['NaNO₂']);
  mech.step([[[ca], [ca, nn], 1], [[nn, cu], [ca, nn], 1], [[nn, cu], [cu], 1]], 'The aryl radical takes the NO₂ group from copper: the nitroarene Ar–NO₂ (a way to put NO₂ where direct nitration cannot).'); mech.dropFrag(cu);
  return done(mech, P); });
/* ArN2+ + SnCl2 / HCl -> ArNHNH2: two rounds of 'Sn(II) gives a pair, HCl cleaves the N–Sn bond' (no N2 is lost) */
WX('diazo_sncl2', (m, o) => { const P = o.product; const q = M(m, '[NX1]#[N+]c')[0]; if (!q) return null; const [nt, na] = q; const mech = new Mech(m);
  const tin = () => { const g = spec('Cl[Sn]Cl'); const S0 = metalId(g, 'Sn'); return mech.add(g, nt, { att: S0, dist: 1.8 * BL }).get(S0); };
  const cleave = (sn, text) => { const s = addSp(mech, '[H]Cl', nt); const cl = s.ids.find(i => el(mech.m, i) === 'Cl'); mech.step([[[nt, sn], [nt, s.H]], [[s.H, cl], [cl]]], text, ['HCl']); mech.dropFrag(sn); mech.dropFrag(cl); };
  const s1 = tin(); mech.step([[[s1], [s1, nt]], [[nt, na], [na]]], 'Sn(II) gives its electron pair to the terminal N; one N≡N π pair moves onto the inner N (N=N now).', ['SnCl₂']);
  cleave(s1, 'HCl cleaves the N–Sn bond (H⁺ onto N; tin ends as Sn(IV)): the aryldiazene Ar–N=N–H.');
  const s2 = tin(); mech.step([[[s2], [s2, nt]], [[nt, na], [na]]], 'A second Sn(II) gives a pair to the same N; the N=N π pair moves onto the inner N (N–N now).', ['SnCl₂']);
  pHX(mech, na, 'Cl', 'The inner N⁻ takes H⁺ from HCl.', ['HCl']);
  cleave(s2, 'HCl cleaves the second N–Sn bond: phenylhydrazine Ar–NH–NH₂ (as its hydrochloride in the acid). The N–N bond survives: a mild reduction, 4 electrons in all.');
  return done(mech, P); });
})(typeof window !== 'undefined' ? window : globalThis);

/* engine_r20_gen5.js: mechanism builders, part 5 of 5 (see engine_r20_gen.js). */
(function (root) {
'use strict';
const G = root.R20G; if (!G) return;
const { C, E, BL, el, Mech, M, W, raw, addSp, addW, addOH, addMetal, pX, dW, dOH, SPEC, WX, pickFrag, diolCleave } = G;
/* orthoester + H3O+ -> ester (+ 2 ROH): two rounds of 'protonate OR, alcohol leaves, water adds' */
WX('orthoester_hyd', (m, o) => { const P = o.product; const q = M(m, '[CX4]([OX2][#6])([OX2][#6])[OX2][#6]')[0]; if (!q) return null; const cc = q[0]; const os = m.nbrs(cc).filter(n => el(m, n) === 'O');
  const [o1, o2, o3] = os; const mech = new Mech(m); pX(mech, o1, 'H⁺ on one –OR oxygen.', ['H₃O⁺']);
  mech.step([[[o2], [o2, cc]], [[cc, o1], [o1]]], 'An alcohol leaves, helped by the next O lone pair: a dialkoxy-carbocation.'); mech.dropFrag(o1);
  const w = addW(mech, cc); mech.step([[[w], [w, cc]], [[cc, o2], [o2]]], 'Water attacks the cation.'); if (!dW(mech, w, 'Loss of H⁺: a hemi-orthoester.')) return null;
  pX(mech, o3, 'H⁺ on a second –OR.', ['H₃O⁺']); mech.step([[[w], [w, cc]], [[cc, o3], [o3]]], 'The O–H lone pair pushes out the second alcohol: a protonated ester.'); mech.dropFrag(o3);
  if (!dW(mech, w, 'Loss of H⁺: the ester (like acetal hydrolysis, one stage further).')) return null; const f = pickFrag(mech.m, P); return f ? { steps: mech.steps, product: f } : null; });
/* Reformatsky: Zn inserts into C-Br (SET), the zinc enolate adds to C=O, acid work-up */
WX('reformatsky', (m, o, c) => { const P = o.product; const q = M(m, '[CX4][Br,I]')[0]; if (!q) return null; const [ca, br] = q; const mech = new Mech(m);
  let k = M(mech.m, '[CX3;!$(C[OX2])]=[OX1]').find(([cc]) => !E.fragIds(mech.m, cc).includes(ca)); if (!k) { const g = mech.add('CC(C)=O', ca, { dist: 3 * BL }); k = [g.get(2), g.get(4)]; } const [ck, ok] = k;
  const zn = addMetal(mech, '[Zn]', ca, 2); mech.step([[[zn], [ca], 1], [[ca, br], [br]]], 'Zn gives one electron to the C–Br carbon as Br⁻ leaves: a radical (dry ether/benzene).', ['Zn']);
  mech.step([[[ca], [ca, zn], 1], [[zn], [ca, zn], 1]], 'The radical pairs with the second Zn electron: C–Zn (with Br⁻ on zinc: the Reformatsky reagent BrZn–CH₂COOR).', ['Zn']);
  mech.step([[[ca, zn], [ca, ck]], [[ck, ok], [ok]]], 'The C–Zn carbon (a zinc enolate) adds to the C=O: a new C–C bond and a zinc alkoxide.'); mech.dropFrag(zn); mech.dropFrag(br);
  pX(mech, ok, 'Acid work-up (H₃O⁺) protonates the alkoxide: the β-hydroxy ester.', ['H₃O⁺']); const f = pickFrag(mech.m, P); return f ? { steps: mech.steps, product: f } : null; });

/* ---------- run 42c batch 4: Lossen, imide (Gabriel) hydrolysis, HVZ, Perkin ---------- */
const epoxides = m => { const out = []; for (const a of m.atoms.values()) { if (a.el !== 'O') continue; const cs = m.nbrs(a.id).filter(n => el(m, n) === 'C'); if (cs.length === 2 && m.bondBetween(cs[0], cs[1])) { out.push([cs[0], a.id, cs[1]]); out.push([cs[1], a.id, cs[0]]); } } return out; };
WX('hio4_epox', (m, o) => { const P = o.product; for (const [c1, oe, c2] of epoxides(m)) { try { const mech = new Mech(m); pX(mech, oe, 'HIO₄ in water is acidic: H⁺ on the epoxide O.', ['HIO₄']);
    const w = addW(mech, c2); mech.step([[[w], [w, c2]], [[c2, oe], [oe]]], 'Water opens the protonated epoxide (back-side attack).'); if (!dW(mech, w, 'Loss of H⁺: the 1,2-diol.')) continue;
    if (!diolCleave(mech, oe, c1, c2, w, 'I')) continue; const f = pickFrag(mech.m, P); if (f) return { steps: mech.steps, product: f }; } catch (e) { } } return null; });
W('tosyl_inversion', (m, o) => { const P = o.product; const q = M(m, '[OX2H1][CX4]')[0]; if (!q) return null; const [oo, cc] = q; const mech = new Mech(m);
  const ts = mech.add('Cc1ccc(cc1)S(=O)(=O)Cl', oo, { dist: 1.9 * BL }); const S = [...ts.values()].find(i => el(mech.m, i) === 'S'); const cl = [...ts.values()].find(i => el(mech.m, i) === 'Cl');
  mech.step([[[oo], [oo, S]], [[S, cl], [cl]]], 'The alcohol O attacks S of TsCl and Cl⁻ leaves (the C–O bond is untouched: retention).', ['TsCl']); mech.dropFrag(cl);
  if (!dW(mech, oo, 'A base (pyridine/water) removes the O–H proton: the tosylate R–OTs.')) return null;
  const ac = mech.add('CC(=O)[O-]', cc, { dist: 1.8 * BL }); const oa = [...ac.values()].find(i => el(mech.m, i) === 'O' && (mech.m.atoms.get(i).chg || 0) === -1); if (oa == null) return null;
  mech.step([[[oa], [oa, cc]], [[cc, oo], [oo]]], 'Acetate attacks from the back side and TsO⁻ leaves (SN2: inversion).', ['AcO⁻']); mech.dropFrag(oo);
  const ca = mech.m.nbrs(oa).find(i => el(mech.m, i) === 'C' && i !== cc); const oc = mech.m.nbrs(ca).find(i => el(mech.m, i) === 'O' && mech.m.bondBetween(ca, i).o === 2);
  const b = addOH(mech, ca); mech.step([[[b], [b, ca]], [[ca, oc], [oc]]], 'OH⁻ attacks the ester C=O.', ['NaOH']); mech.step([[[oc], [oc, ca]], [[ca, oa], [oa]]], 'The C=O re-forms and the alkoxide leaves (the inverted C–O bond is never touched).');
  const hb = mech.H(b); mech.step([[[oa], [oa, hb]], [[hb, b], [b]]], 'Acid–base: the alkoxide takes the acid proton: the alcohol with inverted configuration.'); mech.dropFrag(ca);
  const f = pickFrag(mech.m, P); return f ? { steps: mech.steps, product: f } : null; });
/* Lossen: RCOCl + NH2OH -> hydroxamic acid, O-acylation by a second RCOCl, base -> isocyanate -> amine */
W('curtius_lossen', (m, o) => { const P = o.product; const q = M(m, '[CX3](=[OX1])[Cl,Br]')[0]; if (!q) return null; const [cc, oc, cl] = q; const r = m.nbrs(cc).find(n => n !== oc && n !== cl); if (r == null) return null;
  for (const water of [true, false]) { try { const mech = new Mech(m); const ha = mech.add('NO', cc, { att: 1, dist: 1.75 * BL }); const nn = ha.get(1), on = ha.get(2);
    mech.step([[[nn], [nn, cc]], [[cc, oc], [oc]]], 'NH₂OH attacks the acyl chloride through N (the better nucleophile).', ['NH₂OH']); mech.step([[[oc], [oc, cc]], [[cc, cl], [cl]]], 'C=O re-forms and Cl⁻ leaves.'); mech.dropFrag(cl);
    if (!dW(mech, nn, 'Loss of H⁺: the hydroxamic acid R–CO–NH–OH.')) continue;
    const cp = mech.add(m.sub(E.fragIds(m, cc)), on, { dist: 2.4 * BL }); const c2 = cp.get(cc), oc2 = cp.get(oc), cl2 = cp.get(cl);
    mech.step([[[on], [on, c2]], [[c2, oc2], [oc2]]], 'The N–OH oxygen attacks a second acyl chloride.'); mech.step([[[oc2], [oc2, c2]], [[c2, cl2], [cl2]]], 'Cl⁻ leaves: the O-acyl hydroxamate (a good leaving group on O).'); mech.dropFrag(cl2);
    if (!dW(mech, on, 'Loss of H⁺.')) continue; if (!dOH(mech, nn, 'OH⁻ removes the N–H proton.', ['NaOH'])) continue;
    mech.step([[[cc, r], [r, nn]], [[nn, on], [on]], [[nn], [nn, cc]]], 'Lossen rearrangement: R migrates from C to N as the carboxylate leaves: the isocyanate R–N=C=O.', ['Δ']); mech.dropFrag(on);
    if (water) { const w = addW(mech, cc); mech.step([[[w], [w, cc]], [[cc, nn], [nn]]], 'Water adds to the isocyanate carbon.'); const hw = mech.H(w); mech.step([[[nn], [nn, hw]], [[hw, w], [w]]], 'Proton transfer to N: the carbamic acid.');
      if (!dW(mech, w, 'Loss of the O–H proton.')) continue; mech.step([[[w], [w, cc]], [[cc, nn], [nn]]], 'CO₂ leaves: R–NH⁻.'); mech.dropFrag(cc); const s = addSp(mech, '[H]O', nn); mech.step([[[nn], [nn, s.H]], [[s.H, s.O], [s.O]]], 'Water protonates N: the 1° amine, one carbon shorter.'); mech.dropFrag(s.O); }
    const f = pickFrag(mech.m, P); if (f) return { steps: mech.steps, product: f }; } catch (e) { } } return null; });
/* imide / N-alkylphthalimide hydrolysis in base (Gabriel last step) */
SPEC.push({ last: true, run(st, c, o) { const L = st.L; for (const a of L.atoms.values()) { if (a.el !== 'N') continue; const acs = L.nbrs(a.id).filter(n => el(L, n) === 'C' && L.nbrs(n).some(z => el(L, z) === 'O' && L.bondBetween(n, z).o === 2)); if (acs.length !== 2) continue;
  try { const mech = new Mech(L); const nn = a.id;
    for (const [i, ca] of acs.entries()) { const oc = mech.m.nbrs(ca).find(z => el(mech.m, z) === 'O' && mech.m.bondBetween(ca, z).o === 2); const b = addOH(mech, ca);
      mech.step([[[b], [b, ca]], [[ca, oc], [oc]]], `OH⁻ attacks ${i ? 'the second' : 'one'} C=O of the imide.`, ['NaOH', 'Δ']); mech.step([[[oc], [oc, ca]], [[ca, nn], [nn]]], 'The C=O re-forms and the C–N bond breaks (N⁻ leaves).');
      const hb = mech.H(b); mech.step([[[nn], [nn, hb]], [[hb, b], [b]]], 'Proton transfer from the new COOH to N⁻: a carboxylate and N–H.'); }
    const p = pickFrag(mech.m, o.product); if (p) return { steps: mech.steps, product: p }; } catch (e) { } } return null; } });
/* HVZ: PBr3 makes the acyl bromide, which enolises; the enol takes Br+ from Br2; water returns the acid */
WX('hvz', (m, o, c) => { const P = o.product; const X = /Cl2|Cl₂/.test(raw(c)) ? 'Cl' : 'Br'; const q = M(m, '[CX4;!H0][CX3](=[OX1])[OX2H1]')[0]; if (!q) return null; const [ca, cc, od, oh] = q; const mech = new Mech(m);
  const pb = mech.add(`P(${X})(${X})${X}`, oh, { att: 1, dist: 1.8 * BL }); const pp = pb.get(1); const x1 = mech.m.nbrs(pp).find(n => el(mech.m, n) === X);
  mech.step([[[oh], [oh, pp]], [[pp, x1], [x1]]], `Red P + ${X}₂ give P${X}₃; the acid OH attacks P and ${X}⁻ leaves.`, ['red P', X + '₂']);
  mech.step([[[x1], [x1, cc]], [[cc, od], [od]]], `${X}⁻ adds to the C=O carbon.`); mech.step([[[od], [od, cc]], [[cc, oh], [oh]]], `The C=O re-forms and HOP${X}₂ leaves: the acyl ${X === 'Br' ? 'bromide' : 'chloride'}.`); mech.dropFrag(oh);
  pX(mech, od, `H${X} (formed in the first steps) protonates the acyl halide C=O.`, ['H' + X]); const h = mech.H(ca); const w = addW(mech, h); mech.step([[[w], [w, h]], [[h, ca], [ca, cc]], [[cc, od], [od]]], 'Loss of the α-H: the enol (an acyl halide enolises far more easily than the acid).'); mech.dropFrag(w);
  const xx = mech.add(X + X, ca, { dist: 1.8 * BL }); const y1 = xx.get(1), y2 = xx.get(2); mech.step([[[od], [od, cc]], [[cc, ca], [ca, y1]], [[y1, y2], [y2]]], `The enol C=C attacks ${X}₂: ${X} goes onto the α-carbon.`, [X + '₂']); mech.dropFrag(y2);
  if (!dW(mech, od, `Loss of H⁺: the α-${X === 'Br' ? 'bromo' : 'chloro'} acyl halide.`)) return null; const xc = mech.m.nbrs(cc).find(n => el(mech.m, n) === X);
  const w2 = addW(mech, cc); mech.step([[[w2], [w2, cc]], [[cc, od], [od]]], 'Water attacks the acyl halide C=O (work-up).', ['H₂O']); mech.step([[[od], [od, cc]], [[cc, xc], [xc]]], `C=O re-forms and ${X}⁻ leaves.`); mech.dropFrag(xc);
  if (!dW(mech, w2, `Loss of H⁺: the α-${X === 'Br' ? 'bromo' : 'chloro'} carboxylic acid.`)) return null; const f = pickFrag(mech.m, P); return f ? { steps: mech.steps, product: f } : null; });
/* Perkin: anhydride enolate adds to ArCHO, intramolecular acetyl transfer, E1cB loss of acetate, hydrolysis */
WX('perkin', (m, o) => { const P = o.product; const q = M(m, '[CX3H1](=[OX1])c')[0]; if (!q) return null; const [ca, oa] = q; const mech = new Mech(m);
  const an = mech.add('CC(=O)OC(C)=O', ca, { dist: 3 * BL }); const ids = [...an.values()]; const Cs = ids.filter(i => el(mech.m, i) === 'C'); const cms = Cs.filter(i => mech.m.nbrs(i).filter(n => el(mech.m, n) !== 'H').length === 1);
  const cm = cms[0]; const cco = mech.m.nbrs(cm).find(n => el(mech.m, n) === 'C'); const oco = mech.m.nbrs(cco).find(n => el(mech.m, n) === 'O' && mech.m.bondBetween(cco, n).o === 2); const ob = mech.m.nbrs(cco).find(n => el(mech.m, n) === 'O' && n !== oco);
  const c2 = mech.m.nbrs(ob).find(n => n !== cco); const o2 = mech.m.nbrs(c2).find(n => el(mech.m, n) === 'O' && mech.m.bondBetween(c2, n).o === 2);
  const h = mech.H(cm); const b = mech.add('CC(=O)[O-]', h, { dist: 1.6 * BL }); const bo = [...b.values()].find(i => el(mech.m, i) === 'O' && (mech.m.atoms.get(i).chg || 0) === -1);
  mech.step([[[bo], [bo, h]], [[h, cm], [cm, cco]], [[cco, oco], [oco]]], 'Acetate (from CH₃COONa) removes an α-H of the anhydride: its enolate.', ['CH₃COONa', 'Δ']); mech.dropFrag(bo);
  mech.step([[[oco], [oco, cco]], [[cco, cm], [cm, ca]], [[ca, oa], [oa]]], 'The enolate carbon adds to the aldehyde C=O: an alkoxide.');
  mech.step([[[oa], [oa, c2]], [[c2, o2], [o2]]], 'The alkoxide attacks the other C=O of the anhydride (intramolecular acetyl transfer, six-membered ring).'); mech.step([[[o2], [o2, c2]], [[c2, ob], [ob]]], 'C=O re-forms and the carboxylate leaves: an O-acetyl group on the new carbon.');
  const h2 = mech.H(cm); const b2 = mech.add('CC(=O)[O-]', h2, { dist: 1.6 * BL }); const bo2 = [...b2.values()].find(i => el(mech.m, i) === 'O' && (mech.m.atoms.get(i).chg || 0) === -1);
  mech.step([[[bo2], [bo2, h2]], [[h2, cm], [cm, ca]], [[ca, oa], [oa]]], 'E1cB: the second α-H goes and acetate leaves: the C=C (conjugated with the ring, trans).', ['Δ']); mech.dropFrag(bo2); mech.dropFrag(oa);
  pX(mech, ob, 'Acid work-up: the carboxylate is protonated: cinnamic acid.', ['H₃O⁺']); const f = pickFrag(mech.m, P); return f ? { steps: mech.steps, product: f } : null; });
Object.assign(G, { epoxides });
})(typeof window !== 'undefined' ? window : globalThis);

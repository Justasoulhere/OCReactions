/* engine_r20_gen4.js: mechanism builders, part 4 of 5 (see engine_r20_gen.js). */
(function (root) {
'use strict';
const G = root.R20G; if (!G) return;
const { C, E, BL, el, Mech, key, deprot, M, spec, W, raw, addSp, addW, addOH, addMetal, pX, dW, metalId, valid, WX, pickFrag } = G;
/* Sn / HCl (or Fe / HCl): Ar-NO2 -> Ar-NO -> Ar-NHOH -> Ar-NH2, each 2-electron stage drawn as e-, H+, e-, H+ */
W('nitro_red', (m, o, c) => {
  if (!/\bSn\b|\bFe\b|\bZn\b|tin|iron/i.test(raw(c))) return null; const P = o.product; const q = M(m, '[N+](=[OX1])[OX1-]')[0]; if (!q) return null; const [n, oa, ob] = q;
  const nm = /\bFe\b|iron/i.test(raw(c)) ? 'Fe' : /\bZn\b/i.test(raw(c)) ? 'Zn' : 'Sn'; const mech = new Mech(m);
  const give = (rad) => addMetal(mech, '[' + nm + ']', n, rad);
  pX(mech, ob, 'HCl protonates the nitro O⁻.', ['HCl']);
  let mt = give(2); mech.step([[[mt], [n], 1], [[n, oa], [oa]]], `${nm} gives one electron to N (fishhook); the N=O π pair moves onto O.`, [nm]);
  pX(mech, oa, 'That O⁻ is protonated: Ar–N(OH)₂ radical cation.', ['HCl']);
  mech.step([[[mt], [n], 2]], `${nm} gives its second electron, pairing with the N radical: Ar–N(OH)₂.`, [nm]); mech.dropFrag(mt);
  pX(mech, ob, 'H⁺ on one OH.', ['HCl']); mech.step([[[oa], [oa, n]], [[n, ob], [ob]]], 'Water leaves as the other O forms N=O⁺H.'); mech.dropFrag(ob);
  if (!dW(mech, oa, 'Loss of H⁺: nitrosobenzene Ar–N=O (stage 1, 2 e⁻).')) return null;
  mt = give(2); mech.step([[[mt], [n], 1], [[n, oa], [oa]]], `${nm} gives one electron to N; the N=O π pair moves onto O.`, [nm]);
  pX(mech, oa, 'The O⁻ is protonated.', ['HCl']); mech.step([[[mt], [n], 2]], `The second electron pairs with the N radical: Ar–N⁻–OH.`, [nm]); mech.dropFrag(mt);
  pX(mech, n, 'N is protonated: phenylhydroxylamine Ar–NH–OH (stage 2, 2 e⁻).', ['HCl']);
  pX(mech, oa, 'H⁺ on the OH.', ['HCl']); mt = give(2); mech.step([[[mt], [n], 1], [[n, oa], [oa]]], `${nm} gives one electron to N as water leaves: the aminyl radical Ar–NH•.`, [nm]); mech.dropFrag(oa);
  mech.step([[[mt], [n], 2]], 'The second electron pairs it: Ar–NH⁻.', [nm]); mech.dropFrag(mt);
  pX(mech, n, 'N picks up H⁺: aniline (stage 3; 6 e⁻ and 6 H⁺ in all). In HCl it is the anilinium salt until a base work-up.', ['HCl']);
  const f = pickFrag(mech.m, P); return f ? { steps: mech.steps, product: f } : null;
});

/* cumene process: radical-chain autoxidation, then acid (Hock) rearrangement */
WX('cumene', (m, o) => {
  const P = o.product; const q = M(m, '[CX4H1]([#6])([#6])c')[0]; if (!q) return null; const [cc, , , ar] = q;
  const mech = new Mech(m); const og = mech.add('[O][O]', cc, { dist: 1.8 * BL }); const o1 = og.get(1), o2 = og.get(2); mech.m.atoms.get(o1).rad = 1; mech.m.atoms.get(o2).rad = 1;
  const h = mech.H(cc); mech.step([[[o2], [o2, h], 1], [[cc, h], [o2, h], 1], [[cc, h], [cc], 1]], 'O₂ (a diradical) takes the weak benzylic H atom: the cumyl radical (initiation).', ['O₂']); mech.dropFrag(o2);
  const og2 = mech.add('[O][O]', cc, { dist: 1.8 * BL }); const o3 = og2.get(1), o4 = og2.get(2); mech.m.atoms.get(o3).rad = 1; mech.m.atoms.get(o4).rad = 1;
  mech.step([[[cc], [cc, o3], 1], [[o3], [cc, o3], 1]], 'The cumyl radical adds to O₂: the cumylperoxyl radical R–O–O•.', ['O₂']);
  const cp = mech.add(m.sub(E.fragIds(m, cc)), o4, { dist: 2.6 * BL }); const c2 = cp.get(cc); const h2 = mech.H(c2);
  mech.step([[[o4], [o4, h2], 1], [[c2, h2], [o4, h2], 1], [[c2, h2], [c2], 1]], 'It takes the benzylic H of another cumene: cumene hydroperoxide, and a new cumyl radical carries the chain on.', ['O₂']); mech.dropFrag(c2);
  pX(mech, o4, 'H₃O⁺ protonates the terminal –OH of the hydroperoxide.', ['H₃O⁺']);
  mech.step([[[cc, ar], [ar, o3]], [[o3, o4], [o4]]], 'The phenyl group migrates from C to O as water leaves (a 1,2-shift onto oxygen): an oxocarbenium ion.'); mech.dropFrag(o4);
  const w = addW(mech, cc); mech.step([[[w], [w, cc]]], 'Water attacks the cation.'); if (!dW(mech, w, 'Loss of H⁺: a hemiketal.')) return null;
  pX(mech, o3, 'H⁺ on the O–Ph oxygen.', ['H₃O⁺']); mech.step([[[w], [w, cc]], [[cc, o3], [o3]]], 'The O–H lone pair forms C=O⁺H as phenol leaves.');
  if (!dW(mech, w, 'Loss of H⁺: acetone, alongside phenol.')) return null;
  const f = pickFrag(mech.m, P); return f ? { steps: mech.steps, product: f } : null;
});

/* aldol-type condensations (aldol, Claisen-Schmidt, Knoevenagel/Doebner, acid-catalysed self-condensation): enumerate donor/acceptor pairs, keep the one that gives the reported product */
function condense(m, o, c) {
  const P = o.product, want = key(P); const r = raw(c);
  const acid = /H2SO4|H₂SO₄|HCl|H\+|H⁺|acid|H3O|BF3/i.test(r) && !/NaOH|KOH|OH-|OH⁻|pyridine|piperidine|NaOEt|EtO|AcONa|CH3COONa|base/i.test(r); const pyr = /pyridine|piperidine/i.test(r);
  const fr = m.frags(); const variants = [null].concat(fr.map(f => f));
  for (const cp of variants) {
    const proto = new Mech(m); let cmap = null; if (cp) cmap = proto.add(m.sub(cp), cp.find(id => el(m, id) !== 'H'), { dist: 3.0 * BL });
    const Mx = proto.m; const donors = M(Mx, '[CX4;!H0][CX3]=[OX1]').concat(M(Mx, '[CX4;!H0][CX2]#[NX1]')); const accs = M(Mx, '[CX3;!$(C[OX2]);!$(C[NX3]);!$(C[OX1-])]=[OX1]');
    for (const [d, dz, dzO] of donors) for (const [a, ao] of accs) {
      if (a === dz || d === a) continue;
      for (const mode of ['add', 'dehyd', 'decarb']) { let ok = true; const mech = new Mech(proto.m);
        try {
          if (!acid) {
            const h = mech.H(d); if (h == null) { ok = false; break; } let b, bh;
            if (pyr) { const bm = mech.add('c1ccncc1', h, { dist: 1.6 * BL }); b = [...bm.values()].find(i => el(mech.m, i) === 'N'); } else b = addOH(mech, h);
            mech.step([[[b], [b, h]], [[h, d], [d, dz]], [[dz, dzO], [dzO]]], `${pyr ? 'The base (pyridine)' : 'OH⁻'} removes an α-H: the enolate (a carbanion next to C=O).`, [pyr ? 'pyridine' : 'OH⁻']);
            mech.step([[[dzO], [dzO, dz]], [[dz, d], [d, a]], [[a, ao], [ao]]], 'The enolate carbon attacks the other C=O carbon: a new C–C bond and an alkoxide.');
            if (pyr) { mech.step([[[ao], [ao, h]], [[h, b], [b]]], 'The pyridinium ion gives the proton back to the alkoxide (β-hydroxy compound).'); mech.dropFrag(b); }
            else { mech.dropFrag(b); const w = addSp(mech, '[H]O', ao); mech.step([[[ao], [ao, w.H]], [[w.H, w.O], [w.O]]], 'The alkoxide takes H⁺ from water: the aldol (β-hydroxy carbonyl).'); mech.dropFrag(w.O); }
            if (mode === 'dehyd') { const h2 = mech.H(d); if (h2 == null) { ok = false; } else { const b2 = addOH(mech, h2); mech.step([[[b2], [b2, h2]], [[h2, d], [d, dz]], [[dz, dzO], [dzO]]], 'A second α-H is removed (the enolate again).', ['Δ']); mech.dropFrag(b2);
              mech.step([[[dzO], [dzO, dz]], [[dz, d], [d, a]], [[a, ao], [ao]]], 'E1cB: the C=C forms as OH⁻ leaves; it is conjugated with C=O (α,β-unsaturated product).', ['Δ']); mech.dropFrag(ao); } }
            if (mode === 'decarb') { const cx = mech.m.nbrs(d).find(n => n !== dz && n !== a && el(mech.m, n) === 'C' && mech.m.nbrs(n).filter(z => el(mech.m, z) === 'O').length === 2); if (cx == null) { ok = false; } else {
              const oB = mech.m.nbrs(cx).find(z => el(mech.m, z) === 'O' && mech.m.bondBetween(cx, z).o === 1 && E.hTot(mech.m, z) > 0); if (oB == null) { ok = false; } else { const hB = mech.H(oB); const bm = mech.add(pyr ? 'c1ccncc1' : '[OH-]', hB, { dist: 1.5 * BL }); const b3 = [...bm.values()].find(i => el(mech.m, i) === (pyr ? 'N' : 'O'));
                mech.step([[[b3], [b3, hB]], [[hB, oB], [oB]]], 'The base takes the COOH proton: a carboxylate.', ['Δ']); mech.dropFrag(b3);
                mech.step([[[oB], [oB, cx]], [[cx, d], [d, a]], [[a, ao], [ao]]], 'Decarboxylative elimination: CO₂ leaves, the C=C forms and OH⁻ is lost (Doebner).', ['Δ']); mech.dropFrag(cx); mech.dropFrag(ao); } } }
          } else {
            pX(mech, dzO, 'H⁺ protonates the C=O of the molecule that will become the enol.', ['H⁺']);
            const h = mech.H(d); if (h == null) { ok = false; break; } const w = addW(mech, h); mech.step([[[w], [w, h]], [[h, d], [d, dz]], [[dz, dzO], [dzO]]], 'Water removes an α-H: the enol (the nucleophile).'); mech.dropFrag(w);
            pX(mech, ao, 'H⁺ activates the other C=O (the electrophile).', ['H⁺']);
            mech.step([[[dzO], [dzO, dz]], [[dz, d], [d, a]], [[a, ao], [ao]]], 'The enol C=C attacks the protonated C=O: a new C–C bond.');
            if (!dW(mech, dzO, 'Loss of H⁺: the β-hydroxy carbonyl (aldol).')) { ok = false; }
            if (ok && mode === 'dehyd') { pX(mech, ao, 'H⁺ on the OH (heat).', ['Δ']); const h2 = mech.H(d); if (h2 == null) ok = false; else { const w2 = addW(mech, h2); mech.step([[[w2], [w2, h2]], [[h2, d], [d, a]], [[a, ao], [ao]]], 'Water takes the α-H as water leaves: the conjugated C=C (α,β-unsaturated carbonyl).', ['Δ']); mech.dropFrag(w2); mech.dropFrag(ao); } }
            if (mode === 'decarb') ok = false;
          }
        } catch (e) { ok = false; }
        if (!ok) continue; const f = pickFrag(mech.m, P); if (f && valid(mech.steps)) return { steps: mech.steps, product: f }; } }
  }
  return null;
}
for (const id of ['knoevenagel', 'acid_aldol', 'aldol_acid41', 'claisen_schmidt41', 'aldol', 'aldol_cond', 'crossed_aldol', 'intra_aldol', 'vinylogous41']) if (E.REC.some(x => x.id === id)) W(id, condense);

/* ---------- run 42c batch 3: Curtius, tosylate inversion, reductive amination, Mannich, diol cleavage, orthoesters, Reformatsky ---------- */
function curtiusFrom(mech, cc, nA, nB, nC, r, water) {
  mech.step([[[cc, r], [r, nA]], [[nA, nB], [nA, cc]], [[nA, nB], [nB]], [[nC], [nB, nC]]], 'On warming, R migrates from C to N as N₂ leaves (with retention): the isocyanate R–N=C=O (Curtius).', ['Δ']); mech.dropFrag(nB);
  if (!water) return true; const w = addW(mech, cc); mech.step([[[w], [w, cc]], [[cc, nA], [nA]]], 'Water adds to the isocyanate carbon.');
  const hw = mech.H(w); mech.step([[[nA], [nA, hw]], [[hw, w], [w]]], 'Proton transfer to N: the carbamic acid R–NH–COOH.'); if (!dW(mech, w, 'Loss of the O–H proton: the carbamate.')) return false;
  mech.step([[[w], [w, cc]], [[cc, nA], [nA]]], 'CO₂ leaves (decarboxylation): R–NH⁻.'); mech.dropFrag(cc);
  const s = addSp(mech, '[H]O', nA); mech.step([[[nA], [nA, s.H]], [[s.H, s.O], [s.O]]], 'Water protonates N: the 1° amine, one carbon shorter.'); mech.dropFrag(s.O); return true;
}
W('curtius_drawn', (m, o) => { const P = o.product; const q = M(m, '[CX3](=[OX1])N=[N+]=[N-]')[0]; if (!q) return null; const [cc, , nA, nB, nC] = q; const r = m.nbrs(cc).find(n => n !== nA && el(m, n) !== 'O'); if (r == null) return null;
  for (const water of [false, true]) { const mech = new Mech(m); if (!curtiusFrom(mech, cc, nA, nB, nC, r, water)) continue; const f = pickFrag(mech.m, P); if (f) return { steps: mech.steps, product: f }; } return null; });
W('curtius_pot41', (m, o) => { const P = o.product; const q = M(m, '[CX3](=[OX1])[Cl,Br]')[0]; if (!q) return null; const [cc, oc, cl] = q; const r = m.nbrs(cc).find(n => n !== oc && n !== cl); if (r == null) return null;
  for (const water of [false, true]) { const mech = new Mech(m); const az = mech.add('[N-]=[N+]=[N-]', cc, { dist: 1.75 * BL }); const n1 = az.get(1), n2 = az.get(2), n3 = az.get(3);
    mech.step([[[n1], [n1, cc]], [[cc, oc], [oc]]], 'Azide ion attacks the acyl carbon: tetrahedral intermediate.', ['N₃⁻']); mech.step([[[oc], [oc, cc]], [[cc, cl], [cl]]], 'The C=O re-forms and Cl⁻ leaves: the acyl azide.'); mech.dropFrag(cl);
    if (!curtiusFrom(mech, cc, n1, n2, n3, r, water)) continue; const f = pickFrag(mech.m, P); if (f) return { steps: mech.steps, product: f }; } return null; });
/* ROH -> tosylate (retention) -> acetate by SN2 (inversion) -> NaOH hydrolysis of the ester */
W('tosyl_inversion', (m, o) => { const P = o.product; const q = M(m, '[OX2H1][CX4]')[0]; if (!q) return null; const [oo, cc] = q; const mech = new Mech(m);
  const ts = mech.add('Cc1ccc(cc1)S(=O)(=O)Cl', oo, { dist: 1.9 * BL }); const S = [...ts.values()].find(i => el(mech.m, i) === 'S'); const cl = [...ts.values()].find(i => el(mech.m, i) === 'Cl');
  mech.step([[[oo], [oo, S]], [[S, cl], [cl]]], 'The alcohol O attacks S of TsCl and Cl⁻ leaves (the C–O bond is untouched: retention).', ['TsCl']); mech.dropFrag(cl);
  if (!deprot(mech, oo, 'Pyridine/base removes the O–H proton: the tosylate R–OTs.', 'c1ccncc1', null, ['pyridine'])) return null;
  const ac = mech.add('CC(=O)[O-]', cc, { dist: 1.8 * BL }); const oa = [...ac.values()].find(i => el(mech.m, i) === 'O' && (mech.m.atoms.get(i).chg || 0) === -1);
  mech.step([[[oa], [oa, cc]], [[cc, oo], [oo]]], 'Acetate attacks from the back side and TsO⁻ leaves (SN2: inversion).', ['AcO⁻']); mech.dropFrag(oo);
  const ca = mech.m.nbrs(oa).find(i => el(mech.m, i) === 'C'); const oc = mech.m.nbrs(ca).find(i => el(mech.m, i) === 'O' && mech.m.bondBetween(ca, i).o === 2);
  const b = addOH(mech, ca); mech.step([[[b], [b, ca]], [[ca, oc], [oc]]], 'OH⁻ attacks the ester C=O.', ['NaOH']); mech.step([[[oc], [oc, ca]], [[ca, oa], [oa]]], 'The C=O re-forms and the alkoxide leaves (the inverted C–O bond is never touched).');
  const hb = mech.H(b); mech.step([[[oa], [oa, hb]], [[hb, b], [b]]], 'Acid–base: the alkoxide takes the acetic acid proton: the alcohol with inverted configuration.'); mech.dropFrag(ca);
  const f = pickFrag(mech.m, P); return f ? { steps: mech.steps, product: f } : null; });
/* imine / iminium formation from C=O + N-H (used by reductive amination and Mannich) */
function iminium(mech, nn, cc, oo) { mech.step([[[nn], [nn, cc]], [[cc, oo], [oo]]], 'The amine N attacks the C=O carbon.'); const h = mech.H(nn); if (h == null) return false;
  mech.step([[[oo], [oo, h]], [[h, nn], [nn]]], 'Proton transfer from N⁺–H to O⁻: the carbinolamine.'); pX(mech, oo, 'H⁺ on the OH.', ['H⁺']);
  mech.step([[[nn], [nn, cc]], [[cc, oo], [oo]]], 'The N lone pair pushes out water: the iminium ion C=N⁺.'); mech.dropFrag(oo); return true; }
W('nabh3cn', (m, o) => { const P = o.product; for (const [cc, oo] of M(m, '[CX3]=[OX1]')) for (const [nn] of M(m, '[NX3;!H0;!$(NC=O)]')) { try { const mech = new Mech(m); if (!iminium(mech, nn, cc, oo)) continue;
    if ((mech.m.atoms.get(nn).chg || 0) === 1 && E.hTot(mech.m, nn) > 0 && false) { }
    const bh = mech.add('[BH3-]C#N', cc, { dist: 1.8 * BL }); const B = bh.get(1); const hb = mech.H(B); mech.step([[[B, hb], [hb, cc]], [[cc, nn], [nn]]], 'NaBH₃CN (a mild hydride donor that leaves C=O alone) gives H⁻ to the iminium carbon: the amine.', ['NaBH₃CN']); mech.dropFrag(B);
    if ((mech.m.atoms.get(nn).chg || 0) === 1) { if (!dW(mech, nn, 'Loss of H⁺: the free amine.')) continue; }
    const f = pickFrag(mech.m, P); if (f) return { steps: mech.steps, product: f }; } catch (e) { } } return null; });
W('mannich41', (m, o) => { const P = o.product; const hc = M(m, '[CH2]=[OX1]')[0]; if (!hc) return null; const [cf, of] = hc;
  for (const [nn] of M(m, '[NX3;H1,H2;!$(NC=O)]')) for (const [ca, ck, ok] of M(m, '[CX4;!H0][CX3](=[OX1])[#6]')) { try { if (ck === cf) continue; const mech = new Mech(m); if (!iminium(mech, nn, cf, of)) continue;
    if ((mech.m.atoms.get(nn).chg || 0) === 1 && E.hTot(mech.m, nn) > 0) { }
    pX(mech, ok, 'H⁺ on the ketone C=O.', ['H⁺']); const h = mech.H(ca); const w = addW(mech, h); mech.step([[[w], [w, h]], [[h, ca], [ca, ck]], [[ck, ok], [ok]]], 'Water removes an α-H: the enol.'); mech.dropFrag(w);
    mech.step([[[ok], [ok, ck]], [[ck, ca], [ca, cf]], [[cf, nn], [nn]]], 'The enol attacks the iminium carbon (CH₂=N⁺R₂): a new C–C bond.'); if (!dW(mech, ok, 'Loss of H⁺: the β-amino ketone (Mannich base).')) continue;
    const f = pickFrag(mech.m, P); if (f) return { steps: mech.steps, product: f }; } catch (e) { } } return null; });
/* vicinal diol cleavage: cyclic periodate (HIO4) or lead(IV) ester, then a one-step fragmentation */
function diolCleave(mech, o1, c1, c2, o2, reag) {
  const g = spec(reag === 'Pb' ? 'CC(=O)O[Pb](OC(C)=O)(OC(C)=O)OC(C)=O' : 'OI(=O)(=O)=O'); const X0 = metalId(g, reag); const mt = mech.add(g, o1, { att: X0, dist: 1.8 * BL }).get(X0);
  const h1 = mech.H(o1); if (h1 == null) return false;
  if (reag === 'Pb') { const l1 = mech.m.nbrs(mt).find(n => el(mech.m, n) === 'O'); mech.step([[[o1], [o1, mt]], [[mt, l1], [l1]]], 'An OH oxygen attacks lead and an acetate leaves.', ['Pb(OAc)₄']);
    mech.step([[[l1], [l1, h1]], [[h1, o1], [o1]]], 'The acetate takes the O–H proton.'); mech.dropFrag(l1); const h2 = mech.H(o2); if (h2 == null) return false;
    const l2 = mech.m.nbrs(mt).find(n => el(mech.m, n) === 'O' && n !== o1); mech.step([[[o2], [o2, mt]], [[mt, l2], [l2]]], 'The second OH closes the five-membered cyclic ester on lead.'); mech.step([[[l2], [l2, h2]], [[h2, o2], [o2]]], 'Proton transfer to acetate.'); mech.dropFrag(l2); }
  else { const od = mech.m.nbrs(mt).find(n => el(mech.m, n) === 'O' && mech.m.bondBetween(mt, n).o === 2);
    mech.step([[[o1], [o1, mt]], [[mt, od], [od]]], 'An OH oxygen attacks iodine of HIO₄; an I=O π pair moves onto O.', ['HIO₄']); mech.step([[[od], [od, h1]], [[h1, o1], [o1]]], 'Proton transfer from O⁺–H to that O⁻.');
    pX(mech, od, 'H⁺ on the new I–OH: it can leave as water.', ['H⁺']); mech.step([[[o2], [o2, mt]], [[mt, od], [od]]], 'The second OH attacks iodine and water leaves: the cyclic periodate ester.'); mech.dropFrag(od); if (!dW(mech, o2, 'Loss of H⁺.')) return false; }
  mech.step([[[c1, c2], [c2, o2]], [[o2, mt], [mt]], [[o1], [o1, c1]], [[o1, mt], [o1]]], `The cyclic ester falls apart in one step: the C–C bond breaks and both carbons become C=O (${reag === 'Pb' ? 'Pb(IV) → Pb(II)' : 'I(VII) → I(V)'}).`); mech.dropFrag(mt); return true;
}
W('hio4_all', (m, o, c) => { const P = o.product; const reag = /Pb/.test(raw(c)) ? 'Pb' : 'I'; for (const [o1, c1, c2, o2] of M(m, '[OX2H1][CX4][CX4][OX2H1]')) { try { const mech = new Mech(m); if (!diolCleave(mech, o1, c1, c2, o2, reag)) continue; const f = pickFrag(mech.m, P); if (f) return { steps: mech.steps, product: f }; } catch (e) { } } return null; });
WX('hio4_epox', (m, o) => { const P = o.product; for (const [c1, oe, c2] of M(m, '[CX4]1[OX2][CX4]1').flatMap(q => [q, [q[2], q[1], q[0]]])) { try { const mech = new Mech(m); pX(mech, oe, 'HIO₄ in water is acidic: H⁺ on the epoxide O.', ['HIO₄']);
    const w = addW(mech, c2); mech.step([[[w], [w, c2]], [[c2, oe], [oe]]], 'Water opens the protonated epoxide (back-side attack).'); if (!dW(mech, w, 'Loss of H⁺: the 1,2-diol.')) continue;
    if (!diolCleave(mech, oe, c1, c2, w, 'I')) continue; const f = pickFrag(mech.m, P); if (f) return { steps: mech.steps, product: f }; } catch (e) { } } return null; });
Object.assign(G, { condense, curtiusFrom, iminium, diolCleave });
})(typeof window !== 'undefined' ? window : globalThis);

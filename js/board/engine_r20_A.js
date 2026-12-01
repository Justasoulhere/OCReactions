(function (root) {
'use strict';
const C = root.Chem, E = root.EngineCore, R7 = root.EngineR7, R8 = root.EngineR8;
if (!R7 || !R8) return;
const { BL, el, P, unit, hTot, Mech } = E; const { wrap, key } = R7; const { prot } = R8;
const M = (m, sm) => { try { return C.matchAll(m, sm, {}); } catch (e) { return []; } };
const W = (id, build) => wrap(id, (m, o, c, all, k) => build(m, o, c, all, k));
function fin(mech, o) { const want = key(o.product); for (const ids of mech.m.frags()) { const p = E.cleanProduct(mech.m, ids); if (key(p) === want) return { steps: mech.steps, product: p }; } return { steps: mech.steps, product: mech.product() }; }
const firstAtom = map => [...map.values()][0];
function spec(smi) { const g = C.fromSmilesMB(smi, BL); if (!g) return null; for (const a of g.atoms.values()) a.hFix = null; return g; }

/* Alcohol oxidation: alkoxide -> chromate ester -> E2-like oxidation.  The
   same elementary sequence covers PCC, MnO2, Cu and the alcohol cases of
   dichromate/permanganate.  Acid/aqueous primary-alcohol cases that continue
   to acid are intentionally left to the plain recipe. */
/* run 42b: in acid (H2CrO4, K2Cr2O7/H2SO4, PCC, CrO3) there is no OH-: H+ activates a Cr-OH, the alcohol O attacks Cr, water leaves,
   water removes the O-H proton (chromate ester), then water takes the carbinol C-H as Cr leaves (E2-like). KMnO4 uses MnO4-. */
const ACIDOX = /H2SO4|H₂SO₄|H\+|H⁺|H3O|H₃O|Cr2O7|Cr₂O₇|CrO3|CrO₃|PCC|PDC|Jones|H2CrO4|H₂CrO₄|acid/i;
function oxEsterAcid(mech, cc, oo, mn) {
  const g = spec(mn ? 'O[Mn](=O)(=O)=O' : 'O[Cr](=O)(=O)O'); if (!g) return null; const M0 = [...g.atoms.values()].find(a => a.el === (mn ? 'Mn' : 'Cr')).id;
  const map = mech.add(g, oo, { att: M0, dist: 1.7 * BL }); const mt = map.get(M0); const nm = mn ? 'Mn' : 'Cr';
  const lg = mech.m.nbrs(mt).find(n => el(mech.m, n) === 'O' && mech.m.bondBetween(mt, n).o === 1 && n !== oo); if (lg == null) return null;
  prot(mech, lg, `H⁺ protonates an O–H on ${nm}: it can now leave as water.`, ['H⁺']);
  mech.step([[[oo], [oo, mt]], [[mt, lg], [lg]]], `The alcohol oxygen attacks ${nm} and water leaves.`); mech.dropFrag(lg);
  if (!R8.deprot(mech, oo, `Water removes the proton from that oxygen: the ${mn ? 'permanganate' : 'chromate'} ester R–O–${nm}.`, 'O')) return null;
  const h = mech.H(cc); if (h == null) return null; const w = mech.add('O', h, { dist: 1.45 * BL }); const wo = [...w.values()].find(id => el(mech.m, id) === 'O');
  mech.step([[[wo], [wo, h]], [[h, cc], [cc, oo]], [[oo, mt], [mt]]], `Water takes the C–H proton as the O–${nm} bond breaks (E2-like): C=O forms and the reduced metal leaves.`);
  mech.dropFrag(mt); mech.dropFrag(wo); return mt;
}
const alcoholOx = (m, o, c) => {
  if (c && ACIDOX.test(String(c.raw || ''))) { const q = M(m, '[CX4:1][OX2H1:2]').find(([cc]) => hTot(m, cc) > 0); if (!q) return null; const mech = new Mech(m); if (oxEsterAcid(mech, q[0], q[1], /Mn/.test(String(c.raw || ''))) == null) return null; return fin(mech, o); }
  const q = M(m, '[CX4:1][OX2H1:2]').find(([cc]) => hTot(m, cc) > 0); if (!q) return null;
  const [cc, oo] = q; const mech = new Mech(m);
  const ho = mech.H(oo); const b0 = mech.add('[OH-]', ho, { dist: 1.4 * BL }).get(1);
  mech.step([[[b0], [b0, ho]], [[ho, oo], [oo]]], 'Base removes the alcohol proton, giving the alkoxide that binds the oxidant.'); mech.dropFrag(b0);
  const g = spec('O[Cr](=O)(=O)O'); if (!g) return null; const cr0 = [...g.atoms.values()].find(a => a.el === 'Cr').id;
  const map = mech.add(g, oo, { att: cr0, dist: 1.7 * BL }); const cr = map.get(cr0);
  const lig = mech.m.nbrs(cr).find(n => n !== oo && el(mech.m, n) === 'O');
  mech.step([[[oo], [oo, cr]], [[cr, lig], [lig]]], 'The alkoxide oxygen attacks chromium and a chromate ligand leaves: the chromate ester.');
  const h = mech.H(cc); const b = mech.add('[OH-]', h, { dist: 1.45 * BL }).get(1);
  mech.step([[[b], [b, h]], [[h, cc], [cc, oo]], [[oo, cr], [cr]]], 'Base removes the carbinol C–H as the chromate ester collapses: C=O forms and the chromium group leaves.');
  mech.dropFrag(cr); return fin(mech, o);
};
W('alc_ox_mild', alcoholOx); W('kmno4hot', alcoholOx); W('oppenauer', alcoholOx);

/* Cold permanganate/osmium dihydroxylation: cyclic ester formation followed
   by two metal–oxygen cleavage/protonation events. */
W('diol', (m, o, c) => {
  const al = M(m, '[CX3:1]=[CX3:2]').find(([a, b]) => !E.aromSet(m).has(a) && !E.aromSet(m).has(b)); if (!al) return null;
  const [a, b] = al; const os = c.has('OsO4'); const g = spec(os ? 'O=[Os](=O)(=O)=O' : 'O=[Mn](=O)(=O)[O-]'); if (!g) return null;
  const mt0 = [...g.atoms.values()].find(x => x.el === (os ? 'Os' : 'Mn')).id; const dO = g.nbrs(mt0).filter(n => g.bondBetween(mt0, n).o === 2).slice(0, 2); const mech = new Mech(m);
  const map = mech.add(g, a, { att: mt0, dist: 2.2 * BL }); const mt = map.get(mt0), o1 = map.get(dO[0]), o2 = map.get(dO[1]);
  mech.step([[[a, b], [b, o2]], [[mt, o1], [o1, a]], [[o2, mt], [mt]]], `The alkene makes a cyclic ${os ? 'osmate' : 'manganate'} ester in a concerted syn addition.`);
  /* The ester is a real intermediate.  The metal centre is a spectator after
     heterolysis; removing it leaves the two C–O bonds whose implicit H atoms
     are the aqueous work-up product. */
  /* run 42b: real hydrolysis of the cyclic ester (both M–O bonds break heterolytically, then water protonates the two O⁻) */
  mech.step([[[o1, mt], [o1]], [[o2, mt], [o2]]], `Water hydrolyses the cyclic ${os ? 'osmate' : 'manganate'} ester: both metal–O bonds break and each oxygen keeps the electrons (two C–O⁻).`, ['H₂O']);
  mech.dropFrag(mt);
  const w1 = mech.add('O', o1, { dist: 1.5 * BL }); const w2 = mech.add('O', o2, { dist: 1.5 * BL });
  const W1 = [...w1.values()].find(id => el(mech.m, id) === 'O'), W2 = [...w2.values()].find(id => el(mech.m, id) === 'O');
  const h1 = mech.H(W1), h2 = mech.H(W2);
  mech.step([[[o1], [o1, h1]], [[h1, W1], [W1]], [[o2], [o2, h2]], [[h2, W2], [W2]]], 'Each C–O⁻ takes a proton from water: the syn 1,2-diol (and OH⁻).', ['H₂O']);
  mech.dropFrag(W1); mech.dropFrag(W2); return fin(mech, o);
});

/* Haloform: three explicit enolate/halogenation cycles, then hydroxide
   addition, C–CX3 cleavage and proton transfer. */
W('haloform', (m, o, c) => {
  const X = ((c.get('NaOCl') || {}).X) || (c.has('I2') ? 'I' : /br/i.test(c.raw) ? 'Br' : 'Cl');
  const mk = M(m, '[CH3:1][CX3:2]=[OX1:3]')[0]; if (!mk) return null; const [me, cc, ox] = mk; const mech = new Mech(m);
  for (let i = 0; i < 3; i++) {
    const h = mech.H(me); const base = mech.add('[OH-]', h, { dist: 1.4 * BL }).get(1);
    mech.step([[[base], [base, h]], [[h, me], [me, cc]], [[cc, ox], [ox]]], 'Hydroxide removes an alpha proton and the methyl ketone becomes its enolate.'); mech.dropFrag(base);
    const xs = mech.add(X + X, me, { dist: 1.7 * BL }); const x1 = xs.get(1), x2 = xs.get(2);
    mech.step([[[ox], [ox, cc]], [[cc, me], [me, x1]], [[x1, x2], [x2]]], `The enolate attacks ${X}2; one alpha-${X} is installed and halide leaves.`); mech.dropFrag(x2);
  }
  const w = mech.add('[OH-]', cc, a => a.el === 'O', { dist: 1.6 * BL }).get(1);
  mech.step([[[w], [w, cc]], [[cc, ox], [ox]]], 'Hydroxide adds to the carbonyl carbon, giving the tetrahedral intermediate.');
  mech.step([[[ox], [ox, cc]], [[cc, me], [me]]], `The carbonyl reforms and trihalomethyl anion leaves.`);
  const h = mech.H(w); mech.step([[[me], [me, h]], [[h, w], [w]]], `The trihalomethyl anion takes a proton to give haloform.`);
  return fin(mech, o);
});

/* Periodate cleavage of ethylene glycol (the unambiguous two-carbon case).
   More substituted polyols need repeated site selection and are left to the
   Board result rather than risking a wrong atom mapping. */
W('hio4_all', (m, o) => {
  if (key(m) !== key(spec('OCCO'))) return null;
  const q = []; for (const x of M(m, '[CX4:1][OX2H1:2]')) for (const y of M(m, '[CX4:1][OX2H1:2]')) if (x[0] !== y[0] && m.bondBetween(x[0], y[0])) { q.push([x[0], x[1], y[0], y[1]]); break; }
  if (!q.length) return null; const [c1, o1, c2, o2] = q[0]; const mech = new Mech(m);
  for (const oo of [o1, o2]) { const h = mech.H(oo); const b = mech.add('[OH-]', h, { dist: 1.4 * BL }).get(1); mech.step([[[b], [b, h]], [[h, oo], [oo]]], 'Base reveals the alcohol oxygen for ester formation.'); mech.dropFrag(b); }
  const g = spec('O=[I](=O)(=O)O'); if (!g) return null; const i0 = [...g.atoms.values()].find(a => a.el === 'I').id; const map = mech.add(g, o1, { att: i0, dist: 1.7 * BL }); const ii = map.get(i0); const lig = mech.m.nbrs(ii).filter(n => el(mech.m, n) === 'O').slice(0, 2);
  mech.step([[[o1], [o1, ii]], [[ii, lig[0]], [lig[0]]], [[o2], [o2, ii]], [[ii, lig[1]], [lig[1]]]], 'The two alkoxide oxygens displace periodate ligands, making the cyclic periodate ester.');
  mech.step([[[o1, ii], [o1, c1]], [[o2, ii], [o2, c2]], [[c1, c2], [c2]]], 'The cyclic periodate ester fragments: the C–C bond breaks and both carbons become carbonyls.');
  mech.dropFrag(ii); return fin(mech, o);
});

/* These recipes are deliberately not faked: the ordinary Board mechanism is
   retained (often PARTIAL/BARE) until a complete atom-mapped builder is added. */
for (const id of ['kmno4hot','tollens_first','etard','hio4_epox','seo2','phenol_quinone','sugar_ox','fenton41','kornblum41','oppenauer','cumene','v2o5_ox','ozone','arene_o3','chcl3_air','nbs_alc','peracetyl','cx3_cleave']) W(id, () => null);

/* Primary alcohols under hot dichromate/permanganate: chromate ester -> aldehyde,
   aqueous hydrate -> second chromate oxidation -> carboxylic acid. */
W('kmno4hot', (m, o) => {
  const q = M(m, '[CX4:1][OX2H1:2]').find(([cc]) => hTot(m, cc) >= 2); if (!q) return null;
  const [cc, oo] = q, mech = new Mech(m); const ho = mech.H(oo); const b0 = firstAtom(mech.add('[OH-]', ho, {dist:1.4*BL}));
  mech.step([[[b0],[b0,ho]],[[ho,oo],[oo]]],'Base removes the alcohol proton to give an alkoxide.'); mech.dropFrag(b0);
  const g = spec('O[Cr](=O)(=O)O'); const cr0 = [...g.atoms.values()].find(a=>a.el==='Cr').id; const map=mech.add(g,oo,{att:cr0,dist:1.7*BL}), cr=map.get(cr0); const lig=mech.m.nbrs(cr).find(n=>n!==oo&&el(mech.m,n)==='O');
  mech.step([[[oo],[oo,cr]],[[cr,lig],[lig]]],'The alkoxide attacks chromium: a chromate ester forms.');
  const h=mech.H(cc), b=mech.add('[OH-]',h,{dist:1.45*BL}).get(1); mech.step([[[b],[b,h]],[[h,cc],[cc,oo]],[[oo,cr],[cr]]],'E2-like elimination of the carbinol C–H gives the aldehyde.'); mech.dropFrag(cr);
  const wm=mech.add('O',cc,{dist:1.6*BL}); const w=[...wm.values()][0]; mech.step([[[w],[w,cc]],[[cc,oo],[oo]]],'Water adds to the aldehyde carbonyl to form its hydrate.');
  const hp=mech.H(oo); const base=mech.add('[OH-]',hp,{dist:1.4*BL}).get(1); mech.step([[[base],[base,hp]],[[hp,oo],[oo]]],'Base converts the hydrate to the diolate that is oxidised further.'); mech.dropFrag(base);
  const g2=spec('O[Cr](=O)(=O)O'), cr2a=[...g2.atoms.values()].find(a=>a.el==='Cr').id, mp2=mech.add(g2,oo,{att:cr2a,dist:1.7*BL}),cr2=mp2.get(cr2a),lg2=mech.m.nbrs(cr2).find(n=>n!==oo&&el(mech.m,n)==='O');
  mech.step([[[oo],[oo,cr2]],[[cr2,lg2],[lg2]]],'The hydrate oxygen binds chromium in a second chromate ester.');
  const h2=mech.H(cc), b2=firstAtom(mech.add('[OH-]',h2,{dist:1.45*BL})); mech.step([[[b2],[b2,h2]],[[h2,cc],[cc,oo]],[[oo,cr2],[cr2]]],'Second E2-like oxidation gives the carboxylic acid.'); mech.dropFrag(cr2); return fin(mech,o);
});
W('nbs_alc', alcoholOx);
W('cx3_cleave', (m,o) => {
  const q=M(m,'[CX3H1:1](=[OX1:2])[CX4:3]([Cl,Br,I])([Cl,Br,I])[Cl,Br,I]')[0] || M(m,'[CX4:1]([OX2H1:2])[CX4:3]([Cl,Br,I])([Cl,Br,I])[Cl,Br,I]')[0]; if(!q)return null;
  const cc=q[0], ox=q[1], tri=q[2], mech=new Mech(m); const wm=mech.add('[OH-]',cc,{dist:1.6*BL}); const w=[...wm.values()].find(id=>el(mech.m,id)==='O');
  mech.step([[[w],[w,cc]],[[cc,ox],[ox]]],'Hydroxide adds to the trihalomethyl carbonyl (or its hydrate).');
  mech.step([[[ox],[ox,cc]],[[cc,tri],[tri]]],'The tetrahedral intermediate collapses: trihalomethyl anion leaves.'); const h=mech.H(tri); mech.step([[[tri],[tri,h]],[[h,w],[w]]],'The trihalomethyl anion is protonated to haloform.'); return fin(mech,o);
});

/* Fenton alpha-hydroxy-acid oxidation: hydroxyl-radical abstraction followed by
   oxygen-centered oxidation to the alpha-keto acid. */
W('fenton41',(m,o)=>{const q=M(m,'[CX4:1]([OX2H1:2])[CX3:3](=O)[OX2H1]')[0];if(!q)return null;const [cc,oh]=q,mech=new Mech(m);const hp=mech.H(cc);const h2=mech.add('OO',cc,{dist:1.7*BL}),rO=h2.get(1),rO2=h2.get(2);mech.step([[[rO,rO2],[rO],1],[[rO,rO2],[rO2],1]],'Iron and peroxide generate hydroxyl radicals.',['FeSO4','H2O2']);mech.step([[[rO],[rO,hp],1],[[hp,cc],[rO,hp],1],[[hp,cc],[cc],1]],'A hydroxyl radical abstracts the alpha C–H, leaving an alpha-hydroxy-acid radical.',['Fenton']);const {deprot}=R8; deprot(mech,oh,'The hydroxyl proton is removed as the alpha radical is oxidised: the C–OH becomes C=O.','O',cc);mech.dropFrag(rO2);return fin(mech,o)});
/* Haloform-like trihalomethyl carbonyl cleavage, with explicit hydroxide addition. */
W('cx3_cleave',(m,o)=>{let cc=null,ox=null,tri=null;for(const a of m.atoms.values())if(a.el==='C'&&m.bondsOf(a.id).some(b=>b.o===2&&el(m,m.other(b,a.id))==='O')){const oo=m.nbrs(a.id).find(n=>el(m,n)==='O'&&m.bondBetween(a.id,n).o===2),tt=m.nbrs(a.id).find(n=>el(m,n)==='C'&&m.nbrs(n).filter(z=>['Cl','Br','I'].includes(el(m,z))).length===3);if(tt!=null){cc=a.id;ox=oo;tri=tt;break}}if(cc==null)return null;const mech=new Mech(m),wm=mech.add('[OH-]',cc,{dist:1.6*BL}),w=[...wm.values()][0];if(w==null)return null;mech.step([[[w],[w,cc]],[[cc,ox],[ox]]],'Hydroxide adds to the trihalomethyl aldehyde carbonyl.');mech.step([[[ox],[ox,cc]],[[cc,tri],[tri]]],'The tetrahedral intermediate collapses and trihalomethyl anion leaves.');const h=mech.H(tri);mech.step([[[tri],[tri,h]],[[h,w],[w]]],'The trihalomethyl anion is protonated to haloform.');return fin(mech,o)});
})(typeof window !== 'undefined' ? window : globalThis);

/* engine_r20_gen.js (run 42b, Nov 30): last mechanism layer, loaded after r20_core and r20_A..E.
   1. Specific builders written in this run (alc_na ...).
   2. A generic post-pass: any step that still has no arrows is re-drawn with real arrows when it is a
      tautomer shift (one H moves along a conjugated path), a resonance/charge shift, or plain proton transfers.
      Every candidate is simulated with the electron bookkeeping and kept only if it lands exactly on the old step.
   Run 43: split into engine_r20_gen.js, gen2 ... gen5 (builders) and engine_r20_post.js (the post-pass, loaded last). Shared helpers live on R20G. */
(function (root) {
'use strict';
const C = root.Chem, E = root.EngineCore, R7 = root.EngineR7, R8 = root.EngineR8;
if (!C || !E || !R7 || !R8) return;
const { BL, el, Mech } = E; const { wrap, key } = R7; const { prot, deprot } = R8;
const M = (m, sm) => { try { return C.matchAll(m, sm, {}); } catch (e) { return []; } };
function spec(smi) { const g = C.fromSmilesMB(smi, BL); if (!g) return null; for (const a of g.atoms.values()) a.hFix = null; return g; }
function put(mech, smi, site, pick, opt) { const g = typeof smi === 'string' ? spec(smi) : smi; if (!g) return null; const at = [...g.atoms.values()].find(a => pick(a, g)); if (!at) return null; const map = mech.add(g, site, Object.assign({ att: at.id, dist: 1.75 * BL }, opt || {})); return { map, at: map.get(at.id), ids: [...map.values()] }; }
function fin(mech, o) { const want = key(o.product); for (const ids of mech.m.frags()) { const p = E.cleanProduct(mech.m, ids); if (key(p) === want) return { steps: mech.steps, product: p }; } return { steps: mech.steps, product: mech.product() }; }
const allArrowed = o => (o.steps || []).length && (o.steps || []).every(s => (s.arrows || []).length || /^Work-up/.test(s.text || ''));
const W = (id, build) => wrap(id, (m, o, c, all, k) => allArrowed(o) ? null : build(m, o, c, all, k));
const raw = c => String((c && c.raw) || '');
/* species with explicit H (E.species keeps [H]); returns the new H and O ids */
function addSp(mech, smi, site, dist) { const map = mech.add(smi, site, { dist: (dist || 1.5) * BL }); const ids = [...map.values()]; return { ids, at: ids.find(i => el(mech.m, i) === 'H'), H: ids.find(i => el(mech.m, i) === 'H'), O: ids.find(i => el(mech.m, i) === 'O') }; }

/* ================= specific builders ================= */
/* ROH + Na: Na gives its electron (SET) as the O-H bond breaks; ROH + NaH: hydride takes the proton (H2) */
W('alc_na', (m, o, c) => {
  const q = M(m, '[OX2H1]')[0]; if (!q) return null; const oo = q[0]; const mech = new Mech(m); const h = mech.H(oo); if (h == null) return null;
  if (/NaH\b|KH\b|hydride/i.test(raw(c))) { const b = put(mech, '[H-]', h, a => a.el === 'H'); if (!b) return null;
    mech.step([[[b.at], [b.at, h]], [[h, oo], [oo]]], 'The hydride ion H⁻ takes the O–H proton: H₂ bubbles off and the alkoxide RO⁻ is left (Na⁺ counter-ion).', ['NaH']); mech.dropFrag(b.at); return fin(mech, o); }
  const na = put(mech, '[Na]', h, a => a.el === 'Na'); if (!na) return null; const A = mech.m.atoms.get(na.at); A.rad = 1; A.hFix = 0;
  mech.step([[[h, oo], [oo]], [[na.at], [h], 1]], 'Na gives its one outer electron (fishhook) as the O–H bond breaks: the alkoxide RO⁻, Na⁺ and an H atom (two H atoms pair up as H₂↑).', ['Na']);
  mech.dropFrag(na.at); mech.dropFrag(h); return fin(mech, o);
});

/* ---------- small helpers (every one makes real mech.step arrows) ---------- */
const AR = m => E.aromSet(m);
const WR = (id, build) => wrap(id, build); /* replace even an arrowed earlier version (used where the earlier one drew the wrong reagent) */
const addW = (mech, site) => mech.add('O', site, { dist: 1.45 * BL }).get(1);
const addOH = (mech, site) => mech.add('[OH-]', site, { dist: 1.45 * BL }).get(1);
const addMetal = (mech, smi, site, rad) => { const id = mech.add(smi, site, { dist: 1.8 * BL }).get(1); const a = mech.m.atoms.get(id); if (rad != null) a.rad = rad; a.hFix = 0; return id; };
function pX(mech, x, text, cond) { const s = addSp(mech, '[H][OH2+]', x); mech.step([[[x], [x, s.H]], [[s.H, s.O], [s.O]]], text, cond); mech.dropFrag(s.O); return s.H; }
const dW = (mech, x, text, cond) => deprot(mech, x, text, 'O', null, cond);
const dOH = (mech, x, text, cond) => deprot(mech, x, text, '[OH-]', null, cond);
const metalId = (g, e) => [...g.atoms.values()].find(a => a.el === e).id;

/* ---------- alcohol -> aldehyde / ketone / acid, drawn with the reagent actually used ---------- */
function crOx(mech, cc, oo, mn) {
  const nm = mn ? 'Mn' : 'Cr'; const g = spec(mn ? 'O[Mn](=O)(=O)=O' : 'O[Cr](=O)(=O)O'); if (!g) return false;
  const M0 = metalId(g, nm); const mt = mech.add(g, oo, { att: M0, dist: 1.7 * BL }).get(M0);
  const lg = mech.m.nbrs(mt).find(n => el(mech.m, n) === 'O' && mech.m.bondBetween(mt, n).o === 1); if (lg == null) return false;
  pX(mech, lg, `H⁺ protonates an O–H on ${nm}: it can now leave as water.`, ['H⁺']);
  mech.step([[[oo], [oo, mt]], [[mt, lg], [lg]]], `The alcohol oxygen attacks ${nm} and water leaves.`); mech.dropFrag(lg);
  if (!dW(mech, oo, `Water takes the proton off that oxygen: the ${mn ? 'manganate' : 'chromate'} ester R–O–${nm}.`)) return false;
  const h = mech.H(cc); if (h == null) return false; const w = addW(mech, h);
  mech.step([[[w], [w, h]], [[h, cc], [cc, oo]], [[oo, mt], [mt]]], `Water takes the C–H proton as the O–${nm} bond breaks (E2-like): C=O forms and ${nm} leaves reduced (${mn ? 'Mn(VII) → Mn(V)' : 'Cr(VI) → Cr(IV)'}).`);
  mech.dropFrag(mt); mech.dropFrag(w); return true;
}
function mnBase(mech, cc, oo, isAnion) {
  if (!isAnion && !dOH(mech, oo, 'OH⁻ removes the O–H proton: the alkoxide.')) return false;
  const g = spec('[O-][Mn](=O)(=O)=O'); const M0 = metalId(g, 'Mn'); const mt = mech.add(g, oo, { att: M0, dist: 1.7 * BL }).get(M0);
  const od = mech.m.nbrs(mt).find(n => el(mech.m, n) === 'O' && mech.m.bondBetween(mt, n).o === 2); if (od == null) return false;
  mech.step([[[oo], [oo, mt]], [[mt, od], [od]]], 'The alkoxide O attacks Mn of MnO₄⁻; one Mn=O π pair moves onto O: the manganate ester.');
  const h = mech.H(cc); if (h == null) return false; const b = addOH(mech, h);
  mech.step([[[b], [b, h]], [[h, cc], [cc, oo]], [[oo, mt], [mt]]], 'OH⁻ takes the C–H proton as the O–Mn bond breaks: C=O forms and manganese leaves reduced.');
  mech.dropFrag(mt); mech.dropFrag(b); return true;
}
function mno2(mech, cc, oo) {
  const g = spec('O=[Mn]=O'); const M0 = metalId(g, 'Mn'); const mt = mech.add(g, oo, { att: M0, dist: 1.7 * BL }).get(M0);
  const od = mech.m.nbrs(mt).find(n => el(mech.m, n) === 'O'); const ho = mech.H(oo); if (ho == null) return false;
  mech.step([[[oo], [oo, mt]], [[mt, od], [od]]], 'The alcohol O binds Mn of MnO₂ (on the solid surface); a Mn=O π pair moves onto O.');
  mech.step([[[od], [od, ho]], [[ho, oo], [oo]]], 'Proton transfer from the O–H to that Mn–O⁻.');
  const h = mech.H(cc); if (h == null) return false; const w = addW(mech, h);
  mech.step([[[w], [w, h]], [[h, cc], [cc, oo]], [[oo, mt], [mt]]], 'The allylic/benzylic C–H is lost as the O–Mn bond breaks: C=O forms (MnO₂ only does this for allylic and benzylic alcohols).');
  mech.dropFrag(mt); mech.dropFrag(w); return true;
}
function cuDehyd(mech, cc, oo) {
  const ho = mech.H(oo), hc = mech.H(cc); if (ho == null || hc == null) return false;
  mech.step([[[oo, ho], [oo], 1], [[oo, ho], [ho], 1]], 'On hot copper the O–H bond breaks homolytically (the H atom sits on the Cu surface).', ['Cu', 'Δ']);
  mech.step([[[cc, hc], [hc], 1], [[cc, hc], [cc, oo], 1], [[oo], [cc, oo], 1]], 'The C–H bond breaks too: one electron pairs with the O radical to make the C=O π bond.', ['Cu', 'Δ']);
  mech.step([[[ho], [ho, hc], 1], [[hc], [ho, hc], 1]], 'The two H atoms pair up and leave as H₂ (dehydrogenation).', ['Cu', 'Δ']); mech.dropFrag(ho); return true;
}
function dmp(mech, cc, oo) {
  const g = spec('CC(=O)O[I](OC(C)=O)OC(C)=O'); const I0 = metalId(g, 'I'); const ii = mech.add(g, oo, { att: I0, dist: 1.8 * BL }).get(I0);
  const lg = mech.m.nbrs(ii).find(n => el(mech.m, n) === 'O'); if (lg == null) return false; const ho = mech.H(oo); if (ho == null) return false;
  mech.step([[[oo], [oo, ii]], [[ii, lg], [lg]]], 'The alcohol O attacks iodine of Dess–Martin periodinane (drawn simplified as I(OAc)₃); an acetate leaves.', ['DMP']);
  mech.step([[[lg], [lg, ho]], [[ho, oo], [oo]]], 'That acetate takes the O–H proton (acetic acid).'); mech.dropFrag(lg);
  const h = mech.H(cc); const b = mech.add('[O-]C(C)=O', h, { dist: 1.45 * BL }).get(1);
  mech.step([[[b], [b, h]], [[h, cc], [cc, oo]], [[oo, ii], [ii]]], 'An acetate removes the C–H proton as the O–I bond breaks: C=O forms and iodine is reduced.'); mech.dropFrag(ii); mech.dropFrag(b); return true;
}
function oppen(mech, cc, oo, tBu, m) {
  const g = spec(tBu ? 'CC(C)(C)O[Al](OC(C)(C)C)OC(C)(C)C' : 'CC(C)O[Al](OC(C)C)OC(C)C'); const A0 = metalId(g, 'Al'); const al = mech.add(g, oo, { att: A0, dist: 1.8 * BL }).get(A0);
  const ho = mech.H(oo); if (ho == null) return false;
  mech.step([[[oo], [oo, al]]], 'The alcohol O binds the Lewis-acidic Al of the aluminium alkoxide.', ['Al(OR)₃']);
  const ox = mech.m.nbrs(al).find(n => n !== oo && el(mech.m, n) === 'O');
  mech.step([[[al, ox], [ox]]], 'One alkoxide ligand leaves Al (as RO⁻).'); mech.step([[[ox], [ox, ho]], [[ho, oo], [oo]]], 'It takes the O–H proton: the substrate is now an aluminium alkoxide.'); mech.dropFrag(ox);
  let ac = M(mech.m, '[OX1]=[CX3]([CH3])[CH3]').find(([o1]) => E.fragIds(mech.m, o1).length < 12 && !E.fragIds(mech.m, o1).includes(oo));
  if (!ac) { const g2 = spec('CC(C)=O'); const map = mech.add(g2, al, { att: 4, dist: 1.8 * BL }); ac = [map.get(4), map.get(2)]; }
  const [ok, ck] = ac; const hc = mech.H(cc); if (hc == null) return false;
  mech.step([[[ok], [ok, al]]], 'Acetone (the hydrogen acceptor) binds Al through its C=O oxygen.');
  mech.step([[[cc, hc], [hc, ck]], [[ck, ok], [ok]], [[oo, al], [cc, oo]]], 'Six-membered cyclic transition state: the C–H hydride moves to the acetone carbon, the O–Al bond becomes the new C=O: the ketone.');
  mech.dropFrag(al); return true;
}
function nbsOx(mech, cc, oo, m) {
  let br = [...mech.m.atoms.values()].find(a => a.el === 'Br' && mech.m.nbrs(a.id).some(n => el(mech.m, n) === 'N')); let bid = br && br.id;
  if (bid == null) { const g = spec('O=C1CCC(=O)N1Br'); const B0 = metalId(g, 'Br'); bid = mech.add(g, oo, { att: B0, dist: 1.8 * BL }).get(B0); }
  const nn = mech.m.nbrs(bid).find(n => el(mech.m, n) === 'N'); const ho = mech.H(oo); if (nn == null || ho == null) return false;
  mech.step([[[oo], [oo, bid]], [[bid, nn], [nn]]], 'The alcohol O attacks the Br of NBS; the succinimide anion leaves.', ['NBS']);
  mech.step([[[nn], [nn, ho]], [[ho, oo], [oo]]], 'The succinimide anion takes the O–H proton: an alkyl hypobromite R–O–Br.'); mech.dropFrag(nn);
  const h = mech.H(cc); const w = addW(mech, h);
  mech.step([[[w], [w, h]], [[h, cc], [cc, oo]], [[oo, bid], [bid]]], 'Water takes the C–H proton as Br⁻ leaves from O (E2-like): C=O forms.'); mech.dropFrag(bid); mech.dropFrag(w); return true;
}
function alcOx(m, o, c) {
  const r = raw(c); const P = o.product; const pk = key(P);
  const cand = M(m, '[OX2H1][CX4;!H0]').filter(([, cc]) => !AR(m).has(cc));
  const pick = cand.find(([, cc]) => P.atoms.has(cc) && P.nbrs(cc).some(n => el(P, n) === 'O' && P.bondBetween(cc, n).o === 2)) || cand[0]; if (!pick) return null;
  const [oo, cc] = pick; const acid = P.atoms.has(cc) && P.nbrs(cc).filter(n => el(P, n) === 'O').length >= 2;
  const mech = new Mech(m); let ok;
  const isMn = /KMnO|MnO4|MnO₄|permanganate/i.test(r) && !/MnO2|MnO₂/i.test(r), acidMed = /H2SO4|H₂SO₄|H\+|H⁺|H3O|H₃O|acid/i.test(r);
  if (/NBS/.test(r)) ok = nbsOx(mech, cc, oo, m);
  else if (/Al\s*\(|Al\(O|Oppenauer|aluminium/i.test(r)) ok = oppen(mech, cc, oo, /tBu|t-Bu|O-tBu|OtBu/i.test(r), m);
  else if (/DMP|Dess/i.test(r)) ok = dmp(mech, cc, oo);
  else if (/\bCu\b|copper/i.test(r)) ok = cuDehyd(mech, cc, oo);
  else if (/MnO2|MnO₂/i.test(r)) ok = mno2(mech, cc, oo);
  else if (isMn && !acidMed) ok = mnBase(mech, cc, oo, false);
  else if (/Cr|PCC|PDC|Jones|Collins|chromic|dichromate/i.test(r) || isMn) ok = crOx(mech, cc, oo, isMn);
  else return null;
  if (!ok) return null;
  if (acid) { /* the aldehyde is oxidised again through its hydrate */
    const ald = mech.m.nbrs(cc).find(n => el(mech.m, n) === 'O' && mech.m.bondBetween(cc, n).o === 2); if (ald == null) return null;
    if (isMn && !acidMed) { const b = addOH(mech, cc); mech.step([[[b], [b, cc]], [[cc, ald], [ald]]], 'OH⁻ adds to the aldehyde C=O (hydrate anion).'); if (!mnBase(mech, cc, ald, true)) return null; }
    else { pX(mech, ald, 'H⁺ protonates the aldehyde C=O.', ['H⁺']); const w = addW(mech, cc); mech.step([[[w], [w, cc]], [[cc, ald], [ald]]], 'Water adds to the C=O carbon.'); if (!dW(mech, w, 'Loss of H⁺: the hydrate RCH(OH)₂, which is oxidised like an alcohol.')) return null; if (!crOx(mech, cc, w, isMn)) return null; }
  }
  const f = fin(mech, o); return key(f.product) === pk ? f : null;
}
for (const id of ['alc_ox_mild', 'oppenauer', 'nbs_alc', 'kmno4hot']) WR(id, alcOx);

/* ---------- Tollens / Fehling: OH⁻ adds, then two one-electron transfers to Ag⁺ / Cu²⁺ ---------- */
WR('tollens_first', (m, o, c) => {
  const q = M(m, '[CX3H1]=[OX1]')[0]; if (!q) return null; const [cc, oo] = q; const fe = /Fehling|Benedict/i.test(raw(c)); const ion = fe ? '[Cu+2]' : '[Ag+]', nm = fe ? 'Cu²⁺' : 'Ag⁺', red = fe ? 'Cu⁺ (→ red Cu₂O)' : 'Ag (the silver mirror)';
  const mech = new Mech(m); const b = addOH(mech, cc);
  mech.step([[[b], [b, cc]], [[cc, oo], [oo]]], 'OH⁻ adds to the aldehyde C=O: the anion R–CH(OH)O⁻.', ['OH⁻']);
  const h = mech.H(cc); if (h == null) return null; const b2 = addOH(mech, h); const m1 = addMetal(mech, ion, cc);
  mech.step([[[b2], [b2, h]], [[h, cc], [m1], 1], [[h, cc], [cc], 1]], `OH⁻ takes the C–H proton while one electron of that bond goes to ${nm}: ${red}.`); mech.dropFrag(b2); mech.dropFrag(m1);
  const m2 = addMetal(mech, ion, cc);
  mech.step([[[cc], [m2], 1], [[oo], [oo, cc]]], `The carbon radical gives its electron to a second ${nm} as O⁻ re-forms C=O: the carboxylic acid.`); mech.dropFrag(m2);
  if (/\[O-\]/.test(key(o.product) || '')) { const oh = mech.m.nbrs(cc).find(n => el(mech.m, n) === 'O' && mech.m.bondBetween(cc, n).o === 1); if (oh == null || !dOH(mech, oh, 'In the alkaline solution the acid is a carboxylate.')) return null; }
  return fin(mech, o);
});

/* ---------- nitriles: Na/EtOH (Mendius) and SnCl2/HCl (Stephen) ---------- */
function etH(mech, site) { const s = addSp(mech, '[H]OCC', site); return s; }
function hydrolyseCN(mech, cc, nn, txt) { /* R2C=NH -> R2C=O in aqueous acid, every step drawn */
  pX(mech, nn, 'H₃O⁺ protonates the imine N: iminium ion.', ['H₃O⁺']); const w = addW(mech, cc);
  mech.step([[[w], [w, cc]], [[cc, nn], [nn]]], 'Water attacks the C=N⁺ carbon.'); if (!dW(mech, w, 'Loss of H⁺: the carbinolamine.')) return false;
  pX(mech, nn, 'The N is protonated so it can leave as an amine/NH₃.', ['H₃O⁺']);
  mech.step([[[w], [w, cc]], [[cc, nn], [nn]]], 'The O lone pair pushes the amine out: protonated carbonyl.'); mech.dropFrag(nn);
  return dW(mech, w, txt || 'Water takes the O–H proton: the carbonyl compound.');
}
W('nitrile_rx', (m, o, c) => {
  const r = raw(c); const q = M(m, '[CX2]#[NX1]')[0]; if (!q) return null; const [cc, nn] = q; const mech = new Mech(m); const P = o.product; const pk = key(P);
  if (/\bNa\b/.test(r) && /EtOH|ethanol|C2H5OH|C₂H₅OH/i.test(r)) {
    for (let i = 0; i < 2; i++) {
      const na = addMetal(mech, '[Na]', cc, 1), e1 = etH(mech, nn);
      mech.step([[[na], [cc], 1], [[cc, nn], [nn, e1.H]], [[e1.H, e1.O], [e1.O]]], `Na gives one electron to the C${i ? '=' : '≡'}N carbon (fishhook); the π pair moves to N, which takes H⁺ from ethanol.`, ['Na', 'EtOH']); mech.dropFrag(na); mech.dropFrag(e1.O);
      const na2 = addMetal(mech, '[Na]', cc, 1), e2 = etH(mech, cc);
      mech.step([[[na2], [cc, e2.H], 1], [[cc], [cc, e2.H], 1], [[e2.H, e2.O], [e2.O]]], `A second Na electron and an ethanol proton (together an H atom) cap the carbon radical: ${i ? 'R–CH₂–NH₂' : 'the imine R–CH=NH'}.`, ['Na', 'EtOH']); mech.dropFrag(na2); mech.dropFrag(e2.O);
    }
  } else if (/SnCl2|SnCl₂|Stephen/i.test(r)) {
    const hc = addSp(mech, '[H]Cl', nn); const cl = hc.ids.find(i => el(mech.m, i) === 'Cl');
    mech.step([[[nn], [nn, hc.H]], [[hc.H, cl], [cl]]], 'HCl protonates the nitrile N: nitrilium ion R–C≡N⁺H.', ['HCl']);
    mech.step([[[cl], [cl, cc]], [[cc, nn], [nn]]], 'Cl⁻ adds to the carbon: the imidoyl chloride R–C(Cl)=NH.');
    const g = spec('Cl[Sn]Cl'); const S0 = metalId(g, 'Sn'); const sn = mech.add(g, cc, { att: S0, dist: 1.8 * BL }).get(S0);
    mech.step([[[sn], [sn, cc]], [[cc, cl], [cl]]], 'Sn(II) gives its electron pair to the carbon and Cl⁻ leaves (C–Sn bond).', ['SnCl₂']);
    const h2 = addSp(mech, '[H]Cl', cc); const cl2 = h2.ids.find(i => el(mech.m, i) === 'Cl');
    mech.step([[[cc, sn], [cc, h2.H]], [[h2.H, cl2], [cl2]]], 'HCl cleaves the C–Sn bond (H⁺ onto carbon; tin ends as Sn(IV)): the aldimine R–CH=NH.'); mech.dropFrag(sn); mech.dropFrag(cl); mech.dropFrag(cl2);
    if (P.nbrs([...P.atoms.keys()].find(id => id === cc) || cc).some(n => el(P, n) === 'O') || /=O/.test(pk)) { if (!hydrolyseCN(mech, cc, nn, 'Water takes the proton: the aldehyde R–CHO.')) return null; }
  } else return null;
  const f = fin(mech, o); return key(f.product) === pk ? f : null;
});

/* ---------- diazonium + H3PO2: hydride to N, then the aryldiazene loses N2 ---------- */
W('diazo_rx', (m, o, c) => {
  if (!/H3PO2|H₃PO₂|hypophosph/i.test(raw(c))) return null; const q = M(m, '[NX1]#[N+]c')[0]; if (!q) return null; const [nt, na, ca] = q;
  const mech = new Mech(m); const s = addSp(mech, '[H][PH](=O)O', nt); const p = s.ids.find(i => el(mech.m, i) === 'P');
  mech.step([[[s.H, p], [s.H, nt]], [[nt, na], [na]]], 'H₃PO₂ delivers a hydride (its P–H bond) to the terminal N: the aryldiazene Ar–N=N–H.', ['H₃PO₂']); mech.dropFrag(p);
  mech.step([[[na, ca], [ca, s.H]], [[nt, s.H], [nt, na]]], 'The aryldiazene falls apart: the H moves to the ring carbon as N₂ (N≡N) leaves.'); mech.dropFrag(nt);
  return fin(mech, o);
});

/* ---------- alkyne hydration (Hg²⁺, H₂SO₄): mercury activation, water attack, protodemercuration, keto-enol ---------- */
W('hydration', (m, o, c) => {
  const q = M(m, '[CX2]#[CX2]')[0]; if (!q) return null; const [a, b] = q; const nH = x => E.hTot(m, x);
  const deg = x => m.nbrs(x).filter(n => el(m, n) !== 'H').length; const [cOH, cH] = deg(a) >= deg(b) ? [a, b] : [b, a];
  const mech = new Mech(m); const hg = addMetal(mech, '[Hg+2]', cH);
  mech.step([[[a, b], [cH, hg]]], 'Hg²⁺ takes a π pair of the C≡C (bonds to the less substituted carbon): the positive charge sits on the more substituted carbon (Markovnikov).', ['Hg²⁺']);
  const w = addW(mech, cOH); mech.step([[[w], [w, cOH]]], 'Water attacks that carbon.'); if (!dW(mech, w, 'Loss of H⁺: a vinylmercury enol.')) return null;
  const hs = addSp(mech, '[H][OH2+]', cH); mech.step([[[cH, hg], [cH, hs.H]], [[hs.H, hs.O], [hs.O]]], 'H₃O⁺ replaces Hg on carbon (protodemercuration): the enol; Hg²⁺ is released (it is a catalyst).', ['H₃O⁺']); mech.dropFrag(hg); mech.dropFrag(hs.O);
  const h2 = addSp(mech, '[H][OH2+]', cH); mech.step([[[cOH, cH], [cH, h2.H]], [[h2.H, h2.O], [h2.O]]], 'Keto–enol: H⁺ adds to the C=C carbon next to the C–OH.', ['H₃O⁺']); mech.dropFrag(h2.O);
  const ho = mech.H(w); const w2 = addW(mech, ho); mech.step([[[w2], [w2, ho]], [[ho, w], [w, cOH]]], 'Water takes the O–H proton and the C=O forms: the ketone (an aldehyde from ethyne).'); mech.dropFrag(w2);
  return fin(mech, o);
});
root.R20G = { C, E, R7, R8, BL, el, Mech, wrap, key, prot, deprot, M, spec, put, fin, allArrowed, W, raw, addSp, AR, WR, addW, addOH, addMetal, pX, dW, dOH, metalId, crOx, mnBase, mno2, cuDehyd, dmp, oppen, nbsOx, alcOx, etH, hydrolyseCN };
})(typeof window !== 'undefined' ? window : globalThis);

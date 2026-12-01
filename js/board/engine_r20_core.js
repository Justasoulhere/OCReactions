/* engine_r20_core.js (run 42, Nov 30): Grignard formation drawn with real (fishhook) arrows plus chemoselectivity:
   an acidic H in the same molecule destroys the reagent as it forms (and the anion may then close a 5/6-ring onto
   a C=O / C=S), a C=O 3-5 bonds away is attacked intramolecularly (4-6 ring). Cyclic hemi(thio)acetals from a
   hydroxy / thiol carbonyl in acid. An arrowed work-up step used by engine_solve. */
(function (root) {
'use strict';
const C = root.Chem, E = root.EngineCore, R7 = root.EngineR7, R8 = root.EngineR8;
if (!C || !E || !R7 || !R8) return;
const { BL, el, Mech } = E; const { key } = R7; const { prot, deprot } = R8;
const M = (m, sm) => { try { return C.matchAll(m, sm, {}); } catch (e) { return []; } };
const front = r => E.REC.unshift(r);
function spec(smi) { const g = C.fromSmilesMB(smi, BL); if (!g) return null; for (const a of g.atoms.values()) a.hFix = null; return g; }
function put(mech, smi, site, pick, opt) { const g = typeof smi === 'string' ? spec(smi) : smi; if (!g) return null; const at = [...g.atoms.values()].find(a => pick(a, g)); if (!at) return null; const map = mech.add(g, site, Object.assign({ att: at.id, dist: 1.75 * BL }, opt || {})); return { map, at: map.get(at.id), ids: [...map.values()] }; }
function bfs(m, a, maxD) { const d = new Map([[a, 0]]); const q = [a]; while (q.length) { const x = q.shift(); if (d.get(x) >= maxD) continue; for (const n of m.nbrs(x)) { if (d.has(n) || el(m, n) === 'H') continue; d.set(n, d.get(x) + 1); q.push(n); } } return d; }
/* C.matchAll returns atoms in query order: the acidic atom is written first */
const ACID = [['[OX2H1][CX3]=O', 'COOH'], ['[SX2H1]', 'S–H'], ['[OX2H1]c', 'phenol O–H'], ['[OX2H1]', 'O–H'], ['[NX3;!H0;!$(N-[N,O]);!$([N+])]', 'N–H'], ['[CX2H1]#C', '≡C–H']];
function acidic(m) { for (const [sm, lab] of ACID) { const h = M(m, sm); if (h.length) return { at: h[0][0], lab }; } return null; }
function electrophiles(m) {
  const out = [];
  for (const [c, z] of M(m, '[CX3:1]=[O,S:2]')) { const nb = m.nbrs(c).filter(n => n !== z && el(m, n) !== 'H'); const acyl = nb.some(n => ['O', 'N', 'Cl', 'Br', 'I', 'S', 'F'].includes(el(m, n))); if (!acyl) out.push({ e: c, z, kind: 'carbonyl' }); }
  for (const [c, n] of M(m, '[CX2:1]#[NX1:2]')) out.push({ e: c, z: n, kind: 'nitrile' });
  return out;
}
const anionName = (e, lab) => lab === 'COOH' ? 'carboxylate' : /phenol/.test(lab) ? 'phenoxide' : e === 'S' ? 'thiolate' : e === 'N' ? 'amide ion' : e === 'C' ? 'acetylide' : 'alkoxide';

/* ---------- Mg + R–X ---------- */
front({ id: 'grig_make42', name: 'Grignard reagent formation (step by step)', fam: 'Alkyl halide', canon: 'Mg, dry ether', db: ['Grignard reagent preparation'],
  test: c => c.has('Mg') && !c.has('RMgX'),
  run(m) {
    if (m.frags().length !== 1) return null;
    let hx = null; for (const X of ['I', 'Br', 'Cl']) { const h = M(m, `[#6:1]-[${X}:2]`); if (h.length) { hx = h[0]; break; } }
    if (!hx) return null;
    const cx = M(m, '[#6:1]-[Cl,Br,I:2]').map(x => x[0]);
    if (new Set(cx).size < cx.length) return null; /* gem-dihalide: other rules */
    if (cx.length > 1) { const d = bfs(m, hx[0], 4); if (cx.some(a => a !== hx[0] && d.has(a))) return null; } /* 1,1- to 1,5-dihalides: elimination / ring rules */
    const [cc, x] = hx; const X = el(m, x);
    const mech = new Mech(m);
    const g = put(mech, '[Mg]', x, a => a.el === 'Mg'); if (!g) return null; const mg = g.at; const A = mech.m.atoms.get(mg); A.rad = 2; A.hFix = 0;
    mech.step([[[mg], [mg, x], 1], [[cc, x], [mg, x], 1], [[cc, x], [cc], 1]], `On the Mg surface, Mg gives one electron to the C–${X} bond: it breaks, giving a carbon radical and •Mg${X}.`, ['dry ether']);
    mech.step([[[cc], [cc, mg], 1], [[mg], [cc, mg], 1]], `The two radicals pair up: R–Mg${X}. The C–Mg bond is polarised (Cδ⁻–Mgδ⁺), so this carbon is now a very strong base and a good nucleophile.`, ['dry ether']);
    const t = mech.m; let title = 'Grignard reagent (R–MgX)', why = ['Must be dry: R–MgX + H₂O → R–H'];
    const ac = acidic(t);
    if (ac) {
      const h = mech.H(ac.at); if (h == null) return null; const ae = el(t, ac.at);
      mech.step([[[cc, mg], [cc, h]], [[h, ac.at], [ac.at]]], `But the same molecule has an acidic ${ac.lab}. The carbanion carbon takes that proton at once (from this or a neighbouring molecule): acid–base beats every other reaction, so the Grignard reagent destroys itself and C–H forms.`);
      title = `The ${ac.lab} destroys the Grignard: R–H + ${anionName(ae, ac.lab)}`;
      why = ['A Grignard reagent cannot survive in a molecule with an acidic H (COOH, OH, SH, NH, ≡C–H): it takes that proton.'];
      if ((ae === 'S' || ae === 'O') && ac.lab !== 'COOH') {
        const d = bfs(t, ac.at, 5); const tgt = electrophiles(t).filter(q => q.kind === 'carbonyl' && [4, 5].includes(d.get(q.e))).sort((p, q) => d.get(p.e) - d.get(q.e))[0];
        if (tgt) { const n = d.get(tgt.e) + 1; const ze = el(t, tgt.z);
          mech.step([[[ac.at], [ac.at, tgt.e]], [[tgt.e, tgt.z], [tgt.z]]], `The ${ae === 'S' ? 'thiolate S⁻' : 'alkoxide O⁻'} is ${d.get(tgt.e)} bonds from the C=${ze} carbon of the same chain: it attacks it and a ${n}-membered ring closes (5- and 6-rings form fastest).`);
          title += `, which closes a ${n}-membered ring onto the C=${ze}`; why.push('A 5- or 6-membered ring closes faster than any reaction between two molecules (it is in equilibrium with the open chain).'); }
      }
    } else {
      const d = bfs(t, cc, 5); const tgt = electrophiles(t).filter(q => [3, 4, 5].includes(d.get(q.e))).sort((p, q) => Math.abs(d.get(p.e) - 4.5) - Math.abs(d.get(q.e) - 4.5))[0];
      if (tgt) { const n = d.get(tgt.e) + 1; const ze = el(t, tgt.z);
        mech.step([[[cc, mg], [cc, tgt.e]], [[tgt.e, tgt.z], [tgt.z]]], `A C${tgt.kind === 'nitrile' ? '≡N' : '=' + ze} sits ${d.get(tgt.e)} bonds away: the carbanion carbon attacks it inside the same molecule and a ${n}-membered ring closes.`);
        title = `Intramolecular Grignard addition → ${n}-membered ring`; why = ['A Grignard reagent cannot be kept in a molecule that also has a C=O: it attacks it, here inside the same molecule.']; }
    }
    return E.out({ title, product: mech.product(), steps: mech.steps, why, tags: ['organometallic'] });
  } });

/* ---------- OH / SH and C=O / C=S four or five bonds apart, in acid: cyclic hemi(thio)acetal ---------- */
const ACIDS = new Set(['H3O+', 'H2O', 'H2SO4', 'HCl', 'pTsOH']);
front({ id: 'cyc_hemi42', name: 'Cyclic hemiacetal / hemithioacetal (5- or 6-ring)', fam: 'Carbonyl', canon: 'H₃O⁺', db: [],
  test: c => { const sp = [...c.st.sp.keys()]; return sp.length > 0 && sp.every(x => ACIDS.has(x)) && !c.heat; },
  run(m) {
    if (m.frags().length !== 1) return null;
    const nus = M(m, '[SX2H1]').map(x => x[0]).concat(M(m, '[OX2H1][CX4]').map(x => x[0]));
    if (!nus.length) return null;
    const els = electrophiles(m).filter(q => q.kind === 'carbonyl');
    let best = null; for (const nu of nus) { const d = bfs(m, nu, 5); for (const q of els) { const k = d.get(q.e); if ((k === 4 || k === 5) && (!best || k < best.k)) best = { nu, q, k }; } }
    if (!best) return null;
    const { nu, q, k } = best; const mech = new Mech(m); const ze = el(m, q.z), ne = el(m, nu);
    const ald = m.nbrs(q.e).filter(n => n !== q.z && el(m, n) !== 'H').length < 2;
    const thio = ze === 'S' || ne === 'S';
    prot(mech, q.z, `H₃O⁺ protonates the C=${ze} ${ze === 'O' ? 'oxygen' : 'sulfur'}: its carbon becomes more electrophilic.`, ['H₃O⁺']);
    mech.step([[[nu], [nu, q.e]], [[q.e, q.z], [q.z]]], `The ${ne}–H group ${k} bonds away attacks that carbon: a ${k + 1}-membered ring closes.`);
    if (!deprot(mech, nu, `Water takes the proton off the ring ${ne}: the neutral cyclic hemi${thio ? 'thio' : ''}${ald ? 'acetal' : 'ketal'}.`, 'O')) return null;
    return E.out({ title: `Cyclic hemi${thio ? 'thio' : ''}${ald ? 'acetal' : 'ketal'} (${k + 1}-membered ring)`, product: mech.product(), steps: mech.steps, minor: [m.clone()], why: [`An ${ne}H and a C=${ze} ${k} bonds apart close a ${k + 1}-membered ring; it is in equilibrium with the open chain (shown as minor).`] });
  } });

/* ---------- intramolecular SN2: O / S / N four or five bonds (or two: 3-ring) from a C–X, with base -> cyclic ether / thioether / amine ---------- */
const BASES = ['KOH', 'aqKOH', 'alcKOH', 'NaOEt', 'NaOMe', 'NaOR', 'KOtBu', 'NaH', 'K2CO3', 'Na2CO3', 'NaHCO3', 'NaNH2'];
const hasBase = c => c.any(BASES) || /\b(base|naoh|koh|nah|naoet|k2co3)\b/i.test(String(c.raw || ''));
front({ id: 'intra_sn2_42', name: 'Ring closure by intramolecular SN2 (3-, 5- or 6-ring)', fam: 'Alkyl halide', canon: 'NaOH', db: [],
  test: c => hasBase(c),
  run(m, c) {
    if (m.frags().length !== 1) return null;
    const xs = M(m, '[CX4;!$(C([Cl,Br,I])[Cl,Br,I]):1]-[Cl,Br,I:2]'); if (!xs.length) return null;
    const nus = M(m, '[SX2H1]').map(x => ({ at: x[0], k: 'S' })).concat(M(m, '[OX2H1][CX4]').map(x => ({ at: x[0], k: 'O' })), M(m, '[NX3;H2,H1;!$(N-C=[O,S]);!$(N-[N,O]);!$(N-a)]').map(x => ({ at: x[0], k: 'N' })));
    let best = null;
    for (const nu of nus) { const d = bfs(m, nu.at, 5); for (const [cx, x] of xs) { const k = d.get(cx); if (![2, 4, 5].includes(k)) continue; const score = k === 4 ? 0 : k === 2 ? (nu.k === 'N' ? 3 : 1) : 2; if (!best || score < best.score) best = { nu, cx, x, k, score }; } }
    if (!best) return null;
    const { nu, cx, x, k } = best; const ring = k + 1; const mech = new Mech(m); const X = el(m, x);
    const ringName = { O: { 3: 'epoxide', 5: 'tetrahydrofuran', 6: 'tetrahydropyran' }, S: { 3: 'thiirane', 5: 'thiolane', 6: 'thiane' }, N: { 3: 'aziridine', 5: 'pyrrolidine', 6: 'piperidine' } }[nu.k][ring];
    if (nu.k !== 'N') {
      const b = put(mech, '[OH-]', nu.at, a => a.el === 'O'); const h = mech.H(nu.at); if (!b || h == null) return null;
      mech.step([[[b.at], [b.at, h]], [[h, nu.at], [nu.at]]], `OH⁻ removes the ${nu.k}–H proton: ${nu.k === 'S' ? 'thiolate' : 'alkoxide'} ${nu.k}⁻ (the nucleophile).`, ['base']); mech.dropFrag(b.at);
      mech.step([[[nu.at], [nu.at, cx]], [[cx, x], [x]]], `The ${nu.k}⁻ attacks the C–${X} carbon from the back inside the same molecule (SN2) and ${X}⁻ leaves: a ${ring}-membered ring (${ringName}) closes.`);
    } else {
      mech.step([[[nu.at], [nu.at, cx]], [[cx, x], [x]]], `The N lone pair attacks the C–${X} carbon inside the same molecule (SN2) and ${X}⁻ leaves: a ${ring}-membered ring closes (ammonium ion).`);
      const b = put(mech, '[OH-]', nu.at, a => a.el === 'O'); const h = mech.H(nu.at); if (!b || h == null) return null;
      mech.step([[[b.at], [b.at, h]], [[h, nu.at], [nu.at]]], `The base takes the N–H proton: neutral ${ringName}.`, ['base']); mech.dropFrag(b.at);
    }
    return E.out({ title: `Intramolecular SN2 → ${ringName} (${ring}-membered ring)`, product: mech.product(), steps: mech.steps, why: [`A nucleophile ${k} bonds from a C–X closes a ${ring}-membered ring faster than it reacts with another molecule (5 > 3, 6 rings).`] });
  } });

/* ---------- γ/δ-amino acid or ester + heat -> lactam ---------- */
front({ id: 'lactam42', name: 'Amino acid / amino ester → lactam (5- or 6-ring)', fam: 'Amine', canon: 'Δ', db: [],
  /* heat alone: in water / acid / base the amide (or ester) is hydrolysed instead, and in acid the NH2 is protonated */
  test: c => { const raw = String(c.raw || ''); return !!(c.heat || /heat|Δ|reflux/i.test(raw)) && !/H2O|H₂O|water|aq|H\+|H⁺|H3O|H₃O|HCl|H2SO4|H₂SO₄|HNO3|acid|OH-|OH⁻|NaOH|KOH|base/i.test(raw); },
  run(m) {
    if (m.frags().length !== 1) return null;
    const ns = M(m, '[NX3;H2,H1;!$(N-C=[O,S]);!$(N-a)]').map(x => x[0]);
    /* carbon-only chain between N and the acyl carbon (a dipeptide's amide N in the path is not a lactam) */
    const bfs = (mm, s, lim) => { const d = new Map([[s, 0]]); let fr = [s]; for (let k = 1; k <= lim; k++) { const nx = []; for (const x of fr) { if (x !== s && el(mm, x) !== 'C') continue; for (const y of mm.nbrs(x)) if (!d.has(y)) { d.set(y, k); nx.push(y); } } fr = nx; } return d; };
    const cs = M(m, '[CX3:1](=[OX1:2])[OX2:3]').filter(([cc, , o]) => !m.nbrs(o).some(n => n !== cc && el(m, n) === 'C' && m.bondBetween(o, n) && M(m, '[CX3]=O').some(q => q[0] === n)));
    let best = null; for (const n of ns) { const d = bfs(m, n, 5); for (const [cc, o2, o3] of cs) { const k = d.get(cc); if ((k === 4 || k === 5) && (!best || k < best.k)) best = { n, cc, o2, o3, k }; } }
    if (!best) return null;
    const { n, cc, o2, o3, k } = best; const ring = k + 1; const mech = new Mech(m);
    mech.step([[[n], [n, cc]], [[cc, o2], [o2]]], `The N lone pair attacks the C=O carbon ${k} bonds away: a ${ring}-membered ring closes (tetrahedral intermediate).`, ['Δ']);
    const h = mech.H(n); if (h == null) return null;
    mech.step([[[o3], [o3, h]], [[h, n], [n]]], `Proton transfer from N⁺–H to the ${M(m, '[OX2H1]').some(q => q[0] === o3) ? 'OH' : 'OR'} oxygen, making it a good leaving group.`);
    mech.step([[[o2], [o2, cc]], [[cc, o3], [o3]]], `The O⁻ re-forms C=O and ${M(m, '[OX2H1]').some(q => q[0] === o3) ? 'water' : 'the alcohol'} leaves: the lactam (cyclic amide).`);
    return E.out({ title: `Lactam (${ring}-membered cyclic amide)`, product: mech.product(), steps: mech.steps, why: ['γ- and δ-amino acids/esters close 5- and 6-membered lactams on heating (intramolecular amide formation).'] });
  } });

/* ---------- work-up with arrows (engine_solve calls this; null = keep the old drawing) ---------- */
const WM = new Set(['Mg', 'Li', 'Na', 'K', 'Al', 'B', 'Zn', 'Cu', 'Hg', 'Cd']);
root.R20 = root.R20 || {};
root.R20.carbanion = m => [...m.atoms.values()].some(a => a.el === 'C' && (a.chg || 0) < 0 && !m.nbrs(a.id).some(n => (m.atoms.get(n).chg || 0) > 0));
root.R20.workup = function (cur, want) {
  const mech = new Mech(cur); const sites = []; const seen = new Set();
  for (const b of [...mech.m.bonds.values()]) { const A = mech.m.atoms.get(b.a), B = mech.m.atoms.get(b.b); for (const [x, y] of [[A, B], [B, A]]) if (['O', 'N', 'S', 'C'].includes(x.el) && WM.has(y.el) && !seen.has(x.id)) { sites.push({ at: x.id, met: y.id }); seen.add(x.id); } }
  for (const a of mech.m.atoms.values()) if ((a.chg || 0) < 0 && ['O', 'N', 'S', 'C'].includes(a.el) && !seen.has(a.id) && !mech.m.nbrs(a.id).some(n => (mech.m.atoms.get(n).chg || 0) > 0)) { sites.push({ at: a.id }); seen.add(a.id); }
  if (!sites.length || sites.length > 4) return null;
  for (const s of sites) {
    if (!mech.m.atoms.has(s.at)) return null;
    const hw = mech.add('[H][OH2+]', s.at, { dist: 1.5 * BL }); const h = hw.get(1), w = hw.get(2); const xe = el(mech.m, s.at);
    const lab = xe === 'S' ? 'thiolate S⁻' : xe === 'O' ? 'alkoxide O⁻' : xe === 'N' ? 'N⁻' : 'carbanion carbon';
    mech.step([[s.met != null ? [s.at, s.met] : [s.at], [s.at, h]], [[h, w], [w]]], `Work-up: H₃O⁺ gives a proton to the ${lab}${s.met != null ? ` (the ${xe}–${el(mech.m, s.met)} bond electrons make the new ${xe}–H bond; the metal ion washes away)` : ''}.`, ['H₃O⁺']);
    mech.dropFrag(w);
  }
  const p = mech.product(); if (want && key(p) !== key(want)) return null;
  for (const st of mech.steps) { try { if (!C.isValid(st.L) || !C.isValid(st.R)) return null; } catch (e) { return null; } }
  return { steps: mech.steps, product: p };
};
})(typeof window !== 'undefined' ? window : globalThis);

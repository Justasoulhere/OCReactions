/* engine_r19.js: run 41. General rules found by the blind stress tests (grow/gap1, grow/gap2) and the example agents' disputes. */
(function (root) {
'use strict';
const C = root.Chem, E = root.EngineCore; if (!C || !E) return;
const { BL } = E;
const fresh = smi => { try { const m = C.fromSmilesMB(smi, BL); return m && m.atoms.size ? m : null; } catch (e) { return null; } };
const step = (L, R, text, cond) => ({ L: L.clone(), arrows: [], R: R.clone(), text, cond: cond || [] });
const out = o => Object.assign({ steps: [], minor: [], extra: [], why: [], db: [] }, o);
const RXC = new Map();
function rxn(sma, smis, max) {
  const RD = C.RD; let rx = RXC.get(sma); if (rx === undefined) { try { rx = RD.get_rxn(sma); } catch (e) { rx = null; } RXC.set(sma, rx); } if (!rx) return [];
  const L = new RD.MolList(); const ms = smis.map(s => RD.get_mol(s)); if (ms.some(x => !x)) { ms.forEach(x => x && x.delete()); return []; } ms.forEach(x => L.append(x));
  const res = []; let o = null; try { o = rx.run_reactants(L, max || 24); } catch (e) { o = null; }
  if (o) for (let i = 0; i < o.size(); i++) { const ml = o.get(i); const ps = []; let bad = false;
    for (let k = 0; k < ml.size(); k++) { const x = ml.at(k); let s = null; try { const q = RD.get_mol(x.get_smiles()); if (q) { s = q.get_smiles(); q.delete(); } } catch (e) { s = null; } x.delete && x.delete(); if (!s) bad = true; ps.push(s); }
    if (!bad && !res.some(r => r.join('.') === ps.join('.'))) res.push(ps); }
  ms.forEach(x => x.delete()); return res;
}
const canonS = s => { try { const q = C.RD.get_mol(s); if (!q) return null; const k = q.get_smiles(); q.delete(); return k; } catch (e) { return null; } };
const smiOf = m => { try { return C.canon(m); } catch (e) { return null; } };
const nC = s => (String(s).replace(/Cl|Ca|Cu|Cr|Cs|Cd/g, '').match(/[Cc]/g) || []).length;
const add = r => E.REC.push(r), front = r => E.REC.unshift(r);
const byC = arr => arr.slice().sort((a, b) => nC(b) - nC(a) || b.length - a.length);
const mainFrag = s => byC(String(s || '').split('.'))[0];
function finish(m, prodSmi, o) { const R = fresh(prodSmi); if (!R) return null; return out(Object.assign({}, o, { product: R, steps: o.steps || [step(m, R, o.text || o.title, o.cond)], extra: (o.extra || []).map(fresh).filter(Boolean), minor: (o.minor || []).map(fresh).filter(Boolean) })); }
const none = (title, why) => out({ title, product: null, none: why });
const recipe = id => E.REC.find(x => x.id === id);
const recipesLike = re => E.REC.filter(x => re.test(x.id));
function wrapR(r, fn) { if (!r || r._w41) return; r._w41 = true; const run0 = r.run; r.run = function (m, c, all, k) { let o; try { o = fn.call(this, m, c, all, k, (mm, cc, aa, kk) => run0.call(this, mm, cc, aa, kk)); } catch (e) { o = undefined; } return o === undefined ? run0.call(this, m, c, all, k) : o; }; }
const heat = c => !!(c.heat || c.flag('warm') || c.flag('reflux') || (c.T != null && c.T >= 323) || /\bwarm|reflux|boil|\bheat|Δ/i.test(c.raw || ''));
const raw = c => String(c.raw || '').toLowerCase();
const QC = new Map();
function qOf(sma) { let q = QC.get(sma); if (q === undefined) { try { q = C.RD.get_qmol(sma); } catch (e) { q = null; } QC.set(sma, q); } return q; }
function countS(smi, sma) { const q = qOf(sma); if (!q || !smi) return 0; let mol = null; try { mol = C.RD.get_mol(smi); if (!mol) return 0; const r = JSON.parse(mol.get_substruct_matches(q) || '[]'); return Array.isArray(r) ? r.length : (r && r.atoms ? 1 : 0); } catch (e) { return 0; } finally { if (mol) mol.delete(); } }
const hasS = (smi, sma) => countS(smi, sma) > 0;
const partnerSmis = c => { const out2 = []; for (const k of ['partner', 'org', 'RX', 'ROH', 'R2NH']) { const v = c.get(k); for (const x of (Array.isArray(v) ? v : v ? [v] : [])) if (x && x.smi) out2.push(x.smi); } return out2; };
const TYPED = { HCHO: 'C=O', CH3CHO: 'CC=O', PhCHO: 'O=Cc1ccccc1', acetone: 'CC(C)=O', acrolein: 'C=CC=O' };
function pool(m, c) { let fr = []; try { fr = m.frags().map(ids => smiOf(m.sub(ids))).filter(Boolean); } catch (e) { const s = smiOf(m); fr = s ? s.split('.') : []; } for (const p of partnerSmis(c)) { const k = canonS(p); if (k && !fr.includes(k)) fr.push(k); } for (const [k, d] of Object.entries(TYPED)) if (c.has(k)) { const q = canonS((c.get(k) || {}).smi || d); if (q) fr.push(q); } return fr; }
const BASE_RE = /pyridin|piperidin|pyrrolidin|et3n|triethylamine|\bbase\b|naoh|koh|naoet|naome|ethoxide|methoxide|k2co3|na2co3|nahco3|nanh2|kotbu|\bnh3\b|amine/;
const hasBase = c => c.any(['KOH', 'aqKOH', 'alcKOH', 'NaOEt', 'NaOMe', 'NaOR', 'KOtBu', 'pyrrolidine', 'NH3', 'R2NH', 'NaH']) || BASE_RE.test(raw(c));
const ALD_KET = '[CX3;$([CH1](=O)[#6]),$([CH2]=O),$(C(=O)([#6])[#6]);!$(C(=O)[O,N,S,Cl,Br,I])]=[OX1]';
const AMINE = '[NX3;!$(N[C,S,P]=[O,S,N]);!$(N-[N,O]);!$(N-C#N);H1,H2,H3;!$([N+])]';
const EWG = '$([CX3]=O),$(C#N),$([N+](=O)[O-])';
const AM2 = `[CX4;H2;!R;$(C([${EWG}])[${EWG}])]`;
const T41 = (o, extra) => Object.assign(o, extra || {});

/* 1. aqueous HIO4 opens an epoxide (acid catalysis) to the 1,2-diol, which it then cleaves */
front({ id: 'hio4_epox', name: 'HIO₄ (aq): epoxide → diol → cleavage', fam: 'Oxidation', canon: 'HIO₄, H₂O', db: [], test: c => c.has('HIO4') && !/pb|lead/.test(raw(c)),
  run(m, c, all, k) { const s = smiOf(m); if (!s || !hasS(s, '[CX4;r3]1[OX2;r3][CX4;r3]1')) return null;
    let cur = s; for (let g = 0; g < 4; g++) { const p = rxn('[C:1]1[O:2][C:3]1>>[C:1]([O:2])[C:3]O', [cur]); if (!p.length) break; cur = mainFrag(p[0].join('.')); }
    const D = fresh(cur); if (!D) return null; let o2 = null; for (const hid of ['hio4_all', 'hio4']) { const hr = recipe(hid); try { o2 = hr && hr.run(D, c, all, k); } catch (e) { o2 = null; } if (o2 && o2.product) break; }
    if (!o2 || !o2.product) return null;
    return out({ title: 'HIO₄ (aq): the epoxide opens to the 1,2-diol, then the diol is cut', product: o2.product, extra: o2.extra || [], minor: o2.minor || [], tags: ['oxidation'],
      steps: [step(m, D, 'Periodic acid in water is acidic: water opens the protonated epoxide, giving the vicinal (1,2) diol.', ['H₃O⁺ (from HIO₄)']), ...(o2.steps || [])], why: ['An epoxide is a masked 1,2-diol: aqueous HIO₄ hydrolyses it first, then cleaves the C–C bond between the two OH carbons.'] }); } });

/* 2. NaBH3CN: reductive amination (C=O + amine → amine); it leaves esters, acids, amides and nitriles alone */
front({ id: 'nabh3cn', multi: true, name: 'NaBH₃CN: reductive amination', fam: 'Amine', canon: 'NaBH₃CN, pH ≈ 5', db: [], test: c => c.has('NaBH3CN'),
  run(m, c) { const P = pool(m, c); const carb = P.find(x => hasS(x, ALD_KET)); let am = P.find(x => x !== carb && hasS(x, AMINE)); if (!am && c.has('NH3')) am = 'N';
    if (carb && am) { const p = rxn(`[CX3:1]=[OX1].${AMINE.replace(/\]$/, ':2]')}>>[C:1][N:2]`, [carb, am]); if (p.length) { const prod = mainFrag(p[0].join('.'));
        return finish(fresh(P.join('.')) || m, prod, { title: 'Reductive amination (NaBH₃CN): C=O + amine → iminium → amine', text: 'The amine adds to the C=O and loses water (iminium ion); NaBH₃CN, a weak hydride donor, reduces the C=N⁺ but not the C=O at pH ≈ 5.', tags: ['reduction'] }); } }
    const s = P[0]; if (s && hasS(s, '[CX3]=[NX2;!$(N-O);!$(N-N)]')) { const p = rxn('[CX3:1]=[NX2:2]>>[C:1][N:2]', [s]); if (p.length) return finish(m, mainFrag(p[0].join('.')), { title: 'NaBH₃CN reduces the imine → amine', text: 'Hydride adds to the C=N carbon; the N picks up H⁺.', tags: ['reduction'] }); }
    if (s && hasS(s, ALD_KET)) { const p = rxn('[CX3:1]=[OX1:2]>>[C:1][O:2]', [s]); if (p.length) return finish(m, mainFrag(p[0].join('.')), { title: 'NaBH₃CN (acidic) reduces the C=O slowly → alcohol', text: 'At pH 3–4 NaBH₃CN reduces aldehydes and ketones; its real use is reductive amination with an amine.', tags: ['reduction'] }); }
    return none('NaBH₃CN: no reaction', 'NaBH₃CN is a weak, selective hydride donor: it reduces iminium ions (and aldehydes/ketones in acid) but not esters, acids, amides or nitriles.'); } });

/* 3. Knoevenagel (active methylene + aldehyde/ketone, weak base), Doebner (malonic acid, pyridine), Henry (nitroalkane) */
front({ id: 'knoevenagel', multi: true, name: 'Knoevenagel / Henry condensation', fam: 'Carbonyl', canon: 'piperidine or pyridine', db: [], test: c => hasBase(c),
  run(m, c) { const P = pool(m, c); const carb = P.find(x => hasS(x, ALD_KET) && !hasS(x, AM2) && !hasS(x, '[CX3]=[CX3][CX3]=O'));
    const am = P.find(x => x !== carb && hasS(x, AM2)); if (!carb) return null;
    if (am) { let p = rxn(`[CX3;$([CH1](=O)[#6]),$([CH2]=O),$(C(=O)([#6])[#6]):1]=[OX1].[CX4;H2;!R;$(C([${EWG}])[${EWG}]):2]>>[C:1]=[C:2]`, [carb, am]); if (!p.length) return null;
      let prod = mainFrag(p[0].join('.')); let title = 'Knoevenagel condensation: active CH₂ + C=O → C=C (water lost)'; const minor = [];
      if (hasS(am, '[CH2](C(=O)[OH])C(=O)[OH]') && (/pyridin/.test(raw(c)) || heat(c))) { const d = rxn('[C:1]=[C:2]([C](=O)[OH])[C:4](=O)[OH:5]>>[C:1]=[C:2][C:4](=O)[O:5]', [prod]); if (d.length) { prod = mainFrag(d[0].join('.')); title = 'Knoevenagel–Doebner: malonic acid + aldehyde (pyridine) → α,β-unsaturated acid + CO₂'; } }
      return finish(fresh(P.join('.')) || m, prod, { title, text: 'The weak base removes an H⁺ from the CH₂ flanked by two electron-withdrawing groups; the carbanion adds to the C=O and the alcohol loses water, giving the C=C conjugated with both groups.', extra: ['O'], tags: ['condensation'] }); }
    const nit = P.find(x => x !== carb && hasS(x, '[CX4;H1,H2,H3][N+](=O)[O-]'));
    if (nit) { const p = rxn('[CX3;$([CH1](=O)[#6]),$([CH2]=O),$(C(=O)([#6])[#6]):1]=[OX1:3].[CX4;H1,H2,H3;$(C[N+](=O)[O-]):2]>>[C:1]([O:3])[C:2]', [carb, nit]); if (!p.length) return null; let prod = mainFrag(p[0].join('.')); let title = 'Henry (nitro-aldol) reaction → β-nitro alcohol';
      if (heat(c)) { const d = rxn('[C:1]([OH])[C;H1,H2:2][N+:3](=O)[O-]>>[C:1]=[C:2][N+:3](=O)[O-]', [prod]); if (d.length) { prod = mainFrag(d[0].join('.')); title = 'Henry reaction, then dehydration (heat) → nitroalkene'; } }
      return finish(fresh(P.join('.')) || m, prod, { title, text: 'The base makes the nitronate (the C–H next to NO₂ is acidic); it adds to the C=O like an enolate.', tags: ['condensation'] }); }
    return null; } });

/* 4. Michael: a stabilised carbanion (1,3-dicarbonyl, cyanoester, nitroalkane) adds 1,4 to an α,β-unsaturated acceptor */
front({ id: 'michael41', multi: true, name: 'Michael addition (1,4)', fam: 'Carbonyl', canon: 'NaOEt or base', db: [], test: c => hasBase(c) && !heat(c),
  run(m, c) { const P = pool(m, c); const ACC = '[CX3;H2,H1]=[CX3]-[$([CX3]=O),$(C#N),$([N+](=O)[O-])]';
    const acc = P.find(x => hasS(x, ACC)); if (!acc) return null;
    const DON1 = `[CX4;H1,H2;$(C([${EWG}])[${EWG}])]`, DON2 = '[CX4;H1,H2,H3;$(C[N+](=O)[O-])]';
    const don = P.find(x => x !== acc && (hasS(x, DON1) || hasS(x, DON2))); if (!don) return null; const D = hasS(don, DON1) ? DON1 : DON2;
    for (const tail of ['[CX3,CX2;$(C=O),$(C#N):3]>>[C:4]-[C:1]-[C:2]-[C:3]', '[N+;$([N+](=O)[O-]):3]>>[C:4]-[C:1]-[C:2]-[N+:3]']) {
      const p = rxn(`[CX3;H2,H1:1]=[CX3:2]-${tail.split('>>')[0]}.${D.replace(/\]$/, ':4]')}>>${tail.split('>>')[1]}`, [acc, don]); if (!p.length) continue;
      return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'Michael addition: the stabilised carbanion adds to the β-carbon (1,4)', text: 'The base forms the soft, stabilised carbanion; it attacks the β-carbon of the α,β-unsaturated acceptor (conjugate addition), and the enolate picks up H⁺.', tags: ['addition'] }); }
    return null; } });

/* 5. phenol + HCHO → o-hydroxymethylphenol (bakelite's first step); para as the minor isomer */
add({ id: 'phenol_hcho', multi: true, name: 'Phenol + HCHO (Lederer–Manasse)', fam: 'Phenol', canon: 'HCHO, H⁺ or OH⁻', db: [], test: c => true,
  run(m, c) { const P = pool(m, c); const ph = P.find(x => hasS(x, 'c[OX2H1,OX1-]')); const hc = P.some(x => x === 'C=O') || c.has('HCHO'); if (!ph || !hc) return null;
    const o = rxn('[c:1]([OX2H1,OX1-:2]):[cH:3]>>[c:1]([O+0:2]):[c:3]CO', [ph]); if (!o.length) return null; const pp = rxn('[c:1]([OX2H1,OX1-:2]):[c:4]:[c:5]:[cH:3]>>[c:1]([O+0:2]):[c:4]:[c:5]:[c:3]CO', [ph]);
    return finish(fresh(P.join('.')) || m, mainFrag(o[0].join('.')), { title: 'Phenol + HCHO → o-hydroxymethylphenol (para minor): the first step of bakelite', text: 'The phenol (or phenoxide) ring attacks HCHO at the ortho/para positions; on heating the CH₂OH groups link rings through CH₂ bridges (bakelite).', minor: pp.length ? [mainFrag(pp[0].join('.'))] : [], tags: ['substitution'] }); } });

/* 6. anhydride + amine with a base: the amine is acylated (no hydrolysis) */
front({ id: 'anhyd_amine41', multi: true, name: 'Anhydride + amine → amide', fam: 'Acid derivative', canon: 'amine, base', db: [], test: c => hasBase(c) && !c.has('H3O+'),
  run(m, c) { const P = pool(m, c); const an = P.find(x => hasS(x, '[CX3](=O)O[CX3]=O')); const am = P.find(x => x !== an && hasS(x, AMINE)); if (!an || !am) return null;
    const p = rxn(`[CX3:1](=[O:2])O[CX3:3]=[O:4].${AMINE.replace(/\]$/, ':5]')}>>[C:1](=[O:2])[N:5].[C:3](=[O:4])O`, [an, am]); if (!p.length) return null; const fr = byC(p[0].join('.').split('.'));
    return finish(fresh(P.join('.')) || m, fr[0], { title: 'Anhydride + amine → amide (+ carboxylic acid)', text: 'The amine N attacks a C=O of the anhydride; the tetrahedral intermediate expels the carboxylate.', extra: fr.slice(1), tags: ['acylation'] }); } });

/* 7. any substituted hydrazine H2N–NHR (or H2N–NR2) condenses with an aldehyde or ketone */
add({ id: 'hydrazone41', multi: true, name: 'Hydrazone formation (substituted hydrazine)', fam: 'Carbonyl', canon: 'R–NH–NH₂, H⁺', db: [], test: c => true,
  run(m, c) { const P = pool(m, c); const carb = P.find(x => hasS(x, ALD_KET)); const hz = P.find(x => x !== carb && hasS(x, '[NX3H2][NX3;!$(N=*)]')); if (!carb || !hz) return null;
    const p = rxn('[CX3;$([CH1](=O)[#6]),$([CH2]=O),$(C(=O)([#6])[#6]):1]=[OX1].[NX3H2:2][NX3:3]>>[C:1]=[N:2][N:3]', [carb, hz]); if (!p.length) return null;
    return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'Carbonyl + substituted hydrazine → hydrazone (C=N–NHR)', text: 'The terminal NH₂ adds to the C=O; the carbinolamine loses water (acid catalysis).', extra: ['O'], tags: ['condensation'] }); } });

/* 8. DCC couples a carboxylic acid with an amine (peptide bond); dicyclohexylurea is the by-product */
front({ id: 'dcc41', multi: true, name: 'DCC coupling → amide / peptide', fam: 'Acid derivative', canon: 'DCC', db: [], test: c => c.has('DCC'),
  run(m, c) { const P = pool(m, c); if (P.length < 2) return null;
    const ia = P.findIndex(x => hasS(x, '[CX3](=O)[OX2H1]')); const ib = P.findIndex((x, j) => j !== ia && hasS(x, AMINE)); if (ia < 0 || ib < 0) return null; const a = P[ia], b = P[ib];
    const p = rxn(`[CX3:1](=[O:2])[OX2H1].${AMINE.replace(/\]$/, ':3]')}>>[C:1](=[O:2])[N:3]`, [a, b]); if (!p.length) return null;
    return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'DCC coupling: R–COOH + R′–NH₂ → amide (peptide bond)', text: 'The acid adds to DCC (O-acylisourea, a good leaving group); the amine attacks that activated C=O and dicyclohexylurea leaves.', extra: ['O=C(NC1CCCCC1)NC1CCCCC1'], tags: ['acylation'] }); } });

/* 9. α-keto acids lose CO2 on warming with dilute acid (pyruvic acid → acetaldehyde) */
add({ id: 'ketoacid_a41', name: 'α-Keto acid decarboxylation', fam: 'Acid', canon: 'dil. H₂SO₄, heat', db: [], test: c => heat(c) || c.has('H2SO4'),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[#6][CX3](=O)[CX3](=O)[OX2H1]')) return null; const p = rxn('[#6:3][CX3:1](=[O:2])[CX3](=O)[OX2H1]>>[*:3][C:1]=[O:2]', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'α-Keto acid + heat (dil. H₂SO₄) → aldehyde + CO₂', text: 'Pyruvic-type acids lose CO₂ on warming with dilute acid, leaving the aldehyde.', extra: ['O=C=O'], tags: ['decarboxylation'] }); } });

/* 10. cold concentrated H2SO4 adds across C=C (Markovnikov) → alkyl hydrogen sulphate */
front({ id: 'h2so4_cold41', name: 'Cold conc. H₂SO₄ + alkene → alkyl hydrogen sulphate', fam: 'Alkene', canon: 'cold conc. H₂SO₄', db: [], test: c => c.has('H2SO4') && !c.has('H2O') && !heat(c) && (c.flag('cold') || /cold|0\s*°|273\s*k/.test(raw(c))) && !/dil|aq/.test(raw(c)),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[CX3;!a]=[CX3;!a]')) return null; const ps = rxn('[CX3;!a:1]=[CX3;!a:2]>>[C:1][C:2]OS(=O)(=O)O', [s]); if (!ps.length) return null;
    const score = q => countS(q, '[CX4H0]OS(=O)(=O)[OH]') * 3 + countS(q, '[CX4H1]OS(=O)(=O)[OH]') * 2 + countS(q, '[CX4H2]OS(=O)(=O)[OH]');
    const best = ps.map(p => mainFrag(p.join('.'))).sort((a, b) => score(b) - score(a))[0];
    return finish(m, best, { title: 'Cold conc. H₂SO₄ adds across the C=C (Markovnikov) → alkyl hydrogen sulphate', text: 'H⁺ adds to give the more stable carbocation; HSO₄⁻ captures it. Warming with water then gives the alcohol.', tags: ['addition'] }); } });

/* 11. PPh3 + alkyl halide → phosphonium salt (the Wittig reagent precursor) */
add({ id: 'pph3_rx41', multi: true, name: 'PPh₃ + R–X → phosphonium salt', fam: 'Alkyl halide', canon: 'PPh₃', db: [], test: c => true,
  run(m, c) { const P = pool(m, c); const ph = P.find(x => hasS(x, '[PX3;$(P(c)(c)c)]')) || (/pph3|triphenylphosphine/.test(raw(c)) ? 'c1ccc(P(c2ccccc2)c2ccccc2)cc1' : null); const rx = P.find(x => x !== ph && hasS(x, '[CX4;!$(C([#6])([#6])[#6])][Cl,Br,I]')); if (!ph || !rx) return null;
    for (const X of ['I', 'Br', 'Cl']) { const p = rxn(`[PX3;$(P(c)(c)c):1].[CX4;!$(C([#6])([#6])[#6]):2][${X}:3]>>[P+:1][C:2].[${X}-:3]`, [ph, rx]); if (p.length) { const fr = byC(p[0].join('.').split('.'));
      return finish(fresh(P.join('.')) || m, fr.join('.'), { title: 'PPh₃ + R–X (SN2) → phosphonium salt', text: 'The P lone pair displaces the halide (SN2); a strong base later removes the α-H to give the ylide (Wittig reagent).', tags: ['substitution'] }); } }
    return null; } });

/* 12. carboxylate + acyl chloride → anhydride */
add({ id: 'anhyd_make41', multi: true, name: 'Carboxylate + acyl chloride → anhydride', fam: 'Acid derivative', canon: 'RCOO⁻Na⁺', db: [], test: c => true,
  run(m, c) { const P = pool(m, c); const cx = P.find(x => hasS(x, '[CX3](=O)[OX1-,$(O[Na,K])]')); const ac = P.find(x => x !== cx && hasS(x, '[CX3](=O)[Cl,Br]')); if (!cx || !ac) return null;
    for (const t of ['[CX3:1](=[O:2])[OX1-:3].[CX3:4](=[O:5])[Cl,Br]>>[C:1](=[O:2])[O+0:3][C:4]=[O:5]', '[CX3:1](=[O:2])[O:3][Na,K].[CX3:4](=[O:5])[Cl,Br]>>[C:1](=[O:2])[O:3][C:4]=[O:5]']) { const p = rxn(t, [cx, ac]); if (p.length)
      return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'Carboxylate + acyl chloride → acid anhydride', text: 'The carboxylate O attacks the acyl chloride C=O; chloride leaves.', extra: ['[Na+].[Cl-]'], tags: ['acylation'] }); }
    return null; } });

/* 13. Schmidt on an aldehyde gives the nitrile */
for (const r of recipesLike(/^schmidt/)) wrapR(r, function (m) { const s = smiOf(m); if (!s || !hasS(s, '[CX3H1](=O)[#6]') || hasS(s, '[CX3](=O)[OX2H1]')) return undefined; const p = rxn('[CX3H1:1](=O)>>[C:1]#N', [s]); if (!p.length) return undefined;
  return finish(m, mainFrag(p[0].join('.')), { title: 'Schmidt reaction of an aldehyde (HN₃, H₂SO₄) → nitrile', text: 'HN₃ adds to the protonated C=O; loss of N₂ and water from the azidohydrin leaves R–C≡N.', tags: ['rearrangement'] }); });

/* 14. ArN2+ + SnCl2/HCl → arylhydrazine */
add({ id: 'diazo_sncl2', name: 'ArN₂⁺ + SnCl₂/HCl → ArNHNH₂', fam: 'Diazonium', canon: 'SnCl₂, HCl', db: [], test: c => c.has('SnCl2'),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, 'c[N+]#N')) return null; const p = rxn('[c:1][N+:2]#[N:3]>>[c:1][N+0:2][N:3]', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Diazonium salt + SnCl₂/HCl → arylhydrazine (Ar–NH–NH₂)', text: 'SnCl₂ reduces the N≡N without losing nitrogen: phenylhydrazine is made this way.', tags: ['reduction'] }); } });

/* 15. 1° amine + CS2 (then HgCl2 or heat) → isothiocyanate (Hofmann mustard-oil test) */
add({ id: 'mustard41', name: 'Hofmann mustard-oil reaction', fam: 'Amine', canon: 'CS₂, HgCl₂', db: [], test: c => c.has('CS2'),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[#6][NX3H2]')) return null; const p = rxn('[#6:1][NX3H2:2]>>[*:1][N:2]=C=S', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: '1° amine + CS₂ → dithiocarbamic acid → (HgCl₂) R–N=C=S (mustard-oil smell: test for 1° amines)', text: 'The amine adds to CS₂; HgCl₂ removes H₂S, leaving the isothiocyanate.', extra: ['S'], tags: ['test'], positive: true }); } });

/* 16. Lassaigne's test (sodium fusion): N, S, halogens */
add({ id: 'lassaigne41', name: "Lassaigne's test", fam: 'Test', canon: 'Na fusion', db: [], test: c => c.has('Lassaigne'),
  run(m) { const s = smiOf(m) || ''; const N = /N|n/.test(s.replace(/Na/g, '')), S = /S|s/.test(s.replace(/Si|Se|Sn/g, '')), X = /Cl|Br|I/.test(s); const hits = [];
    if (N && hasS(s, '[#6]')) hits.push(S ? 'N and S together: blood-red colour with Fe³⁺ (NaSCN)' : 'N: Prussian blue with FeSO₄ then Fe³⁺ (sodium ferrocyanide → ferric ferrocyanide)');
    if (S && !N) hits.push('S: violet colour with sodium nitroprusside; black PbS with lead acetate');
    if (X) hits.push('halogen: AgX precipitate with HNO₃/AgNO₃ (white AgCl, pale yellow AgBr, yellow AgI)');
    if (!hits.length) return none("Lassaigne's test negative", 'No N, S or halogen in the compound, so the sodium-fusion extract gives none of the tests.');
    return out({ title: "Lassaigne's test positive: " + hits.map(h => h.split(':')[0]).join(', '), product: null, none: hits.join('; ') + '.', positive: true, tags: ['test'] }); } });

/* 17. Fenton's reagent (Fe2+/H2O2) oxidises an α-hydroxy acid to the α-keto acid */
add({ id: 'fenton41', name: "Fenton's reagent", fam: 'Oxidation', canon: 'FeSO₄, H₂O₂', db: [], test: c => c.has('FeSO4') && c.has('H2O2'),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[CX4;H1,H2]([OX2H1])[CX3](=O)[OX2H1]')) return null; const p = rxn('[CX4;H1,H2:1]([OX2H1:2])[CX3:3](=[O:4])[OX2H1:5]>>[C:1](=[O:2])[C:3](=[O:4])[O:5]', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: "Fenton's reagent: α-hydroxy acid → α-keto acid", text: 'Fe²⁺ + H₂O₂ make HO• radicals, which take the H from the CH(OH) carbon; the radical is oxidised to the C=O.', tags: ['oxidation'] }); } });

/* 18-20. Grignard reagents with CS2, ClCN and NH2Cl */
add({ id: 'grig_cs2', name: 'RMgX + CS₂ → dithioacid', fam: 'Organometallic', canon: 'CS₂ then H₃O⁺', db: [], test: c => c.has('CS2'), eats: s => s.any(['H3O+', 'H2O']),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[#6][Mg]')) return null; const p = rxn('[#6:1][Mg][Cl,Br,I]>>[*:1]C(=S)S', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'RMgX + CS₂, then H₃O⁺ → dithiocarboxylic acid R–C(=S)SH', text: 'The Grignard carbon adds to the C=S carbon of CS₂ (like CO₂); acid work-up protonates the thiocarboxylate.', tags: ['addition'] }); } });
front({ id: 'grig_clcn', multi: true, name: 'RMgX + ClCN → nitrile', fam: 'Organometallic', canon: 'ClCN', db: [], test: c => true,
  run(m, c) { const P = pool(m, c); const g = P.find(x => hasS(x, '[#6][Mg]')); const cn = P.find(x => x === 'N#CCl') || (/clcn|cyanogenchloride|cncl/.test(raw(c).replace(/\s/g, '')) ? 'N#CCl' : null); if (!g || !cn) return null;
    const p = rxn('[#6:1][Mg][Cl,Br,I].Cl[C:2]#[N:3]>>[*:1][C:2]#[N:3]', [g, cn]); if (!p.length) return null;
    return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'RMgX + ClCN → R–C≡N (one carbon added)', text: 'The Grignard carbon displaces chloride from cyanogen chloride.', extra: ['Cl[Mg]Br'], tags: ['substitution'] }); } });
add({ id: 'grig_nh2cl', name: 'RMgX + NH₂Cl → RNH₂', fam: 'Organometallic', canon: 'NH₂Cl then H₃O⁺', db: [], test: c => c.has('NH2Cl'), eats: s => s.any(['H3O+', 'H2O']),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[#6][Mg]')) return null; const p = rxn('[#6:1][Mg][Cl,Br,I]>>[*:1]N', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'RMgX + chloramine → 1° amine R–NH₂', text: 'The carbanion carbon attacks N and chloride leaves.', tags: ['substitution'] }); } });

/* 21. a typed Grignard adds to C=N of an imine (work-up gives the amine) */
add({ id: 'grig_imine41', name: 'RMgX + imine → amine', fam: 'Organometallic', canon: 'RMgX then H₃O⁺', db: [], test: c => c.has('RMgX'), eats: s => s.any(['H3O+', 'H2O']),
  run(m, c) { const s = smiOf(m); if (!s || !hasS(s, '[CX3]=[NX2;!$(N-O);!$(N-N)]') || hasS(s, '[CX3]=O')) return null; const R = ((c.get('RMgX') || {}).smi) || 'C'; if (!/^[A-Za-z0-9()=#\[\]+-]+$/.test(R)) return null;
    const p = rxn(`[CX3:1]=[NX2:2]>>[C:1](${R})[N:2]`, [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'RMgX adds to the imine C=N → (H₃O⁺) amine', text: 'The Grignard carbon attacks the C=N carbon; the N–MgX salt is protonated in the work-up.', tags: ['addition'] }); } });

/* 22. thioacetal + Raney Ni in one step (Mozingo): C=O → CH2 */
front({ id: 'mozingo41', name: 'Mozingo reduction (dithiol, Raney Ni)', fam: 'Carbonyl', canon: 'HSCH₂CH₂SH then Raney Ni, H₂', db: [], test: c => c.has('dithiol') && (c.any(['Pd', 'H2']) || /ni/.test(raw(c))),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, ALD_KET)) return null; const p = rxn('[CX3;!$(C(=O)[O,N]):1]=[OX1]>>[C:1]', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Mozingo: C=O → thioacetal → (Raney Ni, H₂) CH₂', text: 'The dithiol makes the cyclic thioacetal; Raney nickel removes both C–S bonds and puts H in their place.', tags: ['reduction'] }); } });

/* 23. 1 eq H2 on a diene stops after one C=C */
front({ id: 'h2_one41', name: 'H₂ (1 eq) on a diene', fam: 'Alkene', canon: 'H₂ (1 eq), Pd', db: [], test: c => c.has('H2') && c.eq === 1,
  run(m) { const s = smiOf(m); if (!s || countS(s, '[CX3;!a]=[CX3;!a]') < 2 || hasS(s, '[CX3]=O') || hasS(s, 'C#C')) return null; const ps = rxn('[CX3;!a:1]=[CX3;!a:2]>>[C:1][C:2]', [s]); if (!ps.length) return null;
    const sc = q => countS(q, '[CX3H0;!a]=[CX3;!a]') * 2 + countS(q, '[CX3H1;!a]=[CX3;!a]'); const best = ps.map(p => mainFrag(p.join('.'))).sort((a, b) => sc(b) - sc(a))[0];
    return finish(m, best, { title: 'H₂ (1 equivalent): only one C=C is reduced (the less substituted one)', text: 'With one equivalent, H₂ adds to the least hindered C=C on the catalyst surface; the other C=C survives.', tags: ['reduction'] }); } });

/* 24. Sn/HCl reduces nitriles to 1° amines (as in the library) */
front({ id: 'sn_nitrile41', name: 'Sn/HCl: nitrile → 1° amine', fam: 'Nitrile', canon: 'Sn, HCl', db: [], test: c => c.has('Sn') && c.any(['HCl', 'H3O+']),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[CX2]#N')) return null; const p = rxn('[C:1]#[N:2]>>[C:1][N:2]', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Sn/HCl reduces R–C≡N → R–CH₂NH₂', text: 'Nascent hydrogen from Sn/HCl adds 4 H across the C≡N.', tags: ['reduction'] }); } });

/* 25. NaNH2 + heat moves an internal (2-)alkyne to the terminal position */
add({ id: 'alkyne_iso41', name: 'NaNH₂, heat: internal → terminal alkyne', fam: 'Alkyne', canon: 'NaNH₂, heat', db: [], test: c => c.has('NaNH2') && heat(c),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[CH3]C#C[CX4]') || hasS(s, '[CH]#C')) return null; const p = rxn('[CH3:1][C:2]#[C:3][CX4:4]>>[C:1]#[C:2][C:3][C:4]', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'NaNH₂ + heat: the C≡C walks to the end of the chain (terminal alkyne, trapped as its sodium salt)', text: 'Repeated deprotonation/reprotonation (allene intermediates) moves the triple bond; the terminal alkyne is removed from equilibrium as the acetylide.', tags: ['rearrangement'] }); } });

/* 26. Kornblum-type oxidation: TsCl (or R–X), DMSO, NaHCO3 → aldehyde / ketone */
front({ id: 'kornblum41', name: 'Kornblum oxidation (DMSO)', fam: 'Oxidation', canon: 'TsCl then DMSO, NaHCO₃', db: [], test: c => c.has('DMSO'),
  run(m, c) { const s = smiOf(m); if (!s) return null; const T = /tscl|tosyl/.test(raw(c)); for (const [t, ok] of [['[CX4H2:1][OX2H1]>>[C:1]=O', T], ['[CX4H1:1]([#6])([#6])[OX2H1]>>[C:1]=O', T], ['[CX4H2:1][Cl,Br,I,$(OS(=O)(=O)c)]>>[C:1]=O', true]]) { if (!ok) continue; const p = rxn(t, [s]); if (p.length)
      return finish(m, mainFrag(p[0].join('.')), { title: 'Kornblum oxidation: R–CH₂–X (or tosylate) + DMSO, NaHCO₃ → R–CHO', text: 'DMSO oxygen displaces the leaving group (alkoxysulphonium); base removes the α-H and Me₂S leaves.', extra: ['CSC'], tags: ['oxidation'] }); }
    return null; } });

/* 27. Gilman reagent opens an epoxide at the less hindered carbon */
add({ id: 'gilman_epox41', name: 'R₂CuLi + epoxide', fam: 'Organometallic', canon: 'R₂CuLi then H₃O⁺', db: [], test: c => c.has('R2CuLi'), eats: s => s.any(['H3O+', 'H2O']),
  run(m, c) { const s = smiOf(m); if (!s || !hasS(s, '[CX4H2]1O[CX4]1')) return null; const R = ((c.get('R2CuLi') || {}).smi) || 'C'; if (!/^[A-Za-z0-9()=#\[\]+-]+$/.test(R)) return null;
    const p = rxn(`[CX4H2:1]1[O:2][CX4:3]1>>${R}[C:1][C:3][O:2]`, [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Gilman reagent opens the epoxide at the less hindered carbon (SN2) → alcohol', text: 'The cuprate R group attacks the CH₂ end; work-up protonates the alkoxide.', tags: ['substitution'] }); } });

/* 28. Gattermann aldehyde synthesis: HCN/HCl, AlCl3 then H2O */
add({ id: 'gattermann_cho41', name: 'Gattermann aldehyde synthesis', fam: 'Aromatic', canon: 'HCN, HCl, AlCl₃ then H₂O', db: [], test: c => /hcn/.test(raw(c)) && c.has('FeX3'),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, 'c[cH]')) return null; let p = rxn('[c;$(c[!#1;!c]):1]1:[cH:2]:[cH:3]:[cH:4]:[cH:5]:[cH:6]1>>[c:1]1:[c:2]:[c:3]:[c:4](C=O):[c:5]:[c:6]1', [s]); if (!p.length) p = rxn('[cH:1]>>[c:1]C=O', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Gattermann aldehyde synthesis: Ar–H + HCN/HCl (AlCl₃), then H₂O → Ar–CHO', text: 'HCN + HCl give the formimidoyl cation (HC⁺=NH), which attacks the ring (EAS); hydrolysis of the aldimine gives the aldehyde.', extra: ['[NH4+]'], tags: ['substitution'] }); } });

/* 29. Gomberg: diazonium + arene in base → biaryl */
add({ id: 'gomberg41', multi: true, name: 'Gomberg reaction', fam: 'Diazonium', canon: 'arene, NaOH', db: [], test: c => (c.any(['KOH', 'aqKOH']) || /naoh|koh/.test(raw(c))) && !c.flag('cold') && !/cold|0\s*[-–]\s*5|273/.test(raw(c)),
  run(m, c) { const P = pool(m, c); const dz = P.find(x => hasS(x, 'c[N+]#N')); let ar = P.find(x => x !== dz && hasS(x, '[cH]') && !hasS(x, '[N+]#N') && !hasS(x, 'c[OX2H1,OX1-,NX3;H2,H1,H0;!$(N=O);!$([N+])]')); if (!ar && /benzene/.test(raw(c))) ar = 'c1ccccc1'; if (!dz || !ar) return null;
    const p = rxn('[c:1][N+]#N.[cH:2]>>[c:1]-[c:2]', [dz, ar]); if (!p.length) return null;
    return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'Gomberg reaction: ArN₂⁺ + Ar′H (NaOH) → biaryl Ar–Ar′', text: 'In base the diazonium gives an aryl radical (N₂ lost), which attacks the other ring.', extra: ['N#N'], tags: ['radical'] }); } });

/* 30. Hofmann–Martius and Orton rearrangements */
add({ id: 'hofmann_martius41', name: 'Hofmann–Martius rearrangement', fam: 'Amine', canon: 'heat', db: [], test: c => heat(c),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, 'c[N+]([CH3])([CH3])[CH3]')) return null; const p = rxn('[N+:1]([CH3:2])([CH3:3])([CH3])[c:4]1[cH:5][cH:6][cH:7][cH:8][cH:9]1>>[N+0:1]([CH3:2])[c:4]1[cH:5][cH:6][c:7]([CH3:3])[cH:8][cH:9]1', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Hofmann–Martius: N-alkyl anilinium salt + heat → alkyl group moves to the para carbon', text: 'On heating, an N-methyl leaves as CH₃Cl / CH₃⁺ and alkylates the ring para to N.', extra: ['CCl'], tags: ['rearrangement'] }); } });
add({ id: 'orton41', name: 'Orton rearrangement', fam: 'Amine', canon: 'HCl', db: [], test: c => c.any(['HCl', 'H3O+']),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, 'ClN(C=O)c')) return null; const p = rxn('[N:1]([Cl:9])([C:2]=[O:10])[c:3]1[cH:4][cH:5][cH:6][cH:7][cH:8]1>>[N:1]([C:2]=[O:10])[c:3]1[cH:4][cH:5][c:6]([Cl:9])[cH:7][cH:8]1', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Orton rearrangement: N-chloroacetanilide + HCl → p-chloroacetanilide', text: 'HCl releases Cl₂ from the N–Cl compound; Cl₂ then chlorinates the activated ring para to NHAc.', tags: ['rearrangement'] }); } });

/* 31. Elbs persulphate oxidation: phenol → p-dihydroxy (hydroquinone) */
add({ id: 'elbs41', name: 'Elbs persulphate oxidation', fam: 'Phenol', canon: 'K₂S₂O₈, OH⁻', db: [], test: c => c.has('K2S2O8'),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, 'c[OX2H1]')) return null; let p = rxn('[c:1]([OX2H1:2]):[c:3]:[c:4]:[cH:5]>>[c:1]([O:2]):[c:3]:[c:4]:[c:5]O', [s]); if (!p.length) p = rxn('[c:1]([OX2H1:2]):[cH:3]>>[c:1]([O:2]):[c:3]O', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Elbs persulphate oxidation: phenol → p-dihydroxybenzene (ortho if para is blocked)', text: 'The phenoxide attacks the O–O bond of S₂O₈²⁻ (para sulphate ester); hydrolysis gives the second OH.', tags: ['oxidation'] }); } });

/* 32. alkane iodination works only with an oxidant (HIO3) that removes HI */
add({ id: 'iodination41', name: 'Alkane + I₂/HIO₃', fam: 'Alkane', canon: 'I₂, HIO₃', db: [], test: c => c.has('I2') && c.has('HIO3'),
  run(m) { const s = smiOf(m); if (!s || hasS(s, '[!#6;!#1]') || hasS(s, '[#6]=,#[#6]')) return null; for (const t of ['[CX4H1:1]>>[C:1]I', '[CX4H2:1]>>[C:1]I', '[CX4H3:1]>>[C:1]I']) { const p = rxn(t, [s]); if (p.length)
      return finish(m, mainFrag(p[0].join('.')), { title: 'I₂ + HIO₃: iodination of the alkane (HIO₃ removes HI, so the reversible reaction goes forward)', text: 'Iodination is reversible (HI reduces R–I back); the oxidant destroys HI.', extra: ['O'], tags: ['radical'] }); }
    return null; } });

/* 33. Mannich reaction: enolisable ketone + HCHO + amine (HCl) → β-amino ketone */
add({ id: 'mannich41', multi: true, name: 'Mannich reaction', fam: 'Carbonyl', canon: 'HCHO, R₂NH, HCl', db: [], test: c => c.any(['HCl', 'H3O+']) || /hcl/.test(raw(c)),
  run(m, c) { const P = pool(m, c); const hc = P.includes('C=O') || c.has('HCHO'); const ket = P.find(x => x !== 'C=O' && hasS(x, '[CX4;H2,H3][CX3](=O)[#6]')); const am = P.find(x => x !== ket && hasS(x, AMINE)) || (c.has('NH3') ? 'N' : null); if (!hc || !ket || !am) return null;
    const p = rxn(`[CX4;H2,H3:1][CX3:2](=[O:3])[#6:4].[CH2:5]=O.${AMINE.replace(/\]$/, ':6]')}>>[C:1]([CH2:5][N:6])[C:2](=[O:3])[*:4]`, [ket, 'C=O', am]); if (!p.length) return null;
    return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'Mannich reaction: ketone + HCHO + amine → β-amino ketone (Mannich base)', text: 'HCHO and the amine give the iminium ion CH₂=N⁺R₂; the enol of the ketone attacks it.', extra: ['O'], tags: ['condensation'] }); } });

/* 34. Claisen rearrangement ([3,3]): allyl aryl ether → o-allylphenol; allyl vinyl ether → γ,δ-unsaturated carbonyl */
add({ id: 'claisen_rearr41', name: 'Claisen rearrangement [3,3]', fam: 'Ether', canon: 'heat', db: [], test: c => heat(c),
  run(m) { const s = smiOf(m); if (!s) return null; for (const [t, ttl] of [['[c:1](-[O:2]-[CH2:3]-[CH:4]=[CH2:5]):[cH:6]>>[c:1](-[O:2]):[c:6]-[CH2:5]-[CH:4]=[CH2:3]', 'Claisen rearrangement: allyl aryl ether → o-allylphenol'], ['[C:1]=[C:2]-[O:3]-[CX4:4]-[C:5]=[C:6]>>[O:3]=[C:2]-[C:1]-[C:6]-[C:5]=[C:4]', 'Claisen rearrangement: allyl vinyl ether → γ,δ-unsaturated carbonyl']]) { const p = rxn(t, [s]); if (p.length)
      return finish(m, mainFrag(p[0].join('.')), { title: ttl, text: 'A concerted [3,3]-sigmatropic shift through a six-membered (chair) transition state: the O–C bond breaks while the new C–C bond forms at the far end of the allyl group.', tags: ['rearrangement'] }); }
    return null; } });

/* 35. Paal–Knorr: 1,4-dicarbonyl + NH3 / RNH2 → pyrrole; + P2O5 or acid → furan */
front({ id: 'paal41', multi: true, name: 'Paal–Knorr synthesis', fam: 'Carbonyl', canon: 'NH₃ or (NH₄)₂CO₃, heat', db: [], test: c => true,
  run(m, c) { const P = pool(m, c); const d = P.find(x => hasS(x, '[CX3](=O)[CX4][CX4][CX3]=O') && !hasS(x, '[CX3](=O)[OX2]')); if (!d) return null;
    let am = P.find(x => x !== d && hasS(x, '[NX3H2;!$(N[C,S]=[O,S,N])]')); if (!am && c.has('NH3')) am = 'N';
    if (am) { const p = rxn('[CX3:1](=O)[CX4;!H0:2][CX4;!H0:3][CX3:4]=O.[NX3H2:5]>>[C:1]1=[C:2][C:3]=[C:4][N:5]1', [d, am]); if (p.length) return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'Paal–Knorr: 1,4-dicarbonyl + NH₃ (or RNH₂) → pyrrole', text: 'The amine N condenses with both C=O groups (hemiaminal, cyclisation); losing two waters makes the aromatic pyrrole.', extra: ['O'], tags: ['condensation'] }); }
    if (c.any(['P2O5', 'H3O+', 'H2SO4']) || /p2o5|p4o10/.test(raw(c))) { const p = rxn('[CX3:1](=[O:5])[CX4;!H0:2][CX4;!H0:3][CX3:4]=O>>[C:1]1=[C:2][C:3]=[C:4][O:5]1', [d]); if (p.length) return finish(m, mainFrag(p[0].join('.')), { title: 'Paal–Knorr: 1,4-dicarbonyl + acid (P₂O₅) → furan', text: 'One C=O oxygen (as the enol) attacks the other protonated C=O; dehydration gives the aromatic furan.', extra: ['O'], tags: ['condensation'] }); }
    return null; } });

/* 36. alcoholic fermentation */
add({ id: 'ferment41', name: 'Alcoholic fermentation', fam: 'Biomolecule', canon: 'yeast (zymase)', db: [], test: c => c.has('zymase'),
  run(m) { const s = smiOf(m); if (!s || countS(s, '[CX4][OX2H1]') < 3 || nC(s) < 5 || nC(s) > 12) return null;
    if (nC(s) === 12) return finish(m, 'OCC1OC(O)C(O)C(O)C1O', { title: 'Invertase (yeast): sucrose → glucose + fructose', text: 'Invertase hydrolyses the glycosidic bond; zymase then ferments the hexoses.', extra: ['OCC1(O)OCC(O)C(O)C1O'], tags: ['hydrolysis'] });
    return finish(m, 'CCO', { title: 'Zymase (yeast): C₆H₁₂O₆ → 2 C₂H₅OH + 2 CO₂', text: 'Glycolysis then decarboxylation of pyruvate and reduction of acetaldehyde, all enzyme-catalysed.', extra: ['O=C=O'], tags: ['fermentation'] }); } });

/* 37. crossed aldol beats Cannizzaro when an enolisable partner is present and the base is not stated as concentrated */
for (const r of recipesLike(/canniz/)) wrapR(r, function (m, c) { const P = pool(m, c); if (P.length < 2 && !partnerSmis(c).length) return undefined; if (/conc|50\s*%|40\s*%|strong/.test(raw(c))) return undefined;
  if (P.some(x => hasS(x, '[CX4;!H0][CX3;$(C(=O)[#6]),$([CH1]=O)]=O'))) return null; return undefined; });

/* 38. colour tests that also have a product report positive too (silver mirror, red Cu2O, yellow CHI3) */
for (const r of recipesLike(/^(tollens|tollens_first|tollens_plus|fehling)/)) wrapR(r, function (m, c, all, k, run0) { const o = run0(m, c, all, k); if (o && o.product && !o.none) o.positive = true; return o; });
for (const r of recipesLike(/^haloform/)) wrapR(r, function (m, c, all, k, run0) { const o = run0(m, c, all, k); if (o && o.product && !o.none && (c.has('I2') || /iod|naoi|\bi2\b|ki/.test(raw(c)))) o.positive = true; return o; });


/* 39. Claisen–Schmidt: an aryl aldehyde (no α-H) + an enolisable ketone/aldehyde in base → crossed aldol, dehydrated (conjugation with the ring) */
front({ id: 'claisen_schmidt41', multi: true, name: 'Claisen–Schmidt (crossed aldol)', fam: 'Carbonyl', canon: 'dil. NaOH', db: [], test: c => (c.any(['KOH', 'aqKOH', 'NaOEt', 'NaOMe']) || /naoh|koh|base/.test(raw(c))) && !/conc|50\s*%|40\s*%/.test(raw(c)),
  run(m, c) { const P = pool(m, c); const ar = P.find(x => hasS(x, '[CX3H1](=O)c') && !hasS(x, '[CX4;!H0][CX3]=O')); if (!ar) return null;
    const en = P.find(x => x !== ar && hasS(x, '[CX4;!H0][CX3;$(C(=O)[#6]),$([CH1]=O)]=O') && !hasS(x, '[CX3](=O)[OX2,NX3]')); if (!en) return null;
    for (const side of ['[CH3:3]', '[CX4;H2:3]', '[CX4;H1:3]']) { const p = rxn(`[CX3H1:1](=[OX1])[c:2].${side}[CX3:4]=[O:5]>>[c:2][CH:1]=[C:3][C:4]=[O:5]`, [ar, en]); if (!p.length) continue;
      return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'Claisen–Schmidt (crossed aldol) condensation → α,β-unsaturated carbonyl', text: 'OH⁻ makes the enolate of the ketone (from the CH₃ side when there is one); it adds to the aryl aldehyde, which has no α-H and cannot enolise. The β-hydroxy ketone loses water easily because the new C=C is conjugated with the ring and the C=O.', extra: ['O'], tags: ['condensation'] }); }
    return null; } });
/* 40. Dieckmann needs the two ester C=O carbons joined by a 4- or 5-carbon chain (5- or 6-membered ring) */
for (const r of recipesLike(/^claisen_cond$/)) wrapR(r, function (m) { const s = smiOf(m); if (!s || countS(s, '[CX3](=O)O[#6]') < 2) return undefined; if (hasS(s, '[CX3](=O)O[CX4][CX4][CX4]C(=O)O') || hasS(s, '[CX3](=O)O[CX4][CX4][CX4][CX4]C(=O)O')) { if (!(hasS(s, 'O=C(O[#6])[CX4][CX4][CX4][CX4]C(=O)O[#6]') || hasS(s, 'O=C(O[#6])[CX4][CX4][CX4][CX4][CX4]C(=O)O[#6]') || hasS(s, 'O=C(O[#6])[CX4;R][CX4;R][CX4;R][CX4;R]C(=O)O[#6]'))) return null; } return undefined; });

/* 41. dienone–phenol rearrangement: 4,4-disubstituted cyclohexa-2,5-dienone + acid → 3,4-disubstituted phenol */
front({ id: 'dienone_phenol41', name: 'Dienone–phenol rearrangement', fam: 'Carbonyl', canon: 'H⁺', db: [], test: c => c.any(['H3O+', 'H2SO4', 'HCl', 'pTsOH']) || /h\+|acid/.test(raw(c)),
  run(m) { const s = smiOf(m); if (!s) return null; const p = rxn('[CX4:1]1([#6:7])([#6:8])[CH:2]=[CH:3][C:4](=[O:9])[CH:5]=[CH:6]1>>[c:1]1([*:8])[c:2]([*:7])[cH:3][c:4]([OH:9])[cH:5][cH:6]1', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Dienone–phenol rearrangement: a 4,4-disubstituted cyclohexadienone + H⁺ → 3,4-disubstituted phenol', text: 'Protonating the C=O puts + on the ring next to the quaternary carbon; one group shifts (1,2) to that carbon and losing H⁺ makes the aromatic phenol.', tags: ['rearrangement'] }); } });
/* 42. Kharasch radical addition of CBrCl3 / CCl4 to a terminal alkene (peroxide) */
front({ id: 'kharasch41', multi: true, name: 'Radical addition of CBrCl₃ / CCl₄', fam: 'Alkene', canon: 'CBrCl₃, ROOR', db: [], test: c => c.flag('peroxide') || /roor|peroxide|h2o2|hv|hν|light/.test(raw(c)),
  run(m, c) { const P = pool(m, c); const al = P.find(x => hasS(x, '[CH2]=[CH][#6]')); const hal = P.find(x => x === 'ClC(Cl)(Cl)Br' || x === 'ClC(Cl)(Cl)Cl') || (/cbrcl3|brccl3/.test(raw(c)) ? 'ClC(Cl)(Cl)Br' : null); if (!al || !hal) return null;
    const X = hal.includes('Br') ? 'Br' : 'Cl'; const p = rxn(`[CH2:1]=[CH:2][#6:3].${X}C(Cl)(Cl)Cl>>ClC(Cl)(Cl)[CH2:1][CH:2](${X})[*:3]`, [al, hal]); if (!p.length) return null;
    return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: `Radical (Kharasch) addition: •CCl₃ adds to the CH₂ end, ${X} goes to the inner carbon`, text: 'The peroxide starts a chain: •CCl₃ adds to the terminal carbon (more stable 2° radical), which takes X from the next CX₄.', tags: ['radical'] }); } });
/* 43. Fritsch–Buttenberg–Wiechell: 1,1-diaryl-2-haloethene + strong base → diarylalkyne (aryl shift) */
front({ id: 'fbw41', name: 'Fritsch–Buttenberg–Wiechell rearrangement', fam: 'Alkene', canon: 'NaNH₂ (or NaOH, heat)', db: [], test: c => c.has('NaNH2') || ((c.any(['KOH', 'aqKOH']) || /naoh|koh/.test(raw(c))) && heat(c)),
  run(m) { const s = smiOf(m); if (!s) return null; const p = rxn('[Cl,Br,I][CH:4]=[C:1]([c:2])[c:3]>>[c:2][C:1]#[C:4][c:3]', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Fritsch–Buttenberg–Wiechell: 1,1-diaryl-2-haloethene + base → diarylacetylene', text: 'The base removes the vinylic H; the carbenoid loses halide and an aryl group shifts across the C=C, giving Ar–C≡C–Ar′.', tags: ['rearrangement'] }); } });
/* 44. vinylogous aldol: the γ-CH3 of an α,β-unsaturated aldehyde attacks HCHO */
front({ id: 'vinylogous41', multi: true, name: 'Vinylogous aldol', fam: 'Carbonyl', canon: 'dil. NaOH', db: [], test: c => hasBase(c),
  run(m, c) { const P = pool(m, c); const en = P.find(x => hasS(x, '[CH3][CH]=[CH][CH]=O')); const hc = P.includes('C=O') || c.has('HCHO'); if (!en || !hc) return null;
    const p = rxn('[CH3:1][CH:2]=[CH:3][CH:4]=[O:5].[CH2:6]=[O:7]>>[O:7][CH2:6][CH2:1][CH:2]=[CH:3][CH:4]=[O:5]', [en, 'C=O']); if (!p.length) return null;
    return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'Vinylogous aldol: the γ-CH₃ of the enal is acidic (conjugation) and adds to HCHO', text: 'OH⁻ removes a γ-H (the anion is delocalised over C=C–C=O); the γ-carbon attacks HCHO.', tags: ['condensation'] }); } });
/* 45. Lossen rearrangement: O-acyl hydroxamic acid + base → isocyanate */
front({ id: 'lossen41', name: 'Lossen rearrangement', fam: 'Amide', canon: 'OH⁻, heat', db: [], test: c => hasBase(c),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[CX3](=O)[NH]O[CX3]=O')) return null; const p = rxn('[CX3:1](=[O:2])([#6:3])[NH:4][O][CX3:5](=[O:6])[#6:7]>>[*:3][N:4]=[C:1]=[O:2].[C:5](=[O:6])([*:7])O', [s]); if (!p.length) return null; const fr = byC(p[0].join('.').split('.'));
    return finish(m, fr.find(x => x.includes('N=C=O')) || fr[0], { title: 'Lossen rearrangement: O-acyl hydroxamate + base → isocyanate (R migrates to N)', text: 'The base removes the N–H; as the carboxylate leaves from N–O, the R group shifts from C to N, giving R–N=C=O.', extra: fr.filter(x => !x.includes('N=C=O')), tags: ['rearrangement'] }); } });
/* 46. cold OH⁻ turns a diazonium ion into the diazotate */
front({ id: 'diazotate41', name: 'Diazonium + cold OH⁻ → diazotate', fam: 'Diazonium', canon: 'NaOH, cold', db: [], test: c => (c.any(['KOH', 'aqKOH']) || /naoh|koh/.test(raw(c))) && !heat(c) && (c.flag('cold') || /cold|0\s*-\s*5|0–5|273/.test(raw(c))),
  run(m, c) { const P = pool(m, c); if (P.length > 1) return null; const s = P[0]; if (!s || !hasS(s, 'c[N+]#N')) return null; const p = rxn('[c:1][N+:2]#[N:3]>>[c:1][N+0:2]=[N:3][O-]', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'ArN₂⁺ + cold OH⁻ → diazotate Ar–N=N–O⁻', text: 'OH⁻ adds to the terminal N of the diazonium ion (cold, so no N₂ is lost).', tags: ['addition'] }); } });
/* 47. Chugaev: alcohol → xanthate (Na or NaOH, CS2, CH3I) → heat → alkene (syn elimination) */
front({ id: 'chugaev41', name: 'Chugaev elimination', fam: 'Alcohol', canon: 'Na, CS₂, CH₃I then heat', db: [], test: c => c.has('CS2') && (c.has('RX') || /ch3i|mei/.test(raw(c))),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[CX4;!H0][CX4][OX2H1]')) return null; const ps = rxn('[CX4;!H0:1][CX4:2][OX2H1]>>[C:1]=[C:2]', [s]); if (!ps.length) return null; const sc = q => countS(q, '[CX3H2]=') * 2 + countS(q, '[CX3H1]=');
    const best = ps.map(p => mainFrag(p.join('.'))).sort((a, b) => sc(b) - sc(a))[0];
    return finish(m, best, { title: 'Chugaev elimination: alcohol → S-methyl xanthate → (heat) alkene, syn', text: 'Alkoxide + CS₂ gives the xanthate, CH₃I methylates S; on heating a six-membered cyclic TS removes a β-H syn (COS and CH₃SH leave).', extra: ['O=C=S', 'CS'], tags: ['elimination'] }); } });

/* 48. oxime + H2SO4 that is not stated dilute/aqueous: Beckmann, not hydrolysis */
for (const r of recipesLike(/^oxime_hyd$/)) wrapR(r, function (m, c) { if (c.has('H2SO4') && !/dil|aq|water|h2o|h₂o/.test(raw(c))) return null; return undefined; });
/* 49-50. one-pot Curtius (acyl chloride + N3-, then OH-/H2O) and Lossen (acyl chloride + NH2OH, AcCl, OH-) → amine with one carbon less */
front({ id: 'curtius_pot41', name: 'Curtius (one pot): R–COCl → R–NH₂', fam: 'Acid derivative', canon: 'NaN₃, heat; then H₂O', db: [], test: c => /n3|azide/.test(raw(c).replace(/\s/g, '').replace(/₃/g, '3')) && !c.has('HN3'),
  run(m, c) { const s = smiOf(m); if (!s || !hasS(s, '[#6][CX3](=O)[Cl,Br]')) return null; const water = c.any(['H2O', 'KOH', 'aqKOH', 'H3O+']) || /oh|h2o|water/.test(raw(c)); if (!water) return null;
    const p = rxn(water ? '[#6:2][CX3](=O)[Cl,Br]>>[*:2]N' : '[#6:2][CX3:1](=[O:3])[Cl,Br]>>[*:2]N=[C:1]=[O:3]', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: water ? 'Curtius: R–COCl + N₃⁻ → acyl azide → (heat) R–N=C=O → (H₂O/OH⁻) R–NH₂ + CO₂' : 'Curtius: acyl azide → isocyanate (N₂ lost, R migrates to N)', text: 'Azide displaces chloride; on warming the acyl azide loses N₂ while R shifts from C to N, giving the isocyanate, which water turns into the amine (CO₂ lost).', extra: water ? ['O=C=O', 'N#N'] : ['N#N'], tags: ['rearrangement'] }); } });
front({ id: 'lossen_pot41', name: 'Lossen (one pot): R–COCl → R–NH₂', fam: 'Acid derivative', canon: 'NH₂OH; AcCl; OH⁻, H₂O', db: [], test: c => c.has('NH2OH') && (c.has('AcCl') || /accl|ac2o|acetyl/.test(raw(c))) && hasBase(c),
  run(m) { const s = smiOf(m); if (!s || !hasS(s, '[#6][CX3](=O)[Cl,Br]')) return null; const p = rxn('[#6:2][CX3](=O)[Cl,Br]>>[*:2]N', [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: 'Lossen: R–COCl → hydroxamic acid → O-acetyl → (OH⁻) R–N=C=O → R–NH₂', text: 'NH₂OH gives the hydroxamic acid, AcCl makes the O-acetate a leaving group; base starts the shift of R to N (isocyanate), and water gives the amine.', extra: ['O=C=O'], tags: ['rearrangement'] }); } });
/* 51. acid-catalysed aldol condensation when the carbonyl partner is named (CH3CHO + H+ → crotonaldehyde) */
front({ id: 'aldol_acid41', multi: true, name: 'Acid-catalysed aldol condensation', fam: 'Carbonyl', canon: 'H⁺', db: [], test: c => c.any(['H3O+', 'H2SO4', 'HCl', 'pTsOH']) && !c.has('ROH'),
  run(m, c) { const P = pool(m, c); if (P.length < 2) return null; const don = P.find(x => hasS(x, '[CX4;H2,H3][CX3H1]=O') || hasS(x, '[CX4;H2,H3][CX3](=O)[#6]')); const acc = P.find((x, j) => j !== P.indexOf(don) && hasS(x, '[CX3H1](=O)[#6]')); if (!don || !acc) return null;
    const p = rxn('[CX4;H2,H3:1][CX3:2]=[O:3].[CX3H1:4](=O)[#6:5]>>[*:5][C:4]=[C:1][C:2]=[O:3]', [don, acc]); if (!p.length) return null;
    return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'Acid-catalysed aldol condensation → α,β-unsaturated carbonyl', text: 'H⁺ makes the enol (the nucleophile) and activates the other C=O; the β-hydroxy carbonyl dehydrates at once in acid.', extra: ['O'], tags: ['condensation'] }); } });
/* 52. ketene + X2 then water → α-haloacetic acid */
front({ id: 'ketene_x2', name: 'Ketene + X₂, then H₂O', fam: 'Ketene', canon: 'X₂; H₂O', db: [], test: c => c.any(['I2', 'Br2', 'Cl2']),
  run(m, c) { const s = smiOf(m); if (!s || !hasS(s, '[CX3]=[CX2]=O')) return null; const X = c.has('I2') ? 'I' : c.has('Br2') ? 'Br' : 'Cl'; const wat = c.any(['H2O', 'H3O+']) || /h2o|water/.test(raw(c));
    const p = rxn(`[CX3:1]=[CX2:2]=[O:3]>>${X}[C:1][C:2](=[O:3])${wat ? 'O' : X}`, [s]); if (!p.length) return null;
    return finish(m, mainFrag(p[0].join('.')), { title: wat ? `Ketene + ${X}₂ → ${X}CH₂COX → (H₂O) α-haloacetic acid` : `Ketene + ${X}₂ → α-haloacyl halide`, text: 'X₂ adds across the C=C of the ketene; the acyl halide formed is hydrolysed by water.', tags: ['addition'] }); } });
/* 53. Haworth in one stage (arene + succinic anhydride, AlCl3, Zn-Hg/HCl, H2SO4) → α-tetralone */
front({ id: 'haworth41', multi: true, name: 'Haworth synthesis (all stages)', fam: 'Aromatic', canon: 'AlCl₃; Zn-Hg/HCl; H₂SO₄', db: [], test: c => c.has('FeX3') && c.has('H2SO4') && /zn/.test(raw(c)),
  run(m, c) { const P = pool(m, c); let an = P.find(x => hasS(x, 'O=C1CCC(=O)O1')); if (!an && /succinic/.test(raw(c))) an = 'O=C1CCC(=O)O1'; let ar = P.find(x => x !== an && hasS(x, 'c[cH]')); if (!ar && /benzene/.test(raw(c))) ar = 'c1ccccc1'; if (!an || !ar) return null;
    let p = rxn('[cH:1].O=C1CCC(=O)O1>>[c:1]C(=O)CCC(=O)O', [ar, an]); if (!p.length) return null; let cur = mainFrag(p[0].join('.'));
    p = rxn('[c:1][CX3:2](=O)[CH2:3]>>[c:1][C:2][C:3]', [cur]); if (!p.length) return null; cur = mainFrag(p[0].join('.'));
    p = rxn('[c:1](:[cH:2])[CH2:3][CH2:4][CH2:5][CX3:6](=[O:7])[OH]>>[c:1]1:[c:2][C:6](=[O:7])[C:5][C:4][C:3]1', [cur]); if (!p.length) return null;
    return finish(fresh(P.join('.')) || m, mainFrag(p[0].join('.')), { title: 'Haworth: Friedel–Crafts acylation → Clemmensen → ring-closing acylation (H₂SO₄) → α-tetralone', text: 'Succinic anhydride acylates the ring (keto acid); Zn-Hg/HCl turns the ketone C=O into CH₂; hot H₂SO₄ closes the second ring by an intramolecular Friedel–Crafts acylation.', tags: ['cyclisation'] }); } });
root.R19 = { hasS, countS, pool };
})(typeof window !== 'undefined' ? window : globalThis);

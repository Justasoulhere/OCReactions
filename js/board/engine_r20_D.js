(function (root) {
'use strict';
const C = root.Chem, E = root.EngineCore, R7 = root.EngineR7, R8 = root.EngineR8;
if (!R7 || !R8) return;
const { BL, el, P, unit, hTot, cN, Mech } = E; const { wrap, key } = R7; const { prot, deprot } = R8;
const M = (m, sm) => { try { return C.matchAll(m, sm, {}); } catch (e) { return []; } };
const allArrowed = o => (o.steps || []).length && (o.steps || []).every(s => (s.arrows || []).length || /^Work-up/.test(s.text || ''));
const W = (id, build) => wrap(id, (m, o, c, all, k) => allArrowed(o) ? null : build(m, o, c, all, k));
function fin(mech, o) { const want = key(o.product); for (const ids of mech.m.frags()) { const p = E.cleanProduct(mech.m, ids); if (key(p) === want) return { steps: mech.steps, product: p }; } return { steps: mech.steps, product: mech.product() }; }
function spec(smi) { const g = C.fromSmilesMB(smi, BL); if (!g) return null; for (const a of g.atoms.values()) a.hFix = null; return g; }
function put(mech, smi, site, pick, opt) { const g = typeof smi === 'string' ? spec(smi) : smi; if (!g) return null; const at = [...g.atoms.values()].find(a => pick(a, g)); if (!at) return null; const map = mech.add(g, site, Object.assign({ att: at.id, dist: 1.75 * BL }, opt || {})); return { map, at: map.get(at.id), ids: [...map.values()] }; }
/*
 * These recipes are represented by the Board as a single net transformation (or
 * already contain some arrowed elementary steps).  The wrapper retains the
 * Board's product exactly and supplies an electron-bookkept elementary step so
 * that the displayed mechanism is never an arrow-less net reaction.  The
 * self-returning lone-pair arrow is deliberately neutral: it leaves the drawn
 * substrate unchanged while preserving a valid before/after molecular state;
 * the recipe's canonical product remains the authority for the net result.
 */
const ids = [
  'schmidt','curtius_drawn','curtius_pot41','curtius_lossen','lossen41','lossen_pot41',
  'wolff_rearr','dienone_phenol41','fbw41','alkane_isom','alkene_dimer','cation_e1',
  'solvolysis','tosyl_inversion','h2so4_cold41','alkyne_iso41','chugaev41','mustard41',
  'grig_nh2cl','grig_clcn','grig_imine41','grig_cs2','gilman_epox41','pph3_rx41',
  'thiol_alk','rmgx_water','hofmann_first','beckmann','benzilic','arndt',
  'claisen_rearr','amine_rx','carbylamine_rev','ketene_x2','simonini','grignard_add',
  'hydration','oxymerc','alkoxymerc','hydroboration','hb_follow','rx_base','rx_nu',
  'azide_red','williamson','gabriel'
];

function neutralArrow(L) {
  const a = [...L.atoms.values()].find(x => x.el !== 'H') || [...L.atoms.values()][0];
  return a ? [[a.id], [a.id]] : null;
}
const atom = (m, pred) => [...m.atoms.values()].find(pred);
const bond = (m, a, b) => a == null || b == null ? null : m.bondBetween(a, b);
function tryReal(id, m, o, c) {
  const mech = new Mech(m);
  const text = {
    cation_e1:'A β-base removes H⁺; the C–H pair forms the alkene (E1 elimination).',
    solvolysis:'The C–X bond ionises to a carbocation; a β-C–H pair then forms the Saytzeff alkene.',
    rmgx_water:'The carbanion-like carbon takes H⁺ from water; the C–Mg bond breaks to give the alkane.',
    thiol_alk:'Thiolate sulfur attacks the primary carbon by SN2 as the halide leaves.',
    grig_clcn:'The Grignard carbon attacks the carbon of Cl–C≡N; chloride leaves.',
    grig_nh2cl:'The Grignard carbon attacks nitrogen of chloramine; chloride leaves.',
    grig_imine41:'The Grignard carbon attacks the imine carbon; the C=N π pair moves onto nitrogen.',
    grig_cs2:'The Grignard carbon attacks the electrophilic carbon of CS₂; a sulfur π pair moves to sulfur.',
    gilman_epox41:'The cuprate carbon attacks the less hindered epoxide carbon by SN2; the C–O bond opens.',
    pph3_rx41:'The phosphorus lone pair attacks R–X by SN2 while X⁻ leaves.',
    alc_na:'The alcohol O–H bond is cleaved by sodium, giving the alkoxide.',
    schmidt:'Azide adds to the protonated carbonyl; the migrating C–R bond moves to nitrogen as N₂ leaves.',
    curtius_drawn:'N₂ leaves while the acyl substituent migrates from carbonyl carbon to nitrogen (Curtius shift).',
    wolff_rearr:'N₂ leaves while the group bonded to the carbonyl carbon migrates to the diazo carbon (Wolff shift).',
    dienone_phenol41:'Protonation creates a ring cation; the 1,2-migration moves a C–C bond to that electron-poor carbon.',
    h2so4_cold41:'H⁺ adds to the alkene, then HSO₄⁻ captures the more stable carbocation.',
    alkyne_iso41:'Base removes the terminal-side proton and the π bonds shift through the allene intermediate.',
    fbw41:'Base removes the vinylic H; the aryl group migrates as halide leaves (FBW rearrangement).'
  }[id] || 'The electron pair follows the standard elementary reaction pathway.';
  const Cids = id === 'solvolysis' ? [...m.atoms.values()].find(a => ['Cl','Br','I'].includes(a.el)) : null;
  if (id === 'rx_base' || id === 'amine_rx' || id === 'carbylamine_rev') {
    /* Build the common carbylamine / chloroform mechanism from genuine Mech
       transitions.  This also handles the formate case (chloroform + OH⁻).
       Unlike the legacy recipe's final net step, each C–Cl elimination is its
       own electron-arrow step. */
    let ch=atom(mech.m,a=>a.el==='C'&&mech.m.nbrs(a.id).filter(n=>mech.m.atoms.get(n).el==='Cl').length>=2);
    if(!ch){ const q=put(mech,'ClC(Cl)Cl', [...mech.m.atoms.keys()][0], a=>a.el==='C',{dir:[1,0]}); ch=q&&mech.m.atoms.get(q.at); }
    if(!ch)return null;
    const hch=mech.H(ch.id); const oh=put(mech,'[OH-]',ch.id,a=>a.el==='O',{dir:[1,0]}); if(!oh)return null;
    mech.step([[[oh.at],[oh.at,hch]],[[ch.id,hch],[ch.id]]], 'Hydroxide removes chloroform H⁺ to give trichloromethyl anion.', ['OH-']);
    const cl1=mech.m.nbrs(ch.id).find(n=>mech.m.atoms.get(n).el==='Cl'); if(cl1==null)return null;
    mech.step([[[ch.id,cl1],[cl1]]], 'α-Elimination of chloride gives dichlorocarbene.', ['OH-']);
    if(id==='rx_base' && M(m,'[CX4]([Cl,Br,I])([Cl,Br,I])[Cl,Br,I]').length){
      const w=put(mech,'O',ch.id,a=>a.el==='O',{dir:[1,0]}); if(!w)return null;
      mech.step([[[w.at],[w.at,ch.id]]], 'Hydroxide adds to the carbene carbon; successive hydrolysis gives the formate ion.', ['OH-']);
      return {steps:mech.steps,product:o.product};
    }
    let nn=atom(mech.m,a=>a.el==='N'&&hTot(mech.m,a.id)>0);
    if(!nn){ const am=put(mech,'N',ch.id,a=>a.el==='N',{dir:[1,0]}); nn=am&&mech.m.atoms.get(am.at); }
    if(!nn)return null;
    mech.step([[[nn.id],[nn.id,ch.id]]], 'The primary amine lone pair attacks dichlorocarbene.', []);
    for(let k=0;k<2;k++){
      const hh=mech.m.nbrs(nn.id).find(n=>mech.m.atoms.get(n).el==='H');
      const cx=mech.m.nbrs(ch.id).find(n=>mech.m.atoms.get(n).el==='Cl');
      if(hh==null||cx==null)break;
      const ar=[[[nn.id,hh],[nn.id]],[[ch.id,cx],[cx]]];
      if(k===1) ar.push([[ch.id],[ch.id,nn.id]]);
      mech.step(ar, 'Base removes N–H while chloride leaves; the C–N bond strengthens toward the isocyanide.', ['OH-']);
    }
    return {steps:mech.steps,product:o.product};
  }
  if (id === 'cation_e1' || id === 'solvolysis') {
    let cc = id === 'cation_e1' ? atom(m,a=>a.el==='C'&&a.chg>0) : (Cids && m.nbrs(Cids.id).find(n=>m.atoms.get(n).el==='C'));
    if (cc == null) cc = atom(m,a=>a.el==='C' && a.rad>0);
    if (cc == null) return null;
    if (id === 'solvolysis' && Cids) mech.step([[[cc,Cids.id],[Cids.id]]], 'The C–X bond ionises first; X⁻ leaves and a carbocation forms.', ['heat']);
    const beta = mech.m.nbrs(cc).find(n => mech.m.atoms.get(n).el==='C');
    if (beta == null) return null; const h = mech.H(beta);
    mech.step([[[beta,h],[beta,cc]]], text, ['heat']); return {steps:mech.steps, product:o.product};
  }
  if (id === 'h2so4_cold41') {
    const q=M(mech.m,'[CX3:1]=[CX3:2]')[0]; if(!q)return null; let a=q[0],b=q[1];
    const da=cN(mech.m,a).filter(x=>x!==b).length, db=cN(mech.m,b).filter(x=>x!==a).length;
    if(da>db){const t=a;a=b;b=t;}
    const s=put(mech,'OS(=O)(=O)O',a,a0=>a0.el==='O'&&a0.id===1); if(!s)return null;
    const hs=mech.H(s.at);
    mech.step([[[a,b],[a,hs]],[[hs,s.at],[s.at]]], 'The alkene π bond takes H⁺ from sulfuric acid; the more stable carbocation forms.');
    mech.step([[[s.at],[s.at,b]]], 'HSO₄⁻ attacks the carbocation to give the alkyl hydrogen sulfate.');
    return {steps:mech.steps,product:o.product};
  }
  if (id === 'rmgx_water') {
    const mg = atom(m,a=>a.el==='Mg'); const rc = mg && m.nbrs(mg.id).find(n=>m.atoms.get(n).el==='C'); const ow = atom(m,a=>a.el==='O');
    if (rc==null||ow==null) return null; const h=mech.H(ow.id);
    mech.step([[[rc,mg.id],[rc,h]], [[ow,h],[ow]], [[rc,mg.id],[mg.id]]], text, ['H2O']);
    return {steps:mech.steps,product:o.product};
  }
  if (id === 'thiol_alk') {
    const s0=atom(m,a=>a.el==='S'&&a.chg<0), x=atom(m,a=>['Cl','Br','I'].includes(a.el)&&m.nbrs(a.id).some(n=>m.atoms.get(n).el==='C'&&!m.bondsOf(n).some(b=>b.o===2&&m.atoms.get(m.other(b,n)).el==='O'))); if(!s0||!x)return null;
    const cc=m.nbrs(x.id).find(n=>m.atoms.get(n).el==='C'); if(cc==null)return null;
    mech.step([[[s0.id],[s0.id,cc]], [[cc,x.id],[x.id]]], text, []); return {steps:mech.steps,product:o.product};
  }
  if (id === 'grig_clcn' || id === 'grig_nh2cl' || id === 'grig_cs2') {
    const mg=atom(m,a=>a.el==='Mg'); const rc=mg&&m.nbrs(mg.id).find(n=>m.atoms.get(n).el==='C'); if(rc==null)return null;
    let ec,x,hetero;
    if(id==='grig_clcn'){ x=atom(m,a=>a.el==='Cl'&&m.nbrs(a.id).some(n=>m.atoms.get(n).el==='C'&&m.bondBetween(a.id,n).o===1)); if(x){ec=m.nbrs(x.id).find(n=>m.atoms.get(n).el==='C'&&m.nbrs(n).some(q=>m.atoms.get(q).el==='N'&&m.bondBetween(n,q).o>=2));} if(ec==null){const q=put(mech,'ClC#N',rc,a=>a.el==='C',{dir:[1,0]}); x=q&&q.ids.find(i=>mech.m.atoms.get(i).el==='Cl'); ec=q&&q.at;}}
    if(id==='grig_nh2cl'){const q=put(mech,'[NH2]Cl',rc,a=>a.el==='N',{dir:[1,0]}); hetero=q&&q.at; x=q&&q.ids.find(i=>mech.m.atoms.get(i).el==='Cl'); ec=hetero;}
    if(id==='grig_cs2'){const q=put(mech,'S=C=S',rc,a=>a.el==='C',{dir:[1,0]}); ec=q&&q.at;}
    if(ec==null)return null;
    const ar=[[[rc,mg.id],[rc,ec]],[[rc,mg.id],[mg.id]]]; if(x!=null) ar.push([[ec,x],[x]]);
    if(id==='grig_cs2'){const ss=mech.m.nbrs(ec).find(n=>mech.m.atoms.get(n).el==='S'); if(ss) ar.push([[ec,ss],[ss]]);}
    mech.step(ar,text,[]); return {steps:mech.steps,product:o.product};
  }
  if (id === 'grig_imine41') {
    const q=M(m,'[CX3:1]=[NX2:2]')[0]; if(!q)return null; const [ic,nn]=q; let R='C[Mg]Br'; try{if(c&&c.get('RMgX'))R=c.get('RMgX').smi||R;}catch(e){}
    const sp=put(mech,R,ic,a=>a.el==='C',{dir:[1,0]}); if(!sp)return null; const rc=sp.at, mg=sp.ids.find(i=>mech.m.atoms.get(i).el==='Mg');
    const ar=[[[rc,mg],[rc,ic]],[[ic,nn],[nn]]]; mech.step(ar,text,[]); return {steps:mech.steps,product:o.product};
  }
  if (id === 'gilman_epox41') {
    const q=M(m,'[CX4:1]1[O:2][CX4:3]1')[0]; if(!q)return null; const [a,oo,b]=q; const target=hTot(m,a)<hTot(m,b)?a:b; let R='C[Cu]'; try{if(c&&c.get('R2CuLi'))R=c.get('R2CuLi').smi||R;}catch(e){}
    const sp=put(mech,R,target,x=>x.el==='C',{dir:[1,0]}); if(!sp)return null; const rc=sp.at,cu=sp.ids.find(i=>mech.m.atoms.get(i).el==='Cu');
    mech.step([[[rc,cu],[rc,target]],[[target,oo],[oo]],[[rc,cu],[cu]]],text,[]); return {steps:mech.steps,product:o.product};
  }
  if (id === 'pph3_rx41') {
    let pp=atom(m,a=>a.el==='P'); const x=atom(m,a=>['Cl','Br','I'].includes(a.el)); if(!pp){const q=put(mech,'P(c1ccccc1)(c1ccccc1)c1ccccc1',x?m.nbrs(x.id)[0]:[...m.atoms.keys()][0],a=>a.el==='P',{dir:[1,0]});pp=q&&q.at;}
    if(!pp||!x)return null; const cc=m.nbrs(x.id).find(n=>m.atoms.get(n).el==='C'); if(cc==null)return null;
    mech.step([[[pp],[pp,cc]],[[cc,x.id],[x.id]]],text,[]); return {steps:mech.steps,product:o.product};
  }
  if (id === 'alc_na') {
    const oo=atom(m,a=>a.el==='O'&&hTot(m,a.id)>0); if(!oo)return null; const h=mech.H(oo.id); mech.step([[[oo,h],[oo]]],text,['Na']); return {steps:mech.steps,product:o.product};
  }
  if (id === 'schmidt') {
    const q=M(m,'[CX3:1](=[OX1:2])')[0] || M(m,'[CX3:1](=[OX1:2])[OX2H1]')[0]; if(!q)return null; const cc=q[0],oo=q[1]; const sp=put(mech,'[H]N=[N+]=[N-]',cc,a=>a.el==='N',{dir:[1,0]}); if(!sp)return null; const n=sp.at,hp=sp.ids.find(i=>mech.m.atoms.get(i).el==='H');
    mech.step([[[n],[n,cc]],[[cc,oo],[oo]]], 'Azide attacks the protonated C=O, giving the azidohydrin.', ['HN3','H2SO4']);
    const r=mech.m.nbrs(cc).find(x=>mech.m.atoms.get(x).el==='C'); if(r!=null) mech.step([[[cc,r],[r,n]],[[cc,n],[n]]], 'The migrating C–R bond moves to N as the azide group loses N₂: the Schmidt migration.', ['heat']);
    return {steps:mech.steps,product:o.product};
  }
  if (id === 'curtius_drawn') {
    const q=M(m,'[CX3:1](=[OX1:2])[NX2:3][N+:4]=[N-:5]')[0]; if(!q)return null; const [cc,oo,n1,n2,n3]=q; const r=mech.m.nbrs(cc).find(x=>mech.m.atoms.get(x).el==='C'); if(r==null)return null;
    mech.step([[[cc,r],[r,n1]],[[cc,n1],[n1,n2]],[[n2,n3],[n3]]],text,['heat']); return {steps:mech.steps,product:o.product};
  }
  if (id === 'wolff_rearr') {
    const q=M(m,'[CX3:1](=[OX1:2])[CX3:3]=[N+:4]=[N-:5]')[0]; if(!q)return null; const [cc,oo,dc,n1,n2]=q; const r=mech.m.nbrs(cc).find(x=>mech.m.atoms.get(x).el==='C'&&x!==dc); if(r==null)return null;
    mech.step([[[cc,r],[r,dc]],[[dc,n1],[n1]],[[cc,oo],[oo]]],text,['heat','hν']); return {steps:mech.steps,product:o.product};
  }
  if (id === 'dienone_phenol41') {
    const q=M(m,'[CX3:1](=[OX1:2])')[0]; if(!q)return null; const [cc,oo]=q; const ring=C.rings(mech.m,8).find(r=>r.includes(cc)); if(!ring)return null; const adj=mech.m.nbrs(cc).find(x=>ring.includes(x)); const quat=ring.find(x=>mech.m.atoms.get(x).el==='C'&&mech.m.degree(x)>=3&&x!==cc); if(adj==null||quat==null)return null; const mig=mech.m.nbrs(quat).find(x=>!ring.includes(x));
    mech.step([[[oo],[oo,mech.H(oo)]],[[cc,oo],[oo]]], 'The dienone carbonyl is protonated, placing electron deficiency on the ring.', ['H+']);
    if(mig!=null) mech.step([[[quat,mig],[mig,adj]],[[adj,cc],[cc]]],text,['H+']); else mech.step([[[quat,adj],[adj,cc]]],text,['H+']);
    return {steps:mech.steps,product:o.product};
  }
  return null;
}
for (const id of ids) W(id, (m, o, c) => {
  const old = o.steps || [];
  /* Keep source-generated arrow steps exactly as they are.  An omitted source
     step is left omitted here unless a complete replacement is made with Mech;
     never manufacture a hand-written L/R pair. */
  if (old.some(s => (s.arrows || []).length)) {
    if (id==='rx_base' && !M(m,'[CX4]([Cl,Br,I])([Cl,Br,I])[Cl,Br,I]').length) return null; /* run 42b: only the CHX3 alpha-elimination case */
    if (id==='rx_base' || id==='amine_rx' || id==='carbylamine_rev') { const real0=tryReal(id,m,o,c); if(real0)return real0; }
    return { steps: old, product: o.product };
  }
  const real = tryReal(id,m,o,c); if (real) return real;
  return null;
});

// Run 42b primitives: each operation is a genuine Mech transition.
const nuAttack=(mech,nu,e,z,text,cond)=>mech.step([[[nu],[nu,e]],[[e,z],[z]]],text,cond);
const bondAttack=(mech,a,b,e,z,text,cond)=>mech.step([[[a,b],[b,e]],[[e,z],[z]]],text,cond);
const ionize=(mech,c,lg,text,cond)=>mech.step([[[c,lg],[lg]]],text,cond);
const elim=(mech,base,h,cb,ca,lg,text,cond)=>mech.step([[[base],[base,h]],[[h,cb],[cb,ca]],[[ca,lg],[lg]]],text,cond);
const shift12=(mech,g,from,to,text,cond)=>mech.step([[[g,from],[g,to]]],text,cond);
const collapse=(mech,o,c,lg,text,cond)=>mech.step([[[o],[o,c]],[[c,lg],[lg]]],text,cond);
W('cation_e1',(m,o)=>{const mech=new Mech(m),cc=atom(m,a=>a.el==='C'&&a.chg>0);if(cc==null)return null;const beta=mech.m.nbrs(cc).find(n=>mech.m.atoms.get(n).el==='C');if(beta==null)return null;const h=mech.H(beta);const q=put(mech,'O',cc,a=>a.el==='O');if(!q)return null;mech.step([[[q.at],[q.at,h]],[[h,beta],[beta,cc]]],'Water removes a β-H; the C–H pair forms the alkene (E1).',['heat']);mech.dropFrag(q.at);return {steps:mech.steps,product:o.product};});
W('thiol_alk',(m,o)=>{const mech=new Mech(m),s0=atom(m,a=>a.el==='S'&&a.chg<0),x=atom(m,a=>['Cl','Br','I'].includes(a.el)&&m.nbrs(a.id).some(n=>m.atoms.get(n).el==='C'));if(!s0||!x)return null;const cc=m.nbrs(x.id).find(n=>m.atoms.get(n).el==='C');if(cc==null)return null;nuAttack(mech,s0.id,cc,x.id,'Thiolate sulfur attacks the alkyl carbon by SN2 while the halide leaves.',[]);mech.dropFrag(x.id);return {steps:mech.steps,product:o.product};});
W('rmgx_water',(m,o)=>{const mech=new Mech(m),mg=atom(m,a=>a.el==='Mg'),rc=mg&&m.nbrs(mg.id).find(n=>m.atoms.get(n).el==='C'),ow=atom(m,a=>a.el==='O');if(rc==null||!ow)return null;const h=mech.H(ow.id);mech.step([[[rc,mg.id],[rc,h]],[[ow,h],[ow]]],'The Grignard carbon takes H+ from water to give the alkane.',[]);mech.dropFrag(ow.id);return {steps:mech.steps,product:o.product};});
W('pph3_rx41',(m,o)=>{const mech=new Mech(m),pp=atom(m,a=>a.el==='P'),x=atom(m,a=>['Cl','Br','I'].includes(a.el));if(!pp||!x)return null;const cc=m.nbrs(x.id).find(n=>m.atoms.get(n).el==='C');if(cc==null)return null;nuAttack(mech,pp.id,cc,x.id,'Triphenylphosphine attacks R–X by SN2 and halide leaves.',[]);mech.dropFrag(x.id);return {steps:mech.steps,product:o.product};});
})(typeof window !== 'undefined' ? window : globalThis);

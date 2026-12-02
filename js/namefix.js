/* namefix.js: reaction names are stored with plain digits (LiAlH4, KMnO4). Write formula digits as subscripts once, so every view shows LiAlH₄. */
(() => { const D = window.DB; if (!D || !D.R) return; const SUBD = '₀₁₂₃₄₅₆₇₈₉';
  const ELS = new Set('H D Li B C N O F Na Mg Al Si P S Cl K Ca Ti V Cr Mn Fe Co Ni Cu Zn Se Br Pd Ag Sn I Pt Hg Pb Os Ba Cs'.split(' '));
  const fix = s => String(s).replace(/[A-Za-z0-9]+/g, w => { if (!/\d/.test(w) || /^SN\d/.test(w)) return w; const ps = w.match(/[A-Z][a-z]?\d*/g); if (!ps || ps.join('') !== w || !ps.every(p => ELS.has(p.replace(/\d+/, '')))) return w; if (ps.length === 1 && !/^(H|O|N|Cl|Br|I|F|D)2$/.test(w)) return w; return w.replace(/\d/g, d => SUBD[d]); });
  for (const r of D.R) if (r.name) r.name = fix(r.name); })();

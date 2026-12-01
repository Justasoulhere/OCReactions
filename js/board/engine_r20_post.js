/* engine_r20_post.js: the generic post-pass of the mechanism layer. Load it after every builder file (r20_gen*, r21*).
   Any step that still has no arrows is re-drawn with real arrows when a converter can reproduce it exactly. */
(function (root) {
'use strict';
const G = root.R20G; if (!G) return;
const { E, wrap, sdiff, altPath, flow, kSub, valid, medium, tryTautomer, convert, SPEC } = G;
root.R20 = root.R20 || {}; root.R20.convertStep = convert; root.R20._t = { sdiff, altPath, flow, tryTautomer, kSub, valid, medium };
for (const r of E.REC.slice()) wrap(r.id, (m, o, c) => { const st = o.steps || []; if (!st.some(s => !(s.arrows || []).length && s.R && !/^Work-up/.test(s.text || ''))) return null;
  let changed = false, prod = o.product; const out = [];
  for (let i = 0; i < st.length; i++) { const s = st[i]; let cv = convert(s, c);
    if (!cv && !(s.arrows || []).length && s.R && s.L && !/^Work-up/.test(s.text || '')) for (const sp of SPEC) { if (sp.last && i !== st.length - 1) continue; let res = null; try { res = sp.run(s, c, o); } catch (e) { res = null; } if (res && res.steps && valid(res.steps)) { cv = res.steps; if (res.product) prod = res.product; break; } }
    if (cv) { out.push(...cv); changed = true; } else out.push(s); }
  return changed ? { steps: out, product: prod } : null; });
})(typeof window !== 'undefined' ? window : globalThis);

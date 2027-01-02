/* upset.js: UpSet plot shared by the tabs Overview, Assembly and Differential usage (site.py copies it beside theme.css).
   upset(box, {sets:[[id,name,colour]], rows:[[ids,n,part]], label, unit, mark, partName, most})
   rows = exclusive intersections (the sets named, and no other); part = a share of n drawn solid, the rest pale; mark(ids) = drawn in the second colour; most = columns drawn, the rest are summed up below.
   Tooltips: data-t, shown by the page's own #tip, or by one made here. */
function upset(box, o) {
  const esc = s => String(s).replace(/[&<>"]/g, c => '&#' + c.charCodeAt(0) + ';'), nf = x => x.toLocaleString('en-US');
  const all = o.rows.filter(r => r[1]).sort((a, b) => b[1] - a[1] || b[0].length - a[0].length), R = all.slice(0, o.most || 99), rest = all.slice(R.length), part = R.some(r => r[2] != null);
  const size = o.sets.map(([id]) => all.reduce((s, r) => s + (r[0].includes(id) ? r[1] : 0), 0)), names = ids => o.sets.filter(s => ids.includes(s[0])).map(s => s[1]);
  const draw = () => {
    const W = box.clientWidth; if (!W) return;
    const small = W < 620, NW = Math.max(...o.sets.map(s => s[1].length)) * 7.4 + 8, SB = small ? 0 : 138, L = NW + SB + 18, cw = Math.max(nf(R[0][1]).length * 6.2 + 8, Math.min(46, (W - L) / R.length)), w = Math.max(W, L + cw * R.length), H = 190, T = 20, rh = 25, top = T + H + 14, h = top + rh * o.sets.length + (small ? 0 : 22);
    const mx = R[0][1], sx = Math.max(...size, 1), X = k => L + cw * (k + .5), Y = v => T + H * (1 - v / mx), bw = Math.min(24, cw * .62); let g = '';
    const step = [1, 2, 5].flatMap(a => [...Array(7)].map((_, e) => a * 10 ** e)).sort((a, b) => a - b).find(s => mx / s <= 4.5);
    for (let v = step; v <= mx; v += step) g += `<line x1="${L}" x2="${w}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--t-line)"/>`;
    o.sets.forEach(([id, n, c], i) => { const y = top + rh * (i + .5), b = (SB - 66) * size[i] / sx;
      if (i % 2 === 0) g += `<rect x="0" y="${y - rh / 2}" width="${w}" height="${rh}" fill="var(--t-fill)"/>`;
      if (SB) g += `<rect x="${SB - b}" y="${y - 6}" width="${b}" height="12" rx="2" fill="${c || 'var(--t-soft)'}"/><text class="t" x="${SB - b - 6}" y="${y + 4.5}" text-anchor="end">${nf(size[i])}</text>`;
      g += `<text x="${SB + 10}" y="${y + 4.5}">${esc(n)}</text>`; });
    if (SB) g += `<text class="t" x="${SB}" y="${h - 4}" text-anchor="end">in total</text>`;
    R.forEach(([ids, n, p], k) => { const x = X(k), on = o.mark && o.mark(ids), col = on ? 'var(--two,var(--t-acc))' : 'var(--t-ink)', at = o.sets.map((s, i) => ids.includes(s[0]) ? i : -1).filter(i => i >= 0), y = i => top + rh * (i + .5), nm = names(ids);
      const tip = (nm.length ? nm.length === o.sets.length ? 'All of them' : (nm.length === 1 ? 'Only ' : '') + nm.join(', ') : o.none || 'None of them') + `\n${nf(n)} ${o.unit}` + (p != null ? `, ${nf(p)} of them ${o.partName}` : '');
      g += `<g data-t="${esc(tip)}" tabindex="0" role="img" aria-label="${esc(tip)}"><rect x="${x - cw / 2}" y="0" width="${cw}" height="${top + rh * o.sets.length}" fill="transparent"/>`;
      g += p != null ? `<rect x="${x - bw / 2}" y="${Y(n)}" width="${bw}" height="${Math.max(0, Y(p) - Y(n))}" rx="2" fill="${col}" opacity=".28"/><rect x="${x - bw / 2}" y="${Y(p)}" width="${bw}" height="${Y(0) - Y(p)}" rx="2" fill="${col}"/>` : `<rect x="${x - bw / 2}" y="${Y(n)}" width="${bw}" height="${Math.max(1, Y(0) - Y(n))}" rx="2" fill="${col}"/>`;
      g += `<text x="${x}" y="${Y(n) - 5}" text-anchor="middle" style="font-size:12.5px">${nf(n)}</text>`;
      o.sets.forEach((s, i) => g += `<circle cx="${x}" cy="${y(i)}" r="${at.includes(i) ? 6 : 3.5}" fill="${at.includes(i) ? col : 'var(--t-line)'}"/>`);
      if (at.length > 1) g += `<line x1="${x}" x2="${x}" y1="${y(at[0])}" y2="${y(at.at(-1))}" stroke="${col}" stroke-width="2.5"/>`; g += '</g>'; });
    g += `<line x1="${L}" x2="${w}" y1="${Y(0)}" y2="${Y(0)}" stroke="var(--t-soft)"/>`;
    box.innerHTML = `<div style="overflow-x:auto"><svg class="ups" width="${w}" height="${h}" style="display:block;width:${w}px;max-width:none;height:${h}px;overflow:visible" role="group" aria-label="${esc(o.label)}">${g}</svg></div>` + (rest.length ? `<p class="ups-rest" style="margin:6px 0 0;color:var(--t-soft);font-size:14px">Not drawn: ${rest.length} smaller combinations, ${nf(rest.reduce((s, r) => s + r[1], 0))} ${esc(o.unit)} together.</p>` : '');
  };
  box._ro?.disconnect(); let last = 0; box._ro = new ResizeObserver(() => { if (box.clientWidth !== last) { last = box.clientWidth; draw() } }); box._ro.observe(box); last = box.clientWidth; draw();
}
document.head.insertAdjacentHTML('beforeend', '<style>.ups text{font-size:14px;fill:var(--t-ink)}.ups text.t{fill:var(--t-soft)}.ups g:focus{outline:none}.ups g:is(:hover,:focus-visible)>rect:first-child{fill:var(--t-acc);opacity:.13}</style>');
addEventListener('DOMContentLoaded', () => { if (document.getElementById('tip')) return;
  document.body.insertAdjacentHTML('beforeend', '<div id="tip" role="status" style="position:fixed;display:none;z-index:9;pointer-events:none;background:var(--t-ink);color:var(--t-bg);font-size:14px;line-height:1.45;padding:8px 11px;border-radius:6px;max-width:300px;white-space:pre-line"></div>');
  const t = document.getElementById('tip'), show = e => { const a = e.target.closest?.('[data-t]'); if (!a) { t.style.display = 'none'; return } const r = a.getBoundingClientRect(), x = e.clientX ?? r.x + r.width / 2, y = e.clientY ?? r.y; t.textContent = a.dataset.t; t.style.display = 'block'; t.style.left = Math.max(8, Math.min(x + 14, innerWidth - t.offsetWidth - 8)) + 'px'; t.style.top = (y + 16 + t.offsetHeight > innerHeight ? y - t.offsetHeight - 12 : y + 16) + 'px' };
  for (const k of ['pointermove', 'pointerdown', 'focusin']) addEventListener(k, show); addEventListener('focusout', () => t.style.display = 'none'); document.addEventListener('pointerleave', () => t.style.display = 'none') });

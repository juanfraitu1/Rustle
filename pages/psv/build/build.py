#!/usr/bin/env python3
"""build.py OUT_DIR : the served files of "Primary choice versus PSVs" (standard library only): by ms from ../tables into OUT_DIR,
by AS from ../tables_as into OUT_DIR/as. One template, src.html; as_text.py holds the wording and typed numbers of the AS page."""
import sys, shutil, pathlib
from as_text import to_as
H = pathlib.Path(__file__).resolve().parent; O = pathlib.Path(sys.argv[1])
src = (H / 'src.html').read_text(encoding='utf-8')
nav = lambda ms, a: '<nav class="sub" aria-label="Score">' + ''.join(f'<a href="{h}"{c}>{t}</a>' for t, h, c in (('By ms', ms, ' aria-current="page"' * (ms == '#')), ('By AS', a, ' aria-current="page"' * (a == '#')))) + '</nav>'
data = [f'dots_{x}_{i}.csv' for x in 'ABH' for i in range(8)] + [f'reads_{x}.json' for x in 'ABH']
for s, T, D, sub in ((src, H.parent / 'tables', O, nav('#', 'as/index.html')), (to_as(src), H.parent / 'tables_as', O / 'as', nav('../index.html', '#'))):
    D.mkdir(parents=True, exist_ok=True)
    for mark, t in (('/*SUB*/', sub), ('/*DATA*/', (T / 'page.json').read_text()), ('/*HIST*/', (T / 'hist.json').read_text())):
        assert s.count(mark) == 1, mark; s = s.replace(mark, t)
    (D / 'index.html').write_text(s, encoding='utf-8')
    for f in data: shutil.copyfile(T / f, D / f)            # the page fetches these; they are tables already
    print(len(data) + 1, 'files in', D)

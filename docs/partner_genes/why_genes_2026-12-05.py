# description: annotated genes under the aligned part of each partner locus, and look-alike / pseudogene names under the family's loci
import sys, re, collections
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', '..', 'bench', 'denovo_eval')); import famtruth as F
G = F.load_genes('human'); by = collections.defaultdict(list)
for g, r in G.items(): by[r['chrom']].append((min(a for a, _ in r['exons']), max(b for _, b in r['exons']), r['name'], r['biotype']))
ov = lambda c, a, b: sorted({f"{n}[{t.replace('transcribed_', '').replace('unprocessed_', '')[:12]}]" for x, y, n, t in by[c] if x < b and a < y})
name = None
for l in open(sys.argv[1]):
    m = re.match(r'## (\S+) (\S+) (\S+)  locus', l)
    if m: name = m.group(3); print('\n' + l[:60].strip()); fam = []
    m = re.search(r'aligned part of the locus .*?pieces: (.*?); annotated', l)
    if m:
        for p in m.group(1).split(', '): c, se = p.split(':'); a, b = map(int, se.split('-')); print('   under aligned piece', p, ':', ', '.join(x for x in ov(c, a, b) if not x.startswith(name + '[')) or '-')
    m = re.match(r'\s+best: (\S+) (\S+):(\d+)-(\d+) ', l)
    if m: c, a, b = m.group(2), int(m.group(3)), int(m.group(4)); print('   on member', m.group(1), ':', ', '.join(ov(c, a, b)[:10]))

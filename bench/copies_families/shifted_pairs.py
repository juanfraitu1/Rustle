#!/usr/bin/env python3
"""Row 2213 amendment 2: junction calls that are one intron end shifted by <= 10 bp, read against the parents' assemblies.
    shifted_pairs.py windows REPORT.all.txt REF.fa > windows.fa          name = gene|chrom|window start|end a|end b
    shifted_pairs.py classify MAT.paf PAT.paf                             PAFs of windows.fa with --cs
    shifted_pairs.py --selftest"""
import sys, re, collections
FL = 150


def events(cs, strand, qs, qe):
    """PAF cs -> {(query pos, kind, text)}; on the minus strand the walk runs from the query end and positions are counted back"""
    out = set(); p = 0
    for op, x in re.findall(r'([:*+\-~])([^:*+\-~]+)', cs):
        at = lambda n=0: qs + p if strand == '+' else qe - p - n
        if op == ':': p += int(x)
        elif op == '*': out.add((at(1), 'S', x if strand == '+' else x[::-1])); p += 1
        elif op == '+': out.add((at(len(x)), 'I', str(len(x)))); p += len(x)
        elif op == '-': out.add((at(), 'D', str(len(x))))
    return out


def klass(het, a, b):
    """het events in window coordinates, the two shifted ends a < b -> (class, indel length equals the shift)"""
    ind = [e for e in het if e[1] in 'ID' and a - 12 <= e[0] <= b + 12]
    if ind: return 'indel', any(int(e[2]) == b - a for e in ind)
    if any(e[1] == 'S' and min(abs(e[0] - a), abs(e[0] - b)) <= 3 for e in het): return 'site', False
    return 'none', False


def main():
    if sys.argv[1:] == ['--selftest']:
        assert events(':10*ag:5+tt:3-c:2', '+', 0, 21) == {(10, 'S', 'ag'), (16, 'I', '2'), (21, 'D', '1')}
        assert events(':10*ag:5', '-', 0, 16) == {(5, 'S', 'ga')}
        assert klass({(150, 'D', '5')}, 150, 155) == ('indel', True) and klass({(153, 'S', 'ag')}, 150, 160) == ('site', False) and klass({(10, 'S', 'ag')}, 150, 160) == ('none', False)
        print('shifted_pairs selftest ok'); return
    if sys.argv[1] == 'windows':
        import pysam
        C = collections.defaultdict(list); F = pysam.FastaFile(sys.argv[3])
        for l in open(sys.argv[2]):
            m = re.match(r'\s+(\S+) \((\d+), (\d+)\)', l)
            if m: C[m.group(1)].append((int(m.group(2)), int(m.group(3))))
        for g, v in C.items():
            c = re.sub(r'\.rg\d+$', '', g)[3:].rsplit('_', 2)[0]; seen = set()
            for x in v:
                for y in v:
                    for same, d in ((0, 1), (1, 0)):
                        if x[same] == y[same] and 0 < y[d] - x[d] <= 10 and (x[d], y[d]) not in seen:
                            seen.add((x[d], y[d])); lo = x[d] - FL; print(f'>{g}|{c}|{lo}|{x[d]}|{y[d]}\n{F.fetch(c, lo, y[d] + FL)}')
        return
    ev = []
    for p in sys.argv[2:4]:
        best = {}
        for l in open(p):
            f = l.rstrip('\n').split('\t'); cs = next((t[5:] for t in f[12:] if t.startswith('cs:Z:')), None)
            if cs is not None and (f[0] not in best or int(f[9]) > best[f[0]][0]): best[f[0]] = (int(f[9]), events(cs, f[4], int(f[2]), int(f[3])), int(f[2]), int(f[3]))
        ev.append(best)
    n = collections.Counter()
    for q in sorted(set(ev[0]) | set(ev[1])):
        g, c, lo, a, b = q.split('|'); a, b = int(a) - int(lo), int(b) - int(lo)
        if q not in ev[0] or q not in ev[1] or any(e[q][2] > a - 20 or e[q][3] < b + 20 for e in ev): n['not aligned on both parents'] += 1; print(q, 'not_aligned'); continue
        k, eq = klass(ev[0][q][1] ^ ev[1][q][1], a, b); n[k] += 1; n['indel of the length of the shift'] += eq
        print(q, k, 'length=shift' if eq else '', sorted(e for e in ev[0][q][1] ^ ev[1][q][1] if a - 15 <= e[0] <= b + 15))
    print('PAIRS', dict(n))


if __name__ == '__main__': main()

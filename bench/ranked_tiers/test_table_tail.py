"""Self-check of tools/ranked_list.py --tail-tables: python3 bench/ranked_tiers/test_table_tail.py"""
import os, subprocess, sys, tempfile
tool = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'ranked_list.py')
def tx(c, tid, reads, exons, extra=''):
    a = f'gene_id "G"; transcript_id "{tid}";'
    return f'{c}\tr\ttranscript\t{exons[0][0]}\t{exons[-1][1]}\t.\t+\t.\t{a} reads "{reads}";{extra}\n' + ''.join(
        f'{c}\tr\texon\t{s}\t{e}\t.\t+\t.\t{a}\n' for s, e in exons)
with tempfile.TemporaryDirectory() as d:
    w = lambda n, t: open(os.path.join(d, n), 'w').write(t) and os.path.join(d, n)
    final = w('final.gtf', tx('c', 'A', 9, [(1, 10), (20, 30)]))
    one = w('one.gtf', tx('c', 'B', 1, [(1, 10), (40, 50)], ' oneread_score "0.5";'))
    hdr = 'transcript\tcontig\tstrand\texons\treads\trule\n'
    t0 = w('t0.tsv', hdr + 'A2\tc\t+\t1-10,20-30\t2\tism\n'      # tier 1 has the chain: out
                         + 'D1\tc\t+\t1-10,60-70\t3\tfrac\n' + 'M\tc\t+\t5-90\t7\tshadow\n')   # single exon: out
    t1 = w('t1.tsv', hdr + 'D1\tc\t+\t1-10,60-70\t5\tret\n'      # default table wins the chain
                         + 'B2\tc\t+\t1-10,40-50\t1\tfrac\n'     # tier 2 has the chain: out
                         + 'E1\tc\t+\t1-10,80-90\t1\tfrac\n')
    base, out = os.path.join(d, 'base.gtf'), os.path.join(d, 'out.gtf')
    subprocess.run([sys.executable, tool, final, one, base], check=True, stdout=subprocess.DEVNULL)
    subprocess.run([sys.executable, tool, final, one, out, '--tail-tables', t0 + ',' + t1], check=True, stdout=subprocess.DEVNULL)
    b, o = open(base).read(), open(out).read()
    assert o.startswith(b), 'tiers 1 and 2 must not change'
    t3 = [l for l in o[len(b):].splitlines() if '\ttranscript\t' in l]
    assert len(t3) == 2, t3
    assert 'transcript_id "D1.tail"' in t3[0] and 'reads "3"' in t3[0] and 'dropped_by "frac"' in t3[0] and 'dropped_run' not in t3[0] and 'list_rank "3"' in t3[0]
    assert 'transcript_id "E1.tail.f1"' in t3[1] and 'dropped_run "floor1"' in t3[1] and 'list_tier "3"' in t3[1]
    assert subprocess.run([sys.executable, tool, final, one, out, '--tail', base, '--tail-tables', t0], stderr=subprocess.DEVNULL).returncode == 2
print('ok')

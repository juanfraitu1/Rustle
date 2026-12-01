"""self-check for cat_length.py: UTR arithmetic on both strands and the four tail classes."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cat_length as cl


def tx(gene, ex, strand='+', cds=None, chrom='c1'):
    t = dict(gene=gene, chr=chrom, str=strand, ex=ex, cds=cds)
    cl.finish(t)
    return t


def test_utr_strands():
    p = tx('G', [(0, 100), (200, 300)], '+', (50, 250))
    assert (p['u5'], p['u3'], p['L'], p['introns']) == (50, 50, 200, ((100, 200),))
    m = tx('G', [(0, 100), (200, 300)], '-', (80, 250))
    assert (m['u5'], m['u3']) == (50, 80)


def test_classes():
    ref = tx('G', [(1000, 1100), (1200, 1300)])
    neighbour = tx('N', [(5000, 5100)])
    idx = cl.ExonIndex({'r': ref, 'n': neighbour})
    assert cl.classify(tx('G', [(1000, 1100), (1200, 1900)]), [ref], idx)[0] == 'past the ends'
    assert cl.classify(tx('G', [(1000, 1300)]), [ref], idx)[0] == 'inside'  # retained intron
    assert cl.classify(tx('G', [(1000, 1100), (1200, 5050)]), [ref], idx)[0] == 'overlaps other gene'
    assert cl.classify(tx('G', [(9000, 9500)]), [ref], idx)[0] == 'other locus'


if __name__ == '__main__':
    test_utr_strands(); test_classes(); print('ok')


def test_intron_bases():
    import cat_length_reads as cr
    short = tx('G', [(0, 100), (200, 300), (400, 500)])
    long_ = tx('G', [(0, 300), (450, 600)])  # keeps intron 1 entirely, nothing of intron 2
    assert cr.intron_bases(long_, short) == [(100, 200)]


if __name__ == '__main__':
    test_intron_bases(); print('ok reads')


def test_other_introns():
    import cat_length_reads as cr
    short = tx('G', [(0, 100), (200, 300), (400, 500)])
    assert cr.other_introns(tx('G', [(0, 300), (400, 500)]), short) == [(300, 400)]


if __name__ == '__main__':
    test_other_introns(); print('ok control')

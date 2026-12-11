"""tools/diff_usage.py on planted counts: three libraries a side, 600 genes of three transcripts, 60 genes with the usage
of two transcripts swapped in condition B. Not a result about real data: it shows the chain runs and finds planted
switches while staying quiet elsewhere."""
import os, sys
import numpy as np
import pytest
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import diff_usage

LIBS = ["a1", "a2", "a3", "b1", "b2", "b3"]


def planted(path, rng):
    switched = {}                      # transcript -> sign of its planted usage change, B - A
    with open(path, "w") as f:
        f.write("transcript_id\tgene_id\t" + "\t".join(LIBS) + "\n")
        for g in range(600):
            base = rng.dirichlet([4, 2, 1])
            rows = []
            for i, lib in enumerate(LIBS):
                p = base[[1, 0, 2]] if g < 60 and i >= 3 else base
                rows.append(rng.multinomial(rng.integers(200, 1000), rng.dirichlet(p * 50)))   # library-to-library spread
            for t in range(3):
                f.write(f"g{g}.t{t}\tg{g}\t" + "\t".join(f"{r[t]:.2f}" for r in rows) + "\n")
            if g < 60 and abs(base[0] - base[1]) >= 0.2:
                switched[f"g{g}.t0"] = base[1] > base[0]; switched[f"g{g}.t1"] = base[0] > base[1]
    return switched


def test_planted_switches(tmp_path):
    truth = planted(tmp_path / "x.counts.tsv", np.random.default_rng(7))
    design = tmp_path / "design.tsv"
    design.write_text("sample condition\n" + "".join(f"{s} {'ctrl' if s[0] == 'a' else 'treated'}\n" for s in LIBS))
    diff_usage.main([str(tmp_path / "x"), str(design), str(tmp_path / "out")])
    diff_usage.main([str(tmp_path / "x"), str(design), str(tmp_path / "quiet"), "--no-warn"])
    res = "transcripts.treated_vs_ctrl.tsv"                # the warning (default) changes no table and is silent when calls exist
    assert (tmp_path / "out" / res).read_bytes() == (tmp_path / "quiet" / res).read_bytes()
    assert not (tmp_path / "out" / (res + ".warning")).exists()
    lines = (tmp_path / "out" / res).read_text().splitlines()
    h = lines[0].split("\t"); rows = [l.split("\t") for l in lines[1:]]
    called = {r[0] for r in rows if float(r[h.index("empirical_FDR")]) <= 0.05 and abs(float(r[h.index("usage_diff")])) >= 0.1}
    assert len(called & set(truth)) >= 0.8 * len(truth), (len(called & set(truth)), len(truth))
    assert len(called - {f"g{g}.t{t}" for g in range(60) for t in range(3)}) <= 0.05 * len(called), called
    assert all((float(r[h.index("usage_diff")]) > 0) == truth[r[0]] for r in rows if r[0] in called and r[0] in truth)


def test_refuses_no_replicates(tmp_path):
    (tmp_path / "x.counts.tsv").write_text("transcript_id\tgene_id\ta\tb\nt1\tg\t5\t5\nt2\tg\t5\t5\n")
    (tmp_path / "d.tsv").write_text("sample condition\na x\nb y\n")
    with pytest.raises(SystemExit, match="no replicate variance"):
        diff_usage.main([str(tmp_path / "x"), str(tmp_path / "d.tsv"), str(tmp_path / "out")])

import sys, pathlib, runpy, pytest
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
pytest.importorskip('swmm.toolkit')
from olimpus import swmm, rain
EX = pathlib.Path(__file__).resolve().parents[1] / 'examples'

def test_regrade_cut_only_and_less_flooding(tmp_path):
    runpy.run_path(str(EX / 'make_demo.py'))
    I = rain.chicago(lambda t: rain.sp32_depth(t, P=100, q20=55, n=0.69, mr=130, gamma=1.54), 120)
    inp = swmm.Inp(EX / 'demo.inp'); swmm.set_storm(inp, 'STORM', I); b = tmp_path / 'b.inp'; inp.save(str(b))
    inv0 = {n: float(inp.get(i)[1]) for n, i in inp.rows('[JUNCTIONS]').items()}
    fb = swmm.continuity(swmm.run(str(b)))['flooding']
    inp = swmm.Inp(b); swmm.modify(inp, deepen=0.3, regrade={'D2': (0.004, 0.5)}); a = tmp_path / 'a.inp'; inp.save(str(a))
    inv1 = {n: float(inp.get(i)[1]) for n, i in inp.rows('[JUNCTIONS]').items()}
    assert all(inv1[n] <= inv0[n] + 1e-9 for n in inv0)      # дно только срезается
    fa = swmm.continuity(swmm.run(str(a)))['flooding']
    assert fb > 0 and fa < fb

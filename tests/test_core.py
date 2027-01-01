import sys, pathlib, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from olimpus import rain, slope, bench

def test_acads_ex1a():
    """ACADS EX1(a): опубликованный эталон FS = 1,00 (Bishop); допуск 2 %."""
    xg = np.array([0, 20, 30, 50, 70, 90.]); zg = np.array([25, 25, 25, 35, 35, 35.])
    f, _ = slope.search(xg, zg, 3, 19.6, gamma=20)
    assert abs(f - 1.0) < 0.02

def test_cohesionless_vs_infinite_slope():
    """Несвязный откос 2:1, φ 30°: FS ≈ tanφ / tanβ = 1,155."""
    xg = np.array([0, 10, 30, 50.]); zg = np.array([0, 0, 10, 10.])
    f, _ = slope.search(xg, zg, 0.0, 30, gamma=20)
    assert abs(f - np.tan(np.radians(30)) / 0.5) < 0.03

def test_ru_lowers_fs():
    xg, zg = slope.bench(19.3, 56.5)
    assert slope.search(xg, zg, 22.7, 40, ru=0.2)[0] < slope.search(xg, zg, 22.7, 40)[0]

def test_sp32_depth():
    """q20 55, n 0,69, mr 130, γ 1,54, P 100, 2 ч -> 32,1 мм."""
    d = rain.sp32_depth(120, P=100, q20=55, n=0.69, mr=130, gamma=1.54)
    assert abs(d - 32.1) < 0.1

def test_chicago_conserves_depth():
    f = lambda t: rain.sp32_depth(t, P=10, q20=55, n=0.69, mr=130, gamma=1.54)
    I = rain.chicago(f, 120); assert abs(I.sum() / 60 - f(120)) < 1e-6 and I.argmax() == 48

def test_gumbel_monotone():
    q = rain.gumbel(np.random.default_rng(0).gumbel(20, 5, 80)); assert np.all(np.diff(q) > 0)

def test_bench_on_profile():
    s = np.arange(0, 90, 0.5); z = np.where(s < 20, 0.0, np.where(s < 35, -(s - 20) * 2.0, -30.0))
    b = bench.bench_on_profile(s, z); assert b and abs(b['H'] - 30) < 1.5 and 20 <= b['dist'] <= 21

"""Полный прогон на условных данных: ливень по СП 32.13330.2018 -> SWMM -> перелив -> мероприятия ->
устойчивость уступа под точкой перелива. Запуск: python examples/run_demo.py"""
import pathlib, sys, shutil
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from olimpus import rain, swmm, slope
here = pathlib.Path(__file__).parent
if not (here / 'demo.inp').exists():
    import runpy; runpy.run_path(str(here / 'make_demo.py'))

# 1. Ливень: q20 = 55 л/(с·га), «Средняя Сибирь» (n 0,69, mr 130, γ 1,54), P = 100 лет, 2 ч
par = dict(P=100, q20=55, n=0.69, mr=130, gamma=1.54)
I = rain.chicago(lambda t: rain.sp32_depth(t, **par), duration_min=120, r=0.4)
print(f'Ливень: слой за 2 ч {rain.sp32_depth(120, **par):.1f} мм, пик {I.max():.0f} мм/ч')

# 2. До мероприятий
inp = swmm.Inp(here / 'demo.inp'); swmm.set_storm(inp, 'STORM', I); inp.save(str(here / 'before.inp'))
rb = swmm.run(str(here / 'before.inp')); fb = swmm.flooding(rb)
print('До:   ', {k: round(v) for k, v in swmm.continuity(rb).items()}, '| узлы с переливом:', {k: round(v) for k, v in fb.items() if v > 0.5})

# 3. После: углубление 0,3 м и планировка D2 только срезкой (уклон >= 4 ‰)
inp = swmm.Inp(here / 'before.inp'); swmm.modify(inp, deepen=0.3, regrade={'D2': (0.004, 0.5)}); inp.save(str(here / 'after.inp'))
ra = swmm.run(str(here / 'after.inp')); fa = swmm.flooding(ra)
print('После:', {k: round(v) for k, v in swmm.continuity(ra).items()}, '| узлы с переливом:', {k: round(v) for k, v in fa.items() if v > 0.5})

# 4. Уступ под точкой перелива (условный: H 28 м, 64°), прочность из обратного расчёта
xg, zg = slope.bench(28.0, 64.0)
c = slope.c_required(xg, zg, phi=40, target=1.2)
f_dry = slope.search(xg, zg, c, 40)[0]; f_wet = slope.search(xg, zg, c, 40, ru=0.2)[0]
print(f'Уступ 28 м / 64°: c для FS 1,2 при φ 40° = {c:.1f} кПа; FS сухо {f_dry:.2f}, при ru 0,2 {f_wet:.2f}; '
      f'ru при FS 1 = {slope.ru_at_fs(xg, zg, c, 40):.2f}')

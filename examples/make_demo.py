"""Синтетическая сеть из двух нагорных канав на берме уступа — условные данные для проверки пакета.
D1 — мелкая канава с ровным уклоном; D2 — канава с контруклоном (перемычкой) перед выпуском."""
import numpy as np, pathlib
here = pathlib.Path(__file__).parent
OPT = """[TITLE]
Демо: две канавы на берме (условные данные)

[OPTIONS]
FLOW_UNITS CMS
INFILTRATION HORTON
FLOW_ROUTING DYNWAVE
LINK_OFFSETS ELEVATION
START_DATE 01/01/2026
START_TIME 00:00:00
REPORT_START_DATE 01/01/2026
REPORT_START_TIME 00:00:00
END_DATE 01/01/2026
END_TIME 03:00:00
WET_STEP 00:00:15
DRY_STEP 00:01:00
REPORT_STEP 00:01:00
ROUTING_STEP 1.0
VARIABLE_STEP 0
ALLOW_PONDING NO
INERTIAL_DAMPING PARTIAL
NORMAL_FLOW_LIMITED BOTH
MIN_SURFAREA 1.0
MAX_TRIALS 20
HEAD_TOLERANCE 0.0005
THREADS 1

[RAINGAGES]
RG1 INTENSITY 0:01 1.0 TIMESERIES STORM

[TIMESERIES]
STORM 0:00:00 0.0
STORM 0:01:00 0.0
"""
def ditch(name, z0, slopes, L=10.0, depth=0.25, x0=0.0, y0=0.0, area_ha=0.12):
    z = [z0]
    for s in slopes: z.append(z[-1] - s * L)
    nodes = [f'{name}_{i:03d}' for i in range(len(z) - 1)] + [f'{name}_OUT']
    sub, sa, inf, jn, cd, xs, ls, co = [], [], [], [], [], [], [], []
    for i, n in enumerate(nodes):
        co.append(f'{n} {x0 + i*L:.2f} {y0:.2f}')
        if n.endswith('OUT'): continue
        sub.append(f'S_{n} RG1 {n} {area_ha:.4f} 60.0 40.0 50.0 0'); sa.append(f'S_{n} 0.015 0.05 2 5 0 OUTLET')
        inf.append(f'S_{n} 20.0 20.0 4 7 0'); jn.append(f'{n} {z[i]:.3f} {depth:.3f} 0 0 0')
        c = f'C_{name}_{i:03d}'
        cd.append(f'{c} {n} {nodes[i+1]} {L:.2f} 0.04 {z[i]:.3f} {z[i+1]:.3f} 0 0')
        xs.append(f'{c} TRAPEZOIDAL {depth:.3f} 0.500 1.500 1.500 1'); ls.append(f'{c} 0 0 0 NO 3.6')
    return dict(sub=sub, sa=sa, inf=inf, jn=jn, out=[f'{nodes[-1]} {z[-1]:.3f} FREE NO'], cd=cd, xs=xs, ls=ls, co=co)
d1 = ditch('D1', 700.0, [0.004] * 15, depth=0.20)
d2 = ditch('D2', 690.0, [0.03] * 10 + [-0.06, -0.06, -0.04], depth=0.30, y0=40.0)
S = lambda k: '\n'.join(d1[k] + d2[k])
txt = OPT + f"""
[SUBCATCHMENTS]
{S('sub')}

[SUBAREAS]
{S('sa')}

[INFILTRATION]
{S('inf')}

[JUNCTIONS]
{S('jn')}

[OUTFALLS]
{S('out')}

[CONDUITS]
{S('cd')}

[XSECTIONS]
{S('xs')}

[LOSSES]
{S('ls')}

[COORDINATES]
{S('co')}

[REPORT]
INPUT NO
CONTROLS NO
SUBCATCHMENTS ALL
NODES ALL
LINKS NONE
"""
(here / 'demo.inp').write_text(txt, encoding='utf-8'); print('demo.inp')

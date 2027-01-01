"""Работа с моделями EPA SWMM 5: ливень, прогон, перелив по узлам, углубление и планировка дна."""
import re
import numpy as np

class Inp:
    """Текст .inp с доступом к строкам разделов. Требует LINK_OFFSETS ELEVATION."""
    def __init__(self, path):
        self.L = open(path, encoding='utf-8').read().splitlines(); self.reindex()
    def reindex(self):
        self.idx = {}; sec = None
        for i, l in enumerate(self.L):
            if l.startswith('['): sec = l.strip(); continue
            if l.strip() and not l.startswith(';'): self.idx.setdefault(sec, []).append(i)
    def rows(self, sec): return {self.L[i].split()[0]: i for i in self.idx.get(sec, [])}
    def get(self, i): return self.L[i].split()
    def set(self, i, parts): self.L[i] = ' '.join(parts)
    def save(self, path): open(path, 'w', encoding='utf-8').write('\n'.join(self.L) + '\n')

def set_storm(inp, series_name, intensities_mm_h, dt_min=1):
    """Заменить временной ряд ливня (мм/ч по шагам dt_min) в [TIMESERIES]."""
    i0 = inp.L.index('[TIMESERIES]'); i1 = next(i for i in range(i0 + 1, len(inp.L)) if inp.L[i].startswith('['))
    keep = [l for l in inp.L[i0 + 1:i1] if not l.split() or l.split()[0] != series_name]
    new = [f'{series_name} {int(k*dt_min//60)}:{int(k*dt_min%60):02d}:00 {v:.6f}' for k, v in enumerate(intensities_mm_h)]
    new.append(f'{series_name} {int(len(intensities_mm_h)*dt_min//60)}:{int(len(intensities_mm_h)*dt_min%60):02d}:00 0.0')
    inp.L = inp.L[:i0 + 1] + keep + new + inp.L[i1:]; inp.reindex()
    return inp

def run(inp_path):
    from swmm.toolkit import solver
    rpt, out = inp_path[:-4] + '.rpt', inp_path[:-4] + '.out'; solver.swmm_run(inp_path, rpt, out); return rpt

def continuity(rpt):
    """Баланс сети, м³ (FLOW_UNITS CMS): приток, выпуск, перелив, фильтрация."""
    t = open(rpt).read(); s = t[t.index('Flow Routing Continuity'):]; s = s[:s.index('*****', 200)]
    def g(k):
        m = re.search(re.escape(k) + r'\s*\.*\s+([\d.]+)\s+([\d.]+)', s); return float(m.group(2)) * 1000 if m else 0.0
    return dict(inflow=g('Wet Weather Inflow'), outflow=g('External Outflow'), flooding=g('Flooding Loss'), seepage=g('Exfiltration Loss'))

def flooding(rpt):
    """Перелив по узлам, м³ (Node Flooding Summary)."""
    t = open(rpt).read()
    if 'Node Flooding Summary' not in t: return {}
    s = t[t.index('Node Flooding Summary'):]; s = s[:s.index('*****', 300)]; out = {}
    for l in s.splitlines():
        p = l.split()
        if len(p) >= 7 and l.startswith('  '):
            try: out[p[0]] = float(p[5]) * 1000
            except ValueError: pass
    return out

def chain(inp, prefix):
    """Звенья и узлы канавы по порядку: звенья C_<prefix>_*, узлы по связям."""
    C = inp.rows('[CONDUITS]'); cs = sorted(c for c in C if c.startswith('C_' + prefix + '_'))
    nodes = [inp.get(C[c])[1] for c in cs] + [inp.get(C[cs[-1]])[2]]
    lengths = np.array([float(inp.get(C[c])[3]) for c in cs]); return cs, nodes, lengths

def modify(inp, deepen=0.0, regrade=None):
    """Углубить все канавы на deepen, м; regrade = {prefix: (min_slope, min_depth)} — планировка
    только срезкой: дно не поднимается, контруклоны срезаются, уклон не меньше min_slope.
    Отметка бровки сохраняется, глубина растёт на величину срезки."""
    J, O, C, X = inp.rows('[JUNCTIONS]'), inp.rows('[OUTFALLS]'), inp.rows('[CONDUITS]'), inp.rows('[XSECTIONS]')
    inv = {n: float(inp.get(i)[1]) for n, i in {**J, **O}.items()}; dep = {n: float(inp.get(i)[2]) for n, i in J.items()}
    new_inv = dict(inv); new_dep = {n: d + deepen for n, d in dep.items()}
    new_x = {c: float(inp.get(i)[2]) + deepen for c, i in X.items()}
    for k, (smin, dmin) in (regrade or {}).items():
        cs, nodes, Ls = chain(inp, k); z = [inv[nodes[0]]]
        for n, l in zip(nodes[1:], Ls): z.append(min(inv[n], z[-1] - smin * l))
        for n, zz in zip(nodes, z):
            top = inv[n] + dep.get(n, 0); new_inv[n] = zz
            if n in J: new_dep[n] = max(top - zz, dmin)
        for c in cs: new_x[c] = max(new_dep.get(inp.get(C[c])[1], dmin), dmin)
    for n, i in J.items(): p = inp.get(i); p[1], p[2] = f'{new_inv[n]:.3f}', f'{new_dep[n]:.3f}'; inp.set(i, p)
    for n, i in O.items(): p = inp.get(i); p[1] = f'{new_inv[n]:.3f}'; inp.set(i, p)
    for c, i in C.items(): p = inp.get(i); p[5], p[6] = f'{new_inv[p[1]]:.3f}', f'{new_inv[p[2]]:.3f}'; inp.set(i, p)
    for c, i in X.items(): p = inp.get(i); p[2] = f'{new_x[c]:.3f}'; inp.set(i, p)
    return inp

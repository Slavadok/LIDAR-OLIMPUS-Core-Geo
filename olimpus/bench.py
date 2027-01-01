"""Поиск уступа ниже канавы по цифровой модели рельефа вдоль поперечника."""
import numpy as np

def bench_on_profile(s, z, face_deg=35.0, keep_deg=28.0, min_h=3.0, max_dist=70.0):
    """s — расстояние от дна канавы, м; z — отметки. Находит самый высокий откос круче face_deg,
    начинающийся не дальше max_dist. Возвращает dict(dist, H, angle, z_crest, z_toe) или None."""
    s = np.asarray(s, float); z = np.asarray(z, float); ds = s[1] - s[0]
    sl = np.degrees(np.arctan(-(np.roll(z, -2) - np.roll(z, 2)) / (4 * ds))); sl[:2] = sl[-2:] = 0
    best = None; i = 0
    while i < len(s) - 4 and s[i] <= max_dist:
        if sl[i] > face_deg:
            j = i
            while j + 1 < len(s) and sl[j + 1] > keep_deg: j += 1
            H = z[i] - z[j]
            if H >= min_h and (best is None or H > best['H']):
                best = dict(dist=s[i], H=H, angle=np.degrees(np.arctan(H / max(s[j] - s[i], ds))), z_crest=z[i], z_toe=z[j])
            i = j + 1
        i += 1
    return best

def bench_below_node(z_at, x, y, prev_xy, next_xy, length=90.0, ds=0.5):
    """z_at(x, y) -> отметка ЦМР. Поперечник к оси канавы (по соседним узлам) в сторону понижения."""
    ax, ay = next_xy[0] - prev_xy[0], next_xy[1] - prev_xy[1]; L = np.hypot(ax, ay); ax, ay = ax / L, ay / L
    s = np.arange(0, length, ds); res = []
    for sgn in (1, -1):
        ux, uy = -ay * sgn, ax * sgn
        z = np.array([z_at(x + ux * k, y + uy * k) for k in s], float)
        if np.isnan(z).mean() > 0.5: continue
        m = np.isnan(z); z[m] = np.interp(np.flatnonzero(m), np.flatnonzero(~m), z[~m])
        res.append((np.nanmin(z[: int(60 / ds)]), bench_on_profile(s, z)))
    res = [r for r in res if r[1]]
    return min(res, key=lambda r: r[0])[1] if res else None

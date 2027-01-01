"""Устойчивость откоса: упрощённый метод Бишопа, круглоцилиндрические поверхности, поиск минимума FS.
Единицы: м, кПа, кН/м³. Поровое давление через ru: u = ru·γ·h."""
import numpy as np

def bench(H, angle_deg, berm=8.8, toe=15.0, back=30.0):
    """Профиль уступа (x, z): площадка у подошвы, откос H под углом, берма и тыл."""
    L = H / np.tan(np.radians(angle_deg))
    return np.array([0, toe, toe + L, toe + L + berm + back]), np.array([0, 0, H, H], float)

def slices(xg, zg, xc, zc, R, n=60):
    """Полосы для окружности (xc, zc, R): наибольший связный участок дуги ниже поверхности."""
    xs = np.linspace(xg[0], xg[-1], 4000); zgs = np.interp(xs, xg, zg); inside = np.abs(xs - xc) < R
    zarc = np.where(inside, zc - np.sqrt(np.clip(R * R - (xs - xc)**2, 0, None)), np.inf)
    below = inside & (zarc < zgs - 1e-6)
    if below.sum() < 10: return None
    idx = np.flatnonzero(below); seg = max(np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1), key=len)
    e = np.linspace(xs[seg[0]], xs[seg[-1]], n + 1); xm = .5 * (e[1:] + e[:-1]); b = np.diff(e)
    zb = zc - np.sqrt(np.clip(R * R - (xm - xc)**2, 1e-9, None)); zt = np.interp(xm, xg, zg)
    a = np.arctan2(xm - xc, np.sqrt(np.clip(R * R - (xm - xc)**2, 1e-9, None)))
    return dict(xm=xm, b=b, zb=zb, zt=zt, a=a, h=np.clip(zt - zb, 0, None))

def fs_bishop(S, c, phi, gamma, ru=0.0):
    W = gamma * S['b'] * S['h']; u = ru * gamma * S['h']; t = np.tan(np.radians(phi)); a = S['a']
    den = np.sum(W * np.sin(a))
    if den <= 0: return np.inf
    F = 1.5
    for _ in range(100):
        m = np.cos(a) * (1 + np.tan(a) * t / F)
        if np.any(m <= 0.2): return np.inf
        Fn = np.sum((c * S['b'] + (W - u * S['b']) * t) / m) / den
        if abs(Fn - F) < 1e-5: return Fn
        F = Fn
    return F

def search(xg, zg, c, phi, gamma=26.0, ru=0.0, n1=22, n2=22, nd=12):
    """Минимальный FS и окружность (xc, zc, R): перебор точек входа, выхода и стрелы дуги."""
    best = (np.inf, None)
    for x1 in np.linspace(xg[0], xg[-1], n1):
        for x2 in np.linspace(xg[0], xg[-1], n2):
            if x2 <= x1 + 1: continue
            z1, z2 = np.interp(x1, xg, zg), np.interp(x2, xg, zg); L = np.hypot(x2 - x1, z2 - z1)
            mx, mz = (x1 + x2) / 2, (z1 + z2) / 2; nx, nz = -(z2 - z1) / L, (x2 - x1) / L
            for k in np.linspace(.05, 2, nd):
                xc, zc = mx + nx * k * L, mz + nz * k * L; R = np.hypot(x1 - xc, z1 - zc)
                S = slices(xg, zg, xc, zc, R)
                if S is None: continue
                f = fs_bishop(S, c, phi, gamma, ru)
                if f < best[0]: best = (f, (xc, zc, R))
    return best

def ru_at_fs(xg, zg, c, phi, gamma=26.0, target=1.0, ru_max=0.8, iters=10):
    """Коэффициент порового давления ru, при котором FS падает до target (бисекция)."""
    if search(xg, zg, c, phi, gamma, 0.0, 14, 14, 8)[0] <= target: return 0.0
    lo, hi = 0.0, ru_max
    for _ in range(iters):
        m = (lo + hi) / 2
        if search(xg, zg, c, phi, gamma, m, 14, 14, 8)[0] > target: lo = m
        else: hi = m
    return hi

def c_required(xg, zg, phi, target, gamma=26.0, c_max=5000.0, iters=14):
    """Обратный расчёт: сцепление c, кПа, при котором FS = target при заданном φ."""
    lo, hi = 0.0, c_max
    if search(xg, zg, lo, phi, gamma, 0, 16, 16, 9)[0] >= target: return 0.0
    for _ in range(iters):
        m = (lo + hi) / 2
        if search(xg, zg, m, phi, gamma, 0, 16, 16, 9)[0] < target: lo = m
        else: hi = m
    return hi

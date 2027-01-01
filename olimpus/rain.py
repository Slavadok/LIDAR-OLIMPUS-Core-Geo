"""Расчётный ливень: СП 32.13330.2018 (прил. Ж), Гумбель по годовым максимумам, гиетограф Chicago."""
import numpy as np

def sp32_intensity(t_min, P, q20, n, mr, gamma):
    """Интенсивность дождя q, л/(с·га), продолжительностью t_min минут и периодом P лет.
    q = A / t^n,  A = q20 * 20^n * (1 + lg P / lg mr)^gamma  (СП 32.13330.2018, прил. Ж)."""
    A = q20 * 20**n * (1 + np.log10(P) / np.log10(mr))**gamma
    return A / np.asarray(t_min, float)**n

def sp32_depth(t_min, P, q20, n, mr, gamma):
    """Слой осадков, мм, за t_min минут (1 л/(с·га) = 0,36 мм/ч)."""
    return sp32_intensity(t_min, P, q20, n, mr, gamma) * 0.36 * np.asarray(t_min, float) / 60

def chicago(depth_fn, duration_min=120, r=0.4, dt_min=1):
    """Гиетограф Chicago по функции depth_fn(t_min) -> мм. Возвращает интенсивность, мм/ч, по шагам dt_min.
    Сумма слоя приводится точно к depth_fn(duration_min)."""
    n = int(duration_min / dt_min); tp = r * duration_min; I = np.zeros(n)
    for k in range(n):
        tb = (k + 0.5) * dt_min - tp
        d = abs(tb) / (r if tb < 0 else 1 - r); h = 1e-3
        I[k] = (depth_fn(d + h) - depth_fn(max(d - h, 1e-6))) / (2 * h) * 60
    I *= depth_fn(duration_min) / (I.sum() * dt_min / 60)
    return I

def annual_maxima(series, hours=(1, 2, 3, 6, 12, 24), max_missing=24):
    """Годовые максимумы скользящих сумм часового ряда pandas.Series (индекс — время, мм/ч)."""
    import pandas as pd
    miss = series.isna().groupby(series.index.year).sum(); good = miss[miss < max_missing].index
    out = {}
    for k in hours:
        r = series.rolling(k, min_periods=k).sum(); out[k] = r.groupby(r.index.year).max().loc[good]
    return pd.DataFrame(out)

def gumbel(x, T=(2, 5, 10, 20, 50, 100)):
    """Квантили распределения Гумбеля (метод моментов) для периодов T лет."""
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    al = x.std(ddof=1) * np.sqrt(6) / np.pi; u = x.mean() - 0.5772 * al
    T = np.asarray(T, float); return u - al * np.log(-np.log(1 - 1 / T))

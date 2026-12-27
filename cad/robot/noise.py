"""Value noise on 3D points, the grain and blotches of everything painted here."""
import numpy as np


def hashn(i, j, k): h = (i * 374761393 + j * 668265263 + k * 2147483647 + 1274126177) & 0xffffffff; h = ((h ^ (h >> 13)) * 1274126177) & 0xffffffff; return ((h ^ (h >> 16)) & 0xffff) / 65535.


def noise(p, f):
    q = p * f + 1000; i = np.floor(q).astype(np.int64); t = q - i; t = t * t * (3 - 2 * t); o = 0
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1): o = o + np.abs(1 - a - t[..., 0]) * np.abs(1 - b - t[..., 1]) * np.abs(1 - c - t[..., 2]) * hashn(i[..., 0] + a, i[..., 1] + b, i[..., 2] + c)
    return o


def fbm(p, f, n=4): return sum(noise(p, f * 2 ** k) / 2 ** k for k in range(n)) / sum(1 / 2 ** k for k in range(n))
def step(a, b, x): t = np.clip((x - a) / (b - a), 0, 1); return t * t * (3 - 2 * t)
def mix(a, b, t): t = np.asarray(t)[..., None]; return a * (1 - t) + np.asarray(b, float) * t

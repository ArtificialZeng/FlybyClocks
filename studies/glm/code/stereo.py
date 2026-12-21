import numpy as np
import math

equator, polar = 6378.137, 6356.752314245


def surface(lon, lat, h):
    x, y = np.radians(np.asarray([lon, lat]))
    c = math.cos(y)
    s = math.sin(y)
    b = (polar / equator) ** 2
    N = equator / (c * c + b * s * s) ** 0.5
    return np.array(
        [(N + h) * c * math.cos(x), (N + h) * c * math.sin(x), (N * b + h) * s]
    )


def ellipsoidHeight(v):
    x, y, z = v
    p = math.hypot(x, y)
    q = (polar / equator) ** 2
    phi = math.atan2(z, p * q)
    for _ in range(6):
        c = math.cos(phi)
        s = math.sin(phi)
        N = equator / (c * c + q * s * s) ** 0.5
        phi = math.atan2(z + (1 - q) * N * s, p)
    return math.degrees(math.atan2(y, x)), math.degrees(phi), p / math.cos(phi) - N


def center(v, t0, t1):
    a = v[(v[:, 0] >= t0) & (v[:, 0] < t1)]
    if not len(a):
        return None
    return np.average(a[:, 1:3], axis=0, weights=a[:, 3])


def cloud(a, bias=0):
    return 6 + 8 * math.cos(math.radians(a)) ** 2 + bias


def stereo(lo1, lo2, p1, p2, bias=0):
    q = surface(lo1, 0.0, 35786.0234375)
    r = surface(lo2, 0.0, 35786.0234375)
    v = surface(*p1, cloud(p1[1], bias)) - q
    w = surface(*p2, cloud(p2[1], bias)) - r
    e = np.stack([v, -w], axis=1)
    x, y = np.linalg.lstsq(e, r - q, rcond=None)[0]
    p = q + x * v
    u = r + y * w
    lon, lat, h = ellipsoidHeight((p + u) / 2)
    return float(lon), float(lat), float(h), float(np.linalg.norm(p - u))


def profile(v, w, step, off=0):
    st = min(v[:, 0].min(), w[:, 0].min()) - 45 + off
    end = max(v[:, 0].max(), w[:, 0].max()) + 50
    if end - st > 180000:
        raise ValueError("span")
    ed = np.arange(st, end + step, step)
    u = []
    for h in [v, w]:
        hist = np.maximum(0, np.histogram(h[:, 0], ed, weights=h[:, 3])[0])
        u.append(hist / hist.sum())
    return ed, *u


def peak(a, b, lo1, lo2, period=80, stride=5):
    v = a
    w = b
    e, x, y = profile(v, w, stride)
    smooth = np.convolve((x + y) / 2, np.ones(int(period // stride)), mode="valid")
    start = e[smooth.argmax()] if len(x) >= period // stride else e[0]
    p1 = center(v, start, start + period)
    p2 = center(w, start, start + period)
    if p1 is None or p2 is None:
        return None
    lon, lat, h, delta = stereo(lo1, lo2, p1, p2)
    hb = [stereo(lo1, lo2, p1, p2, s)[2] for s in (-5, 5)]
    return dict(
        lon=lon,
        lat=lat,
        height=h,
        sep=delta,
        start=start,
        hminus=hb[0],
        hplus=hb[1],
        lon1=p1[0],
        lat1=p1[1],
        lon2=p2[0],
        lat2=p2[1],
    )


def stats(a, b, l1, l2):
    v = a
    w = b
    e, x, y = profile(v, w, 10)
    h = peak(a, b, l1, l2)
    if not h:
        return {}
    for s in [40, 160, 320]:
        p = peak(a, b, l1, l2, s)
        h["h" + str(s)] = p["height"] if p else None
    return dict(
        **h,
        cosine=float(x @ y / np.linalg.norm(x) / np.linalg.norm(y)),
        dot=float(np.sqrt(x * y).sum()),
        t1=float(np.average(v[:, 0], weights=v[:, 3])),
        t2=float(np.average(w[:, 0], weights=w[:, 3])),
    )

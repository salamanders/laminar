"""Reduce solved .npz fields to area-weighted cross-section statistics."""
import csv
import sys
from pathlib import Path
import numpy as np
from flow import RHO, NU, integrate


def profile(data, x_mm, fraction=1):
    x, r = data['pos'].T
    at = x == x[np.argmin(abs(x * 1000 - x_mm))]
    r = r[at]
    fields = data['U'][at].T
    end = r[-1] * fraction
    xp = np.r_[r[r < end], end]
    return xp, *[np.interp(xp, r, line) for line in fields]


def sample(data, x_mm, fraction=1):
    r, u, v, p = profile(data, x_mm, fraction)
    area = np.pi * r[-1]**2
    avg = integrate(r, u) / area
    def rms(y):
        y0 = 0.5 * (y[:-1] + y[1:])
        dy = np.diff(y) / np.sqrt(12)
        r0 = 0.5 * (r[:-1] + r[1:])
        dr = np.diff(r) / np.sqrt(12)
        return np.sqrt(np.pi * np.sum(np.diff(r) * ((r0 - dr) * (y0 - dy)**2 + (r0 + dr) * (y0 + dy)**2)) / area)
    return avg, rms(u - avg) / avg * 100, rms(v), RHO * integrate(r, p) / area


def summary(file):
    d = np.load(file)
    u, cv, v, p = sample(d, 75.6)
    pin = sample(d, float(d['pos'][:, 0].min() * 1000))[-1]
    q = u * np.pi * 0.004**2 * 60000
    x, r = d['pos'].T
    speed = d['U'][:, 0]
    err = []
    for station in np.unique(x):
        mask = x == station
        rr, uu = r[mask], speed[mask]
        split = np.flatnonzero(np.diff(rr) > 0.003) + 1
        flux = sum(integrate(rr[j], uu[j]) for j in np.split(np.arange(len(rr)), split))
        err.append(abs(flux * 60000 / d['lpm'] - 1))

    x_mm = x * 1000
    neg = (x_mm < -65.0) & (speed < -0.002)
    rev_pct = 100 * neg.sum() / max(1, (x_mm < -65.0).sum())
    u_min = speed[x_mm < -65.0].min() * 1000
    at_p = x == x[np.argmin(abs(x_mm - (-66.7)))]
    rr_p, uu_p = r[at_p], speed[at_p]
    qs = [integrate(rr_p[(rr_p >= a) & (rr_p <= b)], uu_p[(rr_p >= a) & (rr_p <= b)])
          for a, b in [(0.0035, 0.0102), (0.0112, 0.0193), (0.0202, 0.0301)]]
    qt = sum(qs)
    at_in = x == x[np.argmin(abs(x_mm - (-64.0)))]
    return dict(
        case=Path(file).stem,
        elements=len(d['tri']),
        inlet_profile=str(d['inlet_profile']) if 'inlet_profile' in d else 'turb',
        flow_L_min=round(float(q), 4),
        outlet_error_pct=round(float(abs(q / d['lpm'] - 1) * 100), 9),
        max_station_error_pct=round(float(max(err) * 100), 4),
        pressure_Pa=round(float(pin - p), 2),
        mean_exit_m_s=round(float(u), 5),
        Re_exit=round(float(u * 0.008 / NU)),
        rev_pct=round(float(rev_pct), 2),
        u_min_mm_s=round(float(u_min), 1),
        foam_in_max_mm_s=round(float(speed[at_in].max() * 1000), 1),
        foam_in_CV90_pct=round(float(sample(d, -64.0, 0.9)[1]), 2),
        bundle_core_CV_pct=round(float(sample(d, -1.2, 0.9)[1]), 3),
        exit_core_CV_pct=round(float(sample(d, 75.6, 0.9)[1]), 3),
        Q1_pct=round(float(100 * qs[0] / qt), 2),
        Q2_pct=round(float(100 * qs[1] / qt), 2),
        Q3_pct=round(float(100 * qs[2] / qt), 2),
        ideal_range_cm=round(float(100 * u * u / 9.81), 2),
    )


if __name__ == '__main__':
    rows = [summary(file) for file in sys.argv[1:]]
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)

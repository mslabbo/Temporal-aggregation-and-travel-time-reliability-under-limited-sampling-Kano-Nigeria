"""Numerical functions extracted unchanged from the original reproduction script."""
import csv
import numpy as np

def write_csv(path, rows):
    rows = list(rows)
    if not rows:
        raise ValueError(f'Cannot write empty dataset to {path}')
    columns = list(dict.fromkeys(key for row in rows for key in row))
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)

def metrics(time, ff):
    mean = np.mean(time, axis=-1)
    sd = np.std(time, axis=-1, ddof=1)
    p95 = np.quantile(time, .95, axis=-1, method='linear')
    return dict(mean=mean, sd=sd, p95=p95, cv=100 * sd / mean, tti=mean / ff,
                pti=p95 / ff, bti=100 * (p95 - mean) / mean)

def ts(rows):
    return np.array([row['minutes'] for row in rows])

def between_ss(groups, center):
    return sum(len(group) * (group.mean() - center) ** 2 for group in groups)

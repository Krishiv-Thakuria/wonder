"""Read the public measurement tables. Requires only the Python standard library."""
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, median


def read(tag, name):
    path = Path(__file__).with_name('measurements') / (tag + '-' + name + '.csv')
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle))


def compare(rows, expected):
    days = sorted(expected)
    assert list(rows[0])[2:] == days or set(days) < set(list(rows[0])[2:])
    assert float(rows[0]['east']) == float(rows[0]['north']) == 0
    for day in days:
        assert math.isclose(expected[day], float(rows[0][day]), abs_tol=1e-6)
    means = []
    for row in rows:
        v = [float(row[i]) for i in days if row[i]]
        if 5 * len(v) >= 4 * len(days):
            means.append(mean(v))
    center = median(means[1:])
    scale = 1.4826 * median(abs(m - center) for m in means[1:])
    return (sum(x > 0 for x in expected.values()), len(days),
            sum(m >= means[0] for m in means[1:]), len(means) - 1,
            round((means[0] - center) / scale, 3))


def verify(tag):
    frames = read(tag, 'frames')
    by_day = defaultdict(list)
    assert len({r['mjd'] for r in frames}) == len(frames)
    for row in frames:
        by_day[row['day']].append(float(row['fixed']))
    fixed = compare(read(tag, 'fixed'), {day: mean(v) for day, v in by_day.items()})
    pairs = read(tag, 'pairs')
    motion = read(tag, 'motion')
    def evaluate(threshold):
        return compare(motion, {r['day']: float(r['forward']) - float(r['reverse'])
                                for r in pairs if float(r['arcsec']) >= threshold})
    speed = read(tag, 'speed')
    best = float(max(speed, key=lambda r: float(r['all']))['scale'])
    for k, col in [(-1, 'reverse'), (0, 'static'), (1, 'forward')]:
        value = next(float(r['all']) for r in speed if float(r['scale']) == k)
        sample = [float(r[col]) for r in pairs if r['static']]
        assert math.isclose(mean(sample), value, abs_tol=2e-4)
    result = fixed, evaluate(0), evaluate(.5), best
    print(tag, 'nightly, motion, motion >=0.5 arcsec, best speed', result)
    return result


if __name__ == '__main__':
    print('Tuples give positive nights, nights, controls as high, controls, robust score.')
    for obj in ['2025_MA352', '2025_MG352']:
        verify(obj)

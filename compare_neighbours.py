"""Read-only cross-station weather comparison. Requires pandas and matplotlib."""
import argparse
import math
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CHANNELS = ['temp_c', 'pressure_hpa', 'wind_kmh', 'rh_pct', 'rain_mm']


def coordinate(value, hemisphere, latitude):
    x = float(value)
    deg = int(x // 100)
    minutes = x % 100
    limit = 90 if latitude else 180
    if not 0 <= minutes < 60 or not 0 <= deg + minutes/60 <= limit:
        raise ValueError('Invalid coordinate')
    if hemisphere not in ('NS' if latitude else 'EW'):
        raise ValueError('Invalid hemisphere')
    return (deg + minutes/60) * (-1 if hemisphere in 'SW' else 1)


def gps_position(path):
    positions = []
    if not path.exists():
        return None
    with path.open(encoding='utf-8', errors='replace') as f:
        for line in f:
            try:
                sentence = line.strip().split(',', 1)[1]
                body, checksum = sentence[1:].split('*')
                if not sentence.startswith('$') or len(checksum) != 2:
                    continue
                actual = 0
                for c in body:
                    actual ^= ord(c)
                if actual != int(checksum, 16):
                    continue
                p = body.split(',')
                if p[0] == 'GPRMC' and p[2] == 'A':
                    positions.append((coordinate(p[3], p[4], True),
                                      coordinate(p[5], p[6], False)))
            except (ValueError, IndexError, OverflowError):
                continue
    if positions:
        return tuple(pd.DataFrame(positions).median())
    return None


def distance(a, b):
    lat1, lon1, lat2, lon2 = map(math.radians, (*a, *b))
    h = math.sin((lat2-lat1)/2)**2 + math.cos(lat1)*math.cos(lat2)*math.sin((lon2-lon1)/2)**2
    return 6371 * 2 * math.asin(math.sqrt(min(1, max(0, h))))


def load_weather(path):
    raw = pd.read_csv(path)
    df = raw.drop_duplicates().copy()
    print(f'{path.stem}: removed {len(raw)-len(df)} exact duplicate rows')
    t = pd.to_datetime(df['timestamp_utc'], format='%Y-%m-%d %H:%M', errors='coerce', utc=True)
    # Compare original adjacent timestamps; accumulate each inferred correction.
    delta = t.diff()
    shifts = (-delta.where(delta < pd.Timedelta(0), pd.Timedelta(0))).dt.round('h')
    for idx in shifts[delta < pd.Timedelta(0)].index:
        print(f'  Backward jump at original row {idx}: {delta.loc[idx]}; added {shifts.loc[idx]} to subsequent rows')
    df['time'] = t + shifts.cumsum()
    df = df.dropna(subset=['time'])
    for c in CHANNELS:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    # Unresolved collisions cannot be uniquely aligned. Omit all such rows.
    collision = df['time'].duplicated(keep=False)
    print(f'  Invalid timestamps: {t.isna().sum()}; unresolved collision rows omitted: {collision.sum()}')
    return df.loc[~collision].set_index('time')[CHANNELS].sort_index()


def steps(series):
    s = series.sort_index().asfreq('D')
    results = []
    for i in range(4, len(s)-3):
        before, after = s.iloc[i-4:i], s.iloc[i:i+4]
        if before.notna().all() and after.notna().all():
            a, b = before.mean(), after.mean()
            results.append((s.index[i], a, b, b-a))
    return sorted(results, key=lambda x: abs(x[3]), reverse=True)[:3]


def humidity_runs(s, reference, interval):
    good = s.ge(99)
    groups = (good.ne(good.shift()) | s.index.to_series().diff().ne(interval)).cumsum()
    for _, run in s[good].groupby(groups[good]):
        start, end = run.index[0], run.index[-1]
        if end-start > pd.Timedelta(hours=12):
            peer = reference.reindex(run.index)
            print(f'  {start} -> {end}; {len(run)} readings; neighbour median RH mean={peer.mean():.2f}%; matched={peer.count()}/{len(run)}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data_folder', type=Path)
    args = parser.parse_args()
    folder = args.data_folder
    meta = pd.read_csv(folder/'stations.csv', dtype={'station_id': str}).set_index('station_id')
    if not meta.index.is_unique:
        raise ValueError('Duplicate station IDs in stations.csv')
    data, positions, intervals = {}, {}, {}
    for sid, row in meta.iterrows():
        path = folder/f'{sid}.csv'
        if not path.exists():
            print(f'{sid}: missing CSV, skipped')
            continue
        try:
            data[sid] = load_weather(path)
            intervals[sid] = pd.Timedelta(minutes=float(row.logger_interval_min))
            if intervals[sid] <= pd.Timedelta(0) or pd.isna(intervals[sid]):
                raise ValueError('Invalid logger interval')
        except (ValueError, KeyError, OSError) as e:
            print(f'{sid}: skipped: {e}')
            data.pop(sid, None)
            continue
        pos = gps_position(folder/f'{sid}.nmea')
        source = 'GPS median'
        if pos is None:
            source = 'metadata'
            try:
                pos = (float(row.lat), float(row.lon))
            except (ValueError, TypeError):
                pos = None
        if pos is not None and abs(pos[0]) <= 90 and abs(pos[1]) <= 180:
            positions[sid] = pos
            print(f'  Position source: {source}')
        else:
            print('  No usable position')
    daily = {c: {} for c in CHANNELS if c != 'rain_mm'}
    rain = {}
    for sid, df in data.items():
        # Only complete scheduled days qualify as known daily rain totals.
        r = df.rain_mm.resample('D')
        expected = pd.Timedelta(days=1)/intervals[sid]
        rain[sid] = r.sum(min_count=1).where(r.count().eq(expected))
        print(f'\n--- {sid} ---')
        if sid not in positions:
            print('No usable location; neighbour comparisons skipped')
            continue
        nearest = sorted((distance(positions[sid], p), other) for other,p in positions.items() if other != sid)[:3]
        if len(nearest) < 2:
            print('Fewer than two neighbours; comparisons skipped')
            continue
        peers = [other for _,other in nearest]
        print('Neighbours: '+', '.join(f'{other} ({d:.2f} km)' for d,other in nearest))
        for c in daily:
            aligned = pd.concat([data[p][c].rename(p) for p in peers], axis=1).reindex(df.index)
            reference = aligned.median(axis=1).where(aligned.count(axis=1)>=2)
            if c == 'wind_kmh':
                # Ratio of daily means over identical matched timestamps.
                valid = df[c].notna() & reference.notna()
                numerator = df[c].where(valid).resample('D').mean()
                denominator = reference.where(valid).resample('D').mean()
                series = numerator / denominator.where(denominator > 0)
            else:
                series = (df[c]-reference).resample('D').mean()
            daily[c][sid] = series
            print(f'{c}: daily SD={series.std():.4f}; valid days={series.count()}')
            for date,a,b,change in steps(series):
                print(f'  {date.date()}: before={a:.4f}, after={b:.4f}, step={change:+.4f}')
            if c == 'rh_pct':
                print('RH >=99% runs exceeding 12 hours:')
                humidity_runs(df[c], reference, intervals[sid])
    if rain:
        totals = pd.DataFrame(rain).sort_index()
        print('\nDaily rain totals (mm; NaN = incomplete day):')
        print(totals.to_string(float_format=lambda x:f'{x:.2f}'))
        for sid in totals:
            wet = totals.drop(columns=sid).gt(1).sum(axis=1)
            dates = totals.index[totals[sid].eq(0) & wet.ge(3)]
            print(f'{sid}: zero rain with >=3 wet peers: '+(', '.join(str(d.date()) for d in dates) or 'none'))
    out = Path('plots'); out.mkdir(exist_ok=True)
    for c, values in daily.items():
        fig, ax = plt.subplots(figsize=(15,5))
        for sid, s in values.items():
            ax.plot(s.index, s, marker='.', linewidth=1, label=sid)
        ax.axhline(1 if c=='wind_kmh' else 0, color='gray', linestyle='--')
        ax.set(title=f'Daily neighbour comparison: {c}', xlabel='Working UTC date', ylabel='Ratio' if c=='wind_kmh' else f'Difference ({c})')
        if values: ax.legend(ncol=4)
        fig.autofmt_xdate(); fig.tight_layout()
        fig.savefig(out/f'neighbour_{c}.png', dpi=150); plt.close(fig)
    print(f'Plots: {out.resolve()}')


if __name__ == '__main__':
    main()

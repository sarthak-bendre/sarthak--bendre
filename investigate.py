"""Read-only weather and GPS investigation. Run: python investigate.py data"""
import argparse
from pathlib import Path
from collections import defaultdict
from math import isfinite
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

TIME = 'timestamp_utc'
CHANNELS = ['temp_c', 'rh_pct', 'pressure_hpa', 'wind_kmh', 'wind_dir_deg', 'rain_mm', 'ghi_wm2']
# Investigation cutoffs supplied by the assignment user, not final QC limits.
TEMP_LOW, TEMP_HIGH, RH_HIGH, RAIN_HIGH = -39, 84, 100, 2


def show(df):
    print(df.to_string(index=True))


def context(df, i, n):
    show(df.iloc[max(0, i-n):i+n+1])


def longest_run(df, col):
    # Exact numeric equality; missing values break runs.
    x = df[col]
    groups = (x.isna() | x.shift().isna() | x.ne(x.shift())).cumsum()
    sizes = x.notna().groupby(groups).sum()
    if sizes.empty or sizes.max() == 0:
        print(f'{col}: no valid values')
        return None
    ids = groups[groups.eq(sizes.idxmax())].index
    a, b = int(ids[0]), int(ids[-1])
    print(f'{col}: value={x.iloc[a]}, length={len(ids)}, start={df[TIME].iloc[a]}, end={df[TIME].iloc[b]}, rows={a}..{b}')
    return a, b


def duplicates(df):
    valid = df[TIME].notna()
    dup = df.loc[valid & df[TIME].duplicated(keep=False)]
    print(f'Duplicate timestamp rows: {len(dup)}; excess rows: {len(dup)-dup[TIME].nunique()}')
    for stamp, g in dup.groupby(TIME, sort=False):
        same = len(g[CHANNELS].drop_duplicates()) == 1
        print(f'{stamp}: {"identical" if same else "different"} measurements')
        show(g)
    # Find maximal matching contiguous timestamp sequences in file order.
    # Report whether the entire measurement block is also identical.
    positions = defaultdict(list)
    times = df[TIME].tolist()
    for i, t in enumerate(times):
        if pd.notna(t):
            positions[t].append(i)
    print('Repeated timestamp blocks (at least two rows):')
    found = False
    for i, t in enumerate(times):
        if pd.isna(t):
            continue
        for j in positions[t]:
            if j <= i:
                continue
            if i and j and pd.notna(times[i-1]) and times[i-1] == times[j-1]:
                continue  # already covered by a maximal sequence
            k = 0
            while j+k < len(times) and pd.notna(times[i+k]) and times[i+k] == times[j+k]:
                k += 1
            if k < 2:
                continue
            found = True
            a = df.iloc[i:i+k][CHANNELS].reset_index(drop=True)
            b = df.iloc[j:j+k][CHANNELS].reset_index(drop=True)
            print(f'  rows {i}..{i+k-1} and {j}..{j+k-1}; start={t}; end={times[i+k-1]}; length={k}; measurements={"identical" if a.equals(b) else "different"}')
    if not found:
        print('  None')


def coordinate(value, hemisphere, latitude):
    v = float(value)
    if not isfinite(v) or v < 0:
        raise ValueError('invalid coordinate')
    degrees = int(v // 100)
    minutes = v - 100*degrees
    limit = 90 if latitude else 180
    if not 0 <= minutes < 60 or degrees + minutes/60 > limit or hemisphere not in ('NS' if latitude else 'EW'):
        raise ValueError('invalid coordinate')
    return (degrees + minutes/60) * (-1 if hemisphere in 'SW' else 1)


def gps_position(path, meta):
    # Use valid RMC fixes only, avoiding double weighting epochs with GGA.
    coords = []
    bad = invalid = 0
    with path.open(encoding='ascii', errors='replace') as f:
        for line in f:
            try:
                _, sentence = line.strip().split(',', 1)
                body, checksum = sentence[1:].rsplit('*', 1)
                actual = 0
                for c in body:
                    actual ^= ord(c)
                if not sentence.startswith('$') or len(checksum) != 2 or actual != int(checksum, 16):
                    raise ValueError('checksum')
                p = body.split(',')
                if p[0] != 'GPRMC':
                    continue
                if p[2] != 'A':
                    invalid += 1
                    continue
                coords.append((coordinate(p[3], p[4], True), coordinate(p[5], p[6], False)))
            except (ValueError, IndexError):
                bad += 1
    print(f'GPS position: valid RMC coordinates={len(coords)}, rejected lines={bad}, non-A RMC={invalid}')
    if not coords or meta is None:
        print('GPS comparison unavailable (missing valid coordinates or metadata)')
        return
    lat, lon = pd.DataFrame(coords).median()
    ref_lat, ref_lon = float(meta['lat']), float(meta['lon'])
    print(f'Metadata lat={ref_lat:.8f}, lon={ref_lon:.8f}')
    print(f'Median GPS lat={lat:.8f}, lon={lon:.8f}')
    print(f'GPS minus metadata: lat={lat-ref_lat:+.8f}, lon={lon-ref_lon:+.8f} degrees')


def investigate(df):
    print(f'Rows={len(df)}, invalid timestamps={df[TIME].isna().sum()}, unique valid timestamps={df[TIME].nunique()}')
    delta = df[TIME].diff()
    print('Non-increasing timestamps:')
    for i in df.index[delta.le(pd.Timedelta(0))]:
        print(f'Row {i}: signed change={delta.iloc[i]}, backwards magnitude={-delta.iloc[i]}')
        context(df, i, 10)
    duplicates(df)
    valid = df.dropna(subset=[TIME, 'ghi_wm2'])
    peaks = []
    for day, g in valid.groupby(valid[TIME].dt.floor('D')):
        tied = g[g.ghi_wm2.eq(g.ghi_wm2.max())]
        t = tied[TIME].min()
        peaks.append((day, t.hour+t.minute/60+t.second/3600, t.strftime('%H:%M:%S'), g.ghi_wm2.max(), len(tied)))
    peak = pd.DataFrame(peaks, columns=['date','hour','peak_time','peak_ghi','tied_rows']).set_index('date')
    print('Daily peak GHI (recorded timestamps labelled UTC, not corrected):')
    print(peak.to_string())
    print('Temperature persistence:')
    run = longest_run(df, 'temp_c')
    if run:
        print('Start context:'); context(df, run[0], 10)
        print('End context:'); context(df, run[1], 10)
    print('Temperature extremes:'); show(df[df.temp_c.le(TEMP_LOW) | df.temp_c.ge(TEMP_HIGH)])
    print('Humidity above 100:'); show(df[df.rh_pct.gt(RH_HIGH)])
    longest_run(df, 'rh_pct')
    print('Rain above 2 with context:')
    for i in df.index[df.rain_mm.gt(RAIN_HIGH)]:
        print(f'Rain event row {i}:'); context(df, i, 6)
    return peak.hour


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data_folder', type=Path)
    args = parser.parse_args()
    folder = args.data_folder
    meta = pd.read_csv(folder/'stations.csv', dtype={'station_id': str}).set_index('station_id')
    if not meta.index.is_unique:
        raise ValueError('Duplicate station IDs in metadata')
    files = {p.stem: p for p in folder.glob('*.csv') if p.stem != 'stations'}
    ids = sorted(set(meta.index) | set(files) | {p.stem for p in folder.glob('*.nmea')})
    fig, ax = plt.subplots(figsize=(18, 6))
    plotted = False
    for station in ids:
        print(f'\n--- {station} ---')
        if station in files:
            df = pd.read_csv(files[station])
            missing = set([TIME]+CHANNELS)-set(df.columns)
            if missing:
                print(f'Missing required columns: {sorted(missing)}')
            else:
                df[TIME] = pd.to_datetime(df[TIME], format='%Y-%m-%d %H:%M', errors='coerce', utc=True)
                for c in CHANNELS:
                    original = df[c]
                    df[c] = pd.to_numeric(original, errors='coerce')
                    print(f'{c}: nonnumeric conversions={int((original.notna() & df[c].isna()).sum())}')
                peak = investigate(df)
                if not peak.empty:
                    peak = peak.reindex(pd.date_range(peak.index.min(), peak.index.max(), freq='D'))
                    ax.plot(peak.index, peak, marker='.', linewidth=1, label=station)
                    plotted = True
        else:
            print('Weather CSV missing')
        path = folder/f'{station}.nmea'
        if path.exists():
            gps_position(path, meta.loc[station] if station in meta.index else None)
        else:
            print('NMEA file missing')
    ax.set(ylabel='Daily peak GHI hour (recorded UTC label)', xlabel='Recorded date', ylim=(0,24), yticks=range(0,25,2))
    ax.grid(alpha=.25)
    if plotted:
        ax.legend()
    fig.autofmt_xdate(); fig.tight_layout()
    out = Path('plots'); out.mkdir(exist_ok=True)
    fig.savefig(out/'daily_peak_hour.png', dpi=150)
    plt.close(fig)
    print(f'Plot: {(out/"daily_peak_hour.png").resolve()}')


if __name__ == '__main__':
    main()

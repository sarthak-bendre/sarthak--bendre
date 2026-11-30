"""Read-only GPS diagnostics. Run: python gps_check.py DATA_FOLDER"""
import argparse
from pathlib import Path
from collections import Counter
from datetime import datetime, timedelta, timezone
import math
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Diagnostic thresholds supplied in the assignment request.
OFFSET_JUMP = 60
DISTANCE_LIMIT = 100
FIX_GAP = pd.Timedelta(hours=2)
EARTH_RADIUS = 6371000  # conventional mean Earth radius, metres


def coordinate(value, hemisphere, latitude):
    x = float(value)
    degrees = int(x // 100)
    minutes = x - degrees * 100
    limit = 90 if latitude else 180
    if not 0 <= minutes < 60 or not 0 <= degrees + minutes / 60 <= limit:
        raise ValueError('Invalid coordinate')
    if hemisphere not in ('NS' if latitude else 'EW'):
        raise ValueError('Invalid hemisphere')
    return (degrees + minutes / 60) * (-1 if hemisphere in 'SW' else 1)


def distance(lat, lon, ref_lat, ref_lon):
    a, b = math.radians(lat), math.radians(ref_lat)
    dlat, dlon = b-a, math.radians(ref_lon-lon)
    h = math.sin(dlat/2)**2 + math.cos(a)*math.cos(b)*math.sin(dlon/2)**2
    return 2 * EARTH_RADIUS * math.asin(math.sqrt(min(1, max(0, h))))


def gps_time(day, value):
    t = datetime.strptime(value, '%H%M%S.%f' if '.' in value else '%H%M%S').time()
    return datetime.combine(day, t, tzinfo=timezone.utc)


def optional_float(value):
    return float(value) if value else math.nan


def position(row, fields, i):
    if all(fields[i:i+4]):
        row['lat'] = coordinate(fields[i], fields[i+1], True)
        row['lon'] = coordinate(fields[i+2], fields[i+3], False)


def parse_file(path):
    counts = Counter()
    errors = Counter()
    records = []
    last_rmc = None
    with path.open(encoding='utf-8-sig', errors='replace') as stream:
        for line_no, line in enumerate(stream, 1):
            errors['lines'] += 1
            try:
                logger, sentence = line.strip().split(',', 1)
                kind = sentence.split(',', 1)[0].lstrip('$').split('*')[0]
                counts[kind] += 1
                # Count sentence types even when their checksums fail.
                if not sentence.startswith('$') or '*' not in sentence:
                    errors['checksum_failures'] += 1
                    continue
                body, checksum = sentence[1:].rsplit('*', 1)
                expected = 0
                for char in body:
                    expected ^= ord(char)
                if len(checksum) != 2 or checksum.upper() != f'{expected:02X}':
                    errors['checksum_failures'] += 1
                    continue
                f = body.split(',')
                if kind not in ('GPRMC', 'GPGGA'):
                    continue
                logger = datetime.strptime(logger, '%Y-%m-%d %H:%M:%S').replace(tzinfo=timezone.utc)
                row = dict(line=line_no, kind=kind, logger=logger, gps=pd.NaT,
                           status=None, quality=math.nan, satellites=math.nan,
                           hdop=math.nan, altitude=math.nan, lat=math.nan,
                           lon=math.nan, offset=math.nan, valid=False)
                if kind == 'GPRMC':
                    row['status'] = f[2]
                    if f[2] not in ('A', 'V'):
                        raise ValueError('Unknown RMC status')
                    day = datetime.strptime(f[9], '%d%m%y').date()
                    row['gps'] = gps_time(day, f[1])
                    last_rmc = row['gps']
                    row['offset'] = (logger - row['gps']).total_seconds()
                    row['valid'] = f[2] == 'A'
                    position(row, f, 3)
                else:
                    row['quality'] = int(f[6])
                    row['satellites'] = optional_float(f[7])
                    row['hdop'] = optional_float(f[8])
                    row['altitude'] = optional_float(f[9])
                    if f[9] and f[10] != 'M':
                        raise ValueError('Altitude not in metres')
                    row['valid'] = row['quality'] > 0
                    position(row, f, 2)
                    if last_rmc is not None:
                        t = gps_time(last_rmc.date(), f[1])
                        # Resolve midnight using the nearest day to preceding RMC.
                        row['gps'] = min((t-timedelta(days=1), t, t+timedelta(days=1)),
                                         key=lambda x: abs(x-last_rmc))
                    else:
                        errors['gga_without_date'] += 1
                records.append(row)
            except (ValueError, IndexError, OverflowError):
                errors['parse_failures'] += 1
    columns = ['line','kind','logger','gps','status','quality','satellites','hdop',
               'altitude','lat','lon','offset','valid']
    df = pd.DataFrame(records, columns=columns)
    for c in ('logger', 'gps'):
        df[c] = pd.to_datetime(df[c], utc=True)
    return df, counts, errors


def offset_label(seconds):
    minutes = round(abs(seconds)/60)
    return f"{'-' if seconds < 0 else '+'}{minutes//60}:{minutes%60:02d}"


def check_station(path, meta, plots):
    station = path.stem
    df, counts, errors = parse_file(path)
    print(f'\n--- {station} ---')
    print('Sentence counts:', dict(counts))
    print('Line diagnostics:', dict(errors))
    rmc = df[df.kind.eq('GPRMC')].copy()
    gga = df[df.kind.eq('GPGGA')].copy()
    # Compute offsets for all parsed RMC; segment only active fixes.
    fixes = rmc[rmc.valid & rmc.offset.notna()].copy()
    fixes['segment'] = fixes.offset.diff().abs().gt(OFFSET_JUMP).cumsum()
    drifts = []
    medians = []
    for _, seg in fixes.groupby('segment', sort=False):
        start, end = seg.gps.iloc[0], seg.gps.iloc[-1]
        median = seg.offset.median()
        days = (end-start).total_seconds()/86400
        drift = (seg.offset.iloc[-1]-seg.offset.iloc[0])/days if days > 0 else math.nan
        medians.append(median)
        drifts.append(drift)
        print(f'Offset segment GPS {start} -> {end}; fixes={len(seg)}; median={median:.3f} s ({offset_label(median)}); endpoint drift={drift:.3f} s/day')
    if fixes.empty:
        print('No valid RMC fixes for segmentation')
    df['distance_m'] = math.nan
    mask = df.valid & df.lat.notna() & df.lon.notna()
    for idx, row in df.loc[mask].iterrows():
        df.at[idx, 'distance_m'] = distance(row.lat, row.lon, float(meta.lat), float(meta.lon))
    df['altitude_diff_m'] = (pd.to_numeric(df.altitude, errors='coerce') - float(meta.elevation_m)).where(df.valid & df.kind.eq('GPGGA'))
    positioned = df[df.distance_m.notna()]
    max_dist, max_time = math.nan, pd.NaT
    if not positioned.empty:
        row = df.loc[positioned.distance_m.idxmax()]
        max_dist, max_time = row.distance_m, row.gps
        print(f'Max distance: {max_dist:.2f} m; GPS={max_time}; logger={row.logger}; line={row.line}')
    # Runs in file order; invalid/unknown positions and long gaps break a period.
    far = df.distance_m.gt(DISTANCE_LIMIT)
    breaks = (~far) | (~far.shift(fill_value=False)) | df.gps.diff().gt(FIX_GAP) | df.gps.diff().lt(pd.Timedelta(0)) | df.gps.isna() | df.gps.shift().isna()
    periods = 0
    for _, seg in df[far].groupby(breaks.cumsum()[far], sort=False):
        periods += 1
        print(f'Distance > {DISTANCE_LIMIT} m: GPS {seg.gps.iloc[0]} -> {seg.gps.iloc[-1]}; logger {seg.logger.iloc[0]} -> {seg.logger.iloc[-1]}; observations={len(seg)}; max={seg.distance_m.max():.2f} m')
    alt = df.altitude_diff_m.dropna()
    print(f'Altitude difference (GPS minus metadata), metres: min={alt.min():.2f}, median={alt.median():.2f}, max={alt.max():.2f}')
    # Use unique GPS epochs from both valid sentence types, in chronological order.
    epochs = df.loc[df.valid & df.gps.notna(), 'gps'].drop_duplicates().sort_values().reset_index(drop=True)
    gaps = epochs.diff()
    for i in gaps[gaps.gt(FIX_GAP)].index:
        print(f'GPS fix gap: {epochs.iloc[i-1]} -> {epochs.iloc[i]} | {gaps.iloc[i]}')
    v = int(rmc.status.eq('V').sum())
    q0 = int(gga.quality.eq(0).sum())
    print(f'RMC status V={v}; GGA quality 0={q0}; GPS fix gaps >2h={int(gaps.gt(FIX_GAP).sum())}')
    fig, axes = plt.subplots(2, 1, figsize=(18, 7), sharex=True)
    axes[0].plot(rmc.gps, rmc.offset, '.', markersize=2, label='All parsed RMC')
    invalid = rmc[~rmc.valid]
    axes[0].plot(invalid.gps, invalid.offset, 'x', markersize=3, label='Status V')
    axes[0].set_ylabel('Logger - GPS (s)')
    axes[0].legend()
    axes[1].plot(positioned.gps, positioned.distance_m, '.', markersize=2)
    axes[1].axhline(DISTANCE_LIMIT, linestyle='--', label='100 m threshold')
    axes[1].set_ylabel('Distance (m)')
    axes[1].set_xlabel('GPS time (UTC)')
    axes[1].legend()
    fig.suptitle(station + ' GPS diagnostics')
    fig.autofmt_xdate()
    fig.tight_layout()
    fig.savefig(plots / f'{station}_gps.png', dpi=150)
    plt.close(fig)
    return dict(station_id=station, result='ok', total_lines=errors['lines'],
                rmc_lines=counts['GPRMC'], gga_lines=counts['GPGGA'],
                sentence_counts=str(dict(counts)), checksum_failures=errors['checksum_failures'],
                parse_failures=errors['parse_failures'], gga_without_date=errors['gga_without_date'],
                rmc_status_v=v, gga_quality_0=q0, valid_rmc_fixes=len(fixes),
                unique_valid_fix_epochs=len(epochs), offset_segments=len(medians),
                segment_medians_s=str(medians), segment_drifts_s_per_day=str(drifts),
                median_offset_s=fixes.offset.median(), min_offset_s=fixes.offset.min(),
                max_offset_s=fixes.offset.max(), max_distance_m=max_dist,
                max_distance_gps_time=max_time, distance_over_100m_count=int(far.sum()),
                distance_over_100m_periods=periods, altitude_diff_min_m=alt.min(),
                altitude_diff_median_m=alt.median(), altitude_diff_max_m=alt.max(),
                fix_gaps_over_2h=int(gaps.gt(FIX_GAP).sum()), max_fix_gap_s=gaps.max().total_seconds() if gaps.notna().any() else math.nan)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data_folder', type=Path)
    args = parser.parse_args()
    metadata = pd.read_csv(args.data_folder / 'stations.csv', dtype={'station_id': str}).set_index('station_id', verify_integrity=True)
    plots = Path('plots')
    plots.mkdir(exist_ok=True)
    summaries = []
    for i in range(1, 9):
        station = f'S{i:02d}'
        try:
            meta = metadata.loc[station]
            if not (-90 <= float(meta.lat) <= 90 and -180 <= float(meta.lon) <= 180 and math.isfinite(float(meta.elevation_m))):
                raise ValueError('Invalid station metadata')
            summaries.append(check_station(args.data_folder / f'{station}.nmea', meta, plots))
        except (OSError, KeyError, ValueError) as exc:
            print(f'{station}: ERROR: {exc}')
            summaries.append(dict(station_id=station, result=f'error: {exc}'))
    pd.DataFrame(summaries).to_csv('gps_summary.csv', index=False)
    print('Summary:', Path('gps_summary.csv').resolve())


if __name__ == '__main__':
    main()

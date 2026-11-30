"""Plot weather station data and print descriptive diagnostics."""
import argparse
from pathlib import Path

import pandas as pd
import matplotlib
matplotlib.use('Agg')  # Save figures without opening GUI windows.
import matplotlib.pyplot as plt

CHANNELS = {
    'temp_c': 'Temperature (°C)',
    'rh_pct': 'Relative humidity (%)',
    'pressure_hpa': 'Pressure (hPa)',
    'wind_kmh': 'Wind speed (km/h)',
    'wind_dir_deg': 'Wind direction (°)',
    'rain_mm': 'Rain (mm)',
    'ghi_wm2': 'GHI (W/m²)',
}
TIME = 'timestamp_utc'
# Expected sampling interval supplied in the assignment context.
EXPECTED_GAP = pd.Timedelta(minutes=10)


def plot_station(df, station, output):
    # Preserve original file order, including duplicate timestamps.
    fig, axes = plt.subplots(len(CHANNELS), 1, sharex=True,
                             figsize=(18, 2.5 * len(CHANNELS)))
    for ax, (column, label) in zip(axes, CHANNELS.items()):
        ax.plot(df[TIME], df[column], linewidth=0.6)
        ax.set_ylabel(label)
        ax.grid(alpha=0.25)
    axes[-1].set_xlabel('Timestamp (UTC)')
    fig.suptitle(f'{station} — Full-period overview (file order)')
    fig.autofmt_xdate()
    fig.tight_layout()
    fig.savefig(output / f'{station}_overview.png', dpi=150)
    plt.close(fig)

    # Each observation has equal weight; missing hours remain NaN.
    hourly = df.groupby(df[TIME].dt.hour)[list(CHANNELS)].mean()
    hourly = hourly.reindex(range(24))
    fig, axes = plt.subplots(len(CHANNELS), 1, sharex=True,
                             figsize=(18, 2.5 * len(CHANNELS)))
    for ax, (column, label) in zip(axes, CHANNELS.items()):
        ax.plot(hourly.index, hourly[column], marker='o', linewidth=1)
        ax.set_ylabel(label)
        ax.grid(alpha=0.25)
    axes[-1].set_xlabel('Hour of day (UTC)')
    axes[-1].set_xticks(range(24))
    fig.suptitle(f'{station} — Mean diurnal profiles')
    fig.tight_layout()
    fig.savefig(output / f'{station}_diurnal.png', dpi=150)
    plt.close(fig)
    return hourly


def longest_run(values):
    # Missing values break runs. Ties retain the first longest run.
    best_length = length = 0
    best_start = start = None
    previous = None
    for i, value in enumerate(values):
        if pd.isna(value):
            length = 0
            previous = None
            continue
        if length and value == previous:
            length += 1
        else:
            start, length = i, 1
        if length > best_length:
            best_length, best_start = length, start
        previous = value
    return best_length, best_start


def print_diagnostics(df, hourly):
    ghi = hourly['ghi_wm2'].dropna()
    if ghi.empty:
        print('Peak mean GHI hour: unavailable')
    else:
        hours = ghi.index[ghi == ghi.max()]
        print('Peak mean GHI hour(s) UTC:', ', '.join(f'{h:02d}:00' for h in hours))
        print(f'Peak hourly mean GHI: {ghi.max():.3f} W/m²')

    # Compare adjacent rows in file order, never sorted order.
    gaps = df[TIME].diff()
    print('Invalid/missing timestamps:', df[TIME].isna().sum())
    print('Rows with timestamp <= previous row:', (gaps <= pd.Timedelta(0)).sum())
    print('Adjacent pairs with uncomputable gap:', gaps.iloc[1:].isna().sum())
    large = gaps[gaps > EXPECTED_GAP]
    print(f'Gaps longer than 10 minutes: {len(large)}')
    for i, duration in large.items():
        print(f'  {df[TIME].iloc[i-1]} -> {df[TIME].iloc[i]} | {duration}')

    print('Longest identical consecutive runs (rows):')
    for column in CHANNELS:
        length, start = longest_run(df[column])
        time = df[TIME].iloc[start] if start is not None else 'unavailable'
        print(f'  {column}: length={length}, start={time}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data_folder', type=Path)
    args = parser.parse_args()
    if not args.data_folder.is_dir():
        parser.error(f'Not a directory: {args.data_folder}')
    output = Path('plots')
    output.mkdir(exist_ok=True)
    for number in range(1, 9):
        station = f'S{number:02d}'
        path = args.data_folder / f'{station}.csv'
        print(f'\n--- {station} ---')
        if not path.is_file():
            print(f'Missing file: {path.name}')
            continue
        try:
            df = pd.read_csv(path)
            missing = set([TIME, *CHANNELS]) - set(df.columns)
            if missing:
                print('Missing columns:', ', '.join(sorted(missing)))
                continue
            df[TIME] = pd.to_datetime(df[TIME], format='%Y-%m-%d %H:%M', errors='coerce', utc=True)
            for column in CHANNELS:
                original = df[column]
                df[column] = pd.to_numeric(original, errors='coerce')
                invalid = (original.notna() & df[column].isna()).sum()
                if invalid:
                    print(f'{column}: {invalid} nonnumeric values treated as missing for analysis')
            hourly = plot_station(df, station, output)
            print_diagnostics(df, hourly)
        except (OSError, ValueError) as exc:
            print(f'Could not process {path.name}: {exc}')
    print(f'\nPlot folder: {output.resolve()}')


if __name__ == '__main__':
    main()

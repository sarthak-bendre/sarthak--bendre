import argparse
import re
from pathlib import Path
from collections import Counter

import pandas as pd

# Expected logging interval, supplied in the assignment context.
EXPECTED_INTERVAL = pd.Timedelta(minutes=10)


def explore_csv(path, timestamp_column=None):
    df = pd.read_csv(path)
    print('Row count:', len(df))
    print('Column names:', df.columns.tolist())
    print('\nData types:')
    print(df.dtypes.to_string())
    print('\nFirst 3 rows:')
    print(df.head(3).to_string(index=False))

    numeric = df.select_dtypes(include='number')
    print('\nNumeric summary:')
    if numeric.shape[1]:
        print(numeric.agg(['min', 'max', 'mean']).T.to_string())
    else:
        print('No numeric columns detected.')
    print('\nMissing values per column:')
    print(df.isna().sum().to_string())

    # Detect common names without guessing which other columns contain dates.
    names = {str(c).strip().lower(): c for c in df.columns}
    candidates = ['timestamp', 'datetime', 'date_time', 'date time', 'date', 'time']
    if timestamp_column is not None:
        if timestamp_column not in df.columns:
            print('Requested timestamp column not found:', timestamp_column)
            return
        raw = df[timestamp_column]
        label = timestamp_column
    elif 'date' in names and 'time' in names and not any(c in names for c in candidates[:4]):
        raw = df[names['date']].astype('string') + ' ' + df[names['time']].astype('string')
        label = 'date + time'
    else:
        column = next((names[c] for c in candidates if c in names), None)
        if column is None:
            print('\nTimestamp column not detected. Use --timestamp-column.')
            return
        raw = df[column]
        label = column

    print('\nTimestamp source:', label)
    # Avoid silently treating numeric epochs as nanoseconds.
    if pd.api.types.is_numeric_dtype(raw):
        print('Numeric timestamps require a confirmed epoch unit; time summary skipped.')
        return
    timestamps = pd.to_datetime(raw, errors='coerce', format='mixed')
    print('Missing timestamps:', int(raw.isna().sum()))
    print('Non-missing timestamps that fail to parse:', int((raw.notna() & timestamps.isna()).sum()))
    valid = timestamps.dropna()
    if valid.empty:
        print('No valid timestamps available.')
        return
    print('First timestamp (file order):', valid.iloc[0])
    print('Last timestamp (file order):', valid.iloc[-1])
    print('Earliest timestamp:', valid.min())
    print('Latest timestamp:', valid.max())
    print('Duplicate timestamps:', int(valid.duplicated().sum()))
    # Sort a temporary series only; keep duplicate rows in the gap calculation.
    gaps = valid.sort_values().diff().dropna()
    modes = gaps.mode()
    print('Most common time gap(s):', ', '.join(map(str, modes)) if not modes.empty else 'N/A')
    print('Gaps larger than 10 minutes:', int((gaps > EXPECTED_INTERVAL).sum()))


def parse_nmea(line):
    # Basic sentence-level parsing, not validation of individual GPS fields.
    match = re.fullmatch(r'[$!]([A-Z0-9]{5,}),([^*\r\n]*)(?:\*([0-9A-Fa-f]{2}))?', line.strip())
    if not match:
        return None
    sentence_type, _, checksum = match.groups()
    if checksum is not None:
        calculated = 0
        for char in line.strip()[1:].split('*', 1)[0]:
            calculated ^= ord(char)
        if calculated != int(checksum, 16):
            return None
    return sentence_type


def explore_nmea(path):
    counts = Counter()
    failed = 0
    total = 0
    print('First 3 lines:')
    with path.open(encoding='utf-8-sig', errors='replace') as file:
        for line in file:
            total += 1
            if total <= 3:
                print(line.rstrip('\r\n'))
            sentence_type = parse_nmea(line)
            if sentence_type is None:
                failed += 1
            else:
                counts[sentence_type] += 1
    print('\nRow count (physical lines):', total)
    print('Column names and dtypes: N/A (raw text, not tabular)')
    print('Sentence type counts (successfully parsed):')
    for sentence_type, count in sorted(counts.items()):
        print(f'  {sentence_type}: {count}')
    print('Lines that fail to parse:', failed)


def main():
    parser = argparse.ArgumentParser(description='Explore weather station files without modifying them.')
    parser.add_argument('data_folder', type=Path)
    parser.add_argument('--timestamp-column', help='Exact CSV timestamp column name, if needed')
    args = parser.parse_args()
    if not args.data_folder.is_dir():
        parser.error('Data folder does not exist or is not a directory.')
    for path in sorted(args.data_folder.rglob('*')):
        if not path.is_file() or path.suffix.lower() not in {'.csv', '.nmea'}:
            continue
        print('\n' + '=' * 70)
        print('File:', path.relative_to(args.data_folder))
        print('=' * 70)
        try:
            if path.suffix.lower() == '.csv':
                explore_csv(path, args.timestamp_column)
            else:
                explore_nmea(path)
        except Exception as error:
            print(f'Could not complete exploration: {type(error).__name__}: {error}')


if __name__ == '__main__':
    main()

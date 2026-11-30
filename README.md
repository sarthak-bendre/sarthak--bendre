Sarthak Bendre
sarthakbendre5@gmail.com
Video: https://drive.google.com/file/d/1wbxEAq22O8lA6qXPD-C0strPcxwrqsiN/view?usp=sharing
Run: python checker.py <pack_folder>

# Weather station network check

A checker for the volunteer weather network's six-week data pack. It reads every station's 10-minute readings, GPS sentences and the station list, and writes `flags.csv`: one row per problem I think is real, with what to do about it.

## Running it

Needs Python 3.9+ with `pandas` and `numpy` (`pip install pandas numpy`).

```
python checker.py <pack_folder>
```

`flags.csv` is written to the folder you run the command from, not into the pack. A short per-station summary and the numbers behind each decision (offsets, step sizes, scores) are printed to the console. To keep them: `python checker.py <pack_folder> > diagnostics.txt`.

The checker does not change the data pack. It discovers stations from `stations.csv` and the files present, takes the logging interval from `logger_interval_min`, and still runs if a station has no `.nmea` file (it then falls back to the listed position and to sun timing for clock checks).

## What's in the repo

| File | What it is |
|---|---|
| `checker.py` | The checker |
| `flags.csv` | Its output for the pack I was given |
| `report.html` | One-page note for the network coordinator |
| `DECISIONS.md` | My reasoning on the main calls |
| `explore.py`, `plot_stations.py`, `gps_check.py`, `investigate.py`, `compare_neighbours.py` | Exploration scripts I used to find the problems before writing the checker |
| `ai_logs/` | Full exports of my AI chats |

The data pack itself is not committed.

## What each check does

Checks run in this order, because a wrong clock or a duplicated day would otherwise create false gaps and false duplicates later. Once a reading is excluded, later checks treat it as missing.

1. **Logger clock vs GPS.** Each GPS line carries the logger's time and the true GPS time. If the difference jumps by more than half a logging interval and stays there, the readings from that point are shifted back (`correct`). Smaller differences still put each reading in the right 10-minute slot, so they are ignored.
2. **Sun timing (backup for packs without GPS).** Solar noon in UTC is predicted from the station's longitude plus the equation of time. If the weekly median time of peak sunlight is more than 1 hour off and the clock check didn't explain it, the station is flagged `keep` for review.
3. **Duplicated readings.** Exact repeated rows or blocks: the extra copies are excluded; the first occurrence is kept.
4. **Gaps.** Missing 10-minute slots (after the clock fix and de-duplication) are flagged `exclude` with the count. The note says the data may still be on the logger.
5. **Physical limits.** Values that cannot be real: temperature outside −60…60 °C, humidity below 0 or above 103 %, pressure outside 500…1100 hPa, negative wind or rain, wind direction outside 0…360°, sunlight below −10 or above 1500 W/m².
6. **Temperature spikes.** A single reading more than 10 °C away from both the reading before and after, in the same direction. Air temperature does not do that in 10 minutes; normal changes here are 1–2 °C.
7. **Stuck sensor.** Temperature, pressure, humidity (below 99 %) or non-zero wind identical for 3 hours or more, or daytime sunlight frozen for 3 hours. The longest natural repeat across the healthy stations was about 1.5 hours.
8. **Humidity stuck high.** 99 %+ for 12 hours or more. Excluded from the moment the neighbouring stations' median humidity drops below 90 %; while the neighbours are also saturated, it is treated as real fog or rain.
9. **Rain.**
   a. Two or more mm in one interval while the sun is strong (over 400 W/m²), humidity is under 50 % and no neighbour has rain within an hour: excluded.
   b. Blocked gauge: zero rain on at least two wet days in a row (neighbour median 5 mm/day or more), or one missed wet day followed by a burst that roughly matches the missed total. The whole zero-rain stretch is excluded.
10. **Sensor changes, found by comparing neighbours.** Each station is compared with each of its 2–3 nearest stations separately (daily difference for temperature, pressure and humidity, daily ratio for wind), so weather cancels out and a sensor change shows as a step. A step only counts if it shows against at least 2 neighbours individually (one broken station otherwise makes its neighbours look broken) and at least 70 % of it persists over the following week or more (weather shifts fade, sensor changes don't). Pressure offsets are corrected. Wind changes are corrected only if the factor is a clean unit conversion (×3.6 or ÷3.6); otherwise excluded with the estimated factor in the note. Temperature and humidity are never corrected automatically.
11. **Station position.** If the GPS median position is more than 1 km from the station list (normal GPS scatter here is 10–15 m), the station list is flagged `metadata` / `correct` with the new coordinates.
12. **Cold but high.** A station much colder than the network (more than 5 °C) whose difference matches the elevation (−6.5 °C per km, within 2 °C) is flagged `keep`, so nobody "fixes" a real mountain station.

Finally, adjacent or overlapping flags with the same station, channel and action are merged into one row.

## Assumptions

- **Flag times** (`start_utc`, `end_utc`) are the timestamps as recorded in the file, so the rows can be found. Where a clock was wrong, the true UTC time is given in the note.
- **Row numbers** in notes are spreadsheet rows (first data row = row 2).
- **`rain_mm`** is rain per 10-minute interval from a 0.2 mm tipping bucket, not a running total.
- **Maintenance log times** are local time (Colorado, UTC−6 after 9 March). The checker does not read the log; I used it to confirm causes.
- **Humidity up to 103 %** is allowed through the range check, because typical sensors are ±2–3 % and real fog can read slightly over 100 %.

## What I did not get to

- **S04 blocked gauge** ends at 1 April 23:50; strictly it should run until the burst at 16:10 on 2 April.
- **S02 pressure correction** uses the 48-hour local step (6.8 hPa). The three-week difference against neighbours is 6.4–6.6 hPa, which would be the better number.
- **S02 pressure before the swap**: the teacher reported bad readings before the board was replaced. I did not test whether the old board was also off.
- **Unseen packs**: I ran it with one `.nmea` file removed and it still worked, but I have not tested it on a pack with different faults. Thresholds in checks 9b and 10 were designed after seeing this pack, so they are the most likely to behave differently.
- **Wind direction** is not checked beyond its valid range.

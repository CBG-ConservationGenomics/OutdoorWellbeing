#!/usr/bin/env python3
"""
Build analysis_dataset_windows.csv from HRV Full Dataset.csv and referenced files.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timedelta
from pathlib import Path

import pandas as pd


SEGMENT_DEFS = [
    ("Run-In", "Run-In Start", "Run-In End"),
    ("Meditation", "Meditation Start", "Meditation End"),
    ("Walk", "Walk Start", "Walk End"),
    ("Post-Walk_Rest", "Post-Walk_Rest Start", "Post-Walk_Rest End"),
    ("Post-Walk_Meditation", "Post-Walk_Meditation Start", "Post-Walk_Meditation End"),
]


def manifest_value(row: pd.Series, col: str) -> object:
    """Read a manifest cell; accepts space or underscore column names."""
    if col in row.index:
        return row[col]
    alt = col.replace(" ", "_")
    if alt in row.index:
        return row[alt]
    return row.get(col, "")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compile HRV + environment files into one analysis dataset."
    )
    parser.add_argument(
        "--input-dir",
        default=".",
        help="Folder containing HRV_Full_Dataset.csv and all listed source files.",
    )
    parser.add_argument(
        "--manifest",
        default="HRV_Full_Dataset.csv",
        help="Manifest CSV filename inside --input-dir.",
    )
    parser.add_argument(
        "--output",
        default="analysis_dataset_windows.csv",
        help="Output CSV filename inside --input-dir.",
    )
    parser.add_argument(
        "--window-seconds",
        type=int,
        default=30,
        help="Time window in seconds for aggregation (default: 30).",
    )
    parser.add_argument(
        "--segment",
        default=None,
        help="Optional segment filter (e.g., Walk). If omitted, keeps all segments.",
    )
    return parser.parse_args()


def parse_sequence_times(row: pd.Series) -> dict[str, datetime | None] | None:
    date_value = pd.to_datetime(str(row["Date"]), format="%d-%b-%y", errors="coerce")
    if pd.isna(date_value):
        return None

    base_date = date_value.to_pydatetime().replace(hour=0, minute=0, second=0, microsecond=0)
    parsed: dict[str, datetime | None] = {}
    prev: datetime | None = None

    for _, start_col, end_col in SEGMENT_DEFS:
        for col in (start_col, end_col):
            txt = str(manifest_value(row, col)).strip()
            if not txt or txt.lower() == "nan":
                parsed[col] = None
                continue

            parsed_time = None
            for fmt in ("%H:%M:%S", "%I:%M:%S"):
                try:
                    parsed_time = datetime.strptime(txt, fmt).time()
                    break
                except ValueError:
                    continue

            if parsed_time is None:
                parsed[col] = None
                continue

            dt = datetime.combine(base_date.date(), parsed_time)
            if prev is not None:
                # Keep timeline monotonic when 12-hour-style times roll over.
                while dt < prev:
                    dt += timedelta(hours=12)
            parsed[col] = dt
            prev = dt

    return parsed


def apply_time_offset(
    time_map: dict[str, datetime | None], offset: timedelta
) -> dict[str, datetime | None]:
    return {
        key: (value + offset if value is not None else None)
        for key, value in time_map.items()
    }


def count_segment_matches(
    hrv_times_local: pd.Series,
    time_map: dict[str, datetime | None],
    offset: timedelta = timedelta(0),
) -> int:
    assigned = pd.Series(False, index=hrv_times_local.index)
    matches = 0
    for _, start_col, end_col in SEGMENT_DEFS:
        start_dt = time_map.get(start_col)
        end_dt = time_map.get(end_col)
        if start_dt is None or end_dt is None:
            continue
        start_dt += offset
        end_dt += offset
        hit = (~assigned) & (hrv_times_local >= start_dt) & (hrv_times_local <= end_dt)
        matches += int(hit.sum())
        assigned |= hit
    return matches


def _pick_best_offset(
    hrv_times_local: pd.Series,
    time_map: dict[str, datetime | None],
    hour_options: tuple[int, ...],
    minute_options: range,
) -> tuple[timedelta, int]:
    best_count = -1
    best_offset = timedelta(0)
    for hours in hour_options:
        for minutes in minute_options:
            offset = timedelta(hours=hours, minutes=minutes)
            count = count_segment_matches(hrv_times_local, time_map, offset)
            if count > best_count or (
                count == best_count
                and count > 0
                and abs(offset.total_seconds()) < abs(best_offset.total_seconds())
            ):
                best_count = count
                best_offset = offset
    return best_offset, best_count


def find_hrv_continuation(
    meta: pd.Series,
    manifest: pd.DataFrame,
    input_dir: Path,
    hrv_start: datetime,
) -> str | None:
    """If this HRV file starts immediately after another on the same day/PID, return that sample."""
    for _, other in manifest.iterrows():
        if other["Sample_name"] == meta["Sample_name"]:
            continue
        if str(other["Date"]) != str(meta["Date"]) or str(other["PID"]) != str(meta["PID"]):
            continue
        other_path = input_dir / str(other["HRV_file"]).strip()
        if not other_path.exists():
            continue
        other_times = pd.read_csv(other_path, usecols=["Time"])["Time"]
        other_end = pd.to_datetime(other_times, errors="coerce", dayfirst=True).max()
        if pd.isna(other_end):
            continue
        gap_seconds = (hrv_start - other_end.to_pydatetime()).total_seconds()
        if 0 <= gap_seconds <= 5:
            return str(other["Sample_name"])
    return None


def align_time_map_to_hrv(
    time_map: dict[str, datetime | None],
    hrv_times_utc: pd.Series,
) -> dict[str, datetime | None]:
    """Shift manifest segment clocks to overlap the HRV recording window."""
    hrv_times_local = hrv_times_utc.dt.tz_convert("America/Chicago").dt.tz_localize(None)

    best_offset, best_count = _pick_best_offset(
        hrv_times_local, time_map, hour_options=(0, 12, 24), minute_options=range(0, 1)
    )
    # Refine with minutes when hour-only alignment misses most of the recording.
    if best_count < len(hrv_times_local) * 0.5:
        best_offset, best_count = _pick_best_offset(
            hrv_times_local,
            time_map,
            hour_options=(0, 12, 24),
            minute_options=range(-30, 181, 5),
        )

    if best_count > 0 and best_offset != timedelta(0):
        total_minutes = int(best_offset.total_seconds() // 60)
        print(
            f"  Applied {total_minutes} min offset to manifest times "
            f"({best_count} HRV rows matched)"
        )
        return apply_time_offset(time_map, best_offset)
    return time_map


def build_dataset(
    input_dir: Path,
    manifest_filename: str,
    output_filename: str,
    window_seconds: int,
    segment_filter: str | None = None,
) -> tuple[Path, int]:
    manifest_path = input_dir / manifest_filename
    output_path = input_dir / output_filename
    manifest = pd.read_csv(manifest_path)

    print("=== CHECKPOINT 1: Manifest Loaded ===")
    print(f"Shape: {manifest.shape}")
    print(f"Columns: {manifest.columns.tolist()}")
    print(manifest.head())


    frames: list[pd.DataFrame] = []
    window_floor = f"{window_seconds}s"

    for _, meta in manifest.iterrows():
        hrv_file = input_dir / str(meta["HRV_file"]).strip()
        env_file = input_dir / str(meta["Environment_file"]).strip()
        print(f"=== LOOP: Processing row — Sample: {meta.get('Sample_name', 'NO SAMPLE NAME')} | HRV: {meta.get('HRV_file', 'NO HRV FILE')} | Env: {meta.get('Environment_file', 'NO ENV FILE')} ===")
        if not hrv_file.exists():
            print(f"  MISSING HRV file: {hrv_file}")
            continue
        if not env_file.exists():
            print(f"  MISSING env file: {env_file}")
            continue

        print(f"Processing: {hrv_file.name} + {env_file.name}")

        try:
            hrv = pd.read_csv(hrv_file, usecols=["Time", "HRV", "HR", "Activity"])
        except Exception:
            continue

        hrv["Time"] = pd.to_datetime(hrv["Time"], errors="coerce", dayfirst=True)
        hrv = hrv.dropna(subset=["Time"])
        if hrv.empty:
            continue

        hrv["Time"] = hrv["Time"].dt.tz_localize("America/Chicago").dt.tz_convert("UTC")

        for col in ("HRV", "HR", "Activity"):
            hrv[col] = pd.to_numeric(hrv[col], errors="coerce")

        # Exclude known invalid HRV sentinel values.
        hrv.loc[(hrv["HRV"] >= 65000) | (hrv["HRV"] <= 0), "HRV"] = pd.NA

        time_map = parse_sequence_times(meta)

        print(f"=== CHECKPOINT 3: Time Map for {meta['Sample_name']} ===")
        if time_map is None:
            print("  Result: None — date parsing failed, skipping this session")
            continue
        time_map = align_time_map_to_hrv(time_map, hrv["Time"])
        for key, val in time_map.items():
            print(f"  {key}: {val}")

        first_hrv_local = (
            hrv["Time"].dt.tz_convert("America/Chicago").min().tz_localize(None).to_pydatetime()
        )

        def assign_segment(ts_utc: pd.Timestamp) -> tuple[str | None, float | None]:
            ts_local = ts_utc.tz_convert("America/Chicago").replace(tzinfo=None)
            for seg, start_col, end_col in SEGMENT_DEFS:
                start_dt = time_map.get(start_col)
                end_dt = time_map.get(end_col)
                if start_dt is None or end_dt is None:
                    continue
                if start_dt <= ts_local <= end_dt:
                    elapsed_min = (ts_local - start_dt).total_seconds() / 60.0
                    return seg, elapsed_min
            return None, None

        mapped = hrv["Time"].apply(assign_segment)
        hrv["segment"] = mapped.str[0]
        hrv["elapsed_min_in_segment"] = mapped.str[1]
        hrv = hrv.dropna(subset=["segment"])
        if hrv.empty:
            continuation = find_hrv_continuation(
                meta, manifest, input_dir, first_hrv_local
            )
            if continuation:
                print(
                    f"  Skipping: continues {continuation} with no protocol overlap "
                    "(post-session tail only)"
                )
            else:
                print("  Skipping: no HRV timestamps fall within manifest segment windows")
            continue

        hrv["t_win"] = hrv["Time"].dt.floor(window_floor)
        grouped = (
            hrv.groupby(["t_win", "segment"], as_index=False)
            .agg(
                hrv_value=("HRV", "mean"),
                hr=("HR", "mean"),
                activity=("Activity", "mean"),
                elapsed_min_in_segment=("elapsed_min_in_segment", "mean"),
            )
            .dropna(subset=["hrv_value"])
        )
        if grouped.empty:
            continue

        if segment_filter:
            grouped = grouped[grouped["segment"] == segment_filter]
            if grouped.empty:
                continue

        grouped["row_id"] = grouped.groupby("segment").cumcount()
        for col in ("Sample_name", "PID", "Location", "HRV_file", "Environment_file"):
            grouped[col] = meta[col]

        env = pd.read_csv(env_file)
        print(f"=== CHECKPOINT 5: Env File for {meta['Sample_name']} ===")
        print(f"  Columns found: {env.columns.tolist()}")
        print(f"  Shape: {env.shape}")
        for col in ("heat_index", "air_quality", "ndvi"):
            value = env[col].iloc[0] if col in env.columns and len(env) > 0 else pd.NA
            print(f"  {col}: {value}")
            grouped[col] = value

        frames.append(grouped)

    final_cols = [
        "t_win",
        "hrv_value",
        "hr",
        "activity",
        "elapsed_min_in_segment",
        "row_id",
        "Sample_name",
        "PID",
        "Location",
        "segment",
        "HRV_file",
        "Environment_file",
        "heat_index",
        "air_quality",
        "ndvi",
    ]

    if frames:
        final = pd.concat(frames, ignore_index=True)[final_cols]
        final = final.sort_values(["t_win", "Sample_name", "segment"]).reset_index(drop=True)
        final["t_win"] = final["t_win"].dt.strftime("%Y-%m-%dT%H:%M:%SZ")
        final.to_csv(output_path, index=False)
        return output_path, len(final)

    pd.DataFrame(columns=final_cols).to_csv(output_path, index=False)
    return output_path, 0


def main() -> None:
    args = parse_args()
    input_dir = Path(args.input_dir).expanduser().resolve()
    output_path, row_count = build_dataset(
        input_dir=input_dir,
        manifest_filename=args.manifest,
        output_filename=args.output,
        window_seconds=args.window_seconds,
        segment_filter=args.segment,
    )
    print(f"Wrote {row_count} rows to {output_path}")


if __name__ == "__main__":
    main()


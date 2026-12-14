"""Fetch documented ERA5 hourly weather through Open-Meteo, preserving originals.

Run with --download to retrieve uncached responses; rerunning without that flag
performs only deterministic local processing and validation. No gap filling.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "data" / "raw"
YEARS = list(range(2021, 2026))
VARS = ["temperature_2m", "shortwave_radiation", "direct_normal_irradiance",
        "diffuse_radiation", "global_tilted_irradiance"]


def dump_json(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")


def get_url(year):
    params = dict(latitude=41.72, longitude=82.96,
                  start_date=f"{year-1}-12-31", end_date=f"{year+1}-01-01",
                  hourly=",".join(VARS), tilt=35, azimuth=0, models="era5",
                  timezone="Asia/Shanghai", temperature_unit="celsius",
                  timeformat="iso8601")
    return "https://archive-api.open-meteo.com/v1/archive?" + urllib.parse.urlencode(params)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    request_records, frames, raw_checks = [], [], []
    for year in YEARS:
        raw_path = RAW / f"open_meteo_era5_kuqa_{year}.json"
        meta_path = RAW / f"open_meteo_era5_kuqa_{year}.request.json"
        url = get_url(year)
        if not raw_path.exists():
            if not args.download:
                raise FileNotFoundError(f"Missing raw response {raw_path}; use --download")
            print(f"Downloading ERA5 for {year} with adjacent boundary days", flush=True)
            req = urllib.request.Request(url, headers={"User-Agent": "KuqaHydrogenAcademicStudy/1.0"})
            with urllib.request.urlopen(req, timeout=180) as response:
                blob = response.read()
                status = response.status
                headers = dict(response.headers.items())
            parsed = json.loads(blob)
            if "hourly" not in parsed:
                raise ValueError(f"Unexpected API response: {parsed}")
            raw_path.write_bytes(blob)
            dump_json(meta_path, dict(request_url=url,
                      retrieved_at_utc=datetime.now(timezone.utc).isoformat(),
                      http_status=status, response_headers=headers,
                      raw_file=str(raw_path.relative_to(ROOT)),
                      raw_sha256=hashlib.sha256(blob).hexdigest()))
        blob = raw_path.read_bytes()
        response = json.loads(blob)
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        actual_hash = hashlib.sha256(blob).hexdigest()
        assert meta["request_url"] == url, "Cached data request differs from fixed specification"
        assert meta["raw_sha256"] == actual_hash, "Raw response hash mismatch"
        assert response["utc_offset_seconds"] == 28800
        units = response["hourly_units"]
        assert units["temperature_2m"] == "°C"
        assert all(units[v] == "W/m²" for v in VARS[1:])
        h = pd.DataFrame(response["hourly"])
        h["time"] = pd.to_datetime(h["time"])
        expected_raw = pd.date_range(f"{year-1}-12-31", f"{year+1}-01-01 23:00", freq="h")
        assert h["time"].tolist() == expected_raw.tolist(), "Incomplete, reordered or duplicate raw timestamps"
        assert h[VARS].notna().all().all(), "API returned missing values; no interpolation permitted"
        for col in VARS:
            h[col] = pd.to_numeric(h[col], errors="raise")
        assert np.isfinite(h[VARS].to_numpy()).all()
        assert (h[VARS[1:]] >= 0).all().all(), "Negative radiation must be investigated"
        # Radiation at label t is the average in [t-1h,t). Match temperatures
        # by averaging the instantaneous observations at the two interval ends.
        p = pd.DataFrame({
            "timestamp_bjt": h["time"] - pd.Timedelta(hours=1),
            "ghi_wm2": h["shortwave_radiation"],
            "gti_wm2": h["global_tilted_irradiance"],
            "dni_wm2": h["direct_normal_irradiance"],
            "dhi_wm2": h["diffuse_radiation"],
            "temp_c": (h["temperature_2m"].shift(1) + h["temperature_2m"]) / 2,
        })
        p = p.loc[p["timestamp_bjt"].dt.year == year].copy()
        assert p.notna().all().all()
        frames.append(p)
        raw_checks.append(dict(year=year, raw_records=len(h), processed_records=len(p),
                          missing_numeric_values=0, duplicate_raw_timestamps=0,
                          raw_first_label=str(h["time"].iloc[0]),
                          raw_last_label=str(h["time"].iloc[-1])))
        request_records.append({**meta, "returned_grid_latitude": response["latitude"],
                         "returned_grid_longitude": response["longitude"],
                         "returned_elevation_m": response["elevation"],
                         "returned_timezone": response["timezone"],
                         "returned_timezone_abbreviation": response["timezone_abbreviation"],
                         "hourly_units": units})
        print(f"Verified {year}: {len(p)} hours, GTI={p.gti_wm2.sum()/1000:.3f} kWh/m2", flush=True)
    weather = pd.concat(frames, ignore_index=True)
    expected = pd.date_range("2021-01-01", "2025-12-31 23:00", freq="h")
    assert len(expected) == 43824
    assert weather.timestamp_bjt.tolist() == expected.tolist()
    assert weather.notna().all().all()
    csv_path = ROOT / "data" / "weather_hourly.csv"
    weather.to_csv(csv_path, index=False, date_format="%Y-%m-%d %H:%M:%S", float_format="%.6f")
    annual = []
    for year, frame in weather.groupby(weather.timestamp_bjt.dt.year):
        annual.append(dict(year=int(year), hours=len(frame),
                           ghi_kwh_m2=float(frame.ghi_wm2.sum()/1000),
                           gti_kwh_m2=float(frame.gti_wm2.sum()/1000),
                           temp_mean_c=float(frame.temp_c.mean()),
                           temp_min_c=float(frame.temp_c.min()),
                           temp_max_c=float(frame.temp_c.max()),
                           gti_max_wm2=float(frame.gti_wm2.max())))
    provenance = dict(
        dataset="ECMWF ERA5 reanalysis via Open-Meteo Historical Weather API",
        documentation_url="https://open-meteo.com/en/docs/historical-weather-api",
        era5_dataset_url="https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels",
        requested_coordinates={"latitude":41.72,"longitude":82.96,
          "interpretation":"Representative Kuqa study location; not the coordinates of an operating project"},
        model="era5", era5_nominal_grid_degrees=0.25,
        grid_selection="Open-Meteo default land cell selection",
        elevation_handling="Open-Meteo default 90-m DEM elevation and statistical downscaling; returned elevation is not necessarily the ERA5 mean grid elevation",
        panel_tilt_degrees=35, panel_azimuth_degrees=0,
        panel_orientation="south-facing, fixed tilt",
        gti_derivation="Open-Meteo derived tilted-plane radiation with isotropic sky and fixed ground albedo 0.20",
        timestamp_semantics="Beijing time (UTC+08:00), start of one-hour interval [t,t+1h)",
        transformations=[
          "Preserve original API responses and response labels in annual raw JSON files.",
          "Shift radiation's preceding-hour end label back one hour to the interval start.",
          "Represent interval air temperature by the mean of its two instantaneous endpoint temperatures.",
          "Select interval starts in 2021 through 2025, using adjacent boundary days in each annual request.",
          "No gap filling, interpolation of missing records, radiation clipping or data smoothing."],
        output_columns={"timestamp_bjt":"interval start, Asia/Shanghai",
             "ghi_wm2":"global horizontal irradiance, W/m2, preceding-hour mean assigned to its start",
             "gti_wm2":"Open-Meteo derived global tilted irradiance, W/m2, preceding-hour mean assigned to its start",
             "dni_wm2":"direct normal irradiance, W/m2",
             "dhi_wm2":"diffuse horizontal irradiance, W/m2",
             "temp_c":"mean of interval-endpoint 2-m air temperatures, degrees Celsius"},
        requests=request_records,
        processed_file=str(csv_path.relative_to(ROOT)),
        processed_sha256=hashlib.sha256(csv_path.read_bytes()).hexdigest(),
    )
    validation = dict(status="passed", total_hours=len(weather), expected_hours=len(expected),
          first_interval_start=str(weather.timestamp_bjt.iloc[0]),
          last_interval_start=str(weather.timestamp_bjt.iloc[-1]),
          missing_values=int(weather.isna().sum().sum()),
          duplicate_timestamps=int(weather.timestamp_bjt.duplicated().sum()),
          regular_hourly_spacing=bool(weather.timestamp_bjt.diff().dropna().eq(pd.Timedelta(hours=1)).all()),
          all_numeric_values_finite=bool(np.isfinite(weather.select_dtypes("number").to_numpy()).all()),
          all_irradiance_nonnegative=bool((weather[["ghi_wm2","gti_wm2","dni_wm2","dhi_wm2"]]>=0).all().all()),
          raw_year_checks=raw_checks, annual_statistics=annual,
          validated_at_utc=datetime.now(timezone.utc).isoformat())
    dump_json(ROOT / "data" / "weather_provenance.json", provenance)
    dump_json(ROOT / "data" / "weather_validation.json", validation)
    print(json.dumps(validation, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

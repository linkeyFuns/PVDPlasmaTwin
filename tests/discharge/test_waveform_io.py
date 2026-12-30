"""Tests for real-format CSV HiPIMS waveform import policies."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from pvdplasmatwin.discharge import WaveformImportError, WaveformImportSpec, import_waveform_csv


def _write_csv(path: Path, columns: list[str], rows: list[list[float]]) -> None:
    lines = [",".join(columns)]
    for row in rows:
        lines.append(",".join(f"{value:.12g}" for value in row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_csv_waveform_import_units_polarity_period_and_resampling(tmp_path):
    path = tmp_path / "wave.csv"
    # time in us, negative raw current and positive voltage; 0..1000 us period.
    _write_csv(
        path,
        ["t_us", "Vraw", "Iraw"],
        [
            [0.0, 0.0, 0.0],
            [500.0, -600.0, -10.0],
            [1000.0, 0.0, 0.0],
        ],
    )
    spec = WaveformImportSpec(
        time_column="t_us",
        voltage_column="Vraw",
        current_column="Iraw",
        time_unit="us",
        voltage_polarity="as_recorded",
        current_polarity="invert",
        period_s=1.0e-3,
        resample_n=11,
    )
    result = import_waveform_csv(path, spec)
    wf = result.waveform
    assert wf.period_s == pytest.approx(1.0e-3)
    assert wf.n_samples == 11
    assert np.min(wf.voltage_V) == pytest.approx(-600.0)
    assert np.max(wf.current_A) == pytest.approx(10.0)
    assert wf.voltage_V[0] == wf.voltage_V[-1] == 0.0
    assert wf.current_A[0] == wf.current_A[-1] == 0.0
    meta = result.metadata
    assert meta["time_unit"] == "us"
    assert meta["time_unit_factor_s"] == pytest.approx(1.0e-6)
    assert meta["current_polarity"] == "invert"
    assert meta["sampling"]["resampled_n"] == 11
    assert "import_metadata" in wf.to_dict()
    assert result.source_sha256 == meta["source_sha256"]


def test_csv_waveform_endpoint_and_outlier_policies(tmp_path):
    path = tmp_path / "wave.csv"
    _write_csv(
        path,
        ["time", "voltage", "current"],
        [[0.0, -100.0, 0.0], [0.5, -900.0, 12.0], [1.0, -200.0, 0.0]],
    )
    with pytest.raises(WaveformImportError, match="periodic"):
        import_waveform_csv(path, WaveformImportSpec(period_s=1.0))
    averaged = import_waveform_csv(path, WaveformImportSpec(period_s=1.0, endpoint_policy="average"))
    assert averaged.waveform.voltage_V[0] == pytest.approx(-150.0)
    assert averaged.metadata["endpoint_adjusted"] is True

    with pytest.raises(WaveformImportError, match="exceed"):
        import_waveform_csv(
            path,
            WaveformImportSpec(period_s=1.0, endpoint_policy="average", max_abs_voltage_V=800.0),
        )
    clipped = import_waveform_csv(
        path,
        WaveformImportSpec(
            period_s=1.0,
            endpoint_policy="average",
            outlier_policy="clip",
            max_abs_voltage_V=800.0,
            max_abs_current_A=10.0,
        ),
    )
    assert np.max(np.abs(clipped.waveform.voltage_V)) == pytest.approx(800.0)
    assert np.max(clipped.waveform.current_A) == pytest.approx(10.0)
    assert clipped.metadata["outlier_clipped_counts"] == {"voltage": 1, "current": 1}
    assert clipped.metadata["outlier_clipped_indices"] == [1]


@pytest.mark.parametrize(
    ("rows", "spec_kwargs", "message"),
    [
        ([[0, 0, 0], [0, -1, 1], [1, 0, 0]], {}, "strictly increasing"),
        ([[0, 0, 0], [0.5, float("nan"), 1], [1, 0, 0]], {}, "non-finite"),
        ([[0, 0, 0], [0.5, -1, 1], [1, 0, 0]], {"time_unit": "minute"}, "time_unit"),
        ([[0, 0, 0], [0.5, -1, -2], [1, 0, 0]], {}, ">= 0"),
        ([[0, 0, 0], [0.5, -1, 2], [1, 0, 0]], {"period_s": 2.0}, "does not match period_s"),
    ],
)
def test_csv_waveform_rejects_bad_inputs(tmp_path, rows, spec_kwargs, message):
    path = tmp_path / "bad.csv"
    if rows[1][1] != rows[1][1]:
        path.write_text("time,voltage,current\n0,0,0\n0.5,nan,1\n1,0,0\n", encoding="utf-8")
    else:
        _write_csv(path, ["time", "voltage", "current"], rows)
    with pytest.raises(WaveformImportError, match=message):
        import_waveform_csv(path, WaveformImportSpec(**spec_kwargs))


def test_csv_waveform_missing_columns_and_nonperiodic_require(tmp_path):
    path = tmp_path / "bad.csv"
    path.write_text("time,voltage\n0,0\n0.5,1\n1,0\n", encoding="utf-8")
    with pytest.raises(WaveformImportError, match="missing columns"):
        import_waveform_csv(path, WaveformImportSpec())
    _write_csv(path, ["time", "voltage", "current"], [[0, 0, 0], [0.5, -1, 0], [1, -2, 0]])
    with pytest.raises(WaveformImportError, match="periodic"):
        import_waveform_csv(path, WaveformImportSpec(endpoint_policy="require"))

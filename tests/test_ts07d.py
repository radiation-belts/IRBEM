# SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
#
# SPDX-License-Identifier: LGPL-3.0-only

"""Tests of the TS07D data files: download of missing days, the data directory and the model labels."""

import io
import logging
import os
import re
import subprocess
import sys
import tarfile
import threading
import zipfile
from datetime import date, datetime
from pathlib import Path
from typing import Self

import numpy as np
import pytest
from typer.testing import CliRunner, Result

import irbem
from irbem import ts07d

DAY = date(2015, 3, 17)  # day of year 076


def _tgz(members: dict[str, bytes]) -> bytes:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as archive:
        for name, content in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(content)
            archive.addfile(info, io.BytesIO(content))
    return buf.getvalue()


def _tail_par_zip() -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as archive:
        for name in sorted(ts07d._TAIL_PAR_FILES):  # noqa: SLF001
            archive.writestr(name, f"tail {name}\n")
    return buf.getvalue()


class FakeServer:
    """Stands in for ts07d._fetch: serves day archives of two files each, and TAIL_PAR.zip."""

    def __init__(self, missing: frozenset[str] = frozenset()) -> None:
        """Creates the server; the days (YYYY_DDD) in ``missing`` answer 404."""
        self.urls: list[str] = []
        self.missing = missing
        self._lock = threading.Lock()

    def __call__(self, url: str) -> bytes:
        with self._lock:
            self.urls.append(url)
        if url.endswith("TAIL_PAR.zip"):
            return _tail_par_zip()
        name = re.search(r"(\d{4}_\d{3})\.tgz$", url)
        assert name is not None
        if name[1] in self.missing:
            raise ts07d.urllib.error.HTTPError(url, 404, "Not Found", None, None)  # ty: ignore[invalid-argument-type]
        return _tgz({f"{name[1]}_00_00.par": b"a\n", f"{name[1]}_00_05.par": b"b\n"})

    def days(self) -> list[str]:
        return sorted(u.rsplit("/", 1)[1] for u in self.urls if u.endswith(".tgz"))


@pytest.fixture
def server(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> FakeServer:
    """A fake server, an empty TS07_DATA_PATH and fresh in-process caches."""
    fake = FakeServer()
    monkeypatch.setattr(ts07d, "_fetch", fake)
    monkeypatch.setattr(ts07d, "_checked", set())
    monkeypatch.setattr(ts07d, "_tail_par_ok", set())
    monkeypatch.setattr(ts07d, "_warned", set())
    monkeypatch.setenv("TS07_DATA_PATH", str(tmp_path))
    return fake


def test_missing_days_are_downloaded(server: FakeServer, tmp_path: Path) -> None:
    """Missing days and the tail files are downloaded into TS07_DATA_PATH, without leftovers."""
    ts07d.ensure_ts07d_days([DAY, date(2013, 4, 10)])
    assert server.days() == ["2013_100.tgz", "2015_076.tgz"]
    assert (tmp_path / "Coeffs" / "2015_076" / "2015_076_00_05.par").read_bytes() == b"b\n"
    assert sorted(p.name for p in (tmp_path / "TAIL_PAR").iterdir()) == sorted(ts07d._TAIL_PAR_FILES)  # noqa: SLF001
    assert not [p for p in (tmp_path / "Coeffs").iterdir() if p.name.startswith(".tmp")]


def test_days_on_disk_are_not_downloaded(server: FakeServer, tmp_path: Path) -> None:
    """A day directory that already exists is not downloaded again."""
    (tmp_path / "Coeffs" / "2015_076").mkdir(parents=True)
    ts07d.ensure_ts07d_days([DAY])
    assert server.days() == []


def test_second_call_uses_the_cache(server: FakeServer) -> None:
    """Days found once are not checked or downloaded again in the same process."""
    ts07d.ensure_ts07d_days([DAY])
    n = len(server.urls)
    ts07d.ensure_ts07d_days([datetime(2015, 3, 17, 12)])  # noqa: DTZ001
    assert len(server.urls) == n


def test_days_without_coefficients_are_not_downloaded(server: FakeServer, caplog: pytest.LogCaptureFixture) -> None:
    """Days outside the coverage of the coefficients give a warning and no download."""
    with caplog.at_level(logging.WARNING, logger="irbem.ts07d"):
        ts07d.ensure_ts07d_days([date(2020, 1, 1), date(2006, 12, 31)])
    assert server.days() == []
    assert caplog.text.count("No TS07D coefficients") == 2


def test_day_missing_on_server_warns(server: FakeServer, caplog: pytest.LogCaptureFixture, tmp_path: Path) -> None:
    """A day the server does not have gives a warning and no directory."""
    server.missing = frozenset({"2015_076"})
    with caplog.at_level(logging.WARNING, logger="irbem.ts07d"):
        ts07d.ensure_ts07d_days([DAY])
    assert "server has no TS07D coefficients" in caplog.text
    assert not (tmp_path / "Coeffs" / "2015_076").exists()


def test_unexpected_archive_member_is_rejected(
    server: FakeServer, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Archive members other than the coefficient files of the day are refused."""

    def bad(url: str) -> bytes:
        if url.endswith(".zip"):
            return server(url)
        return _tgz({"../../evil.par": b"x"})

    monkeypatch.setattr(ts07d, "_fetch", bad)
    with pytest.raises(RuntimeError, match="Unexpected member"):
        ts07d.ensure_ts07d_days([DAY])
    assert not (tmp_path / "Coeffs" / "2015_076").exists()


def test_many_days_in_parallel(server: FakeServer, tmp_path: Path) -> None:
    """download_ts07d fetches every day of the range."""
    irbem.download_ts07d(date(2015, 1, 1), date(2015, 1, 31), max_workers=8)
    assert len(server.days()) == 31
    assert len(list((tmp_path / "Coeffs").iterdir())) == 31


@pytest.mark.usefixtures("server")
def test_default_directory(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Without TS07_DATA_PATH the files go to ~/.irbem/ts07d and the variable is set."""
    monkeypatch.delenv("TS07_DATA_PATH")
    monkeypatch.setenv("HOME", str(tmp_path))
    assert ts07d.ts07d_data_dir() == tmp_path / ".irbem" / "ts07d"
    assert os.environ["TS07_DATA_PATH"] == str(tmp_path / ".irbem" / "ts07d")


def test_magfields_downloads_the_days_it_needs(server: FakeServer) -> None:
    """MagFields with TS07D downloads the days of the times it is given."""
    mag = irbem.MagFields(kext="T07", sysaxes=irbem.IRBEM_SYSAXIS_GSM)
    times = ["2015-03-17T12:00:00", "2015-03-17T13:00:00", "2015-03-18T00:00:00"]
    mag._prep_time_pos_array(times, {"x1": np.full(3, 5.0), "x2": np.zeros(3), "x3": np.zeros(3)})  # noqa: SLF001
    assert server.days() == ["2015_076.tgz", "2015_077.tgz"]


def test_other_models_download_nothing(server: FakeServer) -> None:
    """Models other than TS07D do not download anything."""
    mag = irbem.MagFields(kext="T89", sysaxes=irbem.IRBEM_SYSAXIS_GSM)
    mag._prep_time_pos("2015-03-17T12:00:00", {"x1": 5.0, "x2": 0.0, "x3": 0.0})  # noqa: SLF001
    assert server.urls == []


def test_model_labels() -> None:
    """The kext names match the Fortran codes; the old name "MT" is gone."""
    assert irbem.EXT_MODELS.index("T07") == 13
    assert irbem.EXT_MODELS.index("T07_2017") == 14
    assert irbem.EXT_MODELS.index("T89B") == 15
    with pytest.raises(ValueError, match="Valid models"):
        irbem.MagFields(kext="MT")


@pytest.mark.network
@pytest.mark.skipif(os.environ.get("IRBEM_NETWORK_TESTS") != "1", reason="set IRBEM_NETWORK_TESTS=1 to download")
@pytest.mark.parametrize("kext", ["T07", "T07_2017"])
def test_ts07d_field_after_download(kext: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """TS07D gives a finite field after downloading the day from the real server."""
    monkeypatch.setenv("TS07_DATA_PATH", str(tmp_path))
    monkeypatch.setattr(ts07d, "_checked", set())
    monkeypatch.setattr(ts07d, "_tail_par_ok", set())
    mag = irbem.MagFields(kext=kext, sysaxes=irbem.IRBEM_SYSAXIS_GSM)
    out = mag.get_field_multi(
        ["2015-03-17T12:00:00"], {"x1": np.array([-6.0]), "x2": np.array([1.0]), "x3": np.array([1.0])}, {}
    )
    assert np.all(np.isfinite(out.bgeo))
    assert len(list((tmp_path / "Coeffs" / "2015_076").iterdir())) == 288


def test_dropped_connections_are_retried(monkeypatch: pytest.MonkeyPatch) -> None:
    """Dropped connections are retried."""
    calls: list[str] = []

    class Response(io.BytesIO):
        def __enter__(self) -> Self:
            return self

    def urlopen(request: object, timeout: float) -> Response:  # noqa: ARG001
        calls.append("x")
        if len(calls) < 3:
            raise ConnectionResetError
        return Response(b"data")

    monkeypatch.setattr(ts07d.urllib.request, "urlopen", urlopen)
    monkeypatch.setattr(ts07d.time, "sleep", lambda _s: None)
    assert ts07d._fetch("https://example.invalid/x.tgz") == b"data"  # noqa: SLF001
    assert len(calls) == 3


def test_not_found_is_not_retried(monkeypatch: pytest.MonkeyPatch) -> None:
    """A 404 (no data) is not retried."""
    calls: list[str] = []

    def urlopen(request: object, timeout: float) -> None:  # noqa: ARG001
        calls.append("x")
        url = "https://example.invalid/x.tgz"
        raise ts07d.urllib.error.HTTPError(url, 404, "Not Found", None, None)  # ty: ignore[invalid-argument-type]

    monkeypatch.setattr(ts07d.urllib.request, "urlopen", urlopen)
    with pytest.raises(ts07d.urllib.error.HTTPError):
        ts07d._fetch("https://example.invalid/x.tgz")  # noqa: SLF001
    assert len(calls) == 1


def _run_cli(*args: str) -> Result:
    return CliRunner().invoke(ts07d.app, list(args))


def test_cli_downloads_everything_by_default(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Without START and END the whole data set is requested."""
    calls: list[tuple] = []
    monkeypatch.setattr(ts07d, "download_ts07d", lambda *a, **k: calls.append((a, k)))
    result = _run_cli("--data-dir", str(tmp_path), "--workers", "3")
    assert result.exit_code == 0, result.output
    assert calls == [((ts07d.TS07D_FIRST_DAY, ts07d.TS07D_LAST_DAY), {"data_dir": tmp_path, "max_workers": 3})]


def test_cli_default_workers(monkeypatch: pytest.MonkeyPatch) -> None:
    """The worker count defaults to DEFAULT_WORKERS."""
    calls: list[tuple] = []
    monkeypatch.setattr(ts07d, "download_ts07d", lambda *a, **k: calls.append((a, k)))
    assert _run_cli().exit_code == 0
    assert calls[0][1]["max_workers"] == ts07d.DEFAULT_WORKERS
    assert 4 <= ts07d.DEFAULT_WORKERS <= 32


def test_cli_start_and_end(monkeypatch: pytest.MonkeyPatch) -> None:
    """START alone runs until the last day with data; START and END select a range."""
    calls: list[tuple] = []
    monkeypatch.setattr(ts07d, "download_ts07d", lambda *a, **_k: calls.append(a))
    assert _run_cli("2015-03-01").exit_code == 0
    assert _run_cli("2015-03-01", "2015-03-31").exit_code == 0
    assert calls == [
        (date(2015, 3, 1), ts07d.TS07D_LAST_DAY),
        (date(2015, 3, 1), date(2015, 3, 31)),
    ]


def test_cli_rejects_bad_input(monkeypatch: pytest.MonkeyPatch) -> None:
    """An end before the start and an unparsable date are errors, and nothing is downloaded."""
    calls: list[tuple] = []
    monkeypatch.setattr(ts07d, "download_ts07d", lambda *a, **_k: calls.append(a))
    assert _run_cli("2015-03-31", "2015-03-01").exit_code != 0
    assert _run_cli("not-a-date").exit_code != 0
    assert _run_cli("--workers", "0").exit_code != 0
    assert calls == []


def test_cli_downloads_into_the_data_dir(server: FakeServer, tmp_path: Path) -> None:
    """End to end with the fake server: the files of the requested days land in --data-dir."""
    target = tmp_path / "out"
    result = _run_cli("2015-03-17", "2015-03-18", "--data-dir", str(target))
    assert result.exit_code == 0, result.output
    assert server.days() == ["2015_076.tgz", "2015_077.tgz"]
    assert (target / "Coeffs" / "2015_077" / "2015_077_00_00.par").is_file()
    assert (target / "TAIL_PAR").is_dir()


def test_python_dash_m_runs_without_warning() -> None:
    """``python -m irbem.ts07d`` works and does not trigger the runpy double import warning."""
    result = subprocess.run(
        [sys.executable, "-W", "error", "-m", "irbem.ts07d", "--help"], capture_output=True, text=True, check=False
    )
    assert result.returncode == 0, result.stderr
    assert "START" in result.stdout
    assert "RuntimeWarning" not in result.stderr

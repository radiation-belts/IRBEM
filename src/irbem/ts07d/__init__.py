# SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
# SPDX-FileContributor: Sahil Jhawar
#
# SPDX-License-Identifier: LGPL-3.0-only

"""Data files of the TS07D magnetic field model (kext 13 and 14).

The Fortran library reads them from the directory in the environment variable ``TS07_DATA_PATH``:

- ``TAIL_PAR/``: 45 files with the parameters of the tail current sheets;
- ``Coeffs/YYYY_DDD/YYYY_DDD_HH_MM.par``: the model coefficients, one file per 5 minutes.

The coefficients cover 2007-01-01 to 2017-03-31. If ``TS07_DATA_PATH`` is not set, it is set to
``~/.irbem/ts07d``. Missing days are downloaded the first time they are needed, in parallel.
"""

from __future__ import annotations

import io
import logging
import os
import re
import shutil
import tarfile
import tempfile
import threading
import time
import urllib.error
import urllib.request
import zipfile
from datetime import date, datetime, timedelta
from functools import partial
from pathlib import Path
from typing import TYPE_CHECKING, Annotated, Optional

import typer
from richpool import p_umap

if TYPE_CHECKING:
    from collections.abc import Iterable

logger = logging.getLogger(__name__)

TS07D_DEFAULT_DIR = Path("~/.irbem/ts07d")
TS07D_FIRST_DAY = date(2007, 1, 1)
TS07D_LAST_DAY = date(2017, 3, 31)

DEFAULT_WORKERS = min(32, max(4, (os.cpu_count() or 4) - 2))

_GATEWAY = "https://rbspgway.jhuapl.edu"
_COEFF_URL = _GATEWAY + "/models/magneticfieldmodeling/ts07d/coeffs/{year}/{year}_{doy:03d}.tgz"
_TAIL_PAR_URL = _GATEWAY + "/sites/default/files/SpaceWeather/TAIL_PAR.zip"
_TIMEOUT = 60.0
_RETRIES = 4
# The Fortran builds the file names in CHARACTER*200 variables; the longest name below the
# directory is "/TAIL_PAR/tailamhr_o_11.par" (27 characters), that of a coefficient file 35.
_MAX_PATH_LEN = 160

_TAIL_PAR_FILES = frozenset(
    [f"tailamebhr{k}.par" for k in range(1, 6)]
    + [f"tailamhr_{s}_{k}{m}.par" for s in "oe" for k in range(1, 6) for m in range(1, 5)]
)
_PAR_NAME = re.compile(r"^(\d{4})_(\d{3})_(\d{2})_(\d{2})\.par$")

# Days already handled in this process (on disk, or without coefficients) and TAIL_PAR directories
# already found, so that repeated calls do not touch the file system; days already warned about.
_lock = threading.Lock()
_checked: set[tuple[str, date]] = set()
_tail_par_ok: set[str] = set()
_warned: set[date] = set()


def ts07d_data_dir() -> Path:
    """Returns the TS07D data directory, setting ``TS07_DATA_PATH`` to the default if it is unset.

    The Fortran library reads ``TS07_DATA_PATH`` at every call (and stops the program if it is not
    set), so the variable is always set once this has run.

    Returns:
        The directory that holds (or will hold) ``TAIL_PAR`` and ``Coeffs``.

    Raises:
        ValueError: If the path is longer than the 160 characters the Fortran library can handle.
    """
    env = os.environ.get("TS07_DATA_PATH", "").strip()
    path = Path(env).expanduser() if env else TS07D_DEFAULT_DIR.expanduser()
    path = path.absolute()
    if len(str(path)) > _MAX_PATH_LEN:
        msg = (
            f"The TS07D data directory {path} is longer than {_MAX_PATH_LEN} characters, which the IRBEM "
            "library cannot handle. Set TS07_DATA_PATH to a shorter path."
        )
        raise ValueError(msg)
    os.environ["TS07_DATA_PATH"] = str(path)
    return path


def _fetch(url: str) -> bytes:
    """Downloads a file and returns its content.

    The server sometimes drops connections, so failures other than an HTTP status below 500 (e.g. 404,
    no data) are retried a few times, waiting 1, 2, 4 and 8 seconds.
    """
    request = urllib.request.Request(url, headers={"User-Agent": "irbem-python"})  # noqa: S310
    for attempt in range(_RETRIES + 1):
        try:
            with urllib.request.urlopen(request, timeout=_TIMEOUT) as response:  # noqa: S310
                return response.read()
        except urllib.error.HTTPError as err:
            if err.code < 500 or attempt == _RETRIES:
                raise
        except OSError:  # URLError, dropped or timed out connections
            if attempt == _RETRIES:
                raise
        logger.debug(f"Retrying {url} (attempt {attempt + 2} of {_RETRIES + 1})")
        time.sleep(2.0**attempt)
    msg = "unreachable"
    raise AssertionError(msg)


def _day_name(day: date) -> str:
    return f"{day.year}_{day.timetuple().tm_yday:03d}"


def _ensure_tail_par(data_dir: Path) -> None:
    key = str(data_dir)
    if key in _tail_par_ok:
        return
    tail_dir = data_dir / "TAIL_PAR"
    if not all((tail_dir / name).is_file() for name in _TAIL_PAR_FILES):
        logger.info(f"Downloading the TS07D tail parameters to {tail_dir}")
        try:
            data = _fetch(_TAIL_PAR_URL)
        except (urllib.error.URLError, OSError) as err:
            msg = f"Could not download {_TAIL_PAR_URL} to {tail_dir}: {err}"
            raise RuntimeError(msg) from err
        tail_dir.mkdir(parents=True, exist_ok=True)
        tmp = Path(tempfile.mkdtemp(prefix=".tmp_", dir=tail_dir))
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as archive:
                for info in archive.infolist():
                    if info.is_dir():
                        continue
                    if info.filename not in _TAIL_PAR_FILES:
                        msg = f"Unexpected file {info.filename!r} in {_TAIL_PAR_URL}"
                        raise RuntimeError(msg)
                    (tmp / info.filename).write_bytes(archive.read(info))
            for name in _TAIL_PAR_FILES:
                (tmp / name).replace(tail_dir / name)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    _tail_par_ok.add(key)


def _download_day(coeff_dir: Path, day: date) -> tuple[date, bool]:
    """Downloads and unpacks the coefficients of one day. Returns the day and False if the server has none."""
    year, doy = day.year, day.timetuple().tm_yday
    url = _COEFF_URL.format(year=year, doy=doy)
    try:
        data = _fetch(url)
    except urllib.error.HTTPError as err:
        if err.code == 404:
            return day, False
        msg = f"Could not download {url} to {coeff_dir}: {err}"
        raise RuntimeError(msg) from err
    except (urllib.error.URLError, OSError) as err:
        msg = f"Could not download {url} to {coeff_dir}: {err}"
        raise RuntimeError(msg) from err

    name = _day_name(day)
    tmp = Path(tempfile.mkdtemp(prefix=f".tmp_{name}_", dir=coeff_dir))
    try:
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
            for member in archive.getmembers():
                if member.isdir():
                    continue
                base = member.name.removeprefix("./")
                match = _PAR_NAME.match(base)
                if not member.isfile() or match is None or f"{match[1]}_{match[2]}" != name:
                    msg = f"Unexpected member {member.name!r} in {url}"
                    raise RuntimeError(msg)
                content = archive.extractfile(member)
                if content is None:
                    msg = f"Could not read {member.name!r} in {url}"
                    raise RuntimeError(msg)
                (tmp / base).write_bytes(content.read())
        try:
            tmp.rename(coeff_dir / name)
        except OSError:
            # Another process unpacked the same day first.
            if not (coeff_dir / name).is_dir():
                raise
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return day, True


def ensure_ts07d_days(days: Iterable[date], data_dir: Path | None = None, max_workers: int = DEFAULT_WORKERS) -> None:
    """Makes sure that the TS07D files of the given days are on disk, downloading what is missing.

    Days outside the range of the coefficients (`TS07D_FIRST_DAY` to `TS07D_LAST_DAY`) are skipped
    with a warning: the library returns NaN for them.

    Args:
        days: The days (UT) for which the model will be evaluated.
        data_dir: The TS07D data directory. Defaults to `ts07d_data_dir`.
        max_workers: Number of parallel downloads.

    Raises:
        RuntimeError: If a download fails for another reason than missing data on the server.
    """
    if data_dir is None:
        data_dir = ts07d_data_dir()
    key = str(data_dir)
    days = {d.date() if isinstance(d, datetime) else d for d in days}
    with _lock:
        days = {d for d in days if (key, d) not in _checked}
        if not days:
            return
        _ensure_tail_par(data_dir)
        coeff_dir = data_dir / "Coeffs"
        missing = []
        for day in sorted(days):
            if (coeff_dir / _day_name(day)).is_dir():
                _checked.add((key, day))
            elif not TS07D_FIRST_DAY <= day <= TS07D_LAST_DAY:
                _checked.add((key, day))
                if day not in _warned:
                    _warned.add(day)
                    logger.warning(
                        f"No TS07D coefficients for {day} (they cover {TS07D_FIRST_DAY} to {TS07D_LAST_DAY}): "
                        "TS07D results for this day are NaN."
                    )
            else:
                missing.append(day)
        if not missing:
            return

        coeff_dir.mkdir(parents=True, exist_ok=True)
        num_cpus = min(max_workers, len(missing))
        logger.info(f"Downloading TS07D coefficients for {len(missing)} day(s) to {coeff_dir} with {num_cpus} workers")
        results = p_umap(
            partial(_download_day, coeff_dir),
            missing,
            kind="thread",
            num_cpus=num_cpus,
            desc="TS07D coefficients",
        )
        for day, ok in results:
            _checked.add((key, day))
            if not ok and day not in _warned:
                _warned.add(day)
                logger.warning(f"The server has no TS07D coefficients for {day}: TS07D results for it are NaN.")


def download_ts07d(
    start: date | datetime, end: date | datetime, data_dir: str | Path | None = None, max_workers: int = DEFAULT_WORKERS
) -> None:
    """Downloads the TS07D files of a range of days in advance.

    Args:
        start: First day.
        end: Last day (included).
        data_dir: Where to put the files. Defaults to ``TS07_DATA_PATH``, or ``~/.irbem/ts07d`` if that
            is not set. If given, ``TS07_DATA_PATH`` is set to it so that the library finds the files.
        max_workers: Number of parallel downloads.
    """
    if data_dir is not None:
        os.environ["TS07_DATA_PATH"] = str(data_dir)
    first = start.date() if isinstance(start, datetime) else start
    last = end.date() if isinstance(end, datetime) else end
    days = [first + timedelta(days=i) for i in range((last - first).days + 1)]
    ensure_ts07d_days(days, ts07d_data_dir(), max_workers=max_workers)


app = typer.Typer(add_completion=False, help="Download the TS07D data files.")


@app.command()
def main(
    start: Annotated[
        Optional[datetime],
        typer.Argument(formats=["%Y-%m-%d"], help="First day. Default: first day with data."),
    ] = None,
    end: Annotated[
        Optional[datetime],
        typer.Argument(formats=["%Y-%m-%d"], help="Last day (included). Default: last day with data."),
    ] = None,
    data_dir: Annotated[
        Optional[Path],
        typer.Option(help="Where to put the files. Default: $TS07_DATA_PATH, or ~/.irbem/ts07d."),
    ] = None,
    workers: Annotated[
        int, typer.Option(min=1, help="Number of parallel downloads. Default: CPU count minus 2, between 4 and 32.")
    ] = DEFAULT_WORKERS,
) -> None:
    """Downloads TS07D data files, all of them (2007-01-01 to 2017-03-31) unless START and END are given.

    Files that are already on disk are skipped. Run as ``python -m irbem.ts07d`` or ``irbem-ts07d``.
    """
    first = start.date() if start else TS07D_FIRST_DAY
    last = end.date() if end else TS07D_LAST_DAY
    if last < first:
        msg = f"END ({last}) is before START ({first})."
        raise typer.BadParameter(msg)
    download_ts07d(first, last, data_dir=data_dir, max_workers=workers)
    typer.echo(f"TS07D data is in {ts07d_data_dir()}")

"""Readers for two-column XRD scan files and reference peak tables.

Leading text headers and comments are skipped; malformed data rows raise
ValueError with the offending 1-based line number.
"""

import csv
import re
from pathlib import Path

import numpy as np

SUPPORTED_SUFFIXES = (".xy", ".txt", ".csv")
_EU_SPACE_PAIR = re.compile(r"\d+,\d+\s+[-+]?\d+(?:,\d+)?(?:[eE][-+]?\d+)?")


def decode(path: Path) -> str:
    """Read and decode a text file from UTF-16, UTF-8, GB18030, or CP1252."""
    raw = path.read_bytes()
    if not raw.strip():
        raise ValueError(f"{path.name}: file is empty")
    if raw.startswith((b"\xff\xfe", b"\xfe\xff")):
        return raw.decode("utf-16")
    if b"\0" in raw:
        raise ValueError("Binary content detected; please export a two-column text file")
    for encoding in ("utf-8-sig", "gb18030", "cp1252"):
        try:
            return raw.decode(encoding)
        except UnicodeDecodeError:
            pass
    raise ValueError("Unable to decode text; please re-save as UTF-8")


def fields(line: str) -> list[str]:
    """Split a data line into fields, normalizing decimal commas where safe."""
    if ";" not in line and ("\t" in line or _EU_SPACE_PAIR.fullmatch(line)):
        return [token.strip('"').replace(",", ".") for token in line.split()]
    if ";" not in line and "," not in line:
        return line.split()
    sep = ";" if ";" in line else ","
    row = next(csv.reader([line], delimiter=sep, skipinitialspace=True))
    return row if sep == "," else [token.replace(",", ".") for token in row]


def read_rows(path: str | Path, reference: bool = False) -> np.ndarray:
    """Parse (2theta, intensity) rows from a scan file or reference table."""
    path = Path(path)
    if path.suffix.lower() not in SUPPORTED_SUFFIXES:
        raise ValueError("Only .xy / .txt / .csv text files are supported (not .raw)")

    rows: list[tuple[float, float]] = []
    semicolon = False

    for line_no, raw_line in enumerate(decode(path).splitlines(), 1):
        line = raw_line.split("#", 1)[0].strip()
        if not line or line.startswith(("!", "//", "%")):
            continue

        parts = fields(line)
        if ";" in line and not parts[0].strip():
            if not semicolon or len(parts) < 2:
                continue
            try:
                float(parts[1])
            except ValueError:
                continue
            raise ValueError(f"{path.name} line {line_no}: missing 2theta angle")

        semicolon = ";" in line
        if (
            reference
            and "two_theta_deg" in parts
            and (parts[0] != "two_theta_deg" or parts.count("two_theta_deg") != 1)
        ):
            raise ValueError(
                f"{path.name} line {line_no}: two_theta_deg must appear once in the first column"
            )

        if not rows and re.match(r"2\s*(theta|θ|th\b)", line, re.I):
            continue

        try:
            angle = float(parts[0])
        except ValueError:
            if not rows:
                continue
            raise ValueError(f"{path.name} line {line_no}: invalid 2theta value") from None

        try:
            value = 0.0 if reference else (float(parts[1]) if len(parts) == 2 else np.nan)
            if not (0.0 <= angle <= 180.0 and np.isfinite(value)):
                raise ValueError
        except ValueError:
            raise ValueError(
                f"{path.name} line {line_no}: invalid row; check column count, angle, and intensity"
            ) from None

        rows.append((angle, value))

    if not rows:
        raise ValueError(f"{path.name}: no numeric data found; check header and delimiter")
    return np.array(rows, dtype=float).T


def read_reference(path: str | Path) -> np.ndarray:
    """Read deduplicated, sorted reference 2theta angles (degrees) from column 1."""
    return np.unique(read_rows(path, reference=True)[0])


def read_scan(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Read a strictly monotonic two-column XRD scan, reversing descending scans."""
    x, y = read_rows(path)
    if len(x) < 3:
        raise ValueError("Scan must contain at least 3 data points")
    if np.all(np.diff(x) < 0):
        return x[::-1], y[::-1]
    if np.any(np.diff(x) <= 0):
        raise ValueError("2theta values must be strictly monotonic without duplicates or disorder")
    return x, y

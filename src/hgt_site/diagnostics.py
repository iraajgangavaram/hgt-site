"""Installation checks for the command-line interface."""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

from . import __version__


def _tool_line(name: str) -> tuple[bool, str]:
    executable = shutil.which(name)
    if executable is None:
        return False, f"{name}: not found on PATH"
    try:
        result = subprocess.run(
            [executable, "--version"], capture_output=True, text=True, timeout=10, check=False
        )
    except (OSError, subprocess.TimeoutExpired):
        return True, f"{name}: found at {executable} (version could not be read)"
    version = (result.stdout or result.stderr).strip().splitlines()
    detail = f" ({version[0]})" if version else ""
    return True, f"{name}: found at {executable}{detail}"


def doctor(*, raw_run: bool = False, kraken_db: str | None = None) -> int:
    """Report whether this installation is ready for the requested workflow."""
    check_raw_run = raw_run or kraken_db is not None
    failures = 0
    print(f"HGT-Site {__version__} environment check")

    python_version = sys.version_info[:2]
    if python_version >= (3, 10):
        print(f"OK   Python {sys.version.split()[0]}")
    else:
        print(f"FAIL Python {sys.version.split()[0]} (HGT-Site requires Python 3.10 or newer)")
        failures += 1

    try:
        import pysam
    except (ImportError, OSError) as problem:
        print(f"FAIL pysam could not be loaded ({problem}); reinstall HGT-Site in this environment")
        failures += 1
    else:
        print(f"OK   pysam {getattr(pysam, '__version__', 'version unavailable')}")

    if check_raw_run:
        for name in ("minimap2", "kraken2"):
            found, line = _tool_line(name)
            print(("OK   " if found else "FAIL ") + line)
            if not found:
                failures += 1
                print("     Install with: conda install -c conda-forge -c bioconda minimap2 kraken2")
        if kraken_db is None:
            print("INFO Kraken2 database not checked; pass --kraken-db PATH to check it")
        else:
            database = Path(kraken_db).expanduser()
            if not database.is_dir():
                print(f"FAIL Kraken2 database directory not found: {database}")
                failures += 1
            else:
                required = ("hash.k2d", "opts.k2d", "taxo.k2d")
                missing = [filename for filename in required if not (database / filename).is_file()]
                if missing:
                    print(f"FAIL Kraken2 database is missing: {', '.join(missing)}")
                    failures += 1
                else:
                    print(f"OK   Kraken2 database files found in {database}")
    else:
        print("INFO For paired FASTQ raw-run checks, add --raw-run and optionally --kraken-db PATH")

    if failures:
        print(f"\n{failures} check(s) need attention.")
        return 1
    print("\nNo problems found in the checks requested.")
    return 0

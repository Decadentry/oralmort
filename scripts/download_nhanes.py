"""Download the NHANES 2011-2014 files and NCHS public-use linked mortality files used by oralmort into data/raw/.

Data sources: National Center for Health Statistics (NCHS), Centers for Disease Control and Prevention.
NHANES (https://www.cdc.gov/nchs/nhanes/) and the NCHS Public-Use Linked Mortality Files, mortality follow-up
through 31 December 2019 (https://www.cdc.gov/nchs/data-linkage/mortality-public.htm). These are US government
works in the public domain; cite NCHS and follow the NCHS data-use restrictions (no attempt to identify
participants). The files are downloaded, never redistributed with this package.
"""

from __future__ import annotations

import sys
import time
import urllib.request
from pathlib import Path

NHANES = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{name}_{letter}.xpt"
MORT = "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_{label}_MORT_2019_PUBLIC.dat"
CYCLES = {"G": (2011, "2011_2012"), "H": (2013, "2013_2014")}
FILES = ("DEMO", "OHQ", "OHXDEN", "SMQ", "ALQ", "PAQ", "HUQ", "HIQ", "DIQ", "MCQ", "DPQ", "BMX")


def fetch(url: str, target: Path) -> None:
    if target.exists() and target.stat().st_size > 0:
        print(f"cached  {target}")
        return
    print(f"fetch   {url}")
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=180) as r:
                data = r.read()
            break
        except OSError:
            if attempt == 2:
                raise
            time.sleep(5)
    tmp = target.with_suffix(".part")
    tmp.write_bytes(data)
    tmp.replace(target)


def main(out: str = "data/raw") -> int:
    dest = Path(out)
    dest.mkdir(parents=True, exist_ok=True)
    for letter, (year, label) in CYCLES.items():
        for name in FILES:
            fetch(NHANES.format(year=year, name=name, letter=letter), dest / f"{name}_{letter}.xpt")
        fetch(MORT.format(label=label), dest / f"NHANES_{label}_MORT_2019_PUBLIC.dat")
    print("NHANES + linked mortality files ready (public domain, CDC/NCHS).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(*sys.argv[1:]))

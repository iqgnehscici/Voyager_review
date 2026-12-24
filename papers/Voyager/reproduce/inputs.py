"""Retrieve only the eight public numerical files named in inputs.csv.

Run without --fetch for a purely local check. The program does not open
archives, fetch videos or run software supplied by a data provider.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import sys
from urllib.parse import urlparse
from urllib.request import Request, urlopen
from time import sleep

HERE = Path(__file__).resolve().parent
HOSTS = {"raw.githubusercontent.com", "ped.fz-juelich.de", "static-content.springer.com"}


def verify(data, row):
    if len(data) != int(row["bytes"]) or hashlib.sha256(data).hexdigest() != row["sha256"]:
        raise ValueError("file differs from the reference, inspect the source version")


def get_file(row, path, fetch):
    if path.exists():
        verify(path.read_bytes(), row)
        return "verified local"
    if not fetch:
        raise FileNotFoundError("missing locally")
    url = row["download"]
    parsed = urlparse(url)
    if parsed.scheme != "https" or parsed.hostname not in HOSTS:
        raise ValueError("check the archive URL")
    for attempt in range(3):
        try:
            req = Request(url, headers={"User-Agent": "Voyager-reproduction/1.0 (academic data check)"})
            with urlopen(req, timeout=90) as response:
                if urlparse(response.geturl()).scheme != "https":
                    raise ValueError("non-HTTPS redirection")
                data = response.read(int(row["bytes"]) + 1)
            break
        except (OSError, TimeoutError):
            if attempt == 2:
                raise
            sleep(2 ** attempt)
    verify(data, row)
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("xb") as output:
        output.write(data)
    return "retrieved and verified"


def main():
    rows = list(csv.DictReader((HERE / "inputs.csv").read_text().splitlines()))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE.parent)
    parser.add_argument("--fetch", action="store_true", help="fetch missing files after consulting the data terms")
    parser.add_argument("--group", nargs="+", choices=sorted({r["group"] for r in rows}))
    args = parser.parse_args()
    failed = 0
    for row in rows:
        if args.group and row["group"] not in args.group:
            continue
        path = (args.root / row["path"]).resolve()
        if not path.is_relative_to(args.root.resolve() / "data" / row["group"]):
            raise ValueError("unexpected target path")
        try:
            print(get_file(row, path, args.fetch), row["path"], row["sha256"], flush=True)
        except (OSError, ValueError) as err:
            failed += 1
            print("Check", row["path"], err, row["source"], flush=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()

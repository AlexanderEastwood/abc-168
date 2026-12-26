"""Extract only the timestamp column from an archived USGS query response.

Pass a CSV path or '-' for stdin. Writes the observations to stdout, with
the raw CSV digest on stderr. This script does not access the network.
"""
import csv
import hashlib
import io
import re
import sys
from pathlib import Path

if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python3 extract.py FILE.csv > candidate.txt')
    raw = sys.stdin.buffer.read() if sys.argv[1] == '-' else Path(sys.argv[1]).read_bytes()
    print('raw CSV SHA256', hashlib.sha256(raw).hexdigest(), file=sys.stderr)
    for row in csv.DictReader(io.StringIO(raw.decode('utf-8-sig'), newline='')):
        t = row['time']
        if not re.fullmatch(r'[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}\.[0-9]{3}Z', t):
            raise ValueError('Unexpected timestamp syntax')
        print(t)

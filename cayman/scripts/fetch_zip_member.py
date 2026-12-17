#!/usr/bin/env python
"""Extract one member of a large remote zip archive with HTTP Range requests, without downloading the whole archive.

The Cayman databases are published as multi-catalogue zip archives on Zenodo (record 10473258; gene_catalogues.zip is
tens of GB). Only the human-gut catalogue and its annotation table are needed, so this script reads the zip central
directory (zip64 aware), finds the member, inflates just that member and, if given, checks its sha256.

Usage: fetch_zip_member.py URL MEMBER OUTFILE [SHA256]
"""
import hashlib
import struct
import sys
import urllib.request
import zlib

url, member, out = sys.argv[1], sys.argv[2], sys.argv[3]
expected = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] not in ("", "null") else None
UA = {"User-Agent": "nextflow-cayman-pipeline"}


def rng(a, b):
    req = urllib.request.Request(url, headers={**UA, "Range": f"bytes={a}-{b}"})
    return urllib.request.urlopen(req, timeout=600)


with rng(0, 0) as f:
    size = int(f.headers["Content-Range"].split("/")[1])
with rng(max(0, size - 200000), size - 1) as f:
    tail = f.read()
i = tail.rfind(b"PK\x06\x06")
if i >= 0:
    cd_size, cd_off = struct.unpack("<QQ", tail[i + 40:i + 56])
else:
    i = tail.rfind(b"PK\x05\x06")
    cd_size, cd_off = struct.unpack("<II", tail[i + 12:i + 20])
with rng(cd_off, cd_off + cd_size - 1) as f:
    cd = f.read()

found, p = None, 0
while p < len(cd) and cd[p:p + 4] == b"PK\x01\x02":
    method, = struct.unpack("<H", cd[p + 10:p + 12])
    csize, usize = struct.unpack("<II", cd[p + 20:p + 28])
    nl, el, cl = struct.unpack("<HHH", cd[p + 28:p + 34])
    off, = struct.unpack("<I", cd[p + 42:p + 46])
    name = cd[p + 46:p + 46 + nl].decode()
    extra, q = cd[p + 46 + nl:p + 46 + nl + el], 0
    while q < len(extra):
        hid, ln = struct.unpack("<HH", extra[q:q + 4])
        if hid == 1:  # zip64 extended information
            vals = list(struct.unpack("<" + "Q" * (ln // 8), extra[q + 4:q + 4 + ln]))
            if usize == 0xFFFFFFFF: usize = vals.pop(0)
            if csize == 0xFFFFFFFF: csize = vals.pop(0)
            if off == 0xFFFFFFFF: off = vals.pop(0)
        q += 4 + ln
    if name == member:
        found = (method, csize, usize, off)
        break
    p += 46 + nl + el + cl
if found is None:
    sys.exit(f"ERROR: {member} not found in {url}")
method, csize, usize, off = found
print(f"{member}: {csize / 1e9:.2f} GB compressed, {usize / 1e9:.2f} GB uncompressed")

with rng(off, off + 29) as f:
    h = f.read()
assert h[:4] == b"PK\x03\x04", "bad local header"
nl, el = struct.unpack("<HH", h[26:30])
start = off + 30 + nl + el
sha, n = hashlib.sha256(), 0
d = zlib.decompressobj(-15) if method == 8 else None
with rng(start, start + csize - 1) as f, open(out, "wb") as o:
    while True:
        b = f.read(1 << 22)
        if not b:
            break
        b = d.decompress(b) if d else b
        o.write(b); sha.update(b); n += len(b)
    if d:
        b = d.flush(); o.write(b); sha.update(b); n += len(b)
if n != usize:
    sys.exit(f"ERROR: wrote {n} bytes, expected {usize}")
digest = sha.hexdigest()
print(f"sha256 {digest}  {out}")
if expected and digest != expected:
    sys.exit(f"ERROR: sha256 mismatch for {member}: got {digest}, expected {expected}")

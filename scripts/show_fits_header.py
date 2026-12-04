"""Print the column definitions (TTYPE/TFORM/TUNIT/TNULL/TCOMM) of a FITS table, for checking conversions.

Usage: python scripts/show_fits_header.py <file.fits> [column ...]
"""
import sys
from astropy.io import fits

h = fits.getheader(sys.argv[1], 1)
want = set(sys.argv[2:])
print(sys.argv[1], "EXTNAME", h.get("EXTNAME"), "NAXIS2", h["NAXIS2"], "TFIELDS", h["TFIELDS"])
for i in range(1, h["TFIELDS"] + 1):
    name = h[f"TTYPE{i}"]
    form = h[f"TFORM{i}"]
    if want and name not in want and not ("P" in form and "all-vla" in want):
        continue
    print(f"{i:4d} {name:32s} {form:12s} unit={h.get(f'TUNIT{i}')!s:14s} null={h.get(f'TNULL{i}')!s:22s} {h.get(f'TCOMM{i}', '')}")

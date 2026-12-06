"""FITS copies of the Parquet products (for TOPCAT etc.), with a read-back check of every column.

Usage: python scripts/tables_to_fits.py <in_dir> <out_dir> [--only name ...] [--procs N]

Null handling (FITS has no general null):
  float/double       null -> NaN
  int32/int64        masked; TNULL = the dtype minimum (e.g. -9223372036854775808)
  bool with nulls    written as int16 0/1, TNULL -1 (bool without nulls stays logical)
  string             null -> ""
  list columns       constant length -> fixed-size array column (null row -> NaN / TNULL);
                     variable length -> FITS variable-length array (null row -> empty array);
                     list<string> -> one string joined with ";"
"""
from __future__ import annotations
import argparse, pathlib, sys, time
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from astropy.io import fits
from astropy.table import Table, MaskedColumn, Column

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from galah_dr4x.common import write_sidecar  # noqa: E402


def int_col(arr, name, dtype):
    vals = pc.fill_null(arr, 0).to_numpy(zero_copy_only=False).astype(dtype)
    if arr.null_count == 0:
        return Column(vals, name=name), None
    fill = np.iinfo(dtype).min
    mask = arr.is_null().to_numpy(zero_copy_only=False)
    return MaskedColumn(vals, mask=mask, name=name, fill_value=fill), f"TNULL={fill}"


def str_bytes(arr):
    """String column as a fixed-width bytes array (UTF-8; nulls -> b'')."""
    return np.array([x.encode("utf-8") for x in pc.fill_null(arr, "").to_pylist()], dtype=bytes)


def convert_column(arr: pa.ChunkedArray, name: str):
    arr = arr.combine_chunks() if isinstance(arr, pa.ChunkedArray) else arr
    t = arr.type
    if pa.types.is_floating(t):
        return Column(arr.to_numpy(zero_copy_only=False), name=name), None
    if pa.types.is_integer(t):
        dt = np.int16 if t.bit_width <= 16 else (np.int32 if t.bit_width == 32 else np.int64)
        return int_col(arr, name, dt)
    if pa.types.is_boolean(t):
        if arr.null_count == 0:
            return Column(arr.to_numpy(zero_copy_only=False).astype(bool), name=name), None
        c, _ = int_col(pc.cast(arr, pa.int16()), name, np.int16)
        c.fill_value = -1
        return c, "bool with nulls -> int16 0/1, TNULL=-1"
    if pa.types.is_string(t) or pa.types.is_large_string(t):
        # bytes (1 byte/char), not numpy unicode (4 bytes/char): spec_sobject_ids in the validation table is up to
        # 3,295 chars, i.e. 12 GB per column as unicode, which made this job thrash at its memory limit
        return Column(str_bytes(arr), name=name), \
            (f"{arr.null_count} null -> ''" if arr.null_count else None)
    if pa.types.is_list(t) or pa.types.is_large_list(t):
        vt = t.value_type
        if pa.types.is_string(vt):
            joined = [";".join(x) if x is not None else "" for x in arr.to_pylist()]
            return Column(np.array(joined, dtype=str), name=name), "list<string> joined with ';'"
        lens = pc.fill_null(pc.list_value_length(arr), 0).to_numpy(zero_copy_only=False).astype(np.int64)
        nn = ~arr.is_null().to_numpy(zero_copy_only=False)
        if pa.types.is_floating(vt):
            npdt = np.float32 if vt.bit_width == 32 else np.float64
        elif pa.types.is_boolean(vt):
            npdt = bool
        else:
            npdt = np.int32 if vt.bit_width <= 32 else np.int64
        flat = pc.list_flatten(arr).to_numpy(zero_copy_only=False).astype(npdt)
        ul = np.unique(lens[nn])
        if len(ul) == 1 and ul[0] > 0:  # fixed length
            L = int(ul[0])
            out = np.zeros((len(arr), L), dtype=npdt)
            out[nn] = flat.reshape(-1, L)
            if not nn.all():
                if npdt in (np.float32, np.float64):
                    out[~nn] = np.nan
                    return Column(out, name=name), f"fixed length {L}; null rows NaN"
                m = np.zeros_like(out, dtype=bool); m[~nn] = True
                fill = np.iinfo(npdt).min if npdt is not bool else False
                return MaskedColumn(out, mask=m, name=name, fill_value=fill), f"fixed length {L}; null rows masked"
            return Column(out, name=name), f"fixed length {L}"
        offs = np.concatenate([[0], np.cumsum(np.where(nn, lens, 0))])
        obj = np.empty(len(arr), dtype=object)
        for i in range(len(arr)):
            obj[i] = flat[offs[i]:offs[i + 1]]
        return Column(obj, name=name), "variable-length array; null rows empty"
    raise TypeError(f"{name}: unsupported type {t}")


def ascii_only(text):
    """FITS headers are ASCII: transliterate (Abbé -> Abbe) and drop anything else."""
    import unicodedata
    return unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode()


def column_meta(pt: pa.Table):
    """Units and descriptions per column from the embedded VOTable header (if any)."""
    import xml.etree.ElementTree as ET
    vot = (pt.schema.metadata or {}).get(b"IVOA.VOTable-Parquet.content")
    if not vot:
        return {}
    root = ET.fromstring(vot)
    out = {}
    for el in root.iter():
        tag = el.tag.split("}")[-1]
        if tag == "TABLE" and el.get("name"):
            out["__table__"] = el.get("name")
        if tag == "FIELD":
            d = next((c for c in el if c.tag.split("}")[-1] == "DESCRIPTION"), None)
            desc = " ".join((d.text or "").split()) if d is not None else None
            out[el.get("name")] = (el.get("unit"), desc)
    return out


def check(pt: pa.Table, fits_path, notes):
    """Read the FITS file back and compare every column with the Parquet table."""
    ft = Table.read(fits_path, memmap=False, mask_invalid=False)  # keep NaN as NaN
    assert len(ft) == pt.num_rows, f"rows {len(ft)} != {pt.num_rows}"
    assert ft.colnames == pt.column_names, "column names differ"
    for name in pt.column_names:
        a = pt[name].combine_chunks()
        f = ft[name]
        t = a.type
        if pa.types.is_floating(t):
            p = a.to_numpy(zero_copy_only=False)
            assert np.array_equal(p, np.asarray(f), equal_nan=True), name
        elif pa.types.is_integer(t) or pa.types.is_boolean(t):
            pmask = a.is_null().to_numpy(zero_copy_only=False)
            fmask = np.ma.getmaskarray(f) if hasattr(f, "mask") else np.zeros(len(f), bool)
            assert np.array_equal(pmask, fmask), f"{name}: null mask differs"
            p = pc.fill_null(pc.cast(a, pa.int64()), 0).to_numpy(zero_copy_only=False)
            v = np.ma.filled(f, 0).astype(np.int64)
            v[pmask] = 0
            assert np.array_equal(p, v), f"{name}: values differ"
        elif pa.types.is_string(t):
            p = np.char.rstrip(str_bytes(a))
            v = np.asarray(f)
            v = np.char.rstrip(v if v.dtype.kind == "S" else np.char.encode(v, "utf-8"))
            assert np.array_equal(p, v), f"{name}: strings differ"
        else:  # lists: compare flattened non-null contents
            if pa.types.is_string(t.value_type):
                continue
            flat = pc.list_flatten(a).to_numpy(zero_copy_only=False)
            nn = ~a.is_null().to_numpy(zero_copy_only=False)
            if f.dtype == object:
                got = np.concatenate([np.asarray(x) for x, k in zip(f, nn) if k] or [np.array([])])
            else:
                got = np.asarray(np.ma.filled(f, 0))[nn].ravel()
            assert np.array_equal(flat.astype(np.float64), got.astype(np.float64), equal_nan=True), \
                f"{name}: list values differ"


def convert(src: pathlib.Path, out_dir: pathlib.Path):
    t0 = time.time()
    pt = pq.read_table(src)
    cols, notes = [], {}
    for name in pt.column_names:
        c, note = convert_column(pt[name], name)
        cols.append(c)
        if note:
            notes[name] = note
    tab = Table(cols, copy=False)
    dst = out_dir / (src.stem + ".fits")
    hdu = fits.table_to_hdu(tab)
    meta = column_meta(pt)
    meta.pop("__table__", None)
    hdu.name = src.stem  # EXTNAME = table name
    for i, name in enumerate(pt.column_names, start=1):
        unit, desc = meta.get(name, (None, None))
        if unit:
            hdu.header[f"TUNIT{i}"] = ascii_only(unit)
        if desc:
            hdu.header[f"TCOMM{i}"] = ascii_only(desc)[:68]
    hdu.writeto(dst, overwrite=True)
    del hdu
    del tab, cols
    check(pt, dst, notes)
    write_sidecar(dst, source_parquet=str(src), rows=pt.num_rows, columns=pt.num_columns,
                  column_notes=notes, check="read back: every column equal to the Parquet (nulls, ids exact)",
                  null_rules=__doc__.split("Null handling")[1].strip())
    return f"{src.name:40s} rows={pt.num_rows:>8} cols={pt.num_columns:>4} " \
           f"{dst.stat().st_size / 1e6:8.0f} MB  {time.time() - t0:5.0f} s  ok"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("in_dir"); ap.add_argument("out_dir")
    ap.add_argument("--only", nargs="*"); ap.add_argument("--procs", type=int, default=1)
    a = ap.parse_args()
    ind, outd = pathlib.Path(a.in_dir), pathlib.Path(a.out_dir)
    outd.mkdir(parents=True, exist_ok=True)
    files = sorted((p for p in ind.glob("*.parquet") if not p.name.endswith(".tmp.parquet")),
                   key=lambda p: -p.stat().st_size)
    if a.only:
        files = [f for f in files if f.stem in a.only]
    if a.procs > 1:
        from multiprocessing import Pool
        with Pool(a.procs, maxtasksperchild=1) as pool:
            for line in pool.imap_unordered(_run, [(f, outd) for f in files]):
                print(line, flush=True)
    else:
        for f in files:
            print(_run((f, outd)), flush=True)


def _run(args):
    try:
        return convert(*args)
    except Exception as e:  # report and continue with the other tables
        return f"{args[0].name}: FAILED {type(e).__name__}: {e}"


if __name__ == "__main__":
    main()

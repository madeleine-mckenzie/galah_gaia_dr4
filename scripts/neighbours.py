"""Step 5 (Slurm array task): Gaia DR4 neighbours of every matched GALAH star, for a blend flag.

A GALAH spectrum comes from a 2" fibre (2dF / HERMES), so a nearby star of similar brightness can
contaminate it. Such stars are also candidates for later spectral disentangling. For every matched DR4
counterpart (the "target") this lists its neighbours in two DR4 sources:
  all_source   every all_source_astrometry source within max_radius_arcsec of the target, excluding the target
               itself, DR4 duplication losers (quality_flag bit 3, the same star published twice) and spurious
               sources (in_gaia_source = false and spurious_class > 0, the definition of the DR4 Content and
               Properties paper, arXiv 2612.06191, App. B.2), with G from all_source_photometry;
  SEA          gaia_source_environment components whose parent_source_id is the target and that are not
               matched to an all_source source (matched = false): close companions found only by the
               source-environment analysis (DR4 known-issues page: ~109 M components around 99 M sources).
Positions are compared at the DR4 epoch (J2017.5); relative motion between neighbours is negligible.
Target G: its all_source_photometry G, or that of its duplication loser when the preferred entry has none.

Per task: regions labels[i::n] of all_source_astrometry; targets are the matched DR4 ids whose region is
one of these. Targets within max_radius of a region edge also read the neighbouring regions (box filter).
Writes <interim_dir>/neighbours/part_<task>.parquet (one row per target-neighbour pair) and a sidecar.
scripts/neighbours_assemble.py turns the pairs into per-star columns and the possible_blend flag.

Usage: python scripts/neighbours.py --task $SLURM_ARRAY_TASK_ID [--n-tasks N] [--max-regions K]
"""
import argparse, collections, time
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.dataset as ds, pyarrow.parquet as pq
import astropy.units as u
from astropy_healpix import HEALPix
from scipy.spatial import cKDTree
from galah_dr4x import dr4_mirror as M
from galah_dr4x.common import load_config, path, write_sidecar

AST = ["parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error"]
ASA_COLS = ["source_id", "ra", "dec", "quality_flag", "astrometric_duplicate_source_id", "spurious_class", "in_gaia_source",
            "astrometric_params", *AST, "ruwe"]
SEA_COLS = ["source_id", "parent_source_id", "matched", "ra", "dec", "phot_g_mean_mag", "distance_to_parent_source", *AST]
OUT_COLS = ["target_source_id", "target_g", "nb_source_id", "origin", "sep_arcsec", "pa_deg", "nb_g", "nb_bp_rp",
            *[f"nb_{c}" for c in AST], "nb_ruwe", "nb_quality_flag", "nb_in_gaia_source", "nb_astrometric_params"]


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def posang(ra1, de1, ra2, de2):
    """Position angle (deg, east of north) of point 2 seen from point 1."""
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    return np.degrees(np.arctan2(np.sin(r2 - r1) * np.cos(d2),
                                 np.cos(d1) * np.sin(d2) - np.sin(d1) * np.cos(d2) * np.cos(r2 - r1))) % 360


def box_filter(ras, decs, half_deg):
    expr = None
    for ra, de in zip(ras, decs):
        w = half_deg / max(np.cos(np.radians(de)), 1e-3)
        e = (pc.field("dec") > de - half_deg) & (pc.field("dec") < de + half_deg)
        lo, hi = ra - w, ra + w
        if lo < 0:
            e = e & ((pc.field("ra") > lo + 360) | (pc.field("ra") < hi))
        elif hi > 360:
            e = e & ((pc.field("ra") > lo) | (pc.field("ra") < hi - 360))
        else:
            e = e & (pc.field("ra") > lo) & (pc.field("ra") < hi)
        expr = e if expr is None else expr | e
    return expr


def read_region(d, r, columns, flt=None):
    return ds.dataset(str(d / "data" / f"region={r}"), format="parquet").to_table(columns=columns, filter=flt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/xmatch.yaml")
    ap.add_argument("--task", type=int, required=True)
    ap.add_argument("--n-tasks", type=int, default=None)
    ap.add_argument("--max-regions", type=int, default=None, help="test: only the first K regions")
    ap.add_argument("--regions", default=None, help="test: comma-separated region labels instead of the task slice")
    a = ap.parse_args()
    cfg = load_config(a.config); nc = cfg["neighbours"]
    n_tasks = a.n_tasks or nc["n_tasks"]
    R = nc["max_radius_arcsec"]; bit = cfg["position_match"]["duplicate_loser_bit"]
    root = M.root(cfg["dr4_root"])
    asa, asp = root / M.TABLES["AllSourceAstrometry"], root / M.TABLES["AllSourcePhotometry"]
    sea = root / M.TABLES["GaiaSourceEnvironment"]
    labels = M.regions(str(asa)); sea_labels = M.regions(str(sea))
    union = sorted(labels)
    mine = union[a.task::n_tasks][:a.max_regions] if a.max_regions else union[a.task::n_tasks]
    if a.regions:
        mine = a.regions.split(",")

    m = pq.read_table(path(cfg["output_dir"]) / "galah_dr4_gaia_dr4_match.parquet", columns=["gaiadr4_source_id"])
    ids = np.unique(pc.drop_null(m["gaiadr4_source_id"]).to_numpy())
    reg_of = np.array([M.region_of(i, labels) or "" for i in ids])
    hp = HEALPix(nside=2**12, order="nested")
    t0 = time.time(); out = []; stats = collections.Counter()
    for k, r in enumerate(mine):
        tid = ids[reg_of == r]
        if not len(tid):
            continue
        src = read_region(asa, r, ASA_COLS).to_pandas(types_mapper={pa.int64(): pd.Int64Dtype()}.get)
        tg = src[src.source_id.isin(tid)]
        stats["targets"] += len(tid); stats["targets_found"] += len(tg)
        # halo: targets whose 3x3 level-12 pixel block touches another region
        pix = hp.lonlat_to_healpix(tg.ra.values * u.deg, tg.dec.values * u.deg)
        nb = hp.neighbours(pix)  # (8, n)
        halo = collections.defaultdict(list)
        for j in range(len(tg)):
            for p in nb[:, j]:
                if p >= 0:
                    rr = M.region_of(int(p) << 35, labels)
                    if rr and rr != r:
                        halo[rr].append(j)
        parts = [src]
        for rr, js in halo.items():
            js = sorted(set(js))
            for c0 in range(0, len(js), 200):
                sub = tg.iloc[js[c0:c0 + 200]]
                parts.append(read_region(asa, rr, ASA_COLS, box_filter(sub.ra.values, sub.dec.values, 2 * R / 3600))
                             .to_pandas(types_mapper={pa.int64(): pd.Int64Dtype()}.get))
            stats["halo_reads"] += 1
        allsrc = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
        qf = allsrc.quality_flag.fillna(0).to_numpy(dtype=np.int64)
        allsrc["loser"] = ((qf >> bit) & 1).astype(bool)
        allsrc["spurious"] = ((allsrc.in_gaia_source == False) & (allsrc.spurious_class.fillna(0) > 0)).astype(bool)  # noqa: E712
        tree = cKDTree(unit(allsrc.ra.values, allsrc.dec.values))
        chord = 2 * np.sin(np.radians(R / 3600) / 2)
        hits = tree.query_ball_point(unit(tg.ra.values, tg.dec.values), chord)
        rows = []
        tgt_ids = tg.source_id.to_numpy(dtype=np.int64)
        for j, h in enumerate(hits):
            for i in h:
                rows.append((tgt_ids[j], i))
        pairs = pd.DataFrame(rows, columns=["target_source_id", "_i"])
        nbr = allsrc.iloc[pairs._i.values].reset_index(drop=True)
        pairs = pd.concat([pairs.drop(columns="_i"), nbr[["source_id", "ra", "dec", "loser", "spurious", "astrometric_duplicate_source_id", *AST, "ruwe",
                                                          "quality_flag", "in_gaia_source", "astrometric_params"]]], axis=1)
        pairs = pairs.rename(columns={"source_id": "nb_source_id", **{c: f"nb_{c}" for c in [*AST, "ruwe", "quality_flag",
                                                                                         "in_gaia_source", "astrometric_params"]}})
        # target's own duplication losers give the target G when the preferred entry has none
        own_loser = pairs.loser & (pairs.astrometric_duplicate_source_id == pairs.target_source_id).fillna(False)
        pairs = pairs[pairs.nb_source_id.astype(np.int64) != pairs.target_source_id]
        need_g = pd.concat([pairs.nb_source_id.astype(np.int64), pd.Series(tgt_ids)]).unique()
        g = []
        for rr in sorted({r, *halo.keys()}):
            g.append(read_region(asp, rr, ["source_id", "phot_g_mean_mag", "bp_rp"], pc.field("source_id").isin(pa.array(need_g, pa.int64()))))
        phot = pa.concat_tables(g).to_pandas().drop_duplicates("source_id").set_index("source_id")
        g = phot.phot_g_mean_mag
        tpos = tg.set_index(tg.source_id.astype(np.int64))[["ra", "dec"]]
        tra = tpos.ra.reindex(pairs.target_source_id).values; tde = tpos.dec.reindex(pairs.target_source_id).values
        pairs["sep_arcsec"] = np.degrees(2 * np.arcsin(np.linalg.norm(
            unit(pairs.ra.values, pairs.dec.values) - unit(tra, tde), axis=1) / 2)) * 3600
        pairs["pa_deg"] = posang(tra, tde, pairs.ra.values, pairs.dec.values)
        pairs["nb_g"] = g.reindex(pairs.nb_source_id.astype(np.int64)).values
        pairs["nb_bp_rp"] = phot.bp_rp.reindex(pairs.nb_source_id.astype(np.int64)).values
        tgt_g = g.reindex(tgt_ids)
        lg = pairs[own_loser.reindex(pairs.index).fillna(False)]
        lg = lg.assign(gl=lg.nb_g).groupby("target_source_id").gl.first()
        tgt_g = tgt_g.fillna(lg.reindex(tgt_g.index))
        pairs["target_g"] = tgt_g.reindex(pairs.target_source_id).values
        pairs["origin"] = "all_source"
        stats["excluded_losers"] += int(pairs.loser.sum())
        stats["excluded_spurious"] += int((pairs.spurious & ~pairs.loser).sum())
        pairs = pairs[~pairs.loser & ~pairs.spurious]
        # SEA components of the targets not matched to an all_source source
        if r in sea_labels:
            s_ = read_region(sea, r, SEA_COLS, pc.field("parent_source_id").isin(pa.array(tgt_ids, pa.int64()))).to_pandas(
                types_mapper={pa.int64(): pd.Int64Dtype()}.get)
            s_ = s_[(s_.matched == False) & (s_.source_id.astype(np.int64) != s_.parent_source_id.astype(np.int64))]  # noqa: E712
            if len(s_):
                tra = tpos.ra.reindex(s_.parent_source_id.astype(np.int64)).values
                tde = tpos.dec.reindex(s_.parent_source_id.astype(np.int64)).values
                sp = pd.DataFrame({"target_source_id": s_.parent_source_id.astype(np.int64).values,
                                   "nb_source_id": s_.source_id.astype("Int64").values,
                                   "ra": s_.ra.values, "dec": s_.dec.values,
                                   "sep_arcsec": np.degrees(2 * np.arcsin(np.linalg.norm(
                                       unit(s_.ra.values, s_.dec.values) - unit(tra, tde), axis=1) / 2)) * 3600,
                                   "pa_deg": posang(tra, tde, s_.ra.values, s_.dec.values),
                                   "nb_g": s_.phot_g_mean_mag.values,
                                   **{f"nb_{c}": s_[c].astype(float).values for c in AST},
                                   "target_g": tgt_g.reindex(s_.parent_source_id.astype(np.int64)).values,
                                   "origin": "sea"})
                sp = sp[sp.sep_arcsec <= R]
                # a component with matched = false can still coincide with an all_source neighbour: drop it then
                an = pairs[["target_source_id", "ra", "dec"]].astype({"target_source_id": np.int64})
                j = sp.reset_index().merge(an, on="target_source_id", suffixes=("", "_a"))
                if len(j):
                    d = np.degrees(2 * np.arcsin(np.linalg.norm(unit(j.ra.values, j.dec.values) - unit(j.ra_a.values, j.dec_a.values), axis=1) / 2)) * 3600
                    dup = j.loc[d <= nc["sea_dedupe_arcsec"], "index"].unique()
                    stats["sea_duplicates_dropped"] += len(dup)
                    sp = sp.drop(index=dup)
                pairs = pd.concat([pairs, sp], ignore_index=True)
                stats["sea_components"] += len(sp)
        # targets with no neighbour still get their G (one row with null neighbour)
        lone = np.setdiff1d(tgt_ids, pairs.target_source_id.to_numpy(dtype=np.int64))
        pairs = pd.concat([pairs, pd.DataFrame({"target_source_id": lone, "target_g": tgt_g.reindex(lone).values,
                                                "origin": "none"})], ignore_index=True)
        out.append(pairs.reindex(columns=OUT_COLS))
        stats["regions"] += 1
        if k % 5 == 0:
            print(f"region {k + 1}/{len(mine)} {r}: {len(tid)} targets, {len(pairs)} rows, {time.time() - t0:.0f}s", flush=True)
    od = path(cfg["interim_dir"]) / "neighbours"; od.mkdir(parents=True, exist_ok=True)
    f = od / f"part_{a.task:03d}.parquet"
    res = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=OUT_COLS)
    res["target_source_id"] = res.target_source_id.astype(np.int64)
    res["nb_source_id"] = res.nb_source_id.astype("Int64")
    res.to_parquet(f, index=False)
    write_sidecar(f, task=a.task, n_tasks=n_tasks, regions=len(mine), max_regions=a.max_regions or a.regions,
                  neighbours=nc, stats=dict(stats), seconds=round(time.time() - t0))
    print(dict(stats), f"{time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()

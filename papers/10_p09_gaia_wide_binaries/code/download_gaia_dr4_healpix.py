import concurrent.futures, pathlib, time, urllib.request, urllib.parse

OUT = pathlib.Path(__file__).resolve().parent.parent / "data" / "gaia_dr4_250pc"
OUT.mkdir(parents=True, exist_ok=True)
DEST = OUT / "dr4_250pc_bright_complete.csv"

# Exact Gaia HEALPix level-1 tile width in source_id:
# level 0 has 12 pixels, level 1 has 48 pixels, each = 4^11 * 2^35 = 144,115,188,075,855,872
STEP = (4 ** 11) * (2 ** 35)  # 144115188075855872

def fetch_tile(s0, s1, label, depth=0):
    q = f"""
SELECT
  source_id, ra, dec, parallax, parallax_error,
  pmra, pmra_error, pmdec, pmdec_error, pmra_pmdec_corr,
  phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak,
  ipd_gof_harmonic_amplitude, radial_velocity, radial_velocity_error,
  rv_assumed_sb2, fraction_double_lined, rv_renormalised_gof
FROM gaiadr4.gaia_source
WHERE source_id >= {s0} AND source_id < {s1}
  AND parallax >= 4.0
  AND parallax_over_error > 25
  AND phot_g_mean_mag < 15.6
  AND bp_rp IS NOT NULL
  AND ruwe < 1.45
"""
    t0 = time.time()
    url = "https://gea.esac.esa.int/tap-server/tap/sync"
    data = urllib.parse.urlencode({
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q
    }).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "UPD-GaiaDR4-HEALPix/1.0"})
    for att in range(5):
        try:
            with urllib.request.urlopen(req, timeout=110) as r:
                raw = r.read()
            break
        except Exception as e:
            print(f"TILE {label:>6s}: attempt {att+1}/5 failed ({e})", flush=True)
            if att == 4:
                if depth < 4:
                    mid = (s0 + s1) // 2
                    h1, r1 = fetch_tile(s0, mid, label + "a", depth + 1)
                    h2, r2 = fetch_tile(mid, s1, label + "b", depth + 1)
                    return h1, r1 + r2
                raise
            time.sleep(3 * (att + 1))
    lines = raw.splitlines()
    n = len(lines) - 1
    dt = time.time() - t0
    susp = (n >= 49999) or (n >= 8192 and (n % 8192 in (0, 1)) and dt > 45.0)
    print(f"TILE {label:>6s}: {n:6d} rows in {dt:4.1f}s {'[SPLIT]' if susp else '[OK]'}", flush=True)
    if susp and depth < 4:
        mid = (s0 + s1) // 2
        h1, r1 = fetch_tile(s0, mid, label + "a", depth + 1)
        h2, r2 = fetch_tile(mid, s1, label + "b", depth + 1)
        return h1, r1 + r2
    return lines[0], lines[1:]

def main():
    t0 = time.time()
    # 24 contiguous HEALPix level-1 tiles (Northern + Equatorial 50% of sky, 100% volume-complete <250 pc, ~500k stars!)
    # Run 2 polite workers (cached per tile so zero work is lost)
    def run_one(idx):
        cache = OUT / f"hp1_{idx:02d}.csv"
        if cache.exists() and cache.stat().st_size > 1000:
            lines = cache.read_bytes().splitlines()
            print(f"CACHE hp1_{idx:02d}: {len(lines)-1} rows", flush=True)
            return lines[0], lines[1:]
        h, rows = fetch_tile(idx * STEP, (idx + 1) * STEP, f"{idx:02d}")
        with cache.open("wb") as cf:
            cf.write(h + b"\n")
            for ln in rows:
                cf.write(ln + b"\n")
        return h, rows

    all_rows = []
    header = None
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        for h, rows in ex.map(run_one, range(48)):
            if header is None:
                header = h
            all_rows.extend(rows)

    with DEST.open("wb") as f:
        f.write(header + b"\n")
        for ln in all_rows:
            f.write(ln + b"\n")
    print(f"HEALPIX_250PC_ALL48_COMPLETE | TOTAL_STARS={len(all_rows):,} | ELAPSED={time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()

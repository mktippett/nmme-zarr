#!/usr/bin/env python
"""
update_archive.py — monthly update of an NMME zarr archive.

For each model:
  1. Check the local group for an interrupted append and trim any leftovers.
  2. Query IRIDL for the current S axes and find starts missing locally.
  3. Append missing starts to the zarr group, writing S last.
  4. Re-fetch the last 2 starts already in the store to absorb late-arriving
     members or IRIDL corrections. A fetch that would lose member-leads the
     store already holds (stale IRIDL cache) is not written.
  5. QA the touched starts for empty or constant fields and corrupt members
     (robust-z member-consistency check on the Niño-3.4 box; WARNING only,
     never masks).
  6. Stamp last_updated and re-consolidate store metadata so
     fingerprint-based downstream caches see the change.

Usage
-----
  mamba run -n pangeo-local python code/update_archive.py            # both stores, all models
  mamba run -n pangeo-local python code/update_archive.py --var sst  # sst only
  mamba run -n pangeo-local python code/update_archive.py --var sst tref  # explicit both
  mamba run -n pangeo-local python code/update_archive.py --models NCEP-CFSv2
  mamba run -n pangeo-local python code/update_archive.py --recheck-n 5
"""

import argparse
import logging
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import xarray as xr
import zarr

sys.path.insert(0, str(Path(__file__).parent))
from nmme_models import MODELS, MODEL_BY_GROUP, resolve_model, VARIABLES
from iridl_io import fetch_data_block, bust_url, open_dods

log = logging.getLogger(__name__)

REMOTE_S_TIMEOUT = 60   # s, per attempt, for the small S-axis requests
RECHECK_TAIL = 2   # number of latest starts to re-fetch even if present

# Member-consistency QA (see qa_member_consistency): a member is flagged when
# its Niño-3.4-box deviation from the ensemble median exceeds
# QA_Z_THRESH * max(1.4826 * MAD, QA_SCALE_FLOOR) at any lead.
QA_Z_THRESH = 6.0     # robust-z threshold
QA_SCALE_FLOOR = 0.15  # °C/K; floor on the member-spread scale so near-identical
                       # ensembles (lead 0) don't flag on numerical noise


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def get_remote_s(url: str) -> np.ndarray:
    """Return remote S coordinate as float32 array."""
    ds = open_dods(url, timeout=REMOTE_S_TIMEOUT)
    s = ds["S"].values.copy().astype(np.float32)
    ds.close()
    return s


def get_local_s(store_path: Path, group_name: str) -> np.ndarray:
    """Return the S coordinate stored in the local zarr group."""
    return _open_group(store_path, group_name, "r")["S"][:].astype(np.float32)


def _open_group(store_path: Path, group_name: str, mode: str) -> zarr.Group:
    """Open one model group, bypassing consolidated metadata.

    Consolidated metadata is only rewritten at the end of a write, so after an
    interrupted run it still shows the old array shapes. The group is opened by
    path because it carries its own consolidated copy, which indexing into the
    root group would pick up.
    """
    return zarr.open_group(str(store_path), path=group_name, mode=mode,
                           use_consolidated=False)


def _consolidate(store_path: Path, group_name: str) -> None:
    """Refresh both consolidated copies: the group's own, then the root's."""
    zarr.consolidate_metadata(str(store_path), path=group_name)
    zarr.consolidate_metadata(str(store_path))


def stamp_and_consolidate(store_path: Path, group_name: str) -> None:
    """Record that a group's data changed, and make the stamp visible.

    Downstream caches (e.g. nmme_enso's load_nino34_ssta) are keyed on
    last_updated, read through consolidated metadata. Every in-place write
    must end here, or they silently keep serving the old data.
    """
    grp = _open_group(store_path, group_name, "r+")
    grp.attrs["last_updated"] = datetime.now(timezone.utc).isoformat()
    _consolidate(store_path, group_name)


def _s_index(s_axis: np.ndarray, sv: float) -> int:
    """Position of sv on an S axis by exact match; raises if absent."""
    hits = np.flatnonzero(s_axis == sv)
    if hits.size != 1:
        raise ValueError(f"S={sv} found {hits.size} times on the S axis")
    return int(hits[0])


def check_s_integrity(store_path: Path, m: dict) -> None:
    """Trim leftovers of an interrupted append; refuse any other damage.

    append_new_starts writes S last, so arrays longer than S hold only starts
    whose append never finished. They are trimmed and fetched again.
    """
    grp = _open_group(store_path, m["group"], "r+")
    n_s = grp["S"].shape[0]
    names = (m["var_name"], "T", "_filled")
    short = {k: grp[k].shape[0] for k in names if grp[k].shape[0] < n_s}
    if short:
        raise RuntimeError(f"[{m['group']}] arrays shorter than S ({n_s}): {short}. "
                           "Starts without data; repair the group by hand.")
    s = grp["S"][:]
    if not (np.diff(s) > 0).all():
        raise RuntimeError(f"[{m['group']}] S is not strictly increasing; "
                           "repair the group by hand.")
    extra = [k for k in names if grp[k].shape[0] > n_s]
    for k in extra:
        log.warning("[%s] Interrupted append: trimming %s from %d to %d starts.",
                    m["group"], k, grp[k].shape[0], n_s)
        grp[k].resize((n_s, *grp[k].shape[1:]))
    if extra:
        _consolidate(store_path, m["group"])


def _valid_fields(slab: np.ndarray) -> np.ndarray:
    """(M, L) mask of fields with real data, for a slab shaped (M, L, Y, X).

    An all-NaN field is absent; a spatially constant one is a fill value (0,
    or −273.15 after unit conversion), as served by a bad IRIDL cache entry.
    """
    da = xr.DataArray(slab, dims=["M", "L", "Y", "X"])
    return (da.max(["Y", "X"]) > da.min(["Y", "X"])).values


def fetch_start(m: dict, sv: float, s_hind: np.ndarray, s_fcst: np.ndarray,
                s_all_remote: np.ndarray, M_max: int) -> np.ndarray | None:
    """Fetch one start as a NaN-padded (M, L, Y, X) slab in store units.

    Returns None if the start is on none of the model's remote S axes.
    """
    if m["combined"]:
        streams = [(m["f_url"], s_all_remote, m["M_fcst"])]
    else:
        streams = [(m["h_url"], s_hind, m["M_hind"]),
                   (m["f_url"], s_fcst, m["M_fcst"])]
    streams = [st for st in streams if np.isin(sv, st[1])]
    if not streams:
        return None

    slab = np.full((M_max, m["L_max"], 181, 360), np.nan, dtype=np.float32)
    for url, s_axis, n_mem in streams:
        pos = _s_index(s_axis, sv)
        data = fetch_data_block(url, m["var_src"], pos, pos + 1, n_mem)[0]
        slab[:n_mem] = data[0]
    if m["k_offset"]:
        slab -= 273.15
    return slab


def _patch_calendar(store_path: Path, group_name: str) -> None:
    """Fix calendar='360' → '360_day' in S and T metadata (cftime rejects '360')."""
    grp = _open_group(store_path, group_name, "r+")
    for arr_name in ("S", "T"):
        if arr_name not in grp:
            continue
        attrs = dict(grp[arr_name].attrs)
        if attrs.get("calendar") == "360":
            attrs["calendar"] = "360_day"
            grp[arr_name].attrs.update(attrs)


def append_new_starts(store_path: Path, m: dict, new_s: np.ndarray,
                      s_hind: np.ndarray, s_fcst: np.ndarray,
                      s_all_remote: np.ndarray, M_max: int) -> None:
    """Fetch new S values and append them to the zarr group.

    Writes the zarr arrays directly, S last: a start becomes visible only once
    its data is in place. (xarray's to_zarr(append_dim=) writes S first, so an
    interrupted append would leave starts that look present but are empty.)
    """
    slab = np.stack([fetch_start(m, sv, s_hind, s_fcst, s_all_remote, M_max)
                     for sv in new_s])

    # Older stores carry calendar='360', which cftime rejects.
    _patch_calendar(store_path, m["group"])

    log.info("[%s] Appending %d new S values ...", m["group"], len(new_s))
    grp = _open_group(store_path, m["group"], "r+")
    n_old = grp["S"].shape[0]
    n_tot = n_old + len(new_s)
    T_new = new_s[:, None] + grp["L"][:][None, :]
    for name, values in ((m["var_name"], slab),
                         ("T", T_new),
                         ("_filled", np.ones(len(new_s), dtype=np.uint8)),
                         ("S", new_s)):                      # S must stay last
        arr = grp[name]
        arr.resize((n_tot, *arr.shape[1:]))
        arr[n_old:n_tot] = values.astype(arr.dtype)
    stamp_and_consolidate(store_path, m["group"])


def refetch_starts(store_path: Path, m: dict, s_values: np.ndarray,
                   local_s: np.ndarray, s_hind: np.ndarray,
                   s_fcst: np.ndarray, s_all_remote: np.ndarray,
                   M_max: int, accept_loss: bool = False) -> None:
    """Re-fetch the given starts (S values) and overwrite them in the store.

    The local copy is kept, with a warning, when the start is missing from the
    remote S axis or when the fetch lacks member-leads the store already
    holds: both are symptoms of a stale IRIDL cache entry. accept_loss=True
    overrides the second check, for data IRIDL has deliberately withdrawn.
    """
    arr = _open_group(store_path, m["group"], "r+")[m["var_name"]]
    wrote = False
    try:
        for sv in s_values:
            local_pos = _s_index(local_s, sv)
            slab = fetch_start(m, sv, s_hind, s_fcst, s_all_remote, M_max)
            if slab is None:
                log.warning("[%s] %s is not on the remote S axis (stale IRIDL "
                            "cache?); keeping the local copy. Try --bust-cache.",
                            m["group"], _s_label(sv))
                continue
            lost = _valid_fields(arr[local_pos]) & ~_valid_fields(slab)
            if lost.any() and not accept_loss:
                log.warning("[%s] %s: fetch lacks %d member-lead field(s) the store "
                            "already has (members %s); keeping the local copy. Try "
                            "--bust-cache; if IRIDL really withdrew them, use "
                            "--accept-loss.", m["group"], _s_label(sv),
                            int(lost.sum()),
                            (np.flatnonzero(lost.any(axis=1)) + 1).tolist())
                continue
            wrote = True
            arr[local_pos:local_pos + 1] = slab[None]
            log.info("[%s] Re-fetched S index %d (value %.1f).",
                     m["group"], local_pos, sv)
    finally:
        # Also on failure partway: starts already overwritten have changed.
        if wrote:
            stamp_and_consolidate(store_path, m["group"])


def _s_label(sv: float) -> str:
    """'YYYY-MM' label for an S value (months since 1960-01, 360-day)."""
    return f"{1960 + int(sv) // 12}-{int(sv) % 12 + 1:02d}"


def qa_member_consistency(store_path: Path, m: dict,
                          s_checked: np.ndarray) -> int:
    """Flag ensemble members inconsistent with their ensemble (corrupt-member QA).

    Motivated by two corrupt COLA-RSMAS-CESM1 members delivered by IRIDL
    (2026-03 M=5: +2.8 °C hot at lead 0; 2026-07 M=1: correct at lead 0,
    then ~3 °C below the ensemble at leads 2-8). Members share the observed
    initial state and monthly Niño-3.4 cannot jump by multiple °C, so a
    member far outside its own ensemble is corrupt, not extreme weather.

    For each checked start, the cos-lat-weighted Niño-3.4 box average
    (X∈[190,240], Y∈[−5,5] — same box as sanity_check.n34_average) is
    computed per (member, lead) and compared to the ensemble median at that
    lead. A member is flagged when its |deviation| exceeds
    QA_Z_THRESH * max(1.4826 * MAD, QA_SCALE_FLOOR). The MAD-based scale
    self-calibrates across leads and ensemble designs: at lead 0 the member
    spread is tiny, so a corrupt member stands out at huge z; at long leads
    (and for lagged ensembles like NCEP-CFSv2 / NASA-GEOSS2S, whose members
    legitimately disagree at nominal lead 0 during rapid transitions) the
    spread — and hence the tolerance — is larger. This is why a fixed
    lead-0 threshold is not used: it would false-alarm on lagged ensembles
    and would have missed the 2026-07 case entirely.

    Flags are WARNINGs only — the data is never masked or modified. A flag
    means: verify the member against IRIDL directly and, if confirmed,
    report upstream to the data provider; once IRIDL serves corrected data,
    repair with --recheck-n covering the affected start.

    Before that test, fields that are empty or spatially constant (fill) over
    the box are reported: a uniformly bad start agrees with its own median, so
    the robust z cannot see it.

    Returns the number of flagged (start, member) pairs plus the number of
    starts that are empty or hold constant fields.
    """
    if len(s_checked) == 0:
        return 0
    ds = xr.open_zarr(str(store_path), group=m["group"], decode_times=False)
    x = (ds[m["var_name"]].sel(S=np.sort(s_checked)).sortby("Y")
         .sel(X=slice(190, 240), Y=slice(-5, 5)).load())
    box = x.weighted(np.cos(np.deg2rad(x.Y))).mean(["X", "Y"])   # (S, M, L)

    n_bad = 0
    empty = x.isnull().all(["M", "L", "Y", "X"])
    n_const = (x.max(["X", "Y"]) == x.min(["X", "Y"])).sum(["M", "L"])
    for sv in x.S.values:
        if bool(empty.sel(S=sv)):
            n_bad += 1
            log.warning("[%s] QA: start %s has no data (all NaN).",
                        m["group"], _s_label(float(sv)))
        elif int(n_const.sel(S=sv)):
            n_bad += 1
            log.warning("[%s] QA: start %s has %d constant member-lead field(s) — "
                        "likely fill from a stale IRIDL cache; re-fetch with "
                        "--bust-cache.", m["group"], _s_label(float(sv)),
                        int(n_const.sel(S=sv)))

    med = box.median("M")
    mad = np.abs(box - med).median("M")
    scale = np.maximum(1.4826 * mad, QA_SCALE_FLOOR)
    dev = box - med
    flagged = (np.abs(dev) > QA_Z_THRESH * scale)      # (S, M, L)

    n_flags = 0
    flagged_sm = flagged.any("L")
    for i_s, i_m in np.argwhere(flagged_sm.values):
        n_flags += 1
        d = dev.isel(S=i_s, M=i_m)
        leads = d.L.values[flagged.isel(S=i_s, M=i_m).values]
        worst = float(d.isel(L=int(np.abs(d).argmax("L"))))
        log.warning(
            "[%s] QA: member M=%d, start %s deviates from the ensemble "
            "median by up to %+.2f at leads %s — possible corrupt member "
            "as delivered by IRIDL; verify upstream, do not mask downstream.",
            m["group"], int(box.M.values[i_m]),
            _s_label(float(box.S.values[i_s])), worst,
            np.round(leads, 1).tolist(),
        )
    if n_flags:
        log.warning("[%s] QA: %d member-consistency flag(s) on %d checked start(s).",
                    m["group"], n_flags, len(s_checked))
    elif not n_bad:
        log.info("[%s] QA: member consistency OK on %d checked start(s).",
                 m["group"], len(s_checked))
    return n_flags + n_bad


# ---------------------------------------------------------------------------
# Per-model update
# ---------------------------------------------------------------------------

def update_model(store_path: Path, m: dict, recheck_n: int = RECHECK_TAIL,
                 bust_cache: bool = False, accept_loss: bool = False) -> None:
    log.info("=== %s ===", m["group"])

    if bust_cache:
        token = str(int(time.time()))
        m = dict(m)
        for key in ("h_url", "f_url"):
            if m.get(key):
                m[key] = bust_url(m[key], token)
        log.info("[%s] Cache-busting this run with token %s", m["group"], token)

    check_s_integrity(store_path, m)

    # --- remote S ---
    if m["combined"]:
        s_all_remote = get_remote_s(m["f_url"])
        s_hind = s_all_remote
        s_fcst = np.array([], dtype=np.float32)
    else:
        s_hind = get_remote_s(m["h_url"])
        s_fcst = get_remote_s(m["f_url"])
        s_all_remote = np.union1d(s_hind, s_fcst)

    # --- local S ---
    local_s = get_local_s(store_path, m["group"])
    new_s = np.setdiff1d(s_all_remote, local_s)

    log.info("[%s] Remote S: %d  Local S: %d  New S: %d",
             m["group"], len(s_all_remote), len(local_s), len(new_s))

    gone = np.setdiff1d(local_s, s_all_remote)
    if gone.size:
        log.warning("[%s] Remote S lacks %d local start(s): %s — likely a stale "
                    "IRIDL cache; rerun with --bust-cache.",
                    m["group"], gone.size, [_s_label(sv) for sv in gone])

    # S is append-only: a start published after a later one cannot be inserted.
    late = new_s[new_s < local_s[-1]]
    if late.size:
        log.error("[%s] Start(s) %s appeared upstream after %s was archived and "
                  "cannot be appended in order; skipped. Rebuild the group to "
                  "include them.", m["group"], [_s_label(sv) for sv in late],
                  _s_label(local_s[-1]))
        new_s = new_s[new_s > local_s[-1]]

    M_max = max(m["M_hind"], m["M_fcst"])

    if len(new_s) > 0:
        append_new_starts(store_path, m, new_s, s_hind, s_fcst,
                          s_all_remote, M_max)
        # Re-read local_s to include the newly appended
        local_s = get_local_s(store_path, m["group"])

    tail = local_s[max(len(local_s) - recheck_n, 0):]   # empty for recheck_n=0
    refetch_starts(store_path, m, tail, local_s, s_hind, s_fcst, s_all_remote,
                   M_max, accept_loss=accept_loss)

    # QA every start touched this run (new appends + rechecked tail)
    qa_member_consistency(store_path, m, np.union1d(new_s, tail))

    stamp_and_consolidate(store_path, m["group"])
    log.info("[%s] Update complete.", m["group"])


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def _nonneg_int(text: str) -> int:
    n = int(text)
    if n < 0:
        raise argparse.ArgumentTypeError("must be 0 or greater")
    return n


def main():
    parser = argparse.ArgumentParser(description="Monthly update of NMME zarr archive")
    parser.add_argument("--var", nargs="+", default=list(VARIABLES),
                        choices=list(VARIABLES),
                        help="Variable(s) to update (default: all)")
    parser.add_argument("--models", nargs="*", default=None)
    parser.add_argument("--store", default=None,
                        help="Path to zarr store; only valid when a single --var is given")
    parser.add_argument("--recheck-n", type=_nonneg_int, default=RECHECK_TAIL,
                        help="Number of tail starts to re-fetch (default: %(default)s)")
    parser.add_argument("--bust-cache", action="store_true",
                        help="Append a fresh per-run cache-busting token to IRIDL URLs, "
                             "bypassing stale Squid cache entries (use if Remote S looks "
                             "stuck below the count shown on the IRIDL data page)")
    parser.add_argument("--accept-loss", action="store_true",
                        help="Let a re-fetch overwrite a start even if it has fewer "
                             "member-leads than the store (only for data IRIDL has "
                             "deliberately withdrawn)")
    parser.add_argument("--log-level", default="INFO")
    args = parser.parse_args()

    if args.store and len(args.var) > 1:
        log.error("--store can only be used when a single --var is specified.")
        sys.exit(1)

    logging.basicConfig(
        level=getattr(logging, args.log_level.upper()),
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
    )

    selected = args.models if args.models else [m["group"] for m in MODELS]
    for group_name in selected:
        if group_name not in MODEL_BY_GROUP:
            log.error("Unknown model group: %s", group_name)
            sys.exit(1)

    failed = []
    for var in args.var:
        store_path = Path(args.store) if args.store else VARIABLES[var]["default_store"]
        if not store_path.exists():
            log.error("Store not found: %s  Run build_archive.py first.", store_path)
            sys.exit(1)
        log.info("===== Updating %s store =====", var)
        for group_name in selected:
            try:
                update_model(store_path, resolve_model(group_name, var),
                             recheck_n=args.recheck_n, bust_cache=args.bust_cache,
                             accept_loss=args.accept_loss)
            except Exception:
                log.exception("[%s] %s update failed; continuing with the next model.",
                              group_name, var)
                failed.append(f"{group_name} ({var})")

    if failed:
        log.error("%d update(s) failed: %s", len(failed), ", ".join(failed))
        sys.exit(1)


if __name__ == "__main__":
    main()

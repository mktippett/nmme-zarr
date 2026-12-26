# Spec: update_archive.py

## 1. Purpose

Incrementally update an existing NMME zarr archive (built by
`build_archive.py`) to include new monthly forecasts issued since the last
update, and to refresh the most recent two starts in case IRIDL has revised
them (late-arriving members, corrections). By default updates **both** stores
(`sst` and `tref`); pass `--var sst` or `--var tref` to restrict to one.
Each variable has its own independent store.

## 2. Inputs

| Source | Details |
|--------|---------|
| IRIDL OPeNDAP dods endpoints | Same URLs as `build_archive.py`. Used to retrieve current S coordinates and new data. |
| `data/nmme_sst.zarr`, `data/nmme_tref.zarr` | Existing zarr stores (both updated by default). Must already have all model groups. |
| `nmme_models.py` | Model config via `resolve_model(group, var)` (same as build). |

## 3. Outputs

| Change | Description |
|--------|-------------|
| Appended S slices | New start times appended to each model group by direct zarr writes, `S` last. |
| Overwritten tail | Last 2 S indices overwritten in-place (zarr region write), unless the fetch would lose data the store already holds (§4 step 5). |
| QA warnings | `qa_member_consistency` WARNINGs for members inconsistent with their ensemble, and for empty starts or constant fields, on the touched starts (log only — data never modified). |
| `last_updated` attr | Updated per-group. |
| Consolidated metadata | Both copies (the group's own `zarr.json` and the root's) re-consolidated after every write, so consolidated-metadata readers see the run's changes. |
| Exit status | 1 if any model/variable failed; the failures are listed at the end of the log. |

## 4. Algorithm

For each model:

0. **Optional cache-bust** (`--bust-cache`): if set, generate one token per
   model per run (`str(int(time.time()))`) and rewrite `h_url`/`f_url` via
   `bust_url()` (in `iridl_io.py`), which inserts a fresh `/<token>/pop/`
   segment before the trailing `/dods`. This token is stacked on top of any
   static bust segment already baked into the URL by `nmme_models.py`
   (`_TREF_HIND_BUST` etc.) and is used consistently for the remote-S probe
   and all subsequent data fetches in that model's run.
   Then `check_s_integrity`: arrays longer than `S` are leftovers of an
   interrupted append and are trimmed to `len(S)`; an array shorter than `S`,
   or an `S` that is not strictly increasing, raises an error.
1. **Retrieve remote S** from IRIDL (`get_remote_s`, with retries).
2. **Retrieve local S**, bypassing consolidated metadata.
3. **New starts** = `setdiff1d(remote_S, local_S)`. Local starts absent from
   the remote axis are logged as a WARNING (likely stale cache). New starts
   earlier than the last local start are logged as an ERROR and skipped.
4. If new starts exist:
   - For each new S value, determine which stream (H or F) it belongs to
     via `np.isin`.
   - Fetch one start at a time (`fetch_start`), locating it on the remote axis
     by exact match, into a NaN-padded slab `(M_max, L, 181, 360)`.
   - Subtract 273.15 if `k_offset`.
   - Resize and write the arrays directly in the order data, `T` (= S + L),
     `_filled`, `S`. `S` last makes it the commit marker: a start is visible
     only once its data is written.
5. **Recheck tail**: for the last `RECHECK_TAIL=2` starts in the local store
   (after any append), re-fetch and overwrite in-place via direct zarr array
   indexing `group[m["var_name"]][local_pos:local_pos+1] = slab`.
   This lives in `refetch_starts(store, m, s_values, …)`, which
   `cfsv2_completeness.py` reuses for arbitrary starts. `--recheck-n 0`
   rechecks nothing. The local copy is kept, with a WARNING, when
   - the start is on none of the remote S axes; or
   - any member-lead field is valid locally but not in the fetch, where valid
     means `max(Y,X) > min(Y,X)` (neither all NaN nor spatially constant).
     `--accept-loss` overrides this second rule only.
6. **Member-consistency QA** on every start touched this run (new appends ∪
   rechecked tail): compute the cos-lat-weighted Niño-3.4 box average
   (X∈[190,240], Y∈[−5,5], same box as `sanity_check.n34_average`) per
   (member, lead) from the *local store after writing*, and flag any member
   whose |deviation from the ensemble median| exceeds
   `QA_Z_THRESH * max(1.4826 * MAD, QA_SCALE_FLOOR)` at any lead. WARNING
   log only — flagged data is never masked or modified (fix-at-source
   discipline: verify against IRIDL, report upstream, repair later with
   `--recheck-n`). Before the robust z, warn for each checked start that is
   all NaN over the box, or that has member-lead fields constant over it.
7. Update `last_updated` and re-consolidate group and root metadata
   (`stamp_and_consolidate`; also called after an append and after any
   overwrite, even if the re-fetch fails partway), so consolidated-metadata readers — in
   particular fingerprint-based downstream caches such as nmme_enso's
   `load_nino34_ssta` — see this run's writes.

## 5. Constants & Scientific Rationale

| Name | Value | Why |
|------|-------|-----|
| `RECHECK_TAIL` | 2 (default) | IRIDL sometimes updates the most recent 1–2 months as new members arrive. Override with `--recheck-n N` when more starts had partial members at build time. |
| Timeout, retries, backoff (data) | Same as build | Same rationale. |
| `REMOTE_S_TIMEOUT` | 60 s per attempt | Limit the earlier code intended but never enforced (see log 2026-12-25); S-axis requests are small. |
| Cache-bust token | `str(int(time.time()))` per model per run, only when `--bust-cache` set | Needs to be unique per run (unlike the static `_TREF_*_BUST`/`_SST_*_BUST` constants in `nmme_models.py`, which bust the cache once and then become stale cache keys themselves once Squid has seen that exact URL). Wall-clock time is a convenient, always-fresh, human-debuggable token; the numeric value has no semantic meaning to IRIDL. |
| `QA_Z_THRESH` | 6.0 | Robust-z threshold for the member-consistency QA. Calibrated against the two known corrupt CESM1 members (z ≈ 13–56, flagged) vs. the largest legitimate deviations found in a full-store lead-0 scan — lagged-ensemble init-date spread (CFSv2/GEOSS2S, up to ~1.4 °C at lead 0 with correspondingly larger MAD) and long-lead ensemble divergence (both pass at z < 6). |
| `QA_SCALE_FLOOR` | 0.15 °C | Floor on the MAD-based spread scale. At lead 0 non-lagged ensembles are near-identical (median lead-0 member range 0.12–0.38 °C across models), so an unfloored MAD would flag numerical noise; the floor sets the minimum flaggable deviation to `6 × 0.15 = 0.9 °C`, comfortably above real lead-0 agreement and below the ≥ 2.8 °C corrupt cases. |
| QA region | Niño-3.4 box (X∈[190,240], Y∈[−5,5]) | Cheap scalar per (member, lead), sensitive to the tropical-Pacific field this archive exists to serve; same box as `sanity_check.n34_average`. Applied to whichever variable is being updated (the check compares differences, so the °C/K offset distinction doesn't matter). |

## 6. Edge Cases & Error Handling

- **No new starts**: only the tail recheck runs. The script exits normally.
- **New model added to IRIDL** (model retired/added): if a group is missing
  from the local store, `update_archive.py` will fail cleanly with an error.
  Run `build_archive.py --models <new_group>` first.
- **Remote S shorter than local S**: rare (IRIDL retraction). The script
  only appends; it does not delete local starts. Logs a warning, and those
  starts are never overwritten by the tail recheck.
- **Stale cache on a recheck**: a plain run can be served an older copy of a
  start already repaired or added with `--bust-cache`. The keep-local rules in
  §4 step 5 prevent it from replacing good data. A stale copy with the same
  member-leads but older values is not detectable this way.
- **Data withdrawn upstream**: if IRIDL removes a corrupt member instead of
  correcting it, the recheck keeps the local copy; use `--accept-loss` after
  verifying the withdrawal.
- **Constant fields**: tested as "spatially constant", not "zero", because
  CanSIPS sst is converted from K and an all-zero field becomes −273.15.
- **Start published out of order**: `S` is append-only, so a start appearing
  after a later one was archived is skipped with an ERROR on every run;
  including it means rebuilding the group.
- **Interrupted append**: `to_zarr(append_dim=)` was observed to write `S`
  first (xarray 2026.4.0), so a killed run could leave starts that look
  present but are empty. Hence the direct writes with `S` last. Group metadata
  is opened by path with `use_consolidated=False`, because each group carries
  its own consolidated copy that still shows the old shapes after a crash.
- **One model fails**: logged with traceback; the remaining models and
  variables still run and the script exits 1.
- **Append creates partial chunk**: zarr handles trailing partial chunks
  correctly; no special treatment needed.
- **T coordinate on append**: the appended Dataset includes `T[S, L] = S + L`
  so the T array stays consistent without rewriting old data.
- **Stale Squid cache (`Remote S` stuck below IRIDL's page count)**: IRIDL's
  Squid proxy caches on exact URL text, including any static `/pop/`
  bust segment baked into `nmme_models.py`. Once that exact busted URL has
  been requested, it too becomes a stale cache key — the symptom recurs on
  any model/variable, not just the ones previously documented in the
  project CLAUDE.md (NCEP-CFSv2 sst, tref zero-fills). Confirmed on
  2026-07-07 for NASA-GEOSS2S tref: the plain run reported `Remote S: 545`
  (matching local, so "nothing new") while IRIDL's own data-selection page
  showed a forecast start through 1 Jul 2026. Re-running with `--bust-cache`
  immediately picked up the missing start (`Remote S: 546`). Diagnostic: compare
  the script's `Remote S` count against the IRIDL variable's data-selection
  HTML page (not just `dds_dims()`, which is served through the same cache).
  Fix: rerun the affected model(s) with `--bust-cache`; no code constant
  needs to be hand-incremented. Recurrence confirmed 2026-08-05, this time
  on NASA-GEOSS2S **sst** (whose URLs carry no static bust segment at all):
  cached `.dds` reported `S = 114` (through 1 Jul 2026), cache-busted
  reported `S = 115` (through 1 Aug 2026), so the run logged `New S: 0` and
  appended nothing. The August init was missing from every downstream
  nmme_enso plume until the model was re-run with `--bust-cache`.
- **A start exists on the remote `S` axis but its data is empty**: distinct
  from the stale-cache symptom above — here cached and cache-busted requests
  *agree* on the `S` count, and the start is simply not populated yet.
  GFDL-SPEAR is the standing example: GFDL posts SPEAR only periodically
  (roughly every second or third month since mid-2025), so IRIDL exposes an
  `S` value ahead of the data. Such starts are written as **all-NaN
  placeholders**, deliberately: `S` is an append dimension, so a start
  skipped at write time could never be inserted in order afterwards — the
  placeholder must be written when the `S` value first appears, or the slot
  is lost permanently.
- **Backfilling an empty start is manual, by design** (decided 2026-08-05).
  There is no automatic NaN-scanning backfill pass: when data appears
  upstream, re-fetch by hand with `--models <MODEL> --recheck-n <N>`,
  choosing `N` large enough to reach back over the gap. The recheck
  re-fetches the last `N` starts and overwrites each unless that would lose
  data, so this fills NaNs without touching the `S` axis. Rejected alternatives: a per-run backfill scan (rechecks that
  are almost always wasted, since SPEAR's older gaps have not filled in
  over a year and are likely permanent) and a known-permanent-gaps skip list
  (would freeze a merely-late gap into a declared-absent one). Trade-off
  accepted: a gap that fills upstream stays NaN locally until someone
  notices — which is what the downstream banner in the next bullet is for.
- **Downstream visibility**: nmme_enso's `config.load_nino34_ssta` prints
  any *interior* all-NaN starts (all-NaN and between that model's own first
  and last valid start) in its load banner, on both its cache-hit and
  recompute paths. This is how an empty start surfaces at analysis time
  without reading update logs. Analysis scripts report these gaps and never
  mask them, per that project's fix-the-source rule.
- **Why the QA is a robust z at every lead, not a fixed lead-0 threshold**:
  the two motivating corrupt members (see Synchronization Log 2026-07-07)
  had opposite signatures — one was +2.8 °C wrong *at* lead 0, the other was
  correct at lead 0 and ~3 °C wrong only at leads 2–8. A fixed lead-0
  threshold misses the second entirely, and any fixed all-lead threshold
  either false-alarms on legitimate long-lead ensemble divergence (±1.5–2.5 °C
  from the median is normal at lead ~10 during ENSO events) or on
  lagged-ensemble models (NCEP-CFSv2 is 4 members × 6 init dates; NASA-GEOSS2S
  similar — their members legitimately disagree by >1 °C at nominal lead 0
  during rapid SST transitions, in coherent blocks by init date). The
  MAD-based scale absorbs both: wherever legitimate spread is large, the
  tolerance is large.
- **QA flags are advisory, never corrective**: per the project's
  fix-at-source discipline, a flag means "verify this member against IRIDL
  and report upstream if confirmed" — the store keeps exactly what IRIDL
  delivered so the defect stays visible and reportable.
- **Consolidated-metadata staleness (fixed 2026-07-07)**: xarray's `to_zarr`
  re-consolidates root metadata on append, but a recheck-only run (raw zarr
  region writes + the attrs stamp) previously did not. Readers that open the
  store through consolidated metadata — including nmme_enso's
  `_store_fingerprint`, which keys its expensive-load cache on `last_updated`
  — saw a stale stamp, so a recheck that repaired data *without* appending
  new starts would not invalidate downstream caches (silent stale-data
  hazard). `update_model` now ends with `zarr.consolidate_metadata()`
  unconditionally. (zarr emits a `ZarrUserWarning` that consolidated
  metadata is not part of the v3 spec — expected, harmless, and pre-existing:
  the stores have carried consolidated metadata since they were built with
  xarray.)
- **xarray/zarr version skew**: `ds_new.to_zarr(..., mode="a", append_dim="S")`
  opens existing store variables (`open_store_variable`) as part of the
  append, which decodes `_FillValue` against the array's zarr dtype metadata.
  Under `zarr>=3.2`, that metadata is a `ZDType` object (e.g. `Float32(...)`)
  with no `.value` attribute; xarray releases older than the zarr 3.2 dtype
  refactor raise `AttributeError: 'Float32' object has no attribute 'value'`
  on every read/write of the store, not just appends. Requires a matched
  xarray/zarr pair (verified: `xarray 2026.4.0` + `zarr 3.2.1` in
  `pangeo-local`). Not an IRIDL issue.

### Open item (2026-12-25)

The rewritten append and recheck have not yet written to the real stores.
**Decision at the January 2027 update:** run one small model first (e.g.
`--var sst --models COLA-RSMAS-CCSM4`), check that the new start opens and
nmme_enso sees the new `last_updated`, then run the rest or fix first.

## 7. Synchronization Log

| Date | Code change | Spec updated |
|------|-------------|-------------|
| 2026-04-06 | Initial implementation | 2026-04-06 |
| 2026-04-06 | zarr v3 fixes: `ZstdCodec`, `compressors=[...]`, `mode='a'` for `append_dim`; `--recheck-n N` CLI argument added | 2026-04-06 |
| 2026-04-22 | Parameterised for multiple variables: `--var {sst,tref}` CLI flag; `resolve_model` replaces direct `MODEL_BY_GROUP` lookup; `m["var_name"]`/`m["var_attrs"]` replace hardcoded `"sst"` literals; `fetch_sst_block` renamed `fetch_data_block` | 2026-04-22 |
| 2026-05-05 | Removed `encoding` argument entirely from `append_new_starts`; xarray raises `ValueError` if encoding is supplied for any variable that already exists in the store during append | 2026-05-05 |
| 2026-05-05 | Added `_patch_calendar()` helper; xarray also reads existing S/T metadata during append validation and cftime rejects `calendar='360'` (requires `'360_day'`); patch fixes the store in-place before each append | 2026-05-05 |
| 2026-05-30 | `--var` changed to `nargs="+"` defaulting to all variables; bare invocation now updates both `sst` and `tref` stores; `--store` now errors if multiple vars are selected | 2026-05-30 |
| 2026-07-03 | Switched documented environment from `pangeo-2025` to `pangeo-local` (usage docstring, README) after `pangeo-2025`'s unpinned `zarr>=3` drifted to 3.2.1 while its `xarray` (2025.3.1) did not, breaking all reads/writes to zarr-format-3 stores; documented as an edge case above | 2026-07-03 |
| 2026-07-07 | Added `--bust-cache` CLI flag and `bust_url()` helper (`iridl_io.py`); generates a fresh timestamp token per model per run to bypass stale Squid cache entries, generalizing the previously model-specific static-constant workaround | 2026-07-07 |
| 2026-07-07 | Added `qa_member_consistency()` (robust-z member-consistency QA on the Niño-3.4 box, run on every start touched per model; `QA_Z_THRESH=6.0`, `QA_SCALE_FLOOR=0.15`; WARNING-only). Motivated by two corrupt COLA-RSMAS-CESM1 members delivered by IRIDL and confirmed unchanged under a cache-busted re-fetch (2026-03 M=5: +2.79 °C at leads 0.5–3.5; 2026-07 M=1: −3.04 °C at leads 1.5–8.5); both flagged by the new QA, reported upstream by MKT. | 2026-07-07 |
| 2026-07-07 | `update_model` now ends with `zarr.consolidate_metadata()`; previously a recheck-only run never refreshed root consolidated metadata, so fingerprint-based downstream caches (nmme_enso `load_nino34_ssta`) saw a stale `last_updated` and would not invalidate after an in-place data repair. Verified end-to-end: nmme_enso's `_store_fingerprint` sees the new stamp immediately after a recheck-only run. | 2026-07-07 |
| 2026-08-05 | **No code change** — documentation only, recording two source-data conditions hit this session. (a) The stale-Squid stale-`S`-axis symptom recurred on NASA-GEOSS2S sst (cached `S = 114` vs. busted `S = 115`), causing a silent `New S: 0` no-op; fixed by re-running with the existing `--bust-cache`. (b) Decided that empty-but-listed starts stay as all-NaN placeholders with **manual** backfill via `--models <M> --recheck-n <N>`, rejecting an automatic per-run backfill scan and a known-gaps skip list. Both written up in §6 Edge Cases and in `README.md` (Monthly update commands + Data Quality Notes), including the standing GFDL-SPEAR gap list. | 2026-08-05 |
| 2026-10-13 | Refactor only, no behavior change: per-start re-fetch factored out of `recheck_tail` into `refetch_starts()` (reused by the new `cfsv2_completeness.py`); its log line changed from "Rechecked tail S index" to "Re-fetched S index". | 2026-10-13 |
| 2026-12-25 | Fixes from a code review. Recheck keeps the local copy when the start is missing remotely or the fetch lacks fields the store has (`--accept-loss` overrides the latter); append writes zarr arrays directly with `S` last, and `check_s_integrity` trims interrupted appends; out-of-order starts skipped; QA reports empty and constant fields; `--recheck-n 0` no longer re-fetches everything; S-axis reads retry; per-model failures no longer stop the run; `recheck_tail` removed (folded into `update_model`); network timeouts now take effect (`netCDF4.default_timeout` was a no-op). Tested on synthetic stores and by read-only comparison with IRIDL; not yet by a full update of the real stores. | 2026-12-25 |

---

## Verification snippet

```python
# Run immediately after update_archive.py on an already-complete store.
# Should report zero new starts and identical tail after recheck.
import zarr, numpy as np

store = "data/nmme_sst.zarr"
root = zarr.open_group(store, mode="r")

for group_name in root.group_keys():
    g = root[group_name]
    local_s = g["S"][:]
    print(f"{group_name}: {len(local_s)} starts, "
          f"last S = {local_s[-1]:.1f}, "
          f"last_updated = {g.attrs.get('last_updated', 'n/a')}")

# Manual check: open one model and confirm SST is not all-NaN for recent starts
import xarray as xr
ds = xr.open_zarr(store, group="NCEP-CFSv2")
recent = ds.sst.isel(S=slice(-3, None), M=0, L=0)
assert not recent.isnull().all(), "Recent SST is all NaN — update may have failed"
print("Tail check passed.")
```

"""Independent check of a reference bundle, from Python only.

Recomputes a few things from inputs/ with plain numpy, following the conventions the
bundle README states, and compares with reference/. If the orientation of the
signals, the 1-based frames or the row key were wrong, these would fail.
"""
import hashlib
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

root = Path(sys.argv[1])
manifest = json.loads((root / "manifest.json").read_text())
thresholds = json.loads((root / "thresholds.json").read_text())
print("bundle", manifest["bundle_id"], "commit", manifest["freeze_ddm"]["commit"][:8])

failures = 0


def check(label, ok, detail=""):
    global failures
    failures += 0 if ok else 1
    print(f"  {'ok  ' if ok else 'FAIL'} {label} {detail}")


# 1. every file arrived whole
bad = 0
for entry in manifest["files"]:
    path = root / entry["path"]
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 24), b""):
            digest.update(block)
    bad += path.stat().st_size != entry["bytes"] or digest.hexdigest() != entry["sha256"]
check(f"{len(manifest['files'])} file hashes", bad == 0, f"{bad} bad")

reference = {(r["dataset"], r["stage"], r["name"]): r for r in manifest["reference"]}


def table(dataset, stage, name):
    return pd.read_parquet(root / reference[(dataset, stage, name)]["file"])


def matrix(dataset, name):
    with h5py.File(root / reference[(dataset, "extract_sm_from_bouts", name)]["file"]) as f:
        return f["values"][:], f["id"][:].astype(int)


for dataset, info in manifest["inputs"].items():
    print(dataset)
    bouts = pd.read_parquet(root / info["bouts"])
    with h5py.File(root / info["signals"]) as f:
        motion = f["motion_cache"][:]
        mindist = f["mindist_cache"][:]
        loom = f["loom_cache"][:]
        fly = f["fly"][:]

    check("bouts shape", len(bouts) == info["n_bouts"], str(bouts.shape))
    check("signals shape", motion.shape == (info["n_flies"], info["n_frames"]), str(motion.shape))
    check("fly numbers", np.array_equal(fly, np.arange(1, info["n_flies"] + 1)))
    check("loom channel is 0/1", set(np.unique(loom)) <= {0.0, 1.0})

    # every entry of the manifest has the shape it claims
    wrong = 0
    for key, r in reference.items():
        if key[0] != dataset:
            continue
        if r["file"].endswith(".parquet"):
            shape = pd.read_parquet(root / r["file"]).shape
        else:
            with h5py.File(root / r["file"]) as f:
                shape = f["values"].shape
        wrong += shape != (r["rows"], r["cols"])
    check("reference shapes", wrong == 0, f"{wrong} wrong")

    # bouts_formatting: le from the windows in thresholds.json
    formatted = table(dataset, "bouts_formatting", "default")
    ons = bouts["onsets_loomaligned"].to_numpy()
    sloom = bouts["sloom"].to_numpy()
    sl, fl = thresholds["le_window_sl"], thresholds["le_window_fl"]
    le = ((sloom == 25) & (ons >= sl[0]) & (ons <= sl[1])) | ((sloom == 50) & (ons >= fl[0]) & (ons <= fl[1]))
    check("le recomputed", np.array_equal(le, formatted["le"].to_numpy()), f"{le.sum()} bouts in the window")
    check("id is the row number", np.array_equal(formatted["id"].to_numpy(), np.arange(1, len(bouts) + 1)))

    freezes = table(dataset, "loom_evoked_freezes", "dur30_contact70")
    print(f"  {len(freezes)} freezes, {freezes['fly'].nunique()} flies, {int(freezes['is_censored'].sum())} censored")
    check("id unique", freezes["id"].is_unique)
    check("selection rules", bool((freezes["le"] == 1).all() and (freezes["frozen_start"] == 0).all()
                                  and freezes["nloom"].between(2, 20).all()
                                  and (freezes["durations"] >= 30).all()))

    # extract_sm_from_bouts, onsets: the row of each freeze against the signal itself
    values, ids = matrix(dataset, "motion_onsets")
    check("matrix rows follow the table", np.array_equal(ids, freezes["id"].to_numpy()))
    n_samples = thresholds["sm_window"] + 1
    check("window width", values.shape[1] == n_samples, f"{values.shape[1]} samples")
    expected = np.full(values.shape, np.nan)
    for row, (f_, o_) in enumerate(zip(freezes["fly"].astype(int), freezes["onsets"].astype(int))):
        chunk = motion[f_ - 1, o_ - 1:o_ - 1 + n_samples] / 10
        expected[row, :len(chunk)] = chunk
    check("motion window from signals", np.allclose(values, expected, rtol=0, atol=1e-12, equal_nan=True))

    # sm_1s and sm_2s from that matrix
    for name, n in (("sm_1s", 60), ("sm_2s", 120)):
        recomputed = np.nanmean(values[:, :n], axis=1)
        check(name, np.allclose(recomputed, freezes[name], rtol=0, atol=1e-9, equal_nan=True))

    # impose_contact_threshold: a small port of it, from the raw ends and mindist
    raw = bouts.iloc[freezes["id"].astype(int) - 1]
    cap = thresholds["obs_cap"]
    ending = np.empty(len(freezes))
    contact = np.zeros(len(freezes), dtype=bool)
    for row, (f_, o_, e_, d_) in enumerate(zip(raw["fly"].astype(int), raw["onsets"].astype(int),
                                               raw["ends"].astype(int), raw["durations"].astype(int))):
        end = min(e_, o_ + cap)
        span = mindist[f_ - 1, o_ - 1:end - 1][:cap]
        below = span < thresholds["contact_threshold"]
        contact[row] = below.any()
        ending[row] = max(np.argmax(below), 1) if contact[row] else min(d_, cap)
    check("censored_contacts", np.array_equal(contact, freezes["censored_contacts"].to_numpy()),
          f"{contact.sum()} contacts")
    check("ending_time", np.array_equal(ending, freezes["ending_time"].to_numpy()))
    check("duration_raw is the raw duration", np.array_equal(raw["durations"].to_numpy(), freezes["duration_raw"].to_numpy()))

    # sm over the observed freeze
    values, _ = matrix(dataset, "motion_onlyfreeze")
    check("sm from onlyfreeze", np.allclose(np.nanmean(values, axis=1), freezes["sm"], rtol=0, atol=1e-9, equal_nan=True))

    # survival: entry rule
    survival = table(dataset, "build_freeze_survival", "landmark30")
    kept = freezes[freezes["ending_time"] > 30]
    check("landmark rule", np.array_equal(kept["id"].to_numpy(), survival["id"].to_numpy()), f"{len(survival)} kept")

print("ALL OK" if failures == 0 else f"{failures} FAILED")
sys.exit(failures > 0)

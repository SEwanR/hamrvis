"""hamrvis study: the cross-write study averages of a bundle, for the viewer's Average tab.

Like jitter and verify it reads a finished bundle and stores one result in it (written back into
manifest.json) that the viewer shows. It is light: only the bundle's stored grain map and grain series
are read, never the raw run files, so it can be run on a bundle that is already reduced (no re-reduce).

It computes the study's averaged film -- for each component film a write stores (the whole grain: VAMPIRE's
grain:magnetisation, kept from its own series; each component that has its own grain series, e.g. a FePt
recording layer and a Top layer), the mean over the bundle's compatible HAMR writes of that write's final
film. A write's "rasterisation" is just its grain map read at the last grain frame: pixel = the grain it
holds, value = that grain's m_z |m| in that part's series -- for the first (recording) component, exactly
the values the down-track profile (jitter) reads, so the film's track band is the 2-D generalisation of the
1-D profile the Average tab already shows. Each part is one bundle-level array (study_film_<part>.f32, one
float per grain-map pixel, NaN where no magnetic atom); together they are a top-level "study_film" block in
the manifest (the grid geometry, the parts, which writes were averaged). `hamrvis reduce` calls the same
step (reduce.study_stage) after its jitter step, so a reduced bundle carries it without this command; the
command exists for a bundle that was reduced before this step existed -- or with --no-study.

The set of writes averaged is the same as the viewer's Average tab (docs/study-averaging.md): HAMR writes
with a write analysis and stored jitter, the same film (size, pixel pitch, bit length, track width, track
count, bits per track) -- and, for the film, a shared grain map, so the writes' pixels line up.
"""
import json
import os

import numpy as np

from . import __version__
from . import reduce as red


def _jblocks(e):
    j = e.get("jitter")
    if isinstance(j, list):
        return j
    return [j] if j else []


def study_writes(manifest):
    """The bundle's compatible HAMR writes, or None of there are fewer than two. The rule is the viewer's
    Average tab's (app.js studySet): a write is a hamr run with a write analysis and stored jitter that has a
    profile for every window; the writes must share the film (size, BL, TW, NPS, track count, bits/track)."""
    def ok(e):
        if not (e.get("hamr") and e.get("analysis")):
            return False
        j = _jblocks(e)
        return bool(j) and all(len(x.get("profiles") or []) > 0 for x in j)
    A = [e for e in manifest["runs"] if ok(e)]
    if len(A) < 2:
        return None
    h0 = A[0]["hamr"]
    def same(e):
        h = e["hamr"]
        return (e.get("size_nm") == A[0].get("size_nm") and h["BL"] == h0["BL"] and h["TW"] == h0["TW"]
                and h["NPS"] == h0["NPS"] and h["n_tracks"] == h0["n_tracks"]
                and h["bits_per_track"] == h0["bits_per_track"])
    if not all(same(e) for e in A[1:]):
        return None
    return A


def _film_writes(A):
    """The compatible writes that share an identical grain map (so the film's pixels line up), or None of there
    are fewer than two."""
    cand = [e for e in A if "grain_map" in e]
    if len(cand) < 2:
        return None
    def key(e):
        g = e["grain_map"]
        return (tuple(e["grains"]["id"]), g["nx"], g["ny"], g["pitch_nm"], g.get("atom_pitch_nm"))
    k0 = key(cand[0])
    grp = [e for e in cand if key(e) == k0]
    return grp if len(grp) >= 2 else None


def _parts(e):
    """The component films a write holds in its own grain series, mirroring the viewer's parts (app.js
    loadParts): [{key, label, series file}], whole grain first. The whole grain is VAMPIRE's
    grain:magnetisation, kept as its own series for grouped runs; the first (recording) component's series is
    the run's own grains.i16/f32; later components only when they have a series of their own."""
    gs = e.get("grain_series") or {}
    ext = "f32" if gs.get("dtype") == "f32" else "i16"
    main = "grains." + ext
    comps = e.get("components") or []
    out = []
    if gs.get("components") == "apart":
        if gs.get("whole"):
            out.append(dict(key="whole", label="Whole grain", series=gs["whole"]))
        for k, c in enumerate(comps):
            series = main if k == 0 else c.get("series")
            if series:
                out.append(dict(key=str(k), label=c["name"], series=series))
    else:
        out.append(dict(key="0", label=comps[0]["name"] if comps else "grain", series=main))
    return out


def film(bundle_dir, A):
    """The compatible writes' final films, averaged pixel by pixel, one array per component film: {runs, n,
    nx, ny, pitch_nm, atom_pitch_nm, parts: [{key, label, file, n}], ...} and their study_film_<part>.f32, or
    None of fewer than two writes line up. A part's film is that write's grain series (the whole grain's own,
    or a component's) read at its last grain frame, value = the grain's m_z |m| (for the recording
    component, the profile's 2-D origin); void pixels (no magnetic atom) are averaged to NaN so the viewer
    leaves them empty. A part is written for the writes that have its series (fewer than two: left out)."""
    grp = _film_writes(A)
    if not grp:
        return None
    gm = grp[0]["grain_map"]
    nx, ny = gm["nx"], gm["ny"]
    gmap = np.fromfile(os.path.join(bundle_dir, grp[0]["id"], "grain_map.i16"), np.int16).reshape(ny, nx)
    gidx = np.where(gmap >= 0, gmap, 0)
    has = gmap >= 0
    parts = []
    for p in _parts(grp[0]):
        num = np.zeros((ny, nx), np.float64)
        used = []
        for e in grp:
            try:
                series, scale = red.open_grain_series(os.path.join(bundle_dir, e["id"]), e, p["series"])
            except Exception:                                # noqa: BLE001  (a write without that series is skipped)
                continue
            v = np.asarray(series[series.shape[0] - 1], np.float64) * scale
            num += np.where(has, (v[:, 2] * v[:, 3])[gidx], 0.0)   # the grain's final m_z |m| at that part
            used.append(e["id"])
        if len(used) < 2:
            continue
        f = f"study_film_{p['key']}.f32"
        np.where(has, num / len(used), np.nan).astype(np.float32).tofile(os.path.join(bundle_dir, f))
        parts.append(dict(key=p["key"], label=p["label"], file=f, n=len(used)))
    if not parts:
        return None
    return dict(runs=[e["id"] for e in grp], n=parts[0]["n"],
                nx=nx, ny=ny, pitch_nm=gm["pitch_nm"], atom_pitch_nm=gm.get("atom_pitch_nm") or gm["pitch_nm"],
                parts=parts, created_by="hamrvis study " + __version__)


def add_arguments(p):
    p.add_argument("bundle", help="bundle directory made by 'hamrvis reduce'")
    p.add_argument("--no-store", action="store_true",
                   help="compute and print it, but do not write it into the bundle")


def main(args):
    """hamrvis study: average the compatible writes' final films and store the result in the bundle for the
    Average tab. Exit status 0, or 2 without a bundle, a set of compatible writes, or a shared grain map."""
    mp = os.path.join(args.bundle, "manifest.json")
    if not os.path.exists(mp):
        print(f"no manifest.json in {args.bundle}: not a bundle made by 'hamrvis reduce'")
        return 2
    man = json.load(open(mp))
    A = study_writes(man)
    if not A:
        print("fewer than two compatible HAMR writes with stored profiles in this bundle (the Average tab shows "
              "none): nothing to average")
        return 2
    f = film(args.bundle, A)
    if not f:
        print(f"{len(A)} compatible writes, but fewer than two share an identical grain map (the film's pixels "
              "must line up): no averaged film")
        return 2
    if not args.no_store:
        man["study_film"] = f
        red._write_manifest(args.bundle, man)
    print(f"averaged film of {f['n']} writes ({', '.join(f['runs'])})")
    for p in f["parts"]:
        print(f"  {p['label']}: {p['file']} -- the mean m_z of {p['n']} writes' final states, "
              f"{f['nx']} x {f['ny']} pixels at {f['pitch_nm']} nm (NaN where no magnetic atom)")
    if not args.no_store:
        print(f"  stored as a 'study_film' block in manifest.json; the Average tab shows it")
    return 0

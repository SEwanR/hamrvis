# How the Average tab is calculated

The Average tab looks at a bundle of the *same study's writes* as one thing: one film written by several
independent runs (the same medium, different noise or medium seeds). It shows the writes' profiles and
transition positions **averaged across the writes**, plus each write's own numbers, so a number built the way
you don't want it to be stands out. Everything here is computed **only from what the bundle already stores**
(the per-write write analysis and stored jitter) — never the raw runs — and each number's formula is written
down here so the choice can be checked and changed. The viewer code is the `study average` block in
`hamrvis/viewer/app.js` (`studySet`, `studyTrackData`, `renderStudy`, `drawStudyCharts`, `drawStudyFilm`); the
averaged film is built in `hamrvis/study.py` — by `hamrvis reduce`'s last step (`reduce.study_stage`) and,
for a bundle reduced before that or with `--no-study`, by `hamrvis study`.

## Which writes are averaged (when the tab exists)

A *write* is a run with a `hamr` block and a write `analysis`, whose stored `jitter` has at least one profile.
The tab appears only when there are **at least two** such writes that are *compatible*: same film, i.e. the same

- `size_nm` (on the run),
- `BL`, `TW`, `NPS`, `n_tracks`, `bits_per_track` (in `hamr`).

If they aren't all compatible (or there's a run literally named `average`) the tab is absent. Whether the bit
*sequences* also match is checked and flagged (different sequences still average, but the note warns the profile
mixes signs and the per-direction tables should be read separately).

`app.js studySet` and `study.py study_writes` implement this — keep them in step.

## The averaged film (the "film-esque view")

A film of one write is what a grain series rasterises on the run's grain map: every grain-map pixel takes the
`m_z·|m|` of the grain it holds (for the recording component the same values the down-track profile reads), and
a pixel with no magnetic atom is void. The **averaged film** is the pixel-by-pixel **mean** of the compatible
writes' films, **computed separately for every component film a write stores** — mirroring the viewer's
component selector, so a two-material run (e.g. an FePt recording layer and a non-magnetic-layer Top cap) is
not silently averaged down to one material:

- the parts are the **whole grain** (VAMPIRE's `grain:magnetisation`, kept from its own series) and **each
  component that has a grain series of its own** (the first/`top` component's is the run's own `grains.*`);
- for each part, for each write, read that part's series at its **last grain frame**, value `= mz·|m|` per
  grain;
- pixel value `= mean over the writes of that write's pixel` (void pixels stay void, i.e. `NaN`, and are not
  counted);
- stored as one bundle-level array per part, `study_film_<part>.f32` (one float per grain-map pixel, `NaN`
  where void), by **`hamrvis reduce`** (its last step, `reduce.study_stage`; skip it with `--no-study`) or by
  **`hamrvis study <bundle>`** (a light post-pass on an existing bundle, like `jitter`/`verify`: reads the
  bundle only, writes back a top-level `study_film` block listing the parts plus their files). The Average tab
  shows the film with the single-run film's `m_z` colour and the same component selector as a run tab (Whole
  grain first, then the components). A part held by fewer than two writes is not averaged.

Only writes that share an **identical grain map** (same `grains.id`, `nx`, `ny`, `pitch_nm`, `atom_pitch_nm`)
line up and are averaged.

Why it is trustworthy: for the **recording component** the film is the 2-D generalisation of the down-track
profile — the column mean of the film over the on-track band **is** the mean of the writes' own down-track
profiles (verified to 0.0 on the FePt_CGC sample). So where all the writes agree the film matches their
profiles, and where their boundaries differ it is the smooth mix of them: the spatial picture of the
cross-write transition jitter.

If the film isn't stored (the bundle predates it, or was reduced with `--no-study`), the tab says so and
points at `hamrvis study`.

## The averaged down-track profile (per track)

Each write's *own* track profile is stored in its `jitter` (`profiles[]`, each `{track, x0, dx, m}`). For a
track:

1. take each write's profile for that track;
2. if the writes' grids differ, resample each onto the widest one by **linear** interpolation in its own
   columns (`studyTrackData`: `at`);
3. each film column `= mean over the writes` of the (non-null) values there; columns no write covers are a gap;
4. the shaded band around the mean is the **standard error of the mean** `= s/√n` of the writes' values in that
   column (`s` the sample standard deviation, ddof 1).

The film view's colour is the same scale as a single run's film (`m_z` in −1..1).

## Cross-write transition scatter (the top number)

For each (track, bit) transition, each write reports its **detected** position `x_detected` (dropped where the
write's detector left it out). Across the writes for that transition: mean `m` and sample standard deviation
`s` (ddof 1). The headline *cross-write transition scatter* **pools** these per-transition spreads, weighting
each transition's variance by its degrees of freedom, then takes one standard deviation:

```
σ = sqrt( Σ_t (n_t − 1)·s_t²  /  Σ_t (n_t − 1) )          (only transitions found by ≥ 2 writes; needs dof > 1)
```

where `n_t` is the number of writes that found transition `t`. This is the spread of *where the same transition
lands* from write to write — the study's transition jitter as a whole, as opposed to a single write's own
within-write jitter below.

## Within-write jitter (mean over the writes)

Each write's own `jitter…summary.jitter_nm` — the σ of *that write's* transition positions about their mean, on
that write's own profile. The tab shows the mean (and σ) of the writes' values. Distinct from the pooled
cross-write scatter above: within-write jitter is a single run's noise/tessellation sensitivity; cross-write
scatter adds the seed-to-seed difference.

## T_f, freeze lag, offset (mean over the writes)

All **stored** per write and not recomputed; the tab shows the mean ± sample σ of the writes' values:

- **T_f** — the write's on-track freezing temperature (`jitter.T_f`, the median decision temperature of erased,
  settled, on-track grains).
- **freeze lag** — `jitter.lag_nm`, each write's measured-or-`T_f` lag (how the boundary follows the laser).
- **offset** — `summary.offset_nm`, the write's mean detected − intended position (the systematic shift of the
  transitions from the boundary of the lag in use). Shown per write in the table.

## Transitions found

Each write's detector (`summary.detected` of `summary.transitions`) on its *own* profile. The tab shows the
min–max over the writes. Writes that are partial (e.g. 42 of 43 bits written) naturally find fewer.

## Bits written ✓

`analysis.summary` per window, summed over the windows: `correct` (erased grains written to the intended sign)
of `written` (addressed, erased grains actually written). Shown per write as `ok / n` and in total.

## The "writes" table

One row per averaged write, linking to its tab, with the colour used for that write's line/marks: jitter,
offset, transitions found, T_f, freeze lag, bits ✓; and a final **mean** row across the writes (mean jitter,
mean T_f, mean lag; found as the rounded mean; bits as totals).

## Per-transition tables (per track)

For each track, a table of every transition: the per-write detected positions (a write that didn't find it is
blank), `n` (writes that found it), the mean, and its σ (sample, ddof 1). The chart also marks, per
transition, each write's detected position (its colour), the cross-write mean (the bar) with its ±1σ over it,
and the **intended** position (the mean of each write's own `x_intended`, dashed).

## Decisions and limits (places to adjust)

- **Profile average is a plain mean** over the writes, per film column (and the film is a plain per-pixel mean).
  No weighting by each write's coverage/area. Identical medium ⇒ identical grain map ⇒ identical coverage, so
  equivalent here; for a study that mixes tessellations this could matter — that's the thing to revisit.
- **The film/profile average is per-x (position), not per-time**: each profile and film is a write's state at
  its **own last frame**. A write that ran longer or settled differently still contributes its end state at the
  same film x.
- **Different bit sequences** are flagged, not rejected: the film/profile average still shows a smooth picture
  where the signs agree and a mix where they cancel; read the per-direction transition tables.
- **Partial writes** (written < bits/track) simply have their last transitions left out — fewer detected marks.
- **Which writes count / what "compatible" means** — `app.js studySet` + `study.py study_writes`.
- **The pooled cross-write scatter and the per-pixel/ per-column means** — `renderStudy` and `studyTrackData`
  (app.js); **the averaged film** — `film` (study.py).

If a number is built the way you don't want, change it where it's stated above: the film in `study.py`,
everything else in the `study average` block of `app.js`.

import json
import os
import tempfile
import unittest

import numpy as np

from hamrvis import study


class StudyFilm(unittest.TestCase):
    # A tiny 2-write film: grain map 3 x 4 at 1 nm, two grains, one void pixel.
    GMAP = np.array([[0, 0, -1, 1],
                     [0, 1, 1, 1],
                     [0, 1, 1, 1]], dtype=np.int16)

    def _run(self, run_id):
        return dict(
            id=run_id, size_nm=[4, 3, 1],
            hamr={"BL": 2.0, "TW": 3.0, "NPS": 2, "n_tracks": 1, "bits_per_track": 2},
            analysis={"grains": []},
            jitter={"profiles": [{"track": 0, "x0": 0.0, "dx": 1.0, "m": [1.0, 0.0, -1.0]}]},
            grain_map={"nx": 4, "ny": 3, "pitch_nm": 1.0, "atom_pitch_nm": 1.0},
            grain_series={"frames": 1, "lead": ["time", "temperature"], "dtype": "f32"},
            grains={"id": [0, 1]})

    def _write(self, out, run, mz0, mz1, extra=None):
        """Write the run's grain map and a 1-frame grain series, mz (mz0, mz1) on the two grains (|m| = 1);
        extra: {series file name: (mz0, mz1)} of the run's own other component-series' final frame."""
        d = os.path.join(out, run["id"])
        os.makedirs(d)
        self.GMAP.tofile(os.path.join(d, "grain_map.i16"))
        for name, (a, b) in dict({"grains.f32": (mz0, mz1)}, **(extra or {})).items():
            np.array([[[0, 0, a, 1.0], [0, 0, b, 1.0]]], dtype=np.float32).tofile(os.path.join(d, name))

    @staticmethod
    def _man(*runs):
        return dict(runs=list(runs))

    def _film(self, out, a, b, extra_a=None, extra_b=None):
        self._write(out, a, 1.0, -1.0, extra_a)          # a: grain 0 +, grain 1 -
        self._write(out, b, 1.0, 1.0, extra_b)           # b: grain 0 +, grain 1 +
        return study.film(out, study.study_writes(self._man(a, b)))

    def test_film_is_the_pixel_mean(self):
        with tempfile.TemporaryDirectory() as out:
            f = self._film(out, self._run("a"), self._run("b"))
            self.assertEqual(len(f["parts"]), 1)
            p = f["parts"][0]
            self.assertEqual(p["key"], "0")              # one series, no components named: the run's own
            self.assertEqual(p["n"], 2)
            g = np.fromfile(os.path.join(out, p["file"]), np.float32).reshape(3, 4)
            expected = np.array([[1, 1, np.nan, 0],   # grain 1 averages +1 and -1 to 0; void pixel is NaN
                                 [1, 0, 0, 0],
                                 [1, 0, 0, 0]], float)
            self.assertTrue(np.allclose(g, expected, equal_nan=True))

    def test_separate_component_series_film_per_part(self):
        # a FePt recording layer + Top cap, the whole grain kept in its own series: three averaged films
        a, b = self._run("a"), self._run("b")
        for e in a, b:
            e["components"] = [dict(name="FePt"), dict(name="Top", series="grains_cap.f32")]
            e["grain_series"]["components"] = "apart"
            e["grain_series"]["whole"] = "grains_whole.f32"
        with tempfile.TemporaryDirectory() as out:
            f = self._film(out, a, b,
                           {"grains_cap.f32": (-1.0, 1.0), "grains_whole.f32": (0.0, 0.5)},
                           {"grains_cap.f32": (1.0, 1.0), "grains_whole.f32": (0.0, 0.7)})
            self.assertEqual([p["key"] for p in f["parts"]], ["whole", "0", "1"])
            self.assertEqual([p["label"] for p in f["parts"]], ["Whole grain", "FePt", "Top"])
            def read(key):
                p = next(x for x in f["parts"] if x["key"] == key)
                return np.fromfile(os.path.join(out, p["file"]), np.float32).reshape(3, 4)
            fept = np.array([[1, 1, np.nan, 0], [1, 0, 0, 0], [1, 0, 0, 0]], float)    # the run's own series
            top = np.array([[0, 0, np.nan, 1], [0, 1, 1, 1], [0, 1, 1, 1]], float)      # the cap's own
            whole = np.array([[0, 0, np.nan, 0.6], [0, 0.6, 0.6, 0.6], [0, 0.6, 0.6, 0.6]], float)   # 0.5 and 0.7
            self.assertTrue(np.allclose(read("0"), fept, equal_nan=True))
            self.assertTrue(np.allclose(read("1"), top, equal_nan=True))
            self.assertTrue(np.allclose(read("whole"), whole, equal_nan=True))

    def test_part_a_write_lacks_is_not_averaged(self):
        # only one of the two writes holds the cap: the Top film is left out, the others are written
        a, b = self._run("a"), self._run("b")
        for e in a, b:
            e["components"] = [dict(name="FePt"), dict(name="Top", series="grains_cap.f32")]
            e["grain_series"]["components"] = "apart"
        with tempfile.TemporaryDirectory() as out:
            f = self._film(out, a, b, {"grains_cap.f32": (1.0, 1.0)})
            self.assertEqual([p["key"] for p in f["parts"]], ["0"])

    def test_incompatible_writes_are_not_grouped(self):
        a, b = self._run("a"), self._run("b")
        b["hamr"]["BL"] = 5.0                        # a different film
        self.assertIsNone(study.study_writes(self._man(a, b)))

    def test_fewer_than_two_writes(self):
        self.assertIsNone(study.study_writes(self._man(self._run("a"))))

    def test_grain_map_must_line_up(self):
        with tempfile.TemporaryDirectory() as out:
            a, b = self._run("a"), self._run("b")
            self._write(out, a, 1.0, -1.0)
            self._write(out, b, 1.0, 1.0)
            b["grain_map"]["nx"] = 5                   # a different grain map: the pixels do not line up
            got = study.study_writes(self._man(a, b))
            self.assertIsNotNone(got)
            self.assertIsNone(study.film(out, got))

    def test_main_reports(self):
        # hamrvis study <bundle>: exit 0 and a study_film block written
        import argparse
        with tempfile.TemporaryDirectory() as out:
            a, b = self._run("a"), self._run("b")
            self._write(out, a, 1.0, -1.0)
            self._write(out, b, 1.0, 1.0)
            with open(os.path.join(out, "manifest.json"), "w") as f:
                json.dump(self._man(a, b), f)
            rc = study.main(argparse.Namespace(bundle=out, no_store=False))
            self.assertEqual(rc, 0)
            man = json.load(open(os.path.join(out, "manifest.json")))
            self.assertEqual(man["study_film"]["n"], 2)
            self.assertEqual(man["study_film"]["parts"][0]["n"], 2)
            self.assertTrue(os.path.exists(os.path.join(out, man["study_film"]["parts"][0]["file"])))

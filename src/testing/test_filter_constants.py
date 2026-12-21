#!/usr/bin/env python3

#   Copyright (C) 2026   INAF - Osservatorio Astronomico di Cagliari
#
#   This program is free software: you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation, either version 3 of the License, or
#   (at your option) any later version.
#
#   This program is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#   GNU General Public License for more details.
#
#   A copy of the GNU General Public License is distributed along with
#   this program in the COPYING file. If not, see: <https://www.gnu.org/licenses/>.

## @package test_filter_constants
#  \ingroup python_tools
#  \brief Tests of filter_constants.py.
#
#  Run from any folder (needs python3 and numpy):
#
#      python3 src/testing/test_filter_constants.py [-v]
#
#  The tests filter synthetic tables (a Lorentz oscillator, flat and
#  sparse data, an absorption onset) and the tables of `ref_data/`, and
#  check that the selected points are tabulated points, that the linear
#  interpolation between them reproduces the data within the tolerance,
#  that the ends and the maxima and minima are kept, that the spacing
#  follows the regular step, and that several files share one grid on the
#  range that all of them cover. They also run the command line on the
#  error cases.

import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np

## \cond
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SCRIPTS = os.path.join(REPO, "src", "scripts")
SCRIPT = os.path.join(SCRIPTS, "filter_constants.py")
REF_DATA = os.path.join(REPO, "ref_data")
sys.path.insert(0, SCRIPTS)
import filter_constants as fc
## \endcond

## \brief Write a table of dielectric constants.
#
#  \param[in] path: `str` The file name.
#  \param[in] wl: `array-like` The wavelengths in meters.
#  \param[in] reps: `array-like` The real parts.
#  \param[in] ieps: `array-like` The imaginary parts.
#  \param[in] header: `str` Header lines (optional).
def write_table(path, wl, reps, ieps, header="# test table\n"):
    with open(path, 'w') as f:
        f.write(header)
        for w, r, i in zip(wl, reps, ieps):
            f.write("{0:.12e},{1:.12e},{2:.12e}\n".format(w, r, i))

## \brief Read an output table.
#
#  \param[in] path: `str` The file name.
#  \returns table: `tuple` The wavelength strings and the arrays of the wavelengths, real and imaginary parts.
def read_output(path):
    names = []
    rows = []
    with open(path) as f:
        for line in f:
            if (line.startswith('#') or line.strip() == ""):
                continue
            items = line.strip().split(',')
            names.append(items[0])
            rows.append([float(v) for v in items])
    rows = np.array(rows)
    return names, rows[:, 0], rows[:, 1], rows[:, 2]

## \brief A Lorentz oscillator on a dense logarithmic grid.
#
#  \param[in] n: `int` Number of points.
#  \returns table: `tuple` The wavelengths and the real and imaginary parts.
def lorentz(n=2000):
    wl = np.geomspace(1.0e-7, 1.0e-4, n)
    w = 1.0 / wl
    w0 = 1.0 / 1.0e-5
    gamma = 0.05 * w0
    eps = 2.0 + 3.0 * w0 * w0 / (w0 * w0 - w * w - 1j * gamma * w)
    return wl, eps.real, eps.imag

## \brief Run the script on the command line.
#
#  \param[in] args: `list(str)` The arguments.
#  \returns result: `subprocess.CompletedProcess` The exit status and the output.
def run_script(args):
    return subprocess.run([sys.executable, SCRIPT, "--no-plots"] + args, capture_output=True, text=True)

## \brief Tests of the selection and of the command line.
class FilterConstantsTest(unittest.TestCase):

    ## \brief Create a temporary folder.
    def setUp(self):
        ## \brief Temporary folder object, removed by `tearDown()`.
        self.tmp = tempfile.TemporaryDirectory()
        ## \brief Temporary folder of the test.
        self.dir = self.tmp.name

    ## \brief Remove the temporary folder.
    def tearDown(self):
        self.tmp.cleanup()

    ## \brief Path of a file in the temporary folder.
    #
    #  \param[in] name: `str` File name.
    #  \returns path: `str` The path.
    def path(self, name):
        return os.path.join(self.dir, name)

    ## \brief Check the general properties of one filtered table.
    #
    #  \param[in] wl: `array` Input wavelengths.
    #  \param[in] reps: `array` Input real parts.
    #  \param[in] ieps: `array` Input imaginary parts.
    #  \param[in] out: `str` Output file.
    #  \param[in] threshold: `float` Relative tolerance.
    #  \param[in] floor: `float` Floor of the tolerance (fraction of the largest value).
    #  \param[in] rel_step: `float` Relative step (0 if none).
    def check_table(self, wl, reps, ieps, out, threshold=0.01, floor=1.0e-3, rel_step=0.05):
        names, owl, ore, oim = read_output(out)
        self.assertTrue(np.all(np.diff(owl) > 0.0), "wavelengths not increasing")
        self.assertAlmostEqual(owl[0], wl[0], delta=1.0e-9 * wl[0])
        self.assertAlmostEqual(owl[-1], wl[-1], delta=1.0e-9 * wl[-1])
        # Tabulated points only, with their values.
        for w, r, i in zip(owl, ore, oim):
            k = int(np.argmin(np.abs(wl - w)))
            self.assertLessEqual(abs(wl[k] - w), 1.0e-9 * w)
            self.assertLessEqual(abs(reps[k] - r), 1.0e-6 * max(1.0, abs(r)))
            self.assertLessEqual(abs(ieps[k] - i), 1.0e-6 * max(1.0, abs(i)))
        # Interpolation error within the tolerance.
        for y, oy in ((reps, ore), (ieps, oim)):
            tol = np.maximum(threshold * np.abs(y), floor * np.max(np.abs(y)))
            err = np.abs(np.interp(wl, owl, oy) - y)
            self.assertTrue(np.all(err <= tol * (1.0 + 1.0e-6) + 1.0e-12), "max err/tol %g" % np.max(err / tol))
        # Regular step, where the data have a point within the step.
        if (rel_step > 0.0):
            for a, b in zip(owl[:-1], owl[1:]):
                if (b - a > rel_step * a * (1.0 + 1.0e-9)):
                    inside = wl[(wl > a) & (wl < b)]
                    self.assertTrue(len(inside) == 0 or inside[0] - a > rel_step * a,
                                    "gap %g-%g larger than the step" % (a, b))
        return owl, ore, oim

    ## \brief Lorentz oscillator: tolerance, step, peaks and ends.
    def test_lorentz(self):
        wl, reps, ieps = lorentz()
        write_table(self.path("lor.csv"), wl, reps, ieps)
        result = run_script(["--in", self.path("lor.csv"), "--out", self.path("lor_f.csv")])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        owl, ore, oim = self.check_table(wl, reps, ieps, self.path("lor_f.csv"))
        self.assertLess(len(owl), len(wl) / 4)
        # The maximum of Im and the extrema of Re are kept.
        for y in (ieps, reps):
            for k in (int(np.argmax(y)), int(np.argmin(y))):
                self.assertTrue(np.any(np.abs(owl - wl[k]) <= 1.0e-9 * wl[k]), "extremum at %g missing" % wl[k])
        # The header and the settings line are written.
        with open(self.path("lor_f.csv")) as f:
            text = f.read()
        self.assertTrue(text.startswith("# test table\n# Filtered by filter_constants.py"))

    ## \brief Without the step, only the tolerance and the extrema select points.
    def test_lorentz_no_step(self):
        wl, reps, ieps = lorentz()
        write_table(self.path("lor.csv"), wl, reps, ieps)
        result = run_script(["--in", self.path("lor.csv"), "--out", self.path("lor_f.csv"), "--rel-step=0"])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        owl, ore, oim = self.check_table(wl, reps, ieps, self.path("lor_f.csv"), rel_step=0.0)
        self.assertLess(len(owl), 80)

    ## \brief Constant data: the ends and the points of the regular step.
    def test_flat(self):
        wl = np.linspace(1.0e-6, 2.0e-6, 1001)
        write_table(self.path("flat.csv"), wl, np.full(len(wl), 2.25), np.zeros(len(wl)))
        result = run_script(["--in", self.path("flat.csv"), "--out", self.path("flat_f.csv"), "--rel-step=0", "--step=1e-7"])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        owl, ore, oim = read_output(self.path("flat_f.csv"))[1:]
        self.assertEqual(len(owl), 11)
        self.assertTrue(np.allclose(np.diff(owl), 1.0e-7))
        self.assertTrue(np.all(oim == 0.0))

    ## \brief Sparse data (spacing larger than the step): all the points, nothing extrapolated.
    def test_sparse(self):
        wl = np.array([1.0e-6, 2.5e-6, 3.5e-6, 4.4e-6, 6.0e-6])
        reps = np.array([2.9, 2.8, 2.7, 2.6, 2.4])
        ieps = np.array([2.0e-4, 5.0e-4, 1.4e-3, 3.0e-3, 9.0e-3])
        write_table(self.path("sparse.csv"), wl, reps, ieps)
        result = run_script(["--in", self.path("sparse.csv"), "--out", self.path("sparse_f.csv")])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        owl, ore, oim = self.check_table(wl, reps, ieps, self.path("sparse_f.csv"))
        self.assertEqual(len(owl), len(wl))

    ## \brief An absorption onset from Im = 0 is followed (floor of the tolerance).
    def test_onset(self):
        wl = np.linspace(1.0e-6, 2.0e-6, 501)
        ieps = np.where(wl > 1.5e-6, (wl - 1.5e-6) / 1.0e-7, 0.0) ** 2
        write_table(self.path("onset.csv"), wl, np.full(len(wl), 3.0), ieps)
        result = run_script(["--in", self.path("onset.csv"), "--out", self.path("onset_f.csv"), "--rel-step=0"])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        owl, ore, oim = self.check_table(wl, np.full(len(wl), 3.0), ieps, self.path("onset_f.csv"), rel_step=0.0)
        self.assertTrue(np.any((owl > 1.49e-6) & (owl < 1.6e-6)), "onset not followed")

    ## \brief Noise on a tiny imaginary part does not select every point.
    def test_noise_floor(self):
        rng = np.random.default_rng(1)
        wl = np.linspace(1.0e-6, 2.0e-6, 1001)
        ieps = 1.0e-6 * (1.0 + 0.1 * rng.standard_normal(len(wl)))
        ieps[500] = 1.0 # a strong, narrow line
        write_table(self.path("noise.csv"), wl, np.full(len(wl), 2.0), ieps)
        result = run_script(["--in", self.path("noise.csv"), "--out", self.path("noise_f.csv"), "--rel-step=0"])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        owl = read_output(self.path("noise_f.csv"))[1]
        self.assertLess(len(owl), 10)
        self.assertTrue(np.any(np.abs(owl - wl[500]) < 1.0e-12), "line missing")

    ## \brief Several files: common grid on the common range, values from the original data.
    def test_multiple_files(self):
        wl1, r1, i1 = lorentz(1500)
        wl2 = np.geomspace(2.0e-7, 3.0e-4, 700)
        r2 = 4.0 + np.sin(np.log(wl2) * 3.0)
        i2 = 0.5 + 0.4 * np.cos(np.log(wl2) * 2.0)
        write_table(self.path("a.csv"), wl1, r1, i1)
        write_table(self.path("b.csv"), wl2, r2, i2)
        result = run_script(["--in", self.path("a.csv") + "," + self.path("b.csv"),
                             "--out", self.path("a_f.csv") + "," + self.path("b_f.csv")])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("WARNING", result.stdout)
        na, wa, ra, ia = read_output(self.path("a_f.csv"))
        nb, wb, rb, ib = read_output(self.path("b_f.csv"))
        self.assertEqual(na, nb) # same wavelength strings: the exact grid mode can use them
        self.assertAlmostEqual(wa[0], 2.0e-7, delta=1.0e-15)
        self.assertAlmostEqual(wa[-1], 1.0e-4, delta=1.0e-12)
        for w, r, i, (wl, rr, ii) in ((wa, ra, ia, (wl1, r1, i1)), (wb, rb, ib, (wl2, r2, i2))):
            self.assertTrue(np.allclose(r, np.interp(w, wl, rr), rtol=1.0e-8, atol=1.0e-12))
            self.assertTrue(np.allclose(i, np.interp(w, wl, ii), rtol=1.0e-8, atol=1.0e-12))
            window = (wl >= w[0]) & (wl <= w[-1])
            for y, oy in ((rr, r), (ii, i)):
                tol = np.maximum(0.01 * np.abs(y[window]), 1.0e-3 * np.max(np.abs(y[window])))
                err = np.abs(np.interp(wl[window], w, oy) - y[window])
                self.assertTrue(np.all(err <= tol * 1.05), "max err/tol %g" % np.max(err / tol))

    ## \brief The window of --wl-start and --wl-stop is respected, with its ends.
    def test_window(self):
        wl, reps, ieps = lorentz()
        write_table(self.path("lor.csv"), wl, reps, ieps)
        result = run_script(["--in", self.path("lor.csv"), "--out", self.path("lor_f.csv"),
                             "--wl_start=1e-6", "--wl-stop", "2e-5"])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        owl = read_output(self.path("lor_f.csv"))[1]
        inside = wl[(wl >= 1.0e-6) & (wl <= 2.0e-5)]
        self.assertAlmostEqual(owl[0], inside[0], delta=1.0e-9 * inside[0])
        self.assertAlmostEqual(owl[-1], inside[-1], delta=1.0e-9 * inside[-1])

    ## \brief The reference tables of ref_data/, one by one.
    def test_ref_data(self):
        for name in sorted(os.listdir(REF_DATA)):
            if (not name.endswith(".csv")):
                continue
            data = fc.read_data_file(os.path.join(REF_DATA, name))
            out = self.path(name)
            result = run_script(["--in", os.path.join(REF_DATA, name), "--out", out])
            self.assertEqual(result.returncode, 0, name + ": " + result.stdout + result.stderr)
            self.check_table(data['wl'], data['reps'], data['ieps'], out)

    ## \brief Input and command line errors.
    def test_errors(self):
        wl, reps, ieps = lorentz(50)
        write_table(self.path("ok.csv"), wl, reps, ieps)
        with open(self.path("ok.csv"), 'a') as f:
            f.write("\n\n") # blank lines are allowed
        self.assertEqual(run_script(["--in", self.path("ok.csv"), "--out", self.path("ok_f.csv")]).returncode, 0)
        write_table(self.path("bad_order.csv"), wl[::-1], reps, ieps)
        result = run_script(["--in", self.path("bad_order.csv")])
        self.assertEqual(result.returncode, 1)
        self.assertIn("strictly increasing", result.stdout)
        with open(self.path("bad_cols.csv"), 'w') as f:
            f.write("1e-6,2.0\n2e-6,2.0,0.1\n")
        result = run_script(["--in", self.path("bad_cols.csv")])
        self.assertEqual(result.returncode, 1)
        self.assertIn("line 1", result.stdout)
        result = run_script(["--in", self.path("ok.csv") + "," + self.path("missing.csv"),
                             "--out", self.path("x.csv") + "," + self.path("y.csv")])
        self.assertEqual(result.returncode, 1)
        self.assertIn("missing.csv", result.stdout)
        self.assertNotIn("ok.csv", result.stdout.split("ERROR")[1])
        self.assertEqual(run_script(["--in", self.path("ok.csv"), "--bogus"]).returncode, 2)
        self.assertEqual(run_script(["--in", self.path("ok.csv"), "--out", self.path("ok.csv")]).returncode, 2)
        self.assertEqual(run_script(["--in", self.path("ok.csv"), "--wl-units=furlongs"]).returncode, 2)
        self.assertEqual(run_script([]).returncode, 2)
        self.assertEqual(run_script(["--help"]).returncode, 0)

## \cond
if __name__ == "__main__":
    unittest.main()
## \endcond

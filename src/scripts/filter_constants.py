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

## @package filter_constants
#  \ingroup python_tools
#  \brief Script to create optical function grids for NPTM_code.
#
#  One of the factors that critically affect the duration of a calculation
#  with NPTM_code is the number of wavelengths for which the calculation
#  is executed. This number depends on the definition of the optical functions
#  of the involved materials. The filter_constants.py script can be used to
#  extract optimized grids of optical functions.
#
#  The script reads one or more tables of dielectric constants (comma
#  separated wavelength in meters, real part and imaginary part, with
#  header lines starting with '#') and selects a subset of the tabulated
#  wavelengths of each table:
#  - the first and the last wavelength of the filtering window;
#  - the significant maxima and minima of the real and imaginary parts
#    (unless `--no-peaks` is given);
#  - enough wavelengths that the linear interpolation between the selected
#    points reproduces every tabulated value within the tolerance
#    (`--threshold` times the value, but at least `--floor` times the
#    largest absolute value of that part in the window);
#  - enough wavelengths that no two consecutive points are farther apart
#    than the regular step (`--step` in meters, `--rel-step` as a fraction
#    of the wavelength), where the data allow it.
#
#  The selected points are always tabulated points: nothing is extrapolated.
#  With several tables, the script works on the wavelength range that all of
#  them cover, and writes every table on the union of the wavelengths
#  selected for each one, interpolating the original data linearly, so that
#  all the output files share the same grid (as the exact grid mode of the
#  model maker and of the model builder requires).
#
#  The script requires python3 and numpy (matplotlib for the plots).

import numpy as np
import sys

## \cond
from nptm_version import __version__
allow_plots = True

try:
    import matplotlib.pyplot as plt
except ImportError:
    allow_plots = False
## \endcond

## \brief Conversion factors from meters to the units of the plots and of the messages.
WL_FACTORS = {
    'nanometers': 1.0e9, 'nm': 1.0e9,
    'micrometers': 1.0e6, 'um': 1.0e6,
    'millimeters': 1.0e3, 'mm': 1.0e3,
    'centimeters': 1.0e2, 'cm': 1.0e2,
    'decimeters': 1.0e1, 'dm': 1.0e1,
    'meters': 1.0, 'm': 1.0
}

## \brief Reasons for selecting a point: added only for the other tables of a common grid.
REASON_OTHER = 0
## \brief Reasons for selecting a point: regular step.
REASON_STEP = 1
## \brief Reasons for selecting a point: interpolation tolerance.
REASON_TOLERANCE = 2
## \brief Reasons for selecting a point: end of the window, or maximum or minimum.
REASON_PEAK = 3

## \brief Error in the input data or in the command line.
class FilterError(Exception):
    ## \brief Build the error.
    #
    #  \param[in] message: `str` The description of the error.
    #  \param[in] exit_code: `int` Exit status of the script (1 for data errors, 2 for usage errors).
    def __init__(self, message, exit_code=1):
        super().__init__(message)
        ## \brief Exit status of the script.
        self.exit_code = exit_code

## \brief Main execution code.
#
#  `main()` parses the command line, filters the input tables and writes
#  the output files.
#
#  \param[in] args: `list(str)` The command line arguments (default: `sys.argv[1:]`).
#  \returns result: `int` Exit code (0 = SUCCESS, 1 = data error, 2 = usage error).
def main(args=None):
    try:
        config = parse_arguments(sys.argv[1:] if args is None else args)
        if (config['version_mode']):
            print("filter_constants.py v%s."%__version__)
            return 0
        if (config['help_mode']):
            print_help()
            return 0
        if (len(config['input_files']) == 0):
            raise FilterError("no input files provided (--in INPUT)!", 2)
        infos = filter_files(config)
        units = config['wl_units']
        factor = WL_FACTORS[units]
        for info, file_name in zip(infos, config['output_files']):
            write_output_file(file_name, info, config)
            quality = get_max_distance(info)
            if (len(infos) == 1):
                count = "{0:d} of {1:d} points".format(len(info['wl_filtered']), info['num_window_data'])
            else:
                count = "{0:d} points on the common grid ({1:d} selected for it, of {2:d})".format(
                    len(info['wl_filtered']), info['num_selected'], info['num_window_data']
                )
            print("INFO: {0:s}: {1:s} between {2:.5g} and {3:.5g} {4:s}, written to {5:s}.".format(
                info['file_name'], count, info['wl_filtered'][0] * factor, info['wl_filtered'][-1] * factor,
                units, file_name
            ))
            if (quality['differing_set'] != ""):
                print("INFO:   largest interpolation error {0:.3g} at {1:.5g} {2:s} in the {3:s} part".format(
                    quality['max_difference'], quality['max_wavelength'] * factor, units,
                    quality['differing_set']
                ))
                print("INFO:   (interpolated {0:.6g}, tabulated {1:.6g}; {2:.3g} times the tolerance).".format(
                    quality['max_fitted'], quality['max_value'], quality['max_ratio']
                ))
        if (config['make_plots']):
            if (allow_plots):
                plot_data(infos, units)
            else:
                print("WARNING: matplotlib not found: no plots.")
    except FilterError as ex:
        print("ERROR: {0:s}".format(str(ex)))
        return ex.exit_code
    return 0

## \brief Read a table of dielectric constants.
#
#  The lines that start with '#' are header lines, blank lines are skipped,
#  and the other lines must hold three comma separated numbers: the
#  wavelength in meters, the real part and the imaginary part of the
#  dielectric constant. The wavelengths must be positive and strictly
#  increasing.
#
#  \param[in] file_name: `str` The name of the file.
#  \returns data: `dict` The header (`header`, `str`) and the arrays of the
#           wavelengths (`wl`), of the real parts (`reps`) and of the
#           imaginary parts (`ieps`).
#  \throws FilterError If the file cannot be read or its format is wrong.
def read_data_file(file_name):
    header = ""
    wl = []
    reps = []
    ieps = []
    try:
        with open(file_name, 'r') as input_file:
            for line_number, file_line in enumerate(input_file, start=1):
                if (file_line.startswith('#')):
                    header += file_line if file_line.endswith('\n') else file_line + '\n'
                    continue
                if (file_line.strip() == ""):
                    continue
                split_line = file_line.split(',')
                if (len(split_line) != 3):
                    raise FilterError("{0:s}, line {1:d}: expected 3 comma separated values, found \"{2:s}\".".format(
                        file_name, line_number, file_line.strip()
                    ))
                try:
                    values = [float(item) for item in split_line]
                except ValueError:
                    raise FilterError("{0:s}, line {1:d}: invalid number in \"{2:s}\".".format(
                        file_name, line_number, file_line.strip()
                    ))
                if (values[0] <= 0.0):
                    raise FilterError("{0:s}, line {1:d}: the wavelength must be positive.".format(file_name, line_number))
                if (len(wl) > 0 and values[0] <= wl[-1]):
                    raise FilterError("{0:s}, line {1:d}: the wavelengths must be strictly increasing.".format(
                        file_name, line_number
                    ))
                wl.append(values[0])
                reps.append(values[1])
                ieps.append(values[2])
    except OSError as ex:
        raise FilterError("cannot read {0:s} ({1:s}).".format(file_name, ex.strerror if ex.strerror else str(ex)))
    if (len(wl) < 2):
        raise FilterError("{0:s} has fewer than 2 data lines.".format(file_name))
    return {
        'header': header,
        'wl': np.array(wl),
        'reps': np.array(reps),
        'ieps': np.array(ieps)
    }

## \brief Indices of the significant maxima and minima of a sequence.
#
#  A maximum or a minimum is significant if it differs from the adjacent
#  opposite extrema (or from the ends of the sequence) by more than the
#  tolerance at its position: the small oscillations of noisy data are
#  ignored. Flat tops count once, at their first point.
#
#  \param[in] y: `numpy.ndarray` The values.
#  \param[in] tol: `numpy.ndarray` The tolerance of each value.
#  \returns indices: `list(int)` The indices of the significant extrema.
def find_extrema(y, tol):
    n = len(y)
    if (n < 3):
        return []
    # Turning points of the sequence without its repeated values.
    keep = np.insert(np.diff(y) != 0.0, 0, True)
    idx = np.nonzero(keep)[0]
    yy = y[idx]
    if (len(yy) < 3):
        return []
    slope = np.sign(np.diff(yy))
    turns = idx[1:-1][slope[:-1] != slope[1:]]
    # Candidates with the ends, to measure each turn against its neighbours.
    points = [0] + list(turns) + [n - 1]
    result = []
    for k in range(1, len(points) - 1):
        i = points[k]
        if (abs(y[i] - y[points[k - 1]]) > tol[i] and abs(y[i] - y[points[k + 1]]) > tol[i]):
            result.append(int(i))
    return result

## \brief Select the points of one table in a wavelength window.
#
#  The selection starts from the first tabulated wavelength of the window
#  and, from each selected point, takes the farthest tabulated point such
#  that the linear interpolation between them reproduces all the
#  tabulated values in between within the tolerance, without going past
#  the next forced point (end of the window, significant extremum) and
#  without exceeding the regular step (when the data have a point closer
#  than the step).
#
#  \param[in] data: `dict` The table, as returned by `read_data_file()`.
#  \param[in] config: `dict` The script configuration.
#  \param[in] wl_min: `float` Shortest wavelength of the window in meters.
#  \param[in] wl_max: `float` Longest wavelength of the window in meters.
#  \returns selection: `dict` The indices of the selected points (`indices`),
#           the reason of each one (`reasons`, `REASON_*` values) and the
#           number of tabulated points in the window (`num_window_data`).
#  \throws FilterError If the window holds fewer than 2 tabulated points.
def select_points(data, config, wl_min, wl_max):
    wl = data['wl']
    inside = np.nonzero((wl >= wl_min * (1.0 - 1.0e-12)) & (wl <= wl_max * (1.0 + 1.0e-12)))[0]
    if (len(inside) < 2):
        raise FilterError("fewer than 2 tabulated points between {0:.5g} m and {1:.5g} m.".format(wl_min, wl_max))
    i0 = int(inside[0])
    i1 = int(inside[-1])
    x = wl[i0:i1 + 1]
    parts = [data['reps'][i0:i1 + 1], data['ieps'][i0:i1 + 1]]
    tols = []
    for y in parts:
        floor = config['floor'] * np.max(np.abs(y))
        tols.append(np.maximum(config['threshold'] * np.abs(y), floor))
    n = len(x)
    forced = {0, n - 1}
    if (config['force_peaks']):
        for y, tol in zip(parts, tols):
            forced.update(find_extrema(y, tol))
    forced = sorted(forced)
    indices = [0]
    reasons = [REASON_PEAK]
    next_forced = 1 # position in forced
    i = 0
    while (i < n - 1):
        while (forced[next_forced] <= i):
            next_forced += 1
        limit = forced[next_forced]
        gap = max_gap(x[i], config)
        best = i + 1
        reason = REASON_PEAK if best == limit else REASON_TOLERANCE
        j = i + 1
        while (j <= limit):
            if (j > i + 1 and x[j] - x[i] > gap * (1.0 + 1.0e-9)):
                reason = REASON_STEP
                break
            if (j > i + 1 and not segment_fits(x, parts, tols, i, j)):
                reason = REASON_TOLERANCE
                break
            best = j
            reason = REASON_PEAK if j == limit else REASON_TOLERANCE
            j += 1
        indices.append(best)
        reasons.append(reason)
        i = best
    return {
        'indices': [i0 + k for k in indices],
        'reasons': reasons,
        'num_window_data': n
    }

## \brief Largest spacing allowed after a wavelength by the regular step.
#
#  \param[in] wl: `float` The wavelength in meters.
#  \param[in] config: `dict` The script configuration (`step` in meters,
#             `rel_step` as a fraction of the wavelength; 0 disables them).
#  \returns gap: `float` The largest spacing in meters (infinite if no step is set).
def max_gap(wl, config):
    gap = np.inf
    if (config['step'] > 0.0):
        gap = config['step']
    if (config['rel_step'] > 0.0):
        gap = min(gap, config['rel_step'] * wl)
    return gap

## \brief Whether the linear interpolation between two points reproduces the points in between.
#
#  \param[in] x: `numpy.ndarray` The wavelengths.
#  \param[in] parts: `list(numpy.ndarray)` The real and the imaginary parts.
#  \param[in] tols: `list(numpy.ndarray)` The tolerance of each value of each part.
#  \param[in] i: `int` Index of the first point.
#  \param[in] j: `int` Index of the second point (j > i).
#  \returns fits: `bool` True if every point strictly between i and j is within its tolerance.
def segment_fits(x, parts, tols, i, j):
    if (j <= i + 1):
        return True
    t = (x[i + 1:j] - x[i]) / (x[j] - x[i])
    for y, tol in zip(parts, tols):
        interpolated = y[i] + (y[j] - y[i]) * t
        if (np.any(np.abs(interpolated - y[i + 1:j]) > tol[i + 1:j] * (1.0 + 1.0e-12))):
            return False
    return True

## \brief Filter the input tables on a common grid.
#
#  Each table is filtered (`select_points()`) on the window that all the
#  tables cover, limited by `--wl-start` and `--wl-stop`; the selected
#  wavelengths of all the tables are merged (points closer than the
#  wavelength tolerance count once, the forced points first), and every
#  table is interpolated linearly from its original data on the merged
#  grid. With one table, the grid is its own selection.
#
#  \param[in] config: `dict` The script configuration.
#  \returns infos: `list(dict)` For each table: its name (`file_name`), header
#           (`header`), original data (`wl_orig`, `reps_orig`, `ieps_orig`),
#           number of tabulated points in the window (`num_window_data`),
#           number of points selected for the table (`num_selected`),
#           filtered data (`wl_filtered`, `reps_filtered`, `ieps_filtered`),
#           the reason of each point for that table (`reason`, `REASON_*`),
#           and the tolerances of the window (`tol_reps`, `tol_ieps`, on
#           the original wavelengths, 0 outside the window).
#  \throws FilterError If a table cannot be read or the window is empty.
def filter_files(config):
    tables = [read_data_file(name) for name in config['input_files']]
    wl_min = max(t['wl'][0] for t in tables)
    wl_max = min(t['wl'][-1] for t in tables)
    if (len(tables) > 1):
        for name, t in zip(config['input_files'], tables):
            if (t['wl'][0] < wl_min or t['wl'][-1] > wl_max):
                print("WARNING: {0:s} covers {1:.5g} m to {2:.5g} m: only {3:.5g} m to {4:.5g} m, covered by all the files, is used.".format(
                    name, t['wl'][0], t['wl'][-1], wl_min, wl_max
                ))
    if (config['wl_start'] > 0.0):
        wl_min = max(wl_min, config['wl_start'])
    if (config['wl_end'] > 0.0):
        wl_max = min(wl_max, config['wl_end'])
    if (wl_max <= wl_min):
        raise FilterError("the wavelength window is empty (from {0:.5g} m to {1:.5g} m).".format(wl_min, wl_max))
    selections = [select_points(t, config, wl_min, wl_max) for t in tables]
    # Merged grid: the forced points first, then the others, each one
    # dropped if it is within the tolerance of a point already taken.
    candidates = []
    for t, s in zip(tables, selections):
        for k, reason in zip(s['indices'], s['reasons']):
            candidates.append((0 if reason == REASON_PEAK else 1, t['wl'][k]))
    tolerance = config['wl_tolerance'] if config['wl_tolerance'] > 0.0 else 1.0e-3 * wl_min
    grid = []
    for priority, w in sorted(candidates):
        if (len(grid) == 0 or np.min(np.abs(np.array(grid) - w)) > tolerance):
            grid.append(w)
    # The wavelengths as they are written (write_output_file()), so that the
    # values match the written wavelengths.
    grid = np.array(sorted(set(float("{0:.9E}".format(w)) for w in grid)))
    infos = []
    for name, t, s in zip(config['input_files'], tables, selections):
        reason = np.full(len(grid), REASON_OTHER, dtype=int)
        for k, r in zip(s['indices'], s['reasons']):
            pos = int(np.argmin(np.abs(grid - t['wl'][k])))
            if (abs(grid[pos] - t['wl'][k]) <= tolerance):
                reason[pos] = max(reason[pos], r)
        tol_parts = []
        for y in (t['reps'], t['ieps']):
            window = (t['wl'] >= grid[0]) & (t['wl'] <= grid[-1])
            floor = config['floor'] * np.max(np.abs(y[window]))
            tol_parts.append(np.where(window, np.maximum(config['threshold'] * np.abs(y), floor), 0.0))
        infos.append({
            'file_name': name,
            'header': t['header'],
            'wl_orig': t['wl'],
            'reps_orig': t['reps'],
            'ieps_orig': t['ieps'],
            'num_window_data': s['num_window_data'],
            'num_selected': len(s['indices']),
            'wl_filtered': grid,
            'reps_filtered': np.interp(grid, t['wl'], t['reps']),
            'ieps_filtered': np.interp(grid, t['wl'], t['ieps']),
            'reason': reason,
            'tol_reps': tol_parts[0],
            'tol_ieps': tol_parts[1]
        })
    return infos

## \brief Largest distance between the input data and the linear interpolation of the filtered data.
#
#  This function returns a dictionary object to make a quick estimate of the quality
#  of the chosen filter. The diagnostic is the maximum absolute offset between the
#  tabulated data in the filtered range and a segmented linear interpolation
#  touching all the filtered data, and its ratio to the tolerance.
#
#  \param[in] scan_info: `dict` A dictionary containing the results of a filtering
#             (one element of the result of `filter_files()`).
#  \returns result: `dict` A dictionary containing the wavelength of the maximum difference
#           in meters (`max_wavelength`), the value of the input data at that wavelength
#           (`max_value`), the value of the interpolated filtered functions at the same
#           wavelength (`max_fitted`), the offset between interpolation and data
#           (`max_difference`), the largest ratio between offset and tolerance
#           (`max_ratio`, at most 1 if every point is within the tolerance), and the
#           part where the difference was observed (`differing_set`, "real" or
#           "imaginary", empty if all the differences are 0).
def get_max_distance(scan_info):
    wl = scan_info['wl_orig']
    window = (wl >= scan_info['wl_filtered'][0]) & (wl <= scan_info['wl_filtered'][-1])
    result = {
        'max_wavelength': 0.0,
        'max_difference': 0.0,
        'max_fitted': 0.0,
        'max_value': 0.0,
        'max_ratio': 0.0,
        'differing_set': ""
    }
    for name, orig, filtered, tol in (
            ("real", scan_info['reps_orig'], scan_info['reps_filtered'], scan_info['tol_reps']),
            ("imaginary", scan_info['ieps_orig'], scan_info['ieps_filtered'], scan_info['tol_ieps'])):
        fitted = np.interp(wl[window], scan_info['wl_filtered'], filtered)
        diff = np.abs(fitted - orig[window])
        if (len(diff) == 0):
            continue
        k = int(np.argmax(diff))
        if (diff[k] > result['max_difference']):
            result['max_difference'] = float(diff[k])
            result['max_wavelength'] = float(wl[window][k])
            result['max_fitted'] = float(fitted[k])
            result['max_value'] = float(orig[window][k])
            result['differing_set'] = name
        with np.errstate(divide='ignore', invalid='ignore'):
            ratio = np.where(tol[window] > 0.0, diff / tol[window], np.where(diff > 0.0, np.inf, 0.0))
        result['max_ratio'] = max(result['max_ratio'], float(np.max(ratio)))
    return result

## \brief Parse the command line arguments.
#
#  The script behaviour can be modified through a set of optional arguments.
#  The purpose of this function is to parse the command line in search for
#  such arguments and prepare the execution accordingly. The options with a
#  value accept both `--option=VALUE` and `--option VALUE`, and their names
#  both '-' and '_' (e.g. `--wl-start` and `--wl_start`).
#
#  \param[in] args: `list(str)` The command line arguments, without the script name.
#  \returns config: `dict` A dictionary containing the script configuration.
#  \throws FilterError With exit code 2 for an invalid command line.
def parse_arguments(args):
    config = {
        'input_files': [],
        'output_files': [],
        'help_mode': False,
        'version_mode': False,
        'force_peaks': True,
        'make_plots': allow_plots,
        'step': 0.0,
        'rel_step': 0.05,
        'threshold': 0.01,
        'floor': 1.0e-3,
        'wl_start': 0.0,
        'wl_end': 0.0,
        'wl_tolerance': 0.0,
        'wl_units': 'micrometers'
    }
    flags = {
        '--help': 'help_mode', '--version': 'version_mode',
        '--no-peaks': 'force_peaks', '--no-plots': 'make_plots'
    }
    valued = {
        '--in': 'input_files', '--out': 'output_files', '--step': 'step',
        '--rel-step': 'rel_step', '--threshold': 'threshold', '--floor': 'floor',
        '--wl-start': 'wl_start', '--wl-stop': 'wl_end', '--wl-tol': 'wl_tolerance',
        '--wl-units': 'wl_units'
    }
    output_given = False
    a = 0
    while (a < len(args)):
        arg = args[a]
        name, has_value, value = arg.partition('=')
        name = '--' + name[2:].replace('_', '-') if name.startswith('--') else name
        if (name in flags and not has_value):
            key = flags[name]
            config[key] = (key in ('help_mode', 'version_mode'))
        elif (name in valued):
            if (not has_value):
                a += 1
                if (a == len(args)):
                    raise FilterError("option {0:s} needs a value.".format(name), 2)
                value = args[a]
            key = valued[name]
            if (key in ('input_files', 'output_files')):
                config[key] = [item for item in value.split(',') if item != ""]
                output_given = output_given or key == 'output_files'
            elif (key == 'wl_units'):
                if (value not in WL_FACTORS):
                    raise FilterError("unrecognized wavelength units \"{0:s}\".".format(value), 2)
                config[key] = value
            else:
                try:
                    config[key] = float(value)
                except ValueError:
                    raise FilterError("option {0:s} needs a number, not \"{1:s}\".".format(name, value), 2)
                if (config[key] < 0.0):
                    raise FilterError("option {0:s} cannot be negative.".format(name), 2)
        else:
            raise FilterError("unrecognized argument \"{0:s}\" (see --help).".format(arg), 2)
        a += 1
    if (config['help_mode'] or config['version_mode']):
        return config
    if (not output_given):
        for name_in in config['input_files']:
            stem = name_in.rsplit('.', 1)[0] if '.' in name_in.split('/')[-1] else name_in
            config['output_files'].append(stem + "_filtered.csv")
    elif (len(config['output_files']) != len(config['input_files'])):
        raise FilterError("the output list (--out) does not match the input list (--in).", 2)
    for name_in, name_out in zip(config['input_files'], config['output_files']):
        if (name_in == name_out):
            raise FilterError("the output file {0:s} would overwrite its input.".format(name_out), 2)
    if (len(set(config['output_files'])) != len(config['output_files'])):
        raise FilterError("the output files (--out) must be different.", 2)
    if (config['threshold'] <= 0.0 and config['floor'] <= 0.0):
        raise FilterError("the tolerance is 0: set --threshold or --floor.", 2)
    return config

## \brief Make a quick-look plot with MATPLOTLIB.
#
#  \param[in] scan_infos: `list` A list of dictionaries with the filtered tables.
#  \param[in] wl_units: `string` The name of the units for the wavelength scale.
def plot_data(scan_infos, wl_units):
    cname_array = ['red', 'blue', 'green', 'purple', 'orange', 'cyan', 'grey', 'black']
    factor = WL_FACTORS[wl_units]
    for i, scan_info in enumerate(scan_infos):
        label = scan_info['file_name'].split('/')[-1]
        rcname = cname_array[(2 * i) % 8]
        icname = cname_array[(2 * i + 1) % 8]
        wl_orig = scan_info['wl_orig'] * factor
        wl_filtered = scan_info['wl_filtered'] * factor
        plt.plot(wl_orig, scan_info['reps_orig'], color=rcname, marker='', ls='-',
                 label=label + r" $\mathfrak{Re}(\varepsilon)$")
        plt.plot(wl_filtered, scan_info['reps_filtered'], color=rcname, marker='o', ls='', fillstyle='none')
        plt.plot(wl_orig, scan_info['ieps_orig'], color=icname, marker='', ls='--',
                 label=label + r" $\mathfrak{Im}(\varepsilon)$")
        plt.plot(wl_filtered, scan_info['ieps_filtered'], color=icname, marker='s', ls='', fillstyle='none')
    plt.xscale('log')
    plt.xlabel("Wavelength ({0:s})".format(wl_units))
    plt.ylabel(r"$\mathfrak{Re}(\varepsilon)$, $\mathfrak{Im}(\varepsilon)$ (lines: data, markers: filtered)")
    plt.legend(loc="best")
    plt.show()

## \brief Print a command-line help summary.
def print_help():
    print("      ###############################################                 ")
    print("      #                                             #                 ")
    print("      #          NPTM_code FILTER_CONSTANTS         #                 ")
    print("      #                                             #                 ")
    print("      ###############################################                 ")
    print("                                                                      ")
    print("Select the wavelengths of tables of dielectric constants.             ")
    print("                                                                      ")
    print("Usage: \"./filter_constants.py --in INPUT [options]\"                 ")
    print("                                                                      ")
    print("Input files: lines \"wavelength in meters,Re(eps),Im(eps)\", with     ")
    print("strictly increasing wavelengths; lines starting with '#' are a header.")
    print("The selected points are tabulated points: the first and the last of  ")
    print("the window, the significant maxima and minima, and enough points for  ")
    print("the linear interpolation to reproduce all the data within the         ")
    print("tolerance and for the spacing not to exceed the regular step. With    ")
    print("several files, the window is the range that all of them cover, and   ")
    print("all the outputs share one grid (the union of the selections), with   ")
    print("the values interpolated from the original data.                       ")
    print("                                                                      ")
    print("Valid options are:                                                    ")
    print("--in FILES            Comma separated list of input files (mandatory).")
    print("--out FILES           Comma separated list of output files (optional, ")
    print("                      but, if given, must be as many as for --in;     ")
    print("                      default: INPUT_filtered.csv).                   ")
    print("--help                Print this help and exit.                       ")
    print("--no-peaks            Do not force the maxima and minima of the real  ")
    print("                      and imaginary parts (default is forcing them).  ")
    print("--no-plots            Disable plotting the solution with MATPLOTLIB   ")
    print("                      (default is enable plots).                      ")
    print("--threshold=VALUE     Relative tolerance of the linear interpolation  ")
    print("                      between the selected points (default is 0.01).  ")
    print("--floor=VALUE         Smallest tolerance, as a fraction of the largest")
    print("                      absolute value of each part in the window, for  ")
    print("                      values close to 0 (default is 0.001).           ")
    print("--step=VALUE          Largest spacing in meters between selected      ")
    print("                      points, where the data allow it (use 0 to       ")
    print("                      disable; default is 0).                         ")
    print("--rel-step=VALUE      Largest spacing between selected points, as a   ")
    print("                      fraction of the wavelength (use 0 to disable;   ")
    print("                      default is 0.05). With --step too, the smaller  ")
    print("                      spacing applies.                                ")
    print("--wl-start=VALUE      Starting wavelength in meters for the filtering ")
    print("                      window.                                         ")
    print("--wl-stop=VALUE       Ending wavelength in meters for the filtering   ")
    print("                      window.                                         ")
    print("--wl-tol=VALUE        Minimum separation in meters to consider two    ")
    print("                      wavelength values as distinct in multiple files ")
    print("                      (default is 0.001 times the shortest wavelength ")
    print("                      of the window).                                 ")
    print("--wl-units=UNITS      Units of the wavelengths in the plots and in the")
    print("                      messages (nm, um, mm, cm, dm, m or their names; ")
    print("                      default is micrometers). The files are always   ")
    print("                      in meters.                                      ")
    print("--version             Print script version and exit.                  ")
    print("                                                                      ")

## \brief Write the filtered data to an output file.
#
#  The file starts with the header of the input file and a line with the
#  filtering settings; the data lines have 10 significant digits, so that
#  the wavelengths of the files written on one grid are equal.
#
#  \param[in] file_name: `string` The name of the file to be written.
#  \param[in] scan_info: `dict` A dictionary with the filtered table.
#  \param[in] config: `dict` The script configuration.
#  \throws FilterError If the file cannot be written.
def write_output_file(file_name, scan_info, config):
    try:
        with open(file_name, 'w') as output_file:
            output_file.write(scan_info['header'])
            output_file.write(
                "# Filtered by filter_constants.py v{0:s} from {1:s}: threshold={2:g}, floor={3:g}, step={4:g}, rel-step={5:g}{6:s}.\n".format(
                    __version__, scan_info['file_name'].split('/')[-1], config['threshold'], config['floor'],
                    config['step'], config['rel_step'], "" if config['force_peaks'] else ", no peaks"
                )
            )
            for w, r, i in zip(scan_info['wl_filtered'], scan_info['reps_filtered'], scan_info['ieps_filtered']):
                output_file.write("{0:.9E},{1:.9E},{2:.9E}\n".format(w, r, i))
    except OSError as ex:
        raise FilterError("cannot write {0:s} ({1:s}).".format(file_name, ex.strerror if ex.strerror else str(ex)))

## \cond
if __name__ == "__main__":
    sys.exit(main())
## \endcond

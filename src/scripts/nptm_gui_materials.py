#   Copyright (C) 2025   INAF - Osservatorio Astronomico di Cagliari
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

## @package nptm_gui_materials
#  \ingroup python_tools
#  \brief Optical functions of the model builder GUI.
#
#  The module reads the files of optical functions of a configuration,
#  checks them against the range of the calculation, tells which sphere
#  types use them, extracts the values that a built model uses at its
#  scales, and plots them with `matplotlib` (imported only by the drawing
#  function). It needs only the standard library otherwise, so that its
#  logic can be tested without a display.

import cmath
import os

import nptm_model
import nptm_gui_config as gc

## \brief Largest tabulated wavelength (in m) that looks like a wavelength in meters.
#
#  The files give the wavelengths in meters: a larger value (for instance
#  0.5 for 0.5 micrometers) suggests another unit.
MAX_WAVELENGTH = 1.0e-2

## \brief Number of points above which the tabulated values are drawn without markers.
MAX_MARKERS = 200

## \brief Number of used values above which they are drawn with smaller circles.
MAX_USED_MARKERS = 60

## \brief Quantities that the plot can show: (key, menu text).
QUANTITIES = (
    ("eps", "Dielectric function \u03b5' + i\u03b5''"),
    ("nk", "Refractive index n + ik"),
)

## \brief A table of optical functions read from a file.
class Table:
    ## \brief Create an empty table.
    #
    #  \param path: `str` Path of the file.
    def __init__(self, path):
        ## \brief Path of the file.
        self.path = path
        ## \brief Tabulated wavelengths, in meters.
        self.wavelengths = []
        ## \brief Line numbers of the data in the file (from 1).
        self.lines = []
        ## \brief Real parts of the dielectric function.
        self.real = []
        ## \brief Imaginary parts of the dielectric function.
        self.imag = []
        ## \brief First comment line of the file, without the `#` (its description).
        self.description = ""
        ## \brief Problems found in the file: list of (level, text), level `WARNING` or `ERROR`.
        self.problems = []

## \brief Read a file of optical functions and check its contents.
#
#  The lines are read as `nptm_model.read_optical_constants()` reads them
#  (comment lines start with `#`, data lines have the wavelength, the real
#  and the imaginary part separated by commas); the lines that it would
#  skip, the wavelengths that do not grow and the values that do not look
#  like meters are reported as problems.
#
#  \param path: `str` Path of the file.
#  \return table: `Table` The table, with its problems (an error if the file
#  cannot be read).
def read_table(path):
    table = Table(path)
    name = os.path.basename(path)
    skipped = []
    try:
        with open(path, 'r') as data:
            for number, line in enumerate(data, start=1):
                if line.startswith('#'):
                    text = line[1:].strip()
                    if not table.description and text:
                        table.description = text
                    continue
                if not line.strip():
                    continue
                parts = line.split(',')
                try:
                    if len(parts) != 3:
                        raise ValueError()
                    values = [float(p) for p in parts]
                except ValueError:
                    skipped.append(number)
                    continue
                table.lines.append(number)
                table.wavelengths.append(values[0])
                table.real.append(values[1])
                table.imag.append(values[2])
    except OSError as ex:
        table.problems.append(("ERROR", "%s cannot be read (%s)."%(name, ex.strerror or str(ex))))
        return table
    except UnicodeDecodeError:
        table.problems.append(("ERROR", "%s is not a text file."%name))
        return table
    if skipped:
        table.problems.append((
            "WARNING", "%s: %d line%s skipped (not \"wavelength, real part, imaginary part\"): %s%s."%(
                name, len(skipped), "s" if len(skipped) > 1 else "", ", ".join(str(n) for n in skipped[:5]),
                ", ..." if len(skipped) > 5 else "")))
    if len(table.wavelengths) < 2:
        table.problems.append(("ERROR", "%s has %s."%(
            name, "no optical functions" if not table.wavelengths else "only one wavelength")))
        return table
    steps = [b - a for a, b in zip(table.wavelengths, table.wavelengths[1:])]
    if any(step <= 0.0 for step in steps):
        bad = [i + 2 for i, step in enumerate(steps) if step <= 0.0]
        table.problems.append((
            "ERROR", "%s: the wavelengths must grow from one line to the next (data line%s %s)."%(
                name, "s" if len(bad) > 1 else "", ", ".join(str(n) for n in bad[:5]) + (", ..." if len(bad) > 5 else ""))))
    if min(table.wavelengths) <= 0.0:
        table.problems.append(("ERROR", "%s has wavelengths that are not positive."%name))
    elif max(table.wavelengths) > MAX_WAVELENGTH:
        table.problems.append((
            "WARNING", "%s: the largest wavelength is %g m; the files give the wavelengths in meters "
            "(are these micrometers or nanometers?)."%(name, max(table.wavelengths))))
    return table

## \brief Number of data lines shown by the preview of a file.
PREVIEW_ROWS = 2000

## \brief Rows of the preview of a table of optical functions.
#
#  \param table: `Table` The table.
#  \param limit: `int` Largest number of rows (`PREVIEW_ROWS` by default).
#  \return preview: `tuple(list, str)` The rows, as (line number in the
#  file, [wavelength, real part, imaginary part] texts), and a note on what
#  is shown.
def preview_rows(table, limit=PREVIEW_ROWS):
    rows = [
        (line, ["%.6e"%w, "%.6g"%r, "%.6g"%i])
        for line, w, r, i in zip(table.lines[:limit], table.wavelengths, table.real, table.imag)
    ]
    name = os.path.basename(table.path)
    if not table.wavelengths:
        note = "%s: no data lines."%name
    else:
        note = "%s: %d data line%s"%(name, len(table.wavelengths), "" if len(table.wavelengths) == 1 else "s")
        if len(table.wavelengths) > limit:
            note += " (the first %d shown)"%limit
        note += ", with their line numbers in the file."
    if table.description:
        note = table.description + "\n" + note
    if table.problems:
        note += " Problems: see the Optical functions tab."
    return rows, note

## \brief Cache of the tables read, by path: ((modification time, size), table).
_TABLES: dict = {}

## \brief A table of optical functions, read again only if its file changed.
#
#  \param path: `str` Path of the file.
#  \return table: `Table` The table, as returned by `read_table()`.
def cached_table(path):
    try:
        stat = os.stat(path)
        key = (stat.st_mtime_ns, stat.st_size)
    except OSError:
        key = None
    cached = _TABLES.get(path)
    if key is not None and cached is not None and cached[0] == key:
        return cached[1]
    table = read_table(path)
    if key is not None:
        _TABLES[path] = (key, table)
    return table

## \brief Materials of the sphere types of a configuration.
#
#  \param model: `dict` The model configuration.
#  \return materials: `list(dict)` For each material of each type, in order:
#  `type` (number, from 1), `label` (as in the materials table of the type)
#  and `value` (the file index with `diel_flag` 0, the pair of real and
#  imaginary parts with -1, None if the configuration does not give it).
def type_materials(model):
    app = gc.application(model)
    files = gc.uses_files(model)
    result = []
    for i, row in enumerate(gc.type_rows(model)):
        labels = gc.material_labels(app, files, i, row['layers'])
        values = list(row['materials'])
        for m, label in enumerate(labels):
            if files:
                value = values[m] if m < len(values) else None
            else:
                value = tuple(values[2 * m:2 * m + 2]) if 2 * m + 1 < len(values) else None
            result.append({'type': i + 1, 'label': label, 'value': value})
    return result

## \brief Files of optical functions of a configuration and their uses.
#
#  \param model: `dict` The model configuration.
#  \param base: `str` Folder of the YAML file (the paths are relative to it).
#  \return files: `list(dict)` For each file of `dielec_file`, in order:
#  `index` (from 1), `name` (as in the configuration), `path` (absolute)
#  and `uses` (texts such as "type 1, material 1 (layer 1)").
def file_entries(model, base):
    folder = str(gc.get_setting(model, 'material_settings', 'dielec_path', ".") or ".")
    if not os.path.isabs(folder):
        folder = os.path.join(base, folder)
    names = gc.get_setting(model, 'material_settings', 'dielec_file', []) or []
    materials = type_materials(model) if gc.uses_files(model) else []
    result = []
    for i, name in enumerate(names):
        uses = []
        for material in materials:
            try:
                used = material['value'] is not None and int(float(material['value'])) == i + 1
            except (TypeError, ValueError):
                used = False
            if used:
                uses.append("type %d, %s"%(material['type'], material['label'][0].lower() + material['label'][1:]))
        result.append({
            'index': i + 1, 'name': str(name), 'path': os.path.normpath(os.path.join(folder, str(name))),
            'uses': uses
        })
    return result

## \brief Range of the calculation in wavelength.
#
#  \param model: `dict` The model configuration.
#  \return range: `tuple(float, float)` First and last wavelength (in
#  meters), or None if the scale variable is not the wavelength or the
#  values are not valid.
def wavelength_range(model):
    if str(gc.get_setting(model, 'radiation_settings', 'scale_name', "XI")) != "WAVELENGTH":
        return None
    try:
        start = float(gc.get_setting(model, 'radiation_settings', 'scale_start', 0.0))
        end = float(gc.get_setting(model, 'radiation_settings', 'scale_end', 0.0))
    except (TypeError, ValueError):
        return None
    if start <= 0.0 or end < start:
        return None
    return (start, end)

## \brief Problems of a table of optical functions with the range of the calculation.
#
#  `INTERPOLATE` needs the table to cover the whole range; `GRID` computes
#  the tabulated wavelengths within the range, so it needs at least one.
#
#  \param table: `Table` The table.
#  \param model: `dict` The model configuration.
#  \return problems: `list(tuple(str, str))` (level, text) for each problem.
def range_problems(table, model):
    span = wavelength_range(model)
    if span is None or len(table.wavelengths) < 2:
        return []
    name = os.path.basename(table.path)
    start, end = span
    mode = str(gc.get_setting(model, 'material_settings', 'match_mode', "GRID"))
    low, high = min(table.wavelengths), max(table.wavelengths)
    if mode == "INTERPOLATE":
        if start < low or end > high:
            return [("ERROR", "%s covers %s, not the whole range of the calculation (%s): INTERPOLATE needs it."%(
                name, format_range(low, high), format_range(start, end)))]
        return []
    inside = sum(1 for w in table.wavelengths if start <= w <= end)
    if inside == 0:
        return [("ERROR", "%s has no wavelength in the range of the calculation (%s): GRID computes only "
                 "the tabulated ones."%(name, format_range(start, end)))]
    return []

## \brief Problems of the files of optical functions that a configuration uses.
#
#  \param model: `dict` The model configuration.
#  \param base: `str` Folder of the YAML file (the paths are relative to it).
#  \return problems: `list(tuple(str, str))` (level, text) for each problem
#  of the files used by some material (none with `diel_flag` -1).
def file_problems(model, base):
    result = []
    if not gc.uses_files(model):
        return result
    for entry in file_entries(model, base):
        if entry['uses']:
            table = cached_table(entry['path'])
            result += table.problems + range_problems(table, model)
    return result

## \brief Text of a range of wavelengths, in micrometers.
#
#  \param low: `float` First wavelength, in meters.
#  \param high: `float` Last wavelength, in meters.
#  \return text: `str` The text, such as "0.42-0.6 um".
def format_range(low, high):
    return "%.4g-%.4g \u00b5m"%(low * 1.0e6, high * 1.0e6)

## \brief Values that a built model uses for a file, at its scales.
#
#  \param sconf: `dict` The scatterer configuration of the built model.
#  \param index: `int` Index of the file (from 1).
#  \return values: `tuple(list, list, list)` Wavelengths, real and imaginary
#  parts, from the first material that uses the file (they are the same
#  for all), or None if no material uses it or the model has no
#  tabulated optical functions.
def used_values(sconf, index):
    if sconf is None or int(sconf.get('idfc', -1)) != 0 or 'rdc0' not in sconf:
        return None
    for i in range(sconf['configurations']):
        for j in range(nptm_model.material_count(sconf, i)):
            if int(sconf['dielec_id'][i][j]) == index:
                count = int(sconf['nxi'])
                return (list(sconf['vec_xi'][:count]), list(sconf['rdc0'][j][i][:count]),
                        list(sconf['idc0'][j][i][:count]))
    return None

## \brief Refractive index of a dielectric constant.
#
#  \param real: `float` Real part of the dielectric constant.
#  \param imag: `float` Imaginary part of the dielectric constant.
#  \return index: `tuple(float, float)` n and k, with n + ik the square root
#  of the constant with non-negative real part.
def refractive_index(real, imag):
    root = cmath.sqrt(complex(real, imag))
    if root.real < 0.0:
        root = -root
    return (root.real, root.imag)

## \brief Text of a dielectric constant and of its refractive index.
#
#  \param real: `float` Real part of the dielectric constant.
#  \param imag: `float` Imaginary part of the dielectric constant.
#  \return text: `str` The text, such as "eps = 2.25 + 0i, n = 1.5 + 0i".
def format_constant(real, imag):
    n, k = refractive_index(real, imag)
    return "\u03b5 = %.6g %s %.6gi, n = %.6g %s %.6gi"%(
        real, "-" if imag < 0 else "+", abs(imag), n, "-" if k < 0 else "+", abs(k))

## \brief Rows of the information table of a file.
#
#  \param entry: `dict` The file, as returned by `file_entries()`.
#  \param table: `Table` Its table.
#  \param model: `dict` The model configuration.
#  \param used: `tuple` The values used by the built model (`used_values()`), or None.
#  \return rows: `list(tuple(str, str, str))` (label, value, level) for each row.
def file_rows(entry, table, model, used):
    rows = []
    if table.description:
        rows.append(("Description", table.description, "INFO"))
    if len(table.wavelengths) >= 2:
        rows.append(("Tabulated", "%d wavelengths, %s"%(
            len(table.wavelengths), format_range(min(table.wavelengths), max(table.wavelengths))), "INFO"))
    rows.append(("Used by", "; ".join(entry['uses']) if entry['uses'] else "no material", "INFO"))
    span = wavelength_range(model)
    mode = str(gc.get_setting(model, 'material_settings', 'match_mode', "GRID"))
    if span is not None:
        text = "%s, %s"%(format_range(*span), mode)
        if used is not None:
            text += ": %d wavelength%s"%(len(used[0]), "" if len(used[0]) == 1 else "s")
        rows.append(("Calculation", text, "INFO"))
    for level, text in table.problems + range_problems(table, model):
        rows.append(("Error" if level == "ERROR" else "Warning", text, level))
    return rows

## \brief Rows of the constants of the sphere types (`diel_flag` -1).
#
#  \param model: `dict` The model configuration.
#  \return rows: `list(tuple(str, str, str))` (label, value, level) for each material.
def constant_rows(model):
    rows = []
    for material in type_materials(model):
        label = "Type %d, %s"%(material['type'], material['label'][0].lower() + material['label'][1:])
        value = material['value']
        try:
            rows.append((label, format_constant(float(value[0]), float(value[1])), "INFO"))
        except (TypeError, ValueError, IndexError):
            rows.append((label, "not given", "ERROR"))
    return rows

## \brief Row of the external medium.
#
#  \param model: `dict` The model configuration.
#  \return row: `tuple(str, str, str)` (label, value, level).
def medium_row(model):
    try:
        value = float(gc.get_setting(model, 'material_settings', 'extern_diel', 1.0))
    except (TypeError, ValueError):
        return ("External medium", "not valid", "ERROR")
    if value <= 0.0:
        return ("External medium", "%g: the dielectric constant must be positive"%value, "ERROR")
    return ("External medium", format_constant(value, 0.0), "INFO")

## \brief Draw a table of optical functions and the values that a model uses.
#
#  Two plots share the wavelength axis (in micrometers): the real part of
#  the quantity above, the imaginary part below. The range of the
#  calculation is shaded, and the values used at the scales of the built
#  model are drawn as circles.
#
#  \param figure: `matplotlib.figure.Figure` The figure (cleared first).
#  \param table: `Table` The table (None to draw only a message).
#  \param used: `tuple` The values used by the built model (`used_values()`), or None.
#  \param options: `dict` `quantity` (`eps` or `nk`), `whole` (the whole table,
#  otherwise the range of the calculation), `log` (logarithmic wavelengths),
#  `span` (the range of the calculation, or None) and `message` (a text drawn
#  instead of the plots, or None).
def draw_table(figure, table, used, options):
    figure.clear()
    if table is None or len(table.wavelengths) < 2 or options.get('message'):
        axes = figure.add_subplot(111)
        axes.set_axis_off()
        axes.text(0.5, 0.5, options.get('message') or "No optical functions to draw.",
                  ha='center', va='center', wrap=True, transform=axes.transAxes)
        return
    nk = options.get('quantity') == "nk"
    top = figure.add_subplot(211)
    bottom = figure.add_subplot(212, sharex=top)
    ## \brief The two parts of the quantity drawn.
    def parts(real, imag):
        if not nk:
            return list(real), list(imag)
        pairs = [refractive_index(r, i) for r, i in zip(real, imag)]
        return [p[0] for p in pairs], [p[1] for p in pairs]
    x = [w * 1.0e6 for w in table.wavelengths]
    first, second = parts(table.real, table.imag)
    marker = "." if len(x) <= MAX_MARKERS else None
    name = os.path.basename(table.path)
    top.plot(x, first, color="#1f5fa8", marker=marker, markersize=4, linewidth=1.2, label=name)
    bottom.plot(x, second, color="#b23a1f", marker=marker, markersize=4, linewidth=1.2, label=name)
    if used is not None and used[0]:
        ux = [w * 1.0e6 for w in used[0]]
        ufirst, usecond = parts(used[1], used[2])
        size = 5 if len(ux) <= MAX_USED_MARKERS else 3
        for axes, values in ((top, ufirst), (bottom, usecond)):
            axes.plot(ux, values, linestyle="none", marker="o", markersize=size, markerfacecolor="none",
                      markeredgecolor="#e08a00", markeredgewidth=0.8, label="used by the model")
    span = options.get('span')
    for axes in (top, bottom):
        if span is not None:
            axes.axvspan(span[0] * 1.0e6, span[1] * 1.0e6, color="#888888", alpha=0.15, linewidth=0)
        axes.grid(True, alpha=0.3)
        if options.get('log'):
            axes.set_xscale('log')
    top.set_ylabel("n" if nk else "\u03b5'")
    bottom.set_ylabel("k" if nk else "\u03b5''")
    bottom.set_xlabel("Wavelength (\u00b5m)")
    top.tick_params(labelbottom=False)
    top.legend(loc='best', fontsize='small')
    if span is not None and not options.get('whole'):
        low, high = span[0] * 1.0e6, span[1] * 1.0e6
        if options.get('log'):
            low, high = low / 1.1, high * 1.1
        else:
            margin = 0.03 * (high - low) if high > low else 0.05 * high
            low, high = low - margin, high + margin
        top.set_xlim(low, high)
        start, end = span[0] * 1.0e6, span[1] * 1.0e6
        used_parts = parts(used[1], used[2]) if used is not None and used[0] else ([], [])
        for axes, values, extra in ((top, first, used_parts[0]), (bottom, second, used_parts[1])):
            # The limits of the values follow the range of the calculation
            # (not its margins, where the functions may change steeply).
            inside = [v for w, v in zip(x, values) if start <= w <= end] + list(extra)
            if inside:
                vmin, vmax = min(inside), max(inside)
                pad = 0.08 * (vmax - vmin) if vmax > vmin else 0.05 * abs(vmax) + 1.0e-3
                axes.set_ylim(vmin - pad, vmax + pad)
    figure.tight_layout()

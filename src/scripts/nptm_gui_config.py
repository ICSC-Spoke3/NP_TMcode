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

## @package nptm_gui_config
#  \ingroup python_tools
#  \brief Settings of the model builder GUI, without any GUI toolkit.
#
#  The module describes the settings of the YAML configuration of
#  `model_maker.py` (section, key, label, type, default value, choices, help
#  text, and when each setting applies), converts them between the text of
#  the GUI fields and the YAML values, and handles the table of the sphere
#  types. `model_builder.py` builds its panels from these descriptions; the
#  model itself is built by `nptm_model.py`.
#
#  The module needs only the standard library, so that it can be tested
#  without a display.

import copy
import math
import os

from contextlib import contextmanager

import nptm_model

## \brief The sections of the YAML configuration, in the order of the files.
SECTIONS = (
    'system_settings', 'runtime', 'input_settings', 'output_settings',
    'particle_settings', 'material_settings', 'radiation_settings',
    'geometry_settings'
)

## \brief Applications of the configuration (`particle_settings:application`).
APPLICATIONS = ("SPHERE", "CLUSTER", "INCLUSION")

## \brief Description of a setting of the YAML configuration.
#
#  `kind` is one of `int`, `float`, `str`, `choice`, `flag` (0 or 1),
#  `folder`, `strs` (a list of strings, edited as a list) and `box` (no
#  value or three numbers).
class Field:
    ## \brief Describe a setting.
    #
    #  \param section: `str` YAML section.
    #  \param key: `str` YAML key.
    #  \param label: `str` Label of the GUI field.
    #  \param kind: `str` Type of the value.
    #  \param default: Default value (a YAML value).
    #  \param help: `str` Help text (tooltip).
    #  \param choices: `tuple` Allowed values, for `choice` settings (optional).
    #  \param applies: `callable` Function of the model configuration telling
    #  whether the setting is used (optional: always).
    #  \param unit: `str` Unit shown next to the field (optional).
    #  \param as_list: `bool` Whether a `choice` value is stored as a list of
    #  one item (optional).
    #  \param choice_labels: `dict` Descriptions of the values of a `choice`
    #  setting, shown after them (optional: the values alone).
    def __init__(self, section, key, label, kind, default, help, choices=None, applies=None, unit="", as_list=False,
                 choice_labels=None):
        ## \brief YAML section.
        self.section = section
        ## \brief YAML key.
        self.key = key
        ## \brief Label of the GUI field.
        self.label = label
        ## \brief Type of the value.
        self.kind = kind
        ## \brief Default value.
        self.default = default
        ## \brief Help text.
        self.help = help
        ## \brief Allowed values of a `choice` setting.
        self.choices = choices
        ## \brief Function of the configuration telling whether the setting is used.
        self.applies = applies
        ## \brief Unit of the value.
        self.unit = unit
        ## \brief Whether a `choice` value is stored as a list of one item.
        self.as_list = as_list
        ## \brief Descriptions of the values of a `choice` setting.
        self.choice_labels = choice_labels or {}

    ## \brief Whether the setting is used by a configuration.
    #
    #  \param model: `dict` The model configuration.
    #  \return used: `bool` True if the setting applies.
    def is_used(self, model):
        return True if self.applies is None else bool(self.applies(model))

## \brief Value of a setting of a configuration, or a default.
#
#  \param model: `dict` The model configuration.
#  \param section: `str` YAML section.
#  \param key: `str` YAML key.
#  \param default: Value returned if the setting is missing (optional).
#  \return value: The value.
def get_setting(model, section, key, default=None):
    block = model.get(section, None)
    if not isinstance(block, dict):
        return default
    return block.get(key, default)

## \brief Set a setting of a configuration, creating its section if needed.
#
#  \param model: `dict` The model configuration.
#  \param section: `str` YAML section.
#  \param key: `str` YAML key.
#  \param value: The value.
def set_setting(model, section, key, value):
    if not isinstance(model.get(section, None), dict):
        model[section] = {}
    model[section][key] = value

## \brief Application of a configuration.
#
#  \param model: `dict` The model configuration.
#  \return application: `str` `SPHERE`, `CLUSTER` or `INCLUSION`.
def application(model):
    return str(get_setting(model, 'particle_settings', 'application', "CLUSTER"))

## \brief Whether a configuration gives no sphere coordinates (random particle).
#
#  \param model: `dict` The model configuration.
#  \return random: `bool` True if the positions are generated randomly.
def is_random(model):
    if (application(model) == "SPHERE" and int(get_setting(model, 'particle_settings', 'n_spheres', 1)) == 1):
        return False
    return len(get_setting(model, 'geometry_settings', 'x_coords', []) or []) == 0

## \brief Whether a configuration uses the sphere positions.
#
#  A single sphere computed by `np_sphere` has no position.
#
#  \param model: `dict` The model configuration.
#  \return used: `bool` True if the positions are used.
def positions_used(model):
    return not (application(model) == "SPHERE" and int(get_setting(model, 'particle_settings', 'n_spheres', 1)) == 1)

## \brief Whether a configuration uses tabulated optical functions (`diel_flag` 0).
#
#  \param model: `dict` The model configuration.
#  \return tabulated: `bool` True for files of optical functions.
def uses_files(model):
    return int(get_setting(model, 'material_settings', 'diel_flag', -1)) == 0

## \cond
_not_sphere = lambda m: application(m) != "SPHERE"
_random = is_random
_files = uses_files
_steps = lambda m: int(get_setting(m, 'radiation_settings', 'step_flag', 0)) != 0
## \endcond

## \brief The settings shown by the GUI, by panel: (panel title, group title, fields).
#
#  The sphere types (`n_types`, `radii`, `n_layers`, `rad_frac`,
#  `dielec_id`, `diel_func`) are edited in tables (see `type_rows()`), and
#  so are the spheres (`sph_types`, `x_coords`, `y_coords`, `z_coords`: see
#  `sphere_rows()`); their number (`n_spheres`) is a field too.
PANELS = (
    ("Particle", "Particle", (
        Field('particle_settings', 'application', "Application", 'choice', "CLUSTER",
              "Program that computes the model: np_sphere, np_cluster or np_inclusion.",
              choices=APPLICATIONS),
        Field('particle_settings', 'n_spheres', "Number of spheres", 'int', 4,
              "Number of spheres of the particle (for an inclusion, the host sphere included): "
              "the rows of the Spheres page, or the spheres that the random generators place. "
              "Changing it adds spheres after the last one or removes the last ones."),
        Field('geometry_settings', 'zero_tolerance', "Zero coordinates below", 'float', 1.0e-12,
              "Coordinates of the sphere centres smaller than this length are written as 0: a centre "
              "at a tiny distance from the origin makes the HJV step of np_cluster and np_inclusion "
              "fail or give NaN results (0: keep the coordinates as they are).",
              applies=positions_used, unit="m"),
    )),
    ("Particle", "Random generation", (
        Field('system_settings', 'rnd_engine', "Random engine", 'choice', "LOOSE",
              "LOOSE (default): spheres ejected in random directions until they touch the aggregate; "
              "COMPACT: compact packing eroded from outside (all types with the same radius).",
              choices=("LOOSE", "COMPACT"), applies=_random),
        Field('system_settings', 'rnd_seed', "Random seed", 'int', 1,
              "Seed of the random sequence (the same seed gives the same particle).",
              applies=_random),
        Field('particle_settings', 'max_rad', "Maximum radius", 'float', 1.0e-6,
              "Maximum distance from the origin of the surface of the spheres.",
              applies=_random, unit="m"),
        Field('particle_settings', 'num_trials', "Attempts per sphere", 'int', 100,
              "LOOSE engine: attempts to place each sphere before giving up.",
              applies=_random),
        Field('particle_settings', 'num_core', "Core spheres", 'int', 1,
              "LOOSE engine: number of first spheres kept centred on the origin.",
              applies=_random),
        Field('particle_settings', 'bound_box', "Bounding box", 'box', [],
              "Sizes of the box, centred on the origin, that contains the particle along x, y, z "
              "(three values in meters, or none), for both engines.",
              applies=_random, unit="m"),
    )),
    ("Materials", "Optical functions", (
        Field('material_settings', 'diel_flag', "Optical functions", 'choice', -1,
              "-1: one dielectric constant per odd layer, with XI as a scale factor for lengths; "
              "0: optical functions tabulated against the wavelength, read from files.",
              choices=(-1, 0), choice_labels={-1: "one dielectric constant per material", 0: "files of optical functions"}),
        Field('material_settings', 'extern_diel', "External medium", 'float', 1.0,
              "Dielectric constant of the external medium."),
        Field('material_settings', 'dielec_path', "Folder of the files", 'folder', ".",
              "Folder of the files of optical functions (relative to the folder of the YAML file).",
              applies=_files),
        Field('material_settings', 'dielec_file', "Files", 'strs', [],
              "Files of optical functions, in the order of their indices in the materials of the "
              "sphere types (1 is the first file). Select a file to see its contents in the preview "
              "below and to plot it in the Optical functions tab, beside the view of the model.",
              applies=_files),
        Field('material_settings', 'dielec_fmt', "File format", 'choice', ["CSV"],
              "Format of the files, the same for all (CSV: wavelength, real part, imaginary part).",
              choices=("CSV",), applies=_files, as_list=True),
        Field('material_settings', 'match_mode', "Wavelengths", 'choice', "GRID",
              "GRID: compute the wavelengths of the files within the range (every file used must "
              "tabulate them); "
              "INTERPOLATE: interpolate the optical functions at the wavelengths of the range.",
              choices=("GRID", "INTERPOLATE"), applies=_files),
    )),
    ("Radiation", "Incident field and scales", (
        Field('radiation_settings', 'polarization', "Polarization", 'choice', "LINEAR",
              "Polarization of the incident field.", choices=("LINEAR", "CIRCULAR")),
        Field('radiation_settings', 'scale_name', "Scale variable", 'choice', "XI",
              "XI: scale factors (with one constant per material, diel_flag -1); "
              "WAVELENGTH: wavelengths in meters (with tabulated optical functions, diel_flag 0).",
              choices=("XI", "WAVELENGTH")),
        Field('radiation_settings', 'scale_start', "First scale", 'float', 1.0,
              "First value of the scale variable."),
        Field('radiation_settings', 'scale_end', "Last scale", 'float', 1.0,
              "Last value of the scale variable."),
        Field('radiation_settings', 'scale_step', "Scale step", 'float', 1.0,
              "Step of the scale variable (not used with the GRID wavelengths of the files)."),
        Field('radiation_settings', 'step_flag', "Scales in the file", 'choice', 0,
              "0: write every scale in the scatterer file; 1: write the first one and the step.",
              choices=(0, 1), choice_labels={0: "every scale", 1: "first scale and step"}),
        Field('radiation_settings', 'wp', "Peak omega (WP)", 'float', 2.99792458e8,
              "Peak angular frequency, in rad/s: the reference of the scale variable."),
        Field('radiation_settings', 'xip', "Peak scale (XIP)", 'float', 1.0,
              "Value of the scale variable at the peak."),
    )),
    ("Geometry", "Expansion orders and integration", (
        Field('geometry_settings', 'li', "Internal order (LI)", 'int', 4,
              "Maximum order of the field expansion of each sphere."),
        Field('geometry_settings', 'le', "External order (LE)", 'int', 4,
              "Maximum order of the expansion of the field of the whole particle (not used by np_sphere).",
              applies=_not_sphere),
        Field('geometry_settings', 'npnt', "Points in transition layers", 'int', 149,
              "Integration points in the transition layers."),
        Field('geometry_settings', 'npntts', "Points in the other layers", 'int', 300,
              "Integration points in the layers that are not transition layers."),
        Field('geometry_settings', 'iavm', "Averaging mode (IAVM)", 'int', 0,
              "Averaging mode of np_cluster and np_inclusion.", applies=_not_sphere),
        Field('geometry_settings', 'isam', "Reference planes (ISAM)", 'int', 0,
              "< 0: scattering plane; 0: meridional planes; 1: scattering plane across the z axis; "
              "> 1: across the z axis with a fixed scattering angle (see the user's manual)."),
        Field('output_settings', 'jwtm', "T-matrix scale (JWTM)", 'int', 0,
              "Index of the scale whose transition matrix is written (0 for none)."),
    )),
    ("Geometry", "Incident directions", (
        Field('geometry_settings', 'in_th_start', "Theta: first", 'float', 0.0, "First incident theta.", unit="deg"),
        Field('geometry_settings', 'in_th_step', "Theta: step", 'float', 0.0, "Step of the incident theta.", unit="deg"),
        Field('geometry_settings', 'in_th_end', "Theta: last", 'float', 0.0, "Last incident theta.", unit="deg"),
        Field('geometry_settings', 'in_ph_start', "Phi: first", 'float', 0.0, "First incident phi.", unit="deg"),
        Field('geometry_settings', 'in_ph_step', "Phi: step", 'float', 0.0, "Step of the incident phi.", unit="deg"),
        Field('geometry_settings', 'in_ph_end', "Phi: last", 'float', 0.0, "Last incident phi.", unit="deg"),
    )),
    ("Geometry", "Scattered directions", (
        Field('geometry_settings', 'sc_th_start', "Theta: first", 'float', 0.0,
              "First scattered theta (with ISAM > 1, THS - TH gives the fixed scattering angle).", unit="deg"),
        Field('geometry_settings', 'sc_th_step', "Theta: step", 'float', 0.0, "Step of the scattered theta.", unit="deg"),
        Field('geometry_settings', 'sc_th_end', "Theta: last", 'float', 0.0, "Last scattered theta.", unit="deg"),
        Field('geometry_settings', 'sc_ph_start', "Phi: first", 'float', 0.0,
              "First scattered phi (not used with ISAM >= 1).", unit="deg"),
        Field('geometry_settings', 'sc_ph_step', "Phi: step", 'float', 0.0, "Step of the scattered phi.", unit="deg"),
        Field('geometry_settings', 'sc_ph_end', "Phi: last", 'float', 0.0, "Last scattered phi.", unit="deg"),
    )),
    ("Hardware", "Memory and devices", (
        Field('system_settings', 'max_host_ram', "Host memory per node", 'float', 0.0,
              "HOST_RAM_GB: host memory that the calculation may use on each node (0: what is available).",
              unit="GiB"),
        Field('system_settings', 'max_gpu_ram', "GPU memory per GPU", 'float', 0.0,
              "GPU_RAM_GB: memory that the calculation may use on each GPU, used as it is "
              "(0: 90% of the free GPU memory).", unit="GiB"),
        Field('system_settings', 'memory_policy', "Memory policy", 'choice', "STOP",
              "STOP: stop before the calculation if it does not fit; FORCE_LARGE_RUN: warn and run anyway.",
              choices=("STOP", "FORCE_LARGE_RUN")),
        Field('system_settings', 'device_policy', "Device policy", 'choice', "STOP",
              "STOP: stop if a GPU is missing or fails; USE_CPU_FALLBACK: warn and invert on the CPU.",
              choices=("STOP", "USE_CPU_FALLBACK")),
    )),
    ("Hardware", "Runtime options", (
        Field('runtime', 'inv_mode', "Inversion", 'choice', "LU",
              "Matrix inversion: LU factorization, GESV (linear system), RBT (MAGMA only).",
              choices=("LU", "GESV", "RBT")),
        Field('runtime', 'refinement', "Iterative refinement", 'flag', 0,
              "Refine the inverse matrices (more memory: see the user's manual)."),
        Field('runtime', 'inv_accuracy', "Refinement target", 'float', 1.0e-7,
              "Target of the largest element of the residual matrix."),
        Field('runtime', 'ref_iterations', "Refinement iterations", 'int', 5,
              "Maximum number of refinement iterations."),
        Field('runtime', 'dyn_orders', "Dynamic orders", 'flag', 1,
              "Lower the expansion orders where the size parameter allows it."),
        Field('runtime', 'quadruple', "Double-double inversion", 'flag', 0,
              "USE_QUADRUPLE: invert the matrices on the GPU in double-double precision (about 32 digits; builds with OpenMP offload)."),
        Field('runtime', 'offload', "GPU offload", 'flag', 1,
              "USE_OFFLOAD: compute and invert the cluster matrix on the GPU (np_cluster builds with MAGMA and offload)."),
        Field('runtime', 'tolerance', "Overlap tolerance", 'float', 0.0,
              "Allowed overlap between spheres (0: the default of the programs).", unit="m"),
        Field('runtime', 'debug_am', "Write cluster matrices", 'flag', 0,
              "DEBUG_AM: write the cluster matrices to text files (debugging)."),
    )),
    ("Files", "Input files", (
        Field('input_settings', 'input_folder', "Folder", 'folder', ".",
              "Folder of the input files (relative to the folder of the YAML file)."),
        Field('input_settings', 'spheres_file', "Scatterer file", 'str', "DEDFB",
              "Name of the scatterer file."),
        Field('input_settings', 'geometry_file', "Geometry file", 'str', "DCLU",
              "Name of the geometry file."),
        Field('system_settings', 'make_3D', "Export a 3D model (OBJ)", 'flag', 0,
              "Write an OBJ model of the particle next to the geometry file (requires pyvista)."),
    )),
)

## \brief All the fields of `PANELS`, in order.
#
#  \return fields: `list(Field)` The fields.
def all_fields():
    return [field for panel, group, fields in PANELS for field in fields]

## \brief Text of a value of a `choice` setting in its GUI field.
#
#  \param field: `Field` The setting.
#  \param choice: One of the values of `field.choices`.
#  \return text: `str` The value, followed by its description if the
#  setting has one (for instance "0: files of optical functions").
def choice_text(field, choice):
    label = field.choice_labels.get(choice, None)
    return str(choice) if label is None else "%s: %s"%(str(choice), label)

## \brief Text of a setting for its GUI field.
#
#  \param field: `Field` The setting.
#  \param value: The YAML value (None for the default).
#  \return text: `str` The text (for a `choice` setting, the value with its
#  description, see `choice_text()`).
def format_value(field, value):
    if value is None:
        value = field.default
    if field.kind in ('strs', 'box'):
        return ", ".join(str(v) for v in (value or []))
    if field.as_list:
        value = value[0] if isinstance(value, list) and len(value) > 0 else field.choices[0]
    if field.kind == 'choice':
        for choice in field.choices:
            if str(choice) == str(value):
                return choice_text(field, choice)
    return str(value)

## \brief Items of a list setting, as texts of a list editor.
#
#  \param field: `Field` The setting (`strs` or `box`).
#  \param value: The YAML value (None for the default).
#  \return texts: `list(str)` The texts of the items.
def format_items(field, value):
    if value is None:
        value = field.default
    return [str(v) for v in (value or [])]

## \brief YAML value of the items of a list editor.
#
#  \param field: `Field` The setting (`strs` or `box`).
#  \param texts: `list(str)` The texts of the items.
#  \return value: `list` The YAML value.
#  \throws ValueError: if an item is not valid, with a message for the user.
def parse_items(field, texts):
    texts = [t.strip() for t in texts]
    if field.kind == 'strs':
        return [t for t in texts if t != ""]
    if all(t == "" for t in texts):
        return []
    try:
        values = [float(t) for t in texts]
    except ValueError:
        raise ValueError("%s: three numbers are needed, or none."%field.label)
    if len(values) != 3 or min(values) <= 0.0:
        raise ValueError("%s: three positive numbers are needed, or none."%field.label)
    return values

## \brief Parse a comma-separated list.
#
#  \param text: `str` Comma-separated values (spaces and brackets allowed).
#  \param convert: `callable` Conversion of each item.
#  \return values: `list` The values.
def parse_list(text, convert):
    text = text.strip().strip('[]')
    if (text.strip() == ""):
        return []
    return [convert(item.strip().strip('"\'')) for item in text.split(',') if item.strip() != ""]

## \brief YAML value of the text of a GUI field.
#
#  \param field: `Field` The setting.
#  \param text: `str` The text of the field.
#  \return value: The YAML value.
#  \throws ValueError: if the text is not a valid value, with a message for the user.
def parse_value(field, text):
    text = text.strip()
    try:
        if field.kind == 'int':
            return int(text)
        if field.kind == 'float':
            return float(text)
        if field.kind == 'flag':
            value = int(text)
            if value not in (0, 1):
                raise ValueError()
            return value
        if field.kind == 'choice':
            for choice in field.choices:
                if text in (str(choice), choice_text(field, choice)):
                    return [choice] if field.as_list else choice
            raise ValueError()
        if field.kind == 'strs':
            return parse_list(text, str)
        if field.kind == 'box':
            return parse_items(field, parse_list(text, str) or [""])
        return text
    except ValueError:
        expected = {
            'int': "an integer", 'float': "a number", 'flag': "0 or 1",
            'choice': "one of " + ", ".join(str(c) for c in (field.choices or ())),
        }.get(field.kind, "a value")
        raise ValueError("%s: \"%s\" is not %s."%(field.label, text, expected))

## \brief A new configuration, with every setting of the GUI.
#
#  The default model is a cluster of four touching spheres of one type, with
#  one dielectric constant per material and one scale: it builds without files
#  of optical functions.
#
#  \return model: `dict` The model configuration.
def new_config():
    model = {section: {} for section in SECTIONS}
    for field in all_fields():
        set_setting(model, field.section, field.key, copy.deepcopy(field.default))
    r = 5.0e-8
    model['particle_settings'].update({
        'n_spheres': 4, 'n_types': 1, 'sph_types': [1, 1, 1, 1],
        'n_layers': [1], 'radii': [r], 'rad_frac': [[1.0]], 'dielec_id': [[1]]
    })
    model['material_settings'].update({'diel_flag': -1, 'extern_diel': 1.0, 'diel_func': [[2.25, 0.0]]})
    model['geometry_settings'].update({
        'x_coords': [-3.0 * r, -r, r, 3.0 * r], 'y_coords': [0.0, 0.0, 0.0, 0.0],
        'z_coords': [0.0, 0.0, 0.0, 0.0]
    })
    return model

## \brief Complete a configuration with the defaults of the missing settings.
#
#  The settings that the GUI does not know are kept as they are.
#
#  \param model: `dict` The model configuration (not modified).
#  \return model: `dict` A completed copy.
def complete_config(model):
    result = copy.deepcopy(model) if model else {}
    for section in SECTIONS:
        if not isinstance(result.get(section, None), dict):
            result[section] = {}
    for field in all_fields():
        if field.key not in result[field.section]:
            result[field.section][field.key] = copy.deepcopy(field.default)
    particle = result['particle_settings']
    for key in ('n_layers', 'radii', 'rad_frac', 'dielec_id'):
        particle.setdefault(key, [])
    particle.setdefault('n_types', len(particle['radii']))
    geometry = result['geometry_settings']
    for key in ('x_coords', 'y_coords', 'z_coords'):
        geometry.setdefault(key, [])
    particle.setdefault('sph_types', [])
    particle.setdefault('n_spheres', max(1, len(geometry['x_coords'] or []), len(particle['sph_types'] or [])))
    result['material_settings'].setdefault('diel_func', [])
    return result

## \brief Convert the old forms of the materials of a configuration.
#
#  Configurations written for earlier versions of `model_maker.py` could
#  give one dielectric constant per layer in `diel_func`, and 1 + layers / 2
#  file indices in `dielec_id` for an even number of layers. The back end
#  accepts them with a warning; the GUI converts them when it opens them, as
#  the back end reads them (the constants of the odd layers; the first
#  indices).
#
#  \param model: `dict` The model configuration (modified).
#  \return messages: `list(str)` What was converted (empty if nothing).
def upgrade_materials(model):
    messages = []
    app = application(model)
    particle = model.get('particle_settings', {}) or {}
    layers = particle.get('n_layers', []) or []
    for key, files in (('dielec_id', True), ('diel_func', False)):
        values = particle.get(key, []) if files else get_setting(model, 'material_settings', key, [])
        values = values or []
        for i in range(min(len(values), len(layers))):
            if not isinstance(values[i], list):
                continue
            nshl = int(layers[i])
            n_radii, expected = expected_counts(app, 0 if files else -1, i, nshl)
            given = values[i]
            if files and len(given) == expected + 1 and nshl % 2 == 0:
                values[i] = given[:expected]
                messages.append("type %d: the last file index is not used with %d layers and was removed."%(i + 1, nshl))
            elif (not files and len(given) == 2 * nshl and len(given) != expected
                  and not (app == "INCLUSION" and i == 0)):
                values[i] = [v for k in range(0, nshl, 2) for v in given[2 * k:2 * k + 2]]
                messages.append("type %d: one dielectric constant per layer was given; the constants of the "
                                "odd layers are kept (the programs read only those)."%(i + 1))
    return messages

## \brief Number of layer radii and of materials of a sphere type.
#
#  As the programs read them (see `nptm_model.material_count()`): one
#  fractional radius per layer and one material per odd layer,
#  (layers + 1) / 2, given as the index of a file (`diel_flag` 0) or as two
#  numbers, the real and imaginary parts of the dielectric constant
#  (`diel_flag` -1). The first type of an inclusion has one more radius and
#  one more material (the external coating of the aggregate).
#
#  \param app: `str` The application.
#  \param diel_flag: `int` The `diel_flag` setting.
#  \param type_index: `int` Index of the type (0 for the first).
#  \param layers: `int` Number of layers of the type.
#  \return counts: `tuple(int, int)` Expected numbers of layer radii and of
#  material values (file indices, or real and imaginary parts).
def expected_counts(app, diel_flag, type_index, layers):
    extra = 1 if (app == "INCLUSION" and type_index == 0) else 0
    radii = layers + extra
    materials = (int(layers) + 1) // 2 + extra
    if (int(diel_flag) != 0):
        materials *= 2
    return (radii, materials)

## \brief Rows of the sphere types table of a configuration.
#
#  \param model: `dict` The model configuration.
#  \return rows: `list(dict)` For each type: `radius` (float), `layers` (int),
#  `rad_frac` (list of float) and `materials` (list: file indices with
#  `diel_flag` 0, real and imaginary parts of the constants with -1).
def type_rows(model):
    particle = model.get('particle_settings', {}) or {}
    n_types = int(particle.get('n_types', 0) or 0)
    files = uses_files(model)
    materials = particle.get('dielec_id', []) if files else get_setting(model, 'material_settings', 'diel_func', [])
    rows = []
    for i in range(n_types):
        ## \brief Item of a list of the types, or a default.
        def item(key, default):
            values = particle.get(key, []) or []
            return values[i] if i < len(values) else default
        rows.append({
            'radius': float(item('radii', 0.0)),
            'layers': int(item('n_layers', 1)),
            'rad_frac': list(item('rad_frac', [1.0])),
            'materials': list(materials[i]) if i < len(materials or []) else ([1] if files else [1.0, 0.0])
        })
    return rows

## \brief Store the rows of the sphere types table in a configuration.
#
#  Sets `n_types`, `radii`, `n_layers`, `rad_frac` and, depending on
#  `diel_flag`, `dielec_id` or `diel_func`.
#
#  \param model: `dict` The model configuration (modified).
#  \param rows: `list(dict)` Rows as returned by `type_rows()`.
def set_type_rows(model, rows):
    particle = model.setdefault('particle_settings', {})
    particle['n_types'] = len(rows)
    particle['radii'] = [float(row['radius']) for row in rows]
    particle['n_layers'] = [int(row['layers']) for row in rows]
    particle['rad_frac'] = [[float(v) for v in row['rad_frac']] for row in rows]
    if uses_files(model):
        particle['dielec_id'] = [[int(v) for v in row['materials']] for row in rows]
    else:
        set_setting(model, 'material_settings', 'diel_func', [[float(v) for v in row['materials']] for row in rows])

## \brief Columns of the sphere types table: (title, unit).
#
#  The layers of the selected type are edited in two more tables: see
#  `radius_labels()` and `material_columns()`.
#
#  \return columns: `tuple` The titles and units of the columns.
def type_columns():
    return (("Radius", "m"), ("Layers", ""))

## \brief Texts of a row of the sphere types table.
#
#  \param row: `dict` A row as returned by `type_rows()`.
#  \return texts: `list(str)` The texts of the cells.
def format_type_row(row):
    return [str(row['radius']), str(row['layers'])]

## \brief Row of the sphere types table from the texts of its cells.
#
#  The lists of the layers keep their values, and grow or shrink to the
#  numbers that the new number of layers needs (see `fit_layers()`).
#
#  \param texts: `list(str)` The texts of the cells (radius, layers).
#  \param row: `dict` The current row, as returned by `type_rows()`.
#  \param model: `dict` The model configuration.
#  \param type_index: `int` Index of the type (0 for the first).
#  \return row: `dict` The new row.
#  \throws ValueError: if a cell is not valid, with a message for the user.
def parse_type_row(texts, row, model, type_index):
    try:
        radius = float(texts[0].strip())
    except ValueError:
        raise ValueError("Radius: \"%s\" is not a number."%texts[0].strip())
    try:
        layers = int(texts[1].strip())
    except ValueError:
        raise ValueError("Layers: \"%s\" is not an integer."%texts[1].strip())
    if (radius <= 0.0):
        raise ValueError("Radius: the radius must be positive.")
    if (layers < 1):
        raise ValueError("Layers: a sphere type needs at least one layer.")
    result = copy.deepcopy(row)
    result['radius'] = radius
    result['layers'] = layers
    return fit_layers(result, model, type_index)

## \brief Fit the layer lists of a type to its number of layers.
#
#  The layer radii are kept if they are as many as the layers and valid
#  (see `radii_problems()`); otherwise they are spread evenly up to 1
#  (1/n, 2/n, ..., 1). The external coating of the first type of an
#  inclusion keeps its fraction if it was above 1, otherwise it gets one
#  that includes the spheres given (see `default_coating()`). Missing
#  materials repeat the last one; extra items are removed.
#
#  \param row: `dict` A row as returned by `type_rows()`.
#  \param model: `dict` The model configuration.
#  \param type_index: `int` Index of the type (0 for the first).
#  \return row: `dict` The fitted row (a copy).
def fit_layers(row, model, type_index):
    files = uses_files(model)
    diel_flag = 0 if files else -1
    n_radii, n_materials = expected_counts(application(model), diel_flag, type_index, row['layers'])
    result = copy.deepcopy(row)
    layers = int(result['layers'])
    old = [float(v) for v in result['rad_frac']]
    coating = old[-1] if (old and old[-1] > 1.0) else None
    own = [v for v in old if v <= 1.0]
    if len(own) != layers or radii_problems("CLUSTER", type_index, own):
        own = [(i + 1) / float(layers) for i in range(layers)]
    if n_radii > layers:
        own.append(coating if coating is not None else default_coating(model))
    result['rad_frac'] = own
    materials = list(result['materials'])
    if files:
        materials = materials[:n_materials]
        while len(materials) < n_materials:
            materials.append(materials[-1] if materials else 1)
    else:
        materials = materials[:n_materials]
        while len(materials) < n_materials:
            materials += materials[-2:] if len(materials) >= 2 else [1.0, 0.0]
    result['materials'] = materials
    return result

## \brief Problems of the layer radii of a type.
#
#  The fractions of the radius at the outer surface of the layers must be
#  positive and strictly increasing; only the first type of an inclusion
#  may go beyond 1, with its last fraction (the external coating). The
#  rules are those of `nptm_model.layer_radii_problems()`, which
#  `model_maker.py` applies too.
#
#  \param app: `str` The application.
#  \param type_index: `int` Index of the type (0 for the first).
#  \param rad_frac: `list(float)` The fractions, from the innermost layer.
#  \return problems: `list(tuple(int, str))` (index of the fraction,
#  message) for each problem.
def radii_problems(app, type_index, rad_frac):
    return nptm_model.layer_radii_problems(app, type_index, rad_frac)

## \brief Fraction of the radius of type 1 for a new external coating.
#
#  The coating of an inclusion is centred in the origin and must include
#  all the spheres: with explicit positions, the fraction is the one of the
#  smallest enclosing sphere, plus 10% (at least 1.1); otherwise 2.
#
#  \param model: `dict` The model configuration.
#  \return fraction: `float` The fraction of the radius of type 1.
def default_coating(model):
    types = type_rows(model)
    if not types or types[0]['radius'] <= 0.0:
        return 2.0
    radii = [row['radius'] for row in types]
    extent = 0.0
    for row in sphere_rows(model):
        if row['x'] is None or row['y'] is None or row['z'] is None:
            return 2.0
        t = row['type'] if (row['type'] is not None and 0 < row['type'] <= len(radii)) else 1
        extent = max(extent, math.sqrt(row['x'] ** 2 + row['y'] ** 2 + row['z'] ** 2) + radii[t - 1])
    fraction = max(1.1, 1.1 * extent / radii[0])
    return math.ceil(fraction * 100.0) / 100.0

## \brief Whether a sphere type can be given to spheres.
#
#  \param model: `dict` The model configuration.
#  \param type_index: `int` Index of the type (0 for the first).
#  \return valid: `bool` True if the type has a positive radius and valid
#  layer radii.
def type_valid(model, type_index):
    rows = type_rows(model)
    if not 0 <= type_index < len(rows):
        return False
    row = rows[type_index]
    return row['radius'] > 0.0 and not radii_problems(application(model), type_index, row['rad_frac'])

## \brief Labels of the layer radii of a type (one row each).
#
#  \param app: `str` The application.
#  \param type_index: `int` Index of the type (0 for the first).
#  \param layers: `int` Number of layers of the type.
#  \return labels: `list(str)` The labels.
def radius_labels(app, type_index, layers):
    labels = ["Layer %d"%(i + 1) for i in range(layers)]
    if (app == "INCLUSION" and type_index == 0):
        labels.append("External coating")
    return labels

## \brief Columns of the materials table of a type.
#
#  \param files: `bool` Whether the materials are file indices (`diel_flag` 0).
#  \return columns: `tuple(str)` The titles.
def material_columns(files):
    return ("File index",) if files else ("Re(epsilon)", "Im(epsilon)")

## \brief Labels of the materials of a type (one row each).
#
#  The materials are those of the odd layers (1, 3, ...) and, for the host
#  type of an inclusion, of the external coating: a file index each with
#  tabulated optical functions, a real and an imaginary part with `diel_flag` -1.
#
#  \param app: `str` The application.
#  \param files: `bool` Whether the materials are file indices (`diel_flag` 0).
#  \param type_index: `int` Index of the type (0 for the first).
#  \param layers: `int` Number of layers of the type.
#  \return labels: `list(str)` The labels.
def material_labels(app, files, type_index, layers):
    n_radii, n_materials = expected_counts(app, 0 if files else -1, type_index, layers)
    if not files:
        n_materials //= 2
    labels = []
    host = (app == "INCLUSION" and type_index == 0)
    for i in range(n_materials):
        if host and i == n_materials - 1:
            labels.append("External coating")
        else:
            labels.append("Material %d (layer %d)"%(i + 1, 2 * i + 1))
    return labels

## \brief Rows of the materials table of a type, as texts.
#
#  \param row: `dict` A row as returned by `type_rows()`.
#  \param files: `bool` Whether the materials are file indices (`diel_flag` 0).
#  \return rows: `list(list(str))` One row per material.
def format_materials(row, files):
    values = [str(v) for v in row['materials']]
    if files:
        return [[v] for v in values]
    return [values[i:i + 2] for i in range(0, len(values), 2)]

## \brief Materials of a type from the texts of its table.
#
#  \param rows: `list(list(str))` The texts, one row per material.
#  \param files: `bool` Whether the materials are file indices (`diel_flag` 0).
#  \return materials: `list` File indices, or real and imaginary parts in turn.
#  \throws ValueError: if a cell is not valid, with a message for the user.
def parse_materials(rows, files):
    materials = []
    for i, texts in enumerate(rows):
        for text in texts:
            try:
                materials.append(int(text.strip()) if files else float(text.strip()))
            except ValueError:
                what = "an integer file index" if files else "a number"
                raise ValueError("material %d: \"%s\" is not %s."%(i + 1, text.strip(), what))
        if files and materials[-1] < 1:
            raise ValueError("material %d: file indices start from 1."%(i + 1))
    return materials

## \brief Layer radii of a type from the texts of its table.
#
#  \param texts: `list(str)` The texts, one per layer.
#  \return rad_frac: `list(float)` The fractions of the radius.
#  \throws ValueError: if a cell is not valid, with a message for the user.
def parse_radii(texts):
    values = []
    for i, text in enumerate(texts):
        try:
            values.append(float(text.strip()))
        except ValueError:
            raise ValueError("layer radius %d: \"%s\" is not a number."%(i + 1, text.strip()))
    return values

## \brief Rows of the spheres table of a configuration.
#
#  \param model: `dict` The model configuration.
#  \return rows: `list(dict)` For each sphere: `type` (int, or None for
#  random types) and `x`, `y`, `z` (floats, or None for random positions).
def sphere_rows(model):
    value = get_setting(model, 'particle_settings', 'n_spheres', 1)
    nsph = max(0, int(value)) if value is not None else 1
    types = get_setting(model, 'particle_settings', 'sph_types', []) or []
    coords = [get_setting(model, 'geometry_settings', k, []) or [] for k in ('x_coords', 'y_coords', 'z_coords')]
    rows = []
    for i in range(nsph):
        row = {'type': int(types[i]) if i < len(types) else None}
        for name, values in zip(('x', 'y', 'z'), coords):
            row[name] = float(values[i]) if i < len(values) else None
        rows.append(row)
    return rows

## \brief Store the rows of the spheres table in a configuration.
#
#  \param model: `dict` The model configuration (modified).
#  \param rows: `list(dict)` Rows as returned by `sphere_rows()`.
#  \param random_positions: `bool` Whether the positions are generated
#  (empty coordinates).
#  \param random_types: `bool` Whether the types are random (empty types;
#  only with random positions).
def set_sphere_rows(model, rows, random_positions, random_types):
    set_setting(model, 'particle_settings', 'n_spheres', len(rows))
    set_setting(model, 'particle_settings', 'sph_types',
                [] if random_types else [int(row['type'] or 1) for row in rows])
    for name, key in (('x', 'x_coords'), ('y', 'y_coords'), ('z', 'z_coords')):
        set_setting(model, 'geometry_settings', key,
                    [] if random_positions else [float(row[name] or 0.0) for row in rows])

## \brief Resize the spheres table, keeping the existing rows.
#
#  A new sphere has the type given by `new_sphere_type()` (the selected
#  type if it is legal, otherwise the lowest legal one; no type with random
#  types) and, when the rows have positions, touches the last sphere along
#  x (the first one is at the origin).
#
#  \param rows: `list(dict)` Rows as returned by `sphere_rows()`.
#  \param count: `int` The new number of spheres.
#  \param model: `dict` The model configuration (for the types and their radii).
#  \param selected: `int` The type selected by the user (optional: none).
#  \return rows: `list(dict)` The resized rows.
def resize_sphere_rows(rows, count, model, selected=None):
    rows = [dict(row) for row in rows[:count]]
    radii = [row['radius'] for row in type_rows(model)]
    ## \brief Radius of a sphere type (of the first one for an unknown type).
    def radius(t):
        return radii[t - 1] if (t is not None and 0 < t <= len(radii)) else (radii[0] if radii else 0.0)
    while len(rows) < count:
        if rows:
            last = rows[-1]
            row = dict(last)
            if last['type'] is not None:
                new_type = new_sphere_type(model, len(rows), selected)
                row['type'] = new_type if new_type is not None else last['type']
            if last['x'] is not None:
                row['x'] = last['x'] + radius(last['type']) + radius(row['type'])
        else:
            new_type = new_sphere_type(model, 0, selected)
            row = {'type': new_type if new_type is not None else 1, 'x': 0.0, 'y': 0.0, 'z': 0.0}
        rows.append(row)
    return rows

## \brief Types that a sphere can have.
#
#  All the defined types whose definition is valid (`type_valid()`),
#  except type 1 of an inclusion, which only the first sphere (the host
#  sphere) has.
#
#  \param model: `dict` The model configuration.
#  \param index: `int` Index of the sphere (0 for the first).
#  \return types: `list(int)` The legal types, in increasing order.
def legal_types(model, index):
    count = len(type_rows(model))
    if application(model) == "INCLUSION":
        candidates = [1] if index == 0 and count > 0 else list(range(2, count + 1))
    else:
        candidates = list(range(1, count + 1))
    return [t for t in candidates if type_valid(model, t - 1)]

## \brief Type of a new sphere.
#
#  The selected type, if it is legal for the sphere, otherwise the lowest
#  legal type; the first sphere of an inclusion is always of type 1.
#
#  \param model: `dict` The model configuration.
#  \param index: `int` Index of the new sphere (0 for the first).
#  \param selected: `int` The type selected by the user (None for none).
#  \return type: `int` The type, or None if no type is legal (an inclusion
#  with only the host type, or types whose definitions are not valid).
def new_sphere_type(model, index, selected=None):
    legal = legal_types(model, index)
    if not legal:
        return None
    return selected if selected in legal else legal[0]

## \brief Problem of the type of a sphere.
#
#  \param model: `dict` The model configuration.
#  \param index: `int` Index of the sphere (0 for the first).
#  \param sphere_type: `int` The type.
#  \return problem: `str` The message, or None if the type is legal.
def sphere_type_problem(model, index, sphere_type):
    count = len(type_rows(model))
    if not 1 <= sphere_type <= count:
        return "Type: %d is not a defined type (1 to %d)."%(sphere_type, count)
    if application(model) == "INCLUSION":
        if index == 0 and sphere_type != 1:
            return "Type: the first sphere of an inclusion is the host sphere, of type 1."
        if index > 0 and sphere_type == 1:
            return "Type: type 1 is the host sphere of the inclusion, only the first sphere can have it."
    if not type_valid(model, sphere_type - 1):
        return "Type: type %d is not valid (see its radius and layer radii on the Sphere types page)."%sphere_type
    return None

## \brief Sort the spheres by one column of the spheres table.
#
#  The sort is stable; the first sphere of an inclusion (the host) stays
#  first. Spheres without a value in the column (random) keep their order
#  after the others.
#
#  \param rows: `list(dict)` Rows as returned by `sphere_rows()`.
#  \param column: `int` Column of `sphere_columns()` (0 type, 1 x, 2 y, 3 z).
#  \param descending: `bool` Whether to sort from the largest value.
#  \param keep_first: `bool` Whether the first sphere stays first.
#  \return rows: `list(dict)` The sorted rows (copies).
def sort_sphere_rows(rows, column, descending, keep_first=False):
    key = ('type', 'x', 'y', 'z')[column]
    fixed = [dict(rows[0])] if (keep_first and rows) else []
    rest = [dict(row) for row in rows[len(fixed):]]
    valued = [row for row in rest if row[key] is not None]
    others = [row for row in rest if row[key] is None]
    valued.sort(key=lambda row: row[key], reverse=descending)
    return fixed + valued + others

## \brief Positions of spheres in a row along x, each touching the next.
#
#  Used when the positions of a random particle become explicit.
#
#  \param rows: `list(dict)` Rows as returned by `sphere_rows()`.
#  \param model: `dict` The model configuration (for the radii of the types).
#  \return rows: `list(dict)` The rows with positions.
def line_positions(rows, model):
    radii = [row['radius'] for row in type_rows(model)]
    result = []
    x = 0.0
    previous = 0.0
    for i, row in enumerate(rows):
        t = row['type'] if row['type'] is not None else 1
        r = radii[t - 1] if 0 < t <= len(radii) else 0.0
        x = 0.0 if i == 0 else x + previous + r
        previous = r
        result.append({'type': row['type'], 'x': x, 'y': 0.0, 'z': 0.0})
    return result

## \brief Spheres of a built model, with the type numbers of the configuration.
#
#  Used to show the generated types and positions of a random particle.
#
#  \param sconf: `dict` The scatterer configuration of `nptm_model.build_model()`.
#  \param gconf: `dict` The geometry configuration of `nptm_model.build_model()`.
#  \return spheres: `list(dict)` For each placed sphere: `type`, `x`, `y`, `z`
#  (as the rows of `sphere_rows()`).
def generated_spheres(sconf, gconf):
    nsph = int(sconf['nsph'])
    type_ids = sconf.get('type_ids', list(range(1, int(sconf['configurations']) + 1)))
    result = []
    for i in range(nsph):
        result.append({
            'type': int(type_ids[int(sconf['vec_types'][i]) - 1]),
            'x': float(gconf['vec_sph_x'][i]), 'y': float(gconf['vec_sph_y'][i]), 'z': float(gconf['vec_sph_z'][i])
        })
    return result

## \brief What the spheres table shows: the values of the configuration and,
#  for the random ones, the values of the last build.
#
#  \param model: `dict` The model configuration.
#  \param generated: `list(dict)` The spheres of the last build
#  (`generated_spheres()`), or None.
#  \param overlapping: `set(int)` Numbers (1-based) of the spheres that
#  overlap by more than the tolerance in the last build.
#  \param protruding: `set(int)` Numbers (1-based) of the spheres of an
#  inclusion that protrude from its external coating in the last build
#  (optional: none).
#  \return table: `dict` `rows` (texts of the cells), `labels` (of the rows),
#  `locked` (set of the columns that cannot be edited), `count` (text of the
#  number of spheres), `random_positions` and `random_types`.
def spheres_table(model, generated, overlapping, protruding=frozenset()):
    rows = sphere_rows(model)
    random_positions = is_random(model)
    random_types = len(get_setting(model, 'particle_settings', 'sph_types', []) or []) == 0
    locked = set()
    if random_types:
        locked.add(0)
    if random_positions or not positions_used(model):
        locked.update((1, 2, 3))
    texts = []
    labels = []
    shown = generated is not None and (random_positions or random_types)
    for i, row in enumerate(rows):
        values = dict(row)
        notes = []
        if shown:
            if i < len(generated):
                if random_types:
                    values['type'] = generated[i]['type']
                if random_positions:
                    for key in ('x', 'y', 'z'):
                        values[key] = generated[i][key]
                notes.append("generated")
            elif random_positions:
                notes.append("not placed")
        if (i + 1) in overlapping:
            notes.append("overlaps")
        if (i + 1) in protruding:
            notes.append("outside the coating")
        texts.append(format_sphere_row(values))
        labels.append("Sphere %d"%(i + 1) + (" (%s)"%", ".join(notes) if notes else ""))
    count = "%d sphere%s"%(len(rows), "" if len(rows) == 1 else "s")
    if shown and random_positions and len(generated) < len(rows):
        count += ", %d placed"%len(generated)
    return {
        'rows': texts, 'labels': labels, 'locked': locked, 'count': count,
        'random_positions': random_positions, 'random_types': random_types
    }

## \brief Columns of the spheres table: (title, unit).
#
#  \return columns: `tuple` The titles and units of the columns.
def sphere_columns():
    return (("Type", ""), ("x", "m"), ("y", "m"), ("z", "m"))

## \brief Texts of a row of the spheres table.
#
#  The coordinates are written with 9 significant digits, as many as the
#  geometry files keep (`%.8E`), so that the generated positions fit in
#  the table.
#
#  \param row: `dict` A row as returned by `sphere_rows()`.
#  \return texts: `list(str)` The texts (empty for random values).
def format_sphere_row(row):
    texts = ["" if row['type'] is None else str(row['type'])]
    for k in ('x', 'y', 'z'):
        texts.append("" if row[k] is None else "%.9g"%float(row[k]))
    return texts

## \brief Row of the spheres table from the texts of its cells.
#
#  \param texts: `list(str)` The texts (type, x, y, z).
#  \param random_positions: `bool` Whether the positions are generated.
#  \param random_types: `bool` Whether the types are random.
#  \return row: `dict` The row, as returned by `sphere_rows()`.
#  \throws ValueError: if a cell is not valid, with a message for the user.
def parse_sphere_row(texts, random_positions, random_types):
    row = {'type': None, 'x': None, 'y': None, 'z': None}
    if not random_types:
        try:
            row['type'] = int(texts[0].strip())
        except ValueError:
            raise ValueError("Type: \"%s\" is not an integer."%texts[0].strip())
    if not random_positions:
        for name, text in zip(('x', 'y', 'z'), texts[1:]):
            try:
                row[name] = float(text.strip())
            except ValueError:
                raise ValueError("%s: \"%s\" is not a number."%(name, text.strip()))
    return row

## \brief Resize the sphere types table, keeping the existing rows.
#
#  New rows copy the last one (or a homogeneous sphere of 50 nm).
#
#  \param rows: `list(dict)` Rows as returned by `type_rows()`.
#  \param n_types: `int` The new number of types.
#  \param files: `bool` Whether the materials are file indices (`diel_flag` 0).
#  \return rows: `list(dict)` The resized rows.
def resize_type_rows(rows, n_types, files):
    rows = [copy.deepcopy(row) for row in rows[:n_types]]
    while len(rows) < n_types:
        if rows:
            rows.append(copy.deepcopy(rows[-1]))
        else:
            rows.append({
                'radius': 5.0e-8, 'layers': 1, 'rad_frac': [1.0],
                'materials': [1] if files else [2.25, 0.0]
            })
    return rows

## \brief Check the sphere types table against the expected list lengths.
#
#  \param model: `dict` The model configuration.
#  \return problems: `list(str)` Messages for the user (empty if consistent).
def check_types(model):
    problems = []
    app = application(model)
    diel_flag = int(get_setting(model, 'material_settings', 'diel_flag', -1))
    files = (diel_flag == 0)
    for i, row in enumerate(type_rows(model)):
        n_radii, n_materials = expected_counts(app, diel_flag, i, row['layers'])
        if (row['radius'] <= 0.0):
            problems.append("type %d: the radius must be positive."%(i + 1))
        if (len(row['rad_frac']) != n_radii):
            problems.append("type %d: %d layer radii expected, %d given."%(i + 1, n_radii, len(row['rad_frac'])))
        for index, message in radii_problems(app, i, row['rad_frac']):
            problems.append("type %d, %s"%(i + 1, message))
        if (len(row['materials']) != n_materials):
            what = "material indices" if files else "values (real and imaginary parts)"
            problems.append("type %d: %d %s expected, %d given."%(i + 1, n_materials, what, len(row['materials'])))
        if files:
            n_files = len(get_setting(model, 'material_settings', 'dielec_file', []) or [])
            for index in row['materials']:
                if (int(index) < 1 or int(index) > n_files):
                    problems.append("type %d: file index %d, but %d files are listed."%(i + 1, int(index), n_files))
                    break
    return problems

## \brief Check the settings of the particle panel.
#
#  \param model: `dict` The model configuration.
#  \return problems: `list(str)` Messages for the user (empty if consistent).
def check_particle(model):
    problems = []
    nsph = int(get_setting(model, 'particle_settings', 'n_spheres', 0))
    n_types = int(get_setting(model, 'particle_settings', 'n_types', 0))
    if (nsph < 1):
        problems.append("the particle needs at least one sphere.")
    if (n_types < 1):
        problems.append("the particle needs at least one sphere type.")
    sph_types = get_setting(model, 'particle_settings', 'sph_types', []) or []
    if (len(sph_types) not in (0, nsph)):
        problems.append("%d sphere types given for %d spheres."%(len(sph_types), nsph))
    for t in sph_types:
        if (int(t) < 1 or int(t) > n_types):
            problems.append("sphere type %s is not between 1 and %d."%(str(t), n_types))
            break
    if (application(model) != "SPHERE" or nsph != 1):
        lengths = [len(get_setting(model, 'geometry_settings', k, []) or []) for k in ('x_coords', 'y_coords', 'z_coords')]
        if (len(set(lengths)) != 1):
            problems.append("the x, y and z coordinates have different lengths.")
        elif (lengths[0] not in (0, nsph)):
            problems.append("%d positions given for %d spheres."%(lengths[0], nsph))
        elif (lengths[0] == 0 and len(sph_types) != 0 and len(sph_types) != nsph):
            problems.append("random positions need one type per sphere, or none.")
    return problems

## \brief Check a configuration before building it.
#
#  These checks give clearer messages than the ones of `build_model()`,
#  which checks the configuration too.
#
#  \param model: `dict` The model configuration.
#  \return problems: `list(str)` Messages for the user (empty if consistent).
def check_config(model):
    return check_particle(model) + check_types(model)

## \brief Copy of a configuration ready for `nptm_model.build_model()`.
#
#  The GUI keeps every setting in the configuration, with an empty value
#  where a setting is not given; the back end expects some of them to be
#  missing instead (an empty `bound_box`, for instance, would be an invalid
#  box). The copy drops them.
#
#  \param model: `dict` The model configuration (not modified).
#  \return model: `dict` The copy to build.
def build_config(model):
    result = copy.deepcopy(model)
    particle = result.get('particle_settings', None)
    if isinstance(particle, dict) and len(particle.get('bound_box', None) or []) == 0:
        particle.pop('bound_box', None)
    return result

## \brief Folders of the input files of a built model that do not exist yet.
#
#  `model_maker.py` expects the input folder to exist; the GUI offers to
#  create it.
#
#  \param sconf: `dict` The scatterer configuration.
#  \param gconf: `dict` The geometry configuration.
#  \return folders: `list(str)` The missing folders.
def missing_folders(sconf, gconf):
    folders = []
    for conf in (sconf, gconf):
        folder = os.path.dirname(str(conf['out_file']))
        if (folder != "" and not os.path.isdir(folder) and folder not in folders):
            folders.append(folder)
    return folders

## \brief Copy of a configuration with absolute paths.
#
#  The folders of the input files and of the optical functions are made
#  absolute from the folder of the YAML file, so that the model can be built
#  without changing the current folder (as the worker thread of the view
#  does).
#
#  \param model: `dict` The model configuration (not modified).
#  \param base: `str` Folder of the YAML file.
#  \return model: `dict` The copy.
def absolute_paths(model, base):
    result = copy.deepcopy(model)
    for section, key in (('input_settings', 'input_folder'), ('material_settings', 'dielec_path')):
        value = get_setting(result, section, key, None)
        if value is not None and not os.path.isabs(str(value)):
            set_setting(result, section, key, os.path.normpath(os.path.join(base, str(value))))
    return result

## \brief Run code in a folder, then go back to the current one.
#
#  The paths of a configuration (`input_folder`, `dielec_path`) are relative
#  to the folder of its YAML file, as when `model_maker.py` runs in that folder.
#
#  \param folder: `str` The folder (None or empty to stay in the current one).
@contextmanager
def in_folder(folder):
    current = os.getcwd()
    if folder:
        os.chdir(folder)
    try:
        yield
    finally:
        os.chdir(current)

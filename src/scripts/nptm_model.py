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

## @package nptm_model
#  \ingroup python_tools
#  \brief Model building back end of `model_maker.py` and of the model builder GUI.
#
#  The module turns a model configuration (the dictionary read from the YAML
#  files of `model_maker.py`) into the scatterer and geometry configurations
#  of the programs, generates random particles, estimates the resources and
#  writes the legacy input files and the 3D model (OBJ).
#
#  The functions do not print and do not stop the interpreter: they report
#  their messages through a callback (`log(level, text)`, with `level` one of
#  `INFO`, `WARNING`), which defaults to printing them as `model_maker.py`
#  does, and they raise `ModelError` when the configuration cannot be built.
#
#  The module requires `numpy` and `yaml`; the OBJ export also requires
#  `pyvista`, imported only when it is used.

import math
import multiprocessing
import os
import random

from pathlib import Path

import numpy as np
import yaml

import nptm_estimates as est

## \brief Error in a model configuration: the model cannot be built.
class ModelError(Exception):
    pass

## \brief Print a message as `model_maker.py` does (`LEVEL: text`).
#
#  \param level: `str` The message level (`INFO`, `WARNING`).
#  \param text: `str` The message.
def print_message(level, text):
    print("%s: %s"%(level, text))

## \brief Whether the 3D export (`pyvista`) is available.
#
#  \return available: `bool` True if `pyvista` can be imported.
def pyvista_available():
    try:
        import pyvista
    except ModuleNotFoundError:
        return False
    return True

## \brief Read a model configuration from a YAML file.
#
#  \param model_file: `str` Path of the YAML file.
#  \return model: `dict` The model configuration.
def read_config(model_file):
    try:
        with open(model_file, 'r') as stream:
            model = yaml.safe_load(stream)
    except yaml.YAMLError:
        raise ModelError(str(model_file) + " is not a valid YAML file!")
    except FileNotFoundError:
        raise ModelError(str(model_file) + " was not found!")
    if not isinstance(model, dict):
        raise ModelError("could not parse " + str(model_file) + "!")
    return model

## \brief Write a model configuration to a YAML file.
#
#  The sections keep the order of the configuration dictionary; the comments
#  of a file read with `read_config()` are not preserved.
#
#  \param model: `dict` The model configuration.
#  \param model_file: `str` Path of the YAML file.
def write_config(model, model_file):
    with open(model_file, 'w') as stream:
        yaml.safe_dump(model, stream, sort_keys=False, default_flow_style=None)

## \brief Whether the configuration asks for the 3D export of the model.
#
#  \param model: `dict` The model configuration.
#  \return make_3d: `bool` The value of `system_settings:make_3D` (False if missing or 0).
def wants_3d(model):
    try:
        value = model['system_settings']['make_3D']
    except (KeyError, TypeError):
        return False
    return str(value).strip() not in ("0", "", "False", "false", "None")

## \brief Populate the dielectric constant data via interpolation.
#
#  \param sconf: `dict` Scatterer configuration dictionary.
def interpolate_constants(sconf):
    err_arg = ""
    try:
        for i in range(sconf['configurations']):
            for j in range(material_count(sconf, i)):
                file_idx = sconf['dielec_id'][i][j]
                dielec_path = Path(sconf['dielec_path'], sconf['dielec_file'][int(file_idx) - 1])
                err_arg = str(dielec_path)
                file_name = err_arg
                wavelengths, rpart, ipart = read_optical_constants(file_name)
                wi = 0
                x0 = 0.0
                x1 = 0.0
                ry0 = 0.0
                iy0 = 0.0
                ry1 = 0.0
                iy1 = 0.0
                for dci in range(sconf['nxi']):
                    w = sconf['vec_xi'][dci]
                    while (w > x1):
                        if (wi >= len(wavelengths) - 1):
                            raise ModelError("file %s does not cover requested wavelengths!"%file_name)
                        x0 = wavelengths[wi]
                        ry0 = rpart[wi]
                        iy0 = ipart[wi]
                        wi += 1
                        x1 = wavelengths[wi]
                        ry1 = rpart[wi]
                        iy1 = ipart[wi]
                    if (wi > 0):
                        x0 = wavelengths[wi - 1]
                        ry0 = rpart[wi - 1]
                        iy0 = ipart[wi - 1]
                        dx = w - x0
                        dry = (ry1 - ry0) / (x1 - x0) * dx
                        diy = (iy1 - iy0) / (x1 - x0) * dx
                        ry = ry0 + dry
                        iy = iy0 + diy
                        sconf['rdc0'][j][i][dci] = ry
                        sconf['idc0'][j][i][dci] = iy
                    else:
                        if (len(wavelengths) > 0 and wavelengths[wi] == w):
                            sconf['rdc0'][j][i][dci] = rpart[0]
                            sconf['idc0'][j][i][dci] = ipart[0]
                        else:
                            raise ModelError("file %s does not cover requested wavelengths!"%file_name)
    except FileNotFoundError:
        raise ModelError("file not found %s!"%err_arg)

## \brief Read a table of optical functions.
#
#  The file has comment lines starting with `#` and lines with the
#  wavelength, the real and the imaginary part, separated by commas.
#
#  \param file_name: `str` Path of the file.
#  \return table: `tuple(list, list, list)` Wavelengths, real and imaginary parts.
def read_optical_constants(file_name):
    wavelengths = []
    rpart = []
    ipart = []
    with open(file_name, 'r') as dielec_file:
        for str_line in dielec_file:
            if (not str_line.startswith('#')):
                split_line = str_line.split(',')
                if (len(split_line) == 3):
                    wavelengths.append(float(split_line[0]))
                    rpart.append(float(split_line[1]))
                    ipart.append(float(split_line[2]))
    return (wavelengths, rpart, ipart)

## \brief Number of materials of a sphere type.
#
#  The programs read one dielectric constant for each odd (non-transition)
#  layer of a type, (NSHL + 1) / 2, and one more for the host type of an
#  inclusion (the external coating of the aggregate).
#
#  \param sconf: `dict` Scatterer configuration dictionary.
#  \param type_index: `int` Index of the type (0 for the first).
#  \return count: `int` The number of materials.
def material_count(sconf, type_index):
    count = (int(sconf['nshl'][type_index]) + 1) // 2
    if (sconf['application'] == "INCLUSION" and type_index == 0):
        count += 1
    return count

## \brief Note on the external coating for the messages about the materials of a type.
#
#  \param sconf: `dict` Scatterer configuration dictionary.
#  \param type_index: `int` Index of the type (0 for the first).
#  \return note: `str` The note (empty for the types that are not the host).
def host_note(sconf, type_index):
    if (sconf['application'] == "INCLUSION" and type_index == 0):
        return ", and the last one for the external coating"
    return ""

## \brief Largest number of materials of the sphere types.
#
#  \param sconf: `dict` Scatterer configuration dictionary.
#  \return count: `int` The largest number of materials.
def max_materials(sconf):
    return max(material_count(sconf, i) for i in range(sconf['configurations']))

## \brief Relative tolerance of `grid_index()` on the wavelengths.
GRID_TOLERANCE = 1.0e-9

## \brief Index of a wavelength in a table of optical functions.
#
#  \param wavelengths: `list(float)` The wavelengths of the table.
#  \param w: `float` The wavelength to find.
#  \return index: `int` The index of the tabulated wavelength equal to `w`
#  (within `GRID_TOLERANCE` relative), or -1 if there is none.
def grid_index(wavelengths, w):
    for wi, x in enumerate(wavelengths):
        if (abs(x - w) <= GRID_TOLERANCE * abs(w)):
            return wi
    return -1

## \brief Populate the dielectric constant data matching a grid.
#
#  The wavelengths of the calculation are those of the first file used
#  (the first material of the first type) within the range of the scales.
#  Every other file used must tabulate the same wavelengths within the
#  range (it may have others too): `GRID` takes the tabulated values as
#  they are, and the files whose wavelengths differ need `INTERPOLATE`.
#
#  \param sconf: `dict` Scatterer configuration dictionary.
def match_grid(sconf):
    max_layers = 0
    nxi = 0
    sconf['vec_xi'] = []
    err_arg = ""
    grid_file = ""
    try:
        for i in range(sconf['configurations']):
            for j in range(material_count(sconf, i)):
                file_idx = sconf['dielec_id'][i][j]
                dielec_path = Path(sconf['dielec_path'], sconf['dielec_file'][int(file_idx) - 1])
                err_arg = str(dielec_path)
                file_name = err_arg
                wavelengths, rpart, ipart = read_optical_constants(file_name)
                if (len(wavelengths) == 0):
                    raise ModelError("file %s has no optical functions!"%file_name)
                if (max_layers == 0):
                    # This is executed only once
                    max_layers = max_materials(sconf)
                    w_start = sconf['xi_start']
                    w_end = sconf['xi_end']
                    for wi in range(len(wavelengths)):
                        w = wavelengths[wi]
                        if (w >= w_start and w <= w_end):
                            sconf['vec_xi'].append(w)
                            nxi += 1
                    if (nxi == 0):
                        raise ModelError("file %s has no wavelength between %g and %g m (match_mode GRID)!"%(
                            file_name, w_start, w_end))
                    grid_file = file_name
                    sconf['rdc0'] = [
                        [
                            [
                                0.0 for dk in range(nxi)
                            ] for dj in range(sconf['configurations'])
                        ] for di in range(max_layers)
                    ]
                    sconf['idc0'] = [
                        [
                            [
                                0.0 for dk in range(nxi)
                            ] for dj in range(sconf['configurations'])
                        ] for di in range(max_layers)
                    ]
                    sconf['nxi'] = nxi
                # This is executed for all layers in all configurations
                for dci in range(sconf['nxi']):
                    w = sconf['vec_xi'][dci]
                    wi = grid_index(wavelengths, w)
                    if (wi < 0):
                        raise ModelError(
                            "file %s has no values at the wavelength %.6e m of %s: with match_mode GRID, "
                            "all the files must tabulate the same wavelengths within the range (use "
                            "INTERPOLATE for files with different wavelengths)!"%(file_name, w, grid_file))
                    sconf['rdc0'][j][i][dci] = rpart[wi]
                    sconf['idc0'][j][i][dci] = ipart[wi]
    except FileNotFoundError:
        raise ModelError("file not found %s!"%err_arg)

## \brief Problems of the layer radii of a sphere type.
#
#  The fractions of the radius at the outer surface of the layers must be
#  positive and strictly increasing, and not above 1, except the last one
#  of the first type of an inclusion (the external coating of the
#  aggregate, which must be larger than the sphere). `build_model()` stops
#  with these problems, and the programs repeat the check with the same
#  messages (`ScattererConfiguration::check_type_radii()` in
#  `src/libnptm/Configuration.cpp`, with the check of the type radius of
#  `build_model()`): keep the rules and the messages identical.
#
#  \param app: `str` The application (`SPHERE`, `CLUSTER` or `INCLUSION`).
#  \param type_index: `int` Index of the type (0 for the first).
#  \param rad_frac: `list(float)` The fractions, from the innermost layer.
#  \return problems: `list(tuple(int, str))` (index of the fraction,
#  message) for each problem.
def layer_radii_problems(app, type_index, rad_frac):
    problems = []
    coating = (app == "INCLUSION" and type_index == 0)
    for i, value in enumerate(rad_frac):
        if value <= 0.0:
            problems.append((i, "layer radius %d: %g is not positive."%(i + 1, value)))
        elif i > 0 and value <= rad_frac[i - 1]:
            problems.append((i, "layer radius %d: %g is not larger than the previous one (%g)."%(
                i + 1, value, rad_frac[i - 1])))
        elif value > 1.0 and not (coating and i == len(rad_frac) - 1):
            problems.append((i, "layer radius %d: %g is larger than 1 (only the external coating of an "
                                "inclusion can be)."%(i + 1, value)))
    return problems

## \brief Build the scatterer and geometry configurations of a model.
#
#  The configurations are the data of the legacy input files. A particle
#  without explicit coordinates is generated with the random engine of the
#  configuration (`system_settings:rnd_engine`, `LOOSE`, the default, or `COMPACT`).
#
#  \param model: `dict` The model configuration (as read from YAML).
#  \param log: `callable` Function receiving the messages, as `log(level, text)` (optional).
#  \return sconf, gconf: `tuple(dict, dict)` Scatterer and geometry configurations.
#  The geometry configuration also holds `max_rad`, the maximum radius of a
#  random particle (0 if the coordinates are given).
def build_model(model, log=print_message):
    try:
        return _build_model(model, log)
    except ModelError:
        raise
    except KeyError as ex:
        raise ModelError("missing setting %s in the configuration!"%str(ex))
    except (ValueError, TypeError, IndexError, ZeroDivisionError) as ex:
        raise ModelError("invalid value in the configuration (%s)."%str(ex))

## \brief Implementation of `build_model()`, without the conversion of the exceptions.
#
#  \param model: `dict` The model configuration.
#  \param log: `callable` Function receiving the messages.
#  \return sconf, gconf: `tuple(dict, dict)` Scatterer and geometry configurations.
def _build_model(model, log):
    max_rad = 0.0
    # Create the sconf dict
    sconf = {
        'out_file': Path(
            model['input_settings']['input_folder'],
            model['input_settings']['spheres_file']
        )
    }
    sconf['nsph'] = int(model['particle_settings']['n_spheres'])
    sconf['application'] = model['particle_settings']['application']
    # Same rule and message as sphere() in src/sphere/sphere.cpp.
    if (sconf['application'] == "SPHERE" and sconf['nsph'] != 1):
        raise ModelError(
            "np_sphere computes a single sphere: the number of spheres must be 1 (%d given)!"%sconf['nsph']
        )
    sconf['ies'] = 1 if sconf['application'] == "INCLUSION" else 0
    sconf['exdc'] = float(model['material_settings']['extern_diel'])
    sconf['wp'] = float(model['radiation_settings']['wp'])
    sconf['xip'] = float(model['radiation_settings']['xip'])
    sconf['idfc'] = int(model['material_settings']['diel_flag'])
    sconf['instpc'] = int(model['radiation_settings']['step_flag'])
    sconf['xi_start'] = float(model['radiation_settings']['scale_start'])
    sconf['xi_end'] = float(model['radiation_settings']['scale_end'])
    sconf['xi_step'] = float(model['radiation_settings']['scale_step'])
    sconf['configurations'] = int(model['particle_settings']['n_types'])
    sconf['dielec_path'] = model['material_settings']['dielec_path']
    sconf['dielec_file'] = model['material_settings']['dielec_file']
    num_dielec = 0
    if (sconf['idfc'] == -1):
        num_dielec = len(model['material_settings']['diel_func'])
    elif (sconf['idfc'] == 0):
        num_dielec = len(model['particle_settings']['dielec_id'])
    if (len(model['particle_settings']['n_layers']) != sconf['configurations']):
        raise ModelError("Declared number of layers does not match number of types!")
    sconf['nshl'] = [0 for i in range(sconf['configurations'])]
    for i in range(sconf['configurations']):
        sconf['nshl'][i] = int(model['particle_settings']['n_layers'][i])
    max_layers = max(sconf['nshl'])
    if (sconf['application'] == "INCLUSION"):
        if (max_layers < sconf['nshl'][0] + 1):
            max_layers = sconf['nshl'][0] + 1
    if (num_dielec != sconf['configurations']):
        raise ModelError("declared array of optical functions does not match configurations!")
    if (sconf['idfc'] == 0):
        sconf['dielec_id'] = [
            [ 0 for j in range(max_materials(sconf))] for i in range(sconf['configurations'])
        ]
        for i in range(sconf['configurations']):
            expected = material_count(sconf, i)
            given = model['particle_settings']['dielec_id'][i]
            if (len(given) == expected + 1 and sconf['nshl'][i] % 2 == 0):
                # Configurations written for earlier versions of model_maker.py
                # gave 1 + NSHL / 2 materials for an even number of layers.
                log("WARNING", "type %d has %d layers: the programs read %d material(s), the last one given is ignored."%(
                    i + 1, sconf['nshl'][i], expected))
            elif (len(given) != expected):
                raise ModelError("type %d needs %d materials (one for each odd layer%s), %d given!"%(
                    i + 1, expected, host_note(sconf, i), len(given)))
            for j in range(expected):
                if (int(given[j]) < 1 or int(given[j]) > len(sconf['dielec_file'])):
                    raise ModelError("type %d uses file %d of the optical functions, but %d files are listed!"%(
                        i + 1, int(given[j]), len(sconf['dielec_file'])))
                sconf['dielec_id'][i][j] = float(given[j])
    if (model['radiation_settings']['scale_name'] == "XI"):
        sconf['insn'] = 1
        sconf['nxi'] = 1 + int((sconf['xi_end'] - sconf['xi_start']) / sconf['xi_step'])
        sconf['vec_xi'] = [0.0 for i in range(sconf['nxi'])]
        for i in range(sconf['nxi']):
            sconf['vec_xi'][i] = sconf['xi_start'] + i * sconf['xi_step']
        # Set up dielectric constants
        if (sconf['idfc'] == -1):
            sconf['rdc0'] = [
                [
                    [0.0 for k in range(1)] for j in range(sconf['configurations'])
                ] for i in range(max_materials(sconf))
            ]
            sconf['idc0'] = [
                [
                    [0.0 for k in range(1)] for j in range(sconf['configurations'])
                ] for i in range(max_materials(sconf))
            ]
            for dj in range(sconf['configurations']):
                values = [float(v) for v in model['material_settings']['diel_func'][dj]]
                expected = material_count(sconf, dj)
                layers = sconf['nshl'][dj]
                pairs = [values[2 * k:2 * k + 2] for k in range(len(values) // 2)]
                host = (sconf['application'] == "INCLUSION" and dj == 0)
                if (len(values) == 2 * layers and layers != expected and not host):
                    # Configurations written for earlier versions of model_maker.py
                    # gave one constant for each layer: the programs use
                    # those of the odd layers.
                    log("WARNING", "type %d: one dielectric constant per layer given; the constants of the "
                        "odd layers are used (layers 1, 3, ...), as the programs read them."%(dj + 1))
                    pairs = [pairs[2 * k] for k in range(expected)]
                elif (len(values) != 2 * expected):
                    raise ModelError("type %d needs %d dielectric constants (a real and an imaginary part for "
                                     "each odd layer%s), %d numbers given!"%(
                                         dj + 1, expected, host_note(sconf, dj), len(values)))
                for di in range(expected):
                    sconf['rdc0'][di][dj][0] = pairs[di][0]
                    sconf['idc0'][di][dj][0] = pairs[di][1]
        else: # sconf[idfc] != -1 and scaling on XI
            raise ModelError("for scaling on XI, the dielectric constants of the materials must be defined (diel_func)!")
    elif (model['radiation_settings']['scale_name'] == "WAVELENGTH"):
        sconf['insn'] = 3
        if (model['material_settings']['match_mode'] == "INTERPOLATE"):
            sconf['nxi'] = 1 + int((sconf['xi_end'] - sconf['xi_start']) / sconf['xi_step'])
            sconf['vec_xi'] = [0.0 for i in range(sconf['nxi'])]
            for i in range(sconf['nxi']):
                sconf['vec_xi'][i] = sconf['xi_start'] + i * sconf['xi_step']
            # Set up the dielectric constants
            if (sconf['idfc'] == 0):
                sconf['rdc0'] = [
                    [
                        [0.0 for k in range(sconf['nxi'])] for j in range(sconf['configurations'])
                    ] for i in range(max_layers)
                ]
                sconf['idc0'] = [
                    [
                        [0.0 for k in range(sconf['nxi'])] for j in range(sconf['configurations'])
                    ] for i in range(max_layers)
                ]
                interpolate_constants(sconf)
            else: # sconf[idfc] != 0 and scaling on wavelength
                raise ModelError("for wavelength scaling, optical functions must be tabulated!")
        elif (model['material_settings']['match_mode'] == "GRID"):
            match_grid(sconf)
        else:
            raise ModelError("%s is not a recognized match mode!"%(model['material_settings']['match_mode']))
    else:
        raise ModelError("%s is not a supported scaling mode!"%(model['radiation_settings']['scale_name']))
    sph_types = model['particle_settings']['sph_types']
    if (len(sph_types) == sconf['nsph']):
        sconf['vec_types'] = [int(str_typ) for str_typ in sph_types]
    else:
        if (len(sph_types) != 0):
            raise ModelError("vector of sphere types does not match the declared number of spheres!")
        len_vec_x = len(model['geometry_settings']['x_coords'])
        len_vec_y = len(model['geometry_settings']['y_coords'])
        len_vec_z = len(model['geometry_settings']['z_coords'])
        if (len_vec_x != 0 or len_vec_y != 0 or len_vec_z != 0):
            raise ModelError("cannot assign random types with explicit sphere positions!")
        if (sconf['application'] == "INCLUSION" and sconf['configurations'] < 2):
            raise ModelError("random inclusions need at least two sphere types (the host and the inclusions)!")
        sconf['vec_types'] = [0 for ti in range(sconf['nsph'])]
    if (len(model['particle_settings']['radii']) != sconf['configurations']):
        raise ModelError("Declared number of radii does not match number of types!")
    sconf['ros'] = [0.0 for i in range(sconf['configurations'])]
    for i in range(sconf['configurations']):
        sconf['ros'][i] = float(model['particle_settings']['radii'][i])
        if (sconf['ros'][i] <= 0.0):
            raise ModelError("type %d: the radius must be positive (%g given)!"%(i + 1, sconf['ros'][i]))
    if (len(model['particle_settings']['rad_frac']) != sconf['configurations']):
        raise ModelError("Declared number of fractional radii does not match number of types!")
    sconf['rcf'] = [
        [0.0 for j in range(max_layers)] for i in range(sconf['configurations'])
    ]
    for i in range(sconf['configurations']):
        expected_radii = sconf['nshl'][i]
        if (sconf['application'] == "INCLUSION" and i == 0):
            expected_radii += 1
        if (len(model['particle_settings']['rad_frac'][i]) != expected_radii):
            raise ModelError("Declared transition radii in type %d do not match the number of layers!"%(i + 1))
        for j in range(expected_radii):
            sconf['rcf'][i][j] = float(model['particle_settings']['rad_frac'][i][j])
        problems = layer_radii_problems(sconf['application'], i, sconf['rcf'][i][:expected_radii])
        if problems:
            raise ModelError("type %d, %s"%(i + 1, "; ".join(message for index, message in problems)))
    # Create the gconf dict
    runtime = model.get('runtime', None) or {}
    use_refinement = False if int(runtime.get('refinement', 0)) == 0 else True
    debug_am = False if int(runtime.get('debug_am', 0)) == 0 else True
    dyn_orders = False if int(runtime.get('dyn_orders', 1)) == 0 else True
    inv_accuracy = float(runtime.get('inv_accuracy', 1.0e-07))
    inv_mode = runtime.get('inv_mode', "LU")
    ref_iters = int(runtime.get('ref_iterations', 5))
    tolerance = float(runtime.get('tolerance', 0.0))
    use_offload = False if int(runtime.get('offload', 1)) == 0 else True
    use_quadruple = False if int(runtime.get('quadruple', 0)) == 0 else True
    str_polar = model['radiation_settings']['polarization']
    if (str_polar not in ["LINEAR", "CIRCULAR"]):
        raise ModelError("%s is not a recognized polarization state."%str_polar)
    gconf = {
        'out_file': Path(
            model['input_settings']['input_folder'],
            model['input_settings']['geometry_file']
        )
    }
    gconf['use_refinement'] = use_refinement
    gconf['debug_am'] = debug_am
    gconf['dyn_orders'] = dyn_orders
    gconf['inv_accuracy'] = inv_accuracy
    gconf['inv_mode'] = inv_mode
    gconf['ref_iters'] = ref_iters
    gconf['tolerance'] = tolerance
    gconf['use_offload'] = use_offload
    gconf['use_quadruple'] = use_quadruple
    system_settings = model.get('system_settings', None) or {}
    gconf['max_host_ram_gb'] = 0
    if ('max_host_ram' in system_settings):
        gconf['max_host_ram_gb'] = float(system_settings['max_host_ram'])
    else:
        log("WARNING", "no host RAM declared. Cannot estimate recommended execution.")
    gconf['max_gpu_ram_gb'] = 0
    if ('max_gpu_ram' in system_settings):
        gconf['max_gpu_ram_gb'] = float(system_settings['max_gpu_ram'])
    else:
        log("WARNING", "no GPU RAM declared.")
    gconf['memory_policy'] = str(system_settings.get('memory_policy', "STOP")).strip()
    if (gconf['memory_policy'] not in ["STOP", "FORCE_LARGE_RUN"]):
        raise ModelError("%s is not a recognized memory policy (use STOP or FORCE_LARGE_RUN)."%gconf['memory_policy'])
    gconf['device_policy'] = str(system_settings.get('device_policy', "STOP")).strip()
    if (gconf['device_policy'] not in ["STOP", "USE_CPU_FALLBACK"]):
        raise ModelError("%s is not a recognized device policy (use STOP or USE_CPU_FALLBACK)."%gconf['device_policy'])
    gconf['nsph'] = sconf['nsph']
    gconf['application'] = model['particle_settings']['application']
    gconf['li'] = int(model['geometry_settings']['li'])
    gconf['le'] = int(
        gconf['li'] if gconf['application'] == "SPHERE" else model['geometry_settings']['le']
    )
    gconf['inpol'] = 0 if str_polar == "LINEAR" else 1
    gconf['npnt'] = int(model['geometry_settings']['npnt'])
    gconf['npntts'] = int(model['geometry_settings']['npntts'])
    if (gconf['application'] != "SPHERE"):
        gconf['iavm'] = int(model['geometry_settings']['iavm'])
    gconf['isam'] = int(model['geometry_settings']['isam'])
    gconf['jwtm'] = int(model['output_settings']['jwtm'])
    gconf['th'] = float(model['geometry_settings']['in_th_start'])
    gconf['thstp'] = float(model['geometry_settings']['in_th_step'])
    gconf['thlst'] = float(model['geometry_settings']['in_th_end'])
    gconf['ph'] = float(model['geometry_settings']['in_ph_start'])
    gconf['phstp'] = float(model['geometry_settings']['in_ph_step'])
    gconf['phlst'] = float(model['geometry_settings']['in_ph_end'])
    gconf['ths'] = float(model['geometry_settings']['sc_th_start'])
    gconf['thsstp'] = float(model['geometry_settings']['sc_th_step'])
    gconf['thslst'] = float(model['geometry_settings']['sc_th_end'])
    gconf['phs'] = float(model['geometry_settings']['sc_ph_start'])
    gconf['phsstp'] = float(model['geometry_settings']['sc_ph_step'])
    gconf['phslst'] = float(model['geometry_settings']['sc_ph_end'])
    gconf['vec_sph_x'] = [0.0 for i in range(gconf['nsph'])]
    gconf['vec_sph_y'] = [0.0 for i in range(gconf['nsph'])]
    gconf['vec_sph_z'] = [0.0 for i in range(gconf['nsph'])]
    gconf['n_core'] = int(model['particle_settings'].get('num_core', 1))
    positions_used = (gconf['application'] != "SPHERE" or gconf['nsph'] != 1)
    if positions_used:
        len_vec_x = len(model['geometry_settings']['x_coords'])
        len_vec_y = len(model['geometry_settings']['y_coords'])
        len_vec_z = len(model['geometry_settings']['z_coords'])
        if (len_vec_x != len_vec_y):
            raise ModelError("X and Y coordinate vectors have different lengths!")
        if (len_vec_x != len_vec_z):
            raise ModelError("X and Z coordinate vectors have different lengths!")
        if (len_vec_y != len_vec_z):
            raise ModelError("Y and Z coordinate vectors have different lengths!")
        if (len_vec_x == 0):
            # Generate random cluster
            rnd_seed = int(system_settings['rnd_seed'])
            bbox = (0.0, 0.0, 0.0)
            if ('max_rad' not in model['particle_settings']):
                raise ModelError("random model generation requires specification of particle_settings:max_rad.")
            max_rad = float(model['particle_settings']['max_rad'])
            if ('bound_box' in model['particle_settings']):
                if (len(model['particle_settings']['bound_box']) == 3):
                    bbox = (
                        float(model['particle_settings']['bound_box'][0]),
                        float(model['particle_settings']['bound_box'][1]),
                        float(model['particle_settings']['bound_box'][2])
                    )
                else:
                    raise ModelError("invalid bounding box!")
            # use the loose generator, if no specification is given
            rnd_engine = system_settings.get('rnd_engine', "LOOSE")
            rnd_attempts = int(model['particle_settings'].get('num_trials', 100))
            if (rnd_engine == "COMPACT"):
                check = random_compact(sconf, gconf, rnd_seed, max_rad, log, bbox)
                if (check == -1):
                    raise ModelError("compact random generator works only when all sphere types have the same radius.")
                elif (check == -2):
                    raise ModelError("sub-particle radius larger than particle radius.")
                elif (check == -3):
                    raise ModelError("requested number of spheres cannot fit in allowed volume.")
            elif (rnd_engine == "LOOSE"):
                # random_aggregate() checks internally whether application is INCLUSION
                check = random_aggregate(sconf, gconf, rnd_seed, max_rad, rnd_attempts, bbox)
            else:
                raise ModelError("unrecognized random generator engine.")
            if (check != sconf['nsph']):
                log("WARNING", "placed only %d out of %d requested spheres."%(check, sconf['nsph']))
                sconf['nsph'] = check
                gconf['nsph'] = check
        else:
            if (len(model['geometry_settings']['x_coords']) != gconf['nsph']):
                raise ModelError("coordinate vectors do not match the number of spheres!")
            for si in range(gconf['nsph']):
                gconf['vec_sph_x'][si] = float(model['geometry_settings']['x_coords'][si])
                gconf['vec_sph_y'][si] = float(model['geometry_settings']['y_coords'][si])
                gconf['vec_sph_z'][si] = float(model['geometry_settings']['z_coords'][si])
    gconf['max_rad'] = max_rad
    if positions_used:
        zero_tolerance = float(model['geometry_settings'].get('zero_tolerance', ZERO_TOLERANCE))
        if (zero_tolerance < 0.0):
            raise ModelError("geometry_settings:zero_tolerance must not be negative (%g given)!"%zero_tolerance)
        zero_tiny_coordinates(gconf, zero_tolerance, log)
    compact_types(sconf, log)
    return (sconf, gconf)

## \brief Keep the sphere types that the spheres use, in the order of the spheres.
#
#  The scatterer file describes the types in the order of their first
#  sphere (the `IOG` vector gives, for each sphere, the first sphere of its
#  type), and the programs read one block of layers and constants for each
#  type that a sphere uses. The function removes the types that no sphere
#  uses (a random choice of types may leave some out) and numbers the others
#  in the order of their first sphere, with their radii, layers and
#  dielectric constants.
#
#  `sconf['type_ids']` keeps the number of each type in the configuration
#  (`particle_settings:sph_types`), for the messages and the views.
#
#  \param sconf: `dict` Scatterer configuration dictionary (modified).
#  \param log: `callable` Function receiving the messages, as `log(level, text)`.
#  \throws ModelError: if the host sphere of an inclusion is not the first
#  sphere, or another sphere has the host type.
def compact_types(sconf, log):
    nsph = sconf['nsph']
    types = [int(t) for t in sconf['vec_types'][:nsph]]
    order = []
    for t in types:
        if t not in order:
            order.append(t)
    if (sconf['application'] == "INCLUSION"):
        if (types[0] != 1):
            raise ModelError("the first sphere of an inclusion is the host sphere and must be of type 1!")
        if (1 in types[1:]):
            raise ModelError("type 1 is the host of the inclusion: only the first sphere can be of type 1!")
    unused = [t for t in range(1, sconf['configurations'] + 1) if t not in order]
    if unused:
        log("WARNING", "sphere type%s %s not used by any sphere: not written in the scatterer file."%(
            "s" if len(unused) > 1 else "", ", ".join(str(t) for t in unused) + (" are" if len(unused) > 1 else " is")))
    sconf['type_ids'] = list(range(1, sconf['configurations'] + 1))
    if (order == sconf['type_ids']):
        return
    sconf['type_ids'] = order
    index = [t - 1 for t in order]
    sconf['vec_types'] = [order.index(t) + 1 for t in types]
    sconf['configurations'] = len(order)
    for key in ('nshl', 'ros', 'rcf', 'dielec_id'):
        if key in sconf:
            sconf[key] = [sconf[key][i] for i in index]
    for key in ('rdc0', 'idc0'):
        if key in sconf:
            sconf[key] = [[layer[i] for i in index] for layer in sconf[key]]

## \brief Radius of the smallest sphere centred in the origin that contains the particle.
#
#  The radius computed by the code (`get_particle_radius()`): max(|r_i| + a_i)
#  over the spheres, or the radius of the external sphere of an inclusion.
#
#  \param scatterer: `dict` A dictionary for the scatterer configuration.
#  \param geometry: `dict` A dictionary for the geometry configuration.
#  \return radius: `float` The encircling radius, in meters.
def model_radius(scatterer, geometry):
    nsph = scatterer['nsph']
    if (scatterer['application'] == "INCLUSION"):
        return est.particle_radius(
            [], [], [], [], scatterer['ros'][0] * scatterer['rcf'][0][scatterer['nshl'][0]]
        )
    radii = [scatterer['ros'][scatterer['vec_types'][i] - 1] for i in range(nsph)]
    zeros = [0.0 for i in range(nsph)]
    return est.particle_radius(
        radii, geometry.get('vec_sph_x', zeros), geometry.get('vec_sph_y', zeros),
        geometry.get('vec_sph_z', zeros)
    )

## \brief Model description for the memory estimates of `nptm_estimates`.
#
#  \param scatterer: `dict` A dictionary for the scatterer configuration.
#  \param geometry: `dict` A dictionary for the geometry configuration.
#  \return model: `dict` The model description used by `nptm_estimates.memory_needs()`.
def estimate_model(scatterer, geometry):
    # Incident and scattered theta, then incident and scattered phi.
    angles = [
        geometry['th'], geometry['thstp'], geometry['thlst'],
        geometry['ths'], geometry['thsstp'], geometry['thslst'],
        geometry['ph'], geometry['phstp'], geometry['phlst'],
        geometry['phs'], geometry['phsstp'], geometry['phslst']
    ]
    return {
        'app': scatterer['application'],
        'nsph': scatterer['nsph'],
        'lm': geometry['li'],
        'li': geometry['li'],
        'le': geometry['le'],
        'npnt': geometry['npnt'],
        'npntts': geometry['npntts'],
        'nxi': scatterer['nxi'],
        'configurations': scatterer['configurations'],
        'nshl': scatterer['nshl'],
        'angles': angles,
        'isam': geometry['isam'],
        'refine': bool(geometry['use_refinement']),
        'inv_mode': geometry['inv_mode'],
        'device_policy': geometry.get('device_policy', "STOP"),
        'quad': bool(geometry.get('use_quadruple', False))
    }

## \brief Radii that describe the size of a model.
#
#  \param scatterer: `dict` A dictionary for the scatterer configuration.
#  \param geometry: `dict` A dictionary for the geometry configuration.
#  \return summary: `dict` `rmin` and `rmax` (smallest and largest sphere),
#  `reqv` (radius of the sphere with the same volume) and `rcirc` (radius of
#  the smallest sphere centred in the origin that contains the particle), in
#  meters.
def model_summary(scatterer, geometry):
    Rmin = 0.0
    Rmax = 0.0
    R3tot = 0.0
    for i in range(scatterer['nsph']):
        sph_type_index = scatterer['vec_types'][i] - 1
        ros = scatterer['ros'][sph_type_index]
        R3tot += math.pow(ros, 3.0)
        if (ros > Rmax):
            Rmax = ros
        if (Rmin == 0.0 or ros < Rmin):
            Rmin = ros
    # As in the code: the smallest sphere centred in the origin of the
    # coordinates that contains the particle (the external sphere of an
    # inclusion), which sets the external order with dynamic orders.
    return {
        'rmin': Rmin,
        'rmax': Rmax,
        'reqv': math.pow(R3tot, 1.0 / 3.0),
        'rcirc': model_radius(scatterer, geometry)
    }

## \brief Report the radii of a model, as `model_maker.py` prints them.
#
#  \param scatterer: `dict` A dictionary for the scatterer configuration.
#  \param geometry: `dict` A dictionary for the geometry configuration.
#  \param log: `callable` Function receiving the messages, as `log(level, text)` (optional).
def report_summary(scatterer, geometry, log=print_message):
    summary = model_summary(scatterer, geometry)
    if (summary['rmax'] == summary['rmin']):
        log("INFO", "monomer radius is Rsph = %.5em"%summary['rmin'])
    else:
        log("INFO", "smallest monomer radius is Rmin = %.5em"%summary['rmin'])
        log("INFO", "largest monomer radius is Rmax = %.5em"%summary['rmax'])
    log("INFO", "equivalent volume radius is Reqv = %.5em"%summary['reqv'])
    log("INFO", "minimum encircling radius around the origin is Rcirc = %.5em"%summary['rcirc'])

## \brief Overlaps between the spheres, as the programs check them.
#
#  The same test as `check_overlaps()` and `get_overlap()` of the code
#  (`Configuration.cpp`), run by `np_cluster` and `np_inclusion` before the
#  calculation: two spheres overlap by `r1 + r2 - d`, and an overlap larger
#  than the tolerance stops the program (exit status 4). The tolerance is
#  the `TOLERANCE` of the geometry file or, when it is not given (0 in the
#  configuration), 0.1 times the smallest sphere radius. The values are
#  rounded as the input files write them; for an inclusion, the host sphere
#  counts with the radius of its type, as in the code.
#
#  \param scatterer: `dict` The scatterer configuration.
#  \param geometry: `dict` The geometry configuration.
#  \return overlaps: `dict` `tolerance` (meters) and `pairs`, the list of
#  (sphere, sphere, overlap) with 1-based sphere numbers and the overlap in
#  meters, for the overlaps larger than the tolerance (empty for
#  `np_sphere`, which has no check).
def find_overlaps(scatterer, geometry):
    nsph = int(scatterer['nsph'])
    radii = [float("%.7E"%scatterer['ros'][int(scatterer['vec_types'][i]) - 1]) for i in range(nsph)]
    tolerance = float(geometry.get('tolerance', 0.0))
    if (tolerance == 0.0):
        tolerance = 0.1 * min(float("%.7E"%r) for r in scatterer['ros'][:scatterer['configurations']])
    result = {'tolerance': tolerance, 'pairs': []}
    if (scatterer['application'] == "SPHERE" or nsph < 2):
        return result
    xs = [float("%.8E"%geometry['vec_sph_x'][i]) for i in range(nsph)]
    ys = [float("%.8E"%geometry['vec_sph_y'][i]) for i in range(nsph)]
    zs = [float("%.8E"%geometry['vec_sph_z'][i]) for i in range(nsph)]
    for i in range(nsph - 1):
        for j in range(i + 1, nsph):
            dist = math.sqrt((xs[j] - xs[i]) ** 2 + (ys[j] - ys[i]) ** 2 + (zs[j] - zs[i]) ** 2)
            if (dist < radii[i] + radii[j] - tolerance):
                result['pairs'].append((i + 1, j + 1, radii[i] + radii[j] - dist))
    return result

## \brief Report the overlaps that would stop the programs.
#
#  \param overlaps: `dict` The result of `find_overlaps()`.
#  \param log: `callable` Function receiving the messages, as `log(level, text)` (optional).
#  \param limit: `int` Largest number of pairs listed (optional).
def report_overlaps(overlaps, log=print_message, limit=10):
    pairs = overlaps['pairs']
    if not pairs:
        return
    log("ERROR", "%d pair%s of spheres overlap by more than the tolerance (%.3e m): np_cluster and "
        "np_inclusion would stop (exit status 4)."%(len(pairs), "s" if len(pairs) > 1 else "",
                                                    overlaps['tolerance']))
    for i, j, overlap in pairs[:limit]:
        log("ERROR", "spheres %d and %d overlap by %.3e m."%(i, j, overlap))
    if len(pairs) > limit:
        log("ERROR", "... and %d more pairs."%(len(pairs) - limit))

## \brief Relative tolerance of `find_protrusions()` on the radius of the coating.
PROTRUSION_TOLERANCE = 1.0e-9

## \brief Default of `geometry_settings:zero_tolerance`, in meters.
#
#  Coordinates of the sphere centres below this length are set to zero
#  (`zero_tiny_coordinates()`): 1e-12 m is far below the scales at which a
#  material has a dielectric constant (about 1e-10 m), and far above the
#  distances at which HJV fails or gives NaN results for the usual orders
#  (about 1e-17 m for the cluster test case, order 8). Same value as
#  `TINY_DISTANCE_TOLERANCE` in `src/include/Configuration.h`, below which
#  `np_cluster` and `np_inclusion` warn about a centre near the origin.
ZERO_TOLERANCE = 1.0e-12

## \brief Set to zero the coordinates of the sphere centres that are tiny.
#
#  A centre at a tiny distance from the origin, left for instance by the
#  round-off of the re-centring of a random aggregate, makes HJV fail, or
#  gives NaN results, in `np_cluster` and `np_inclusion`: HJV treats only
#  centres exactly in the origin apart. The coordinates whose absolute value
#  is below `tolerance` become 0.
#
#  \param gconf: `dict` Geometry configuration dictionary (modified).
#  \param tolerance: `float` The length in meters (0: no change).
#  \param log: `callable` Function receiving the messages, as `log(level, text)`.
#  \return count: `int` The number of coordinates set to zero.
def zero_tiny_coordinates(gconf, tolerance, log):
    nsph = gconf['nsph']
    if (tolerance <= 0.0 or nsph == 0):
        return 0
    threshold = tolerance
    count = 0
    for key in ('vec_sph_x', 'vec_sph_y', 'vec_sph_z'):
        for i in range(nsph):
            value = gconf[key][i]
            if (value != 0.0 and abs(value) < threshold):
                gconf[key][i] = 0.0
                count += 1
    if (count > 0):
        log("INFO", "%d coordinate%s of the sphere centres below %.3e m (geometry_settings:zero_tolerance) "
            "set to 0."%(count, "s" if count > 1 else "", threshold))
    return count

## \brief Spheres of an inclusion that are not inside its external coating.
#
#  The external coating of an inclusion (the extra layer of type 1) is
#  centred in the origin, and it must fully include all the spheres of the
#  aggregate: a sphere protrudes by `d + r - R`, with `d` the distance of its
#  centre from the origin, `r` its radius and `R` the radius of the coating
#  (the values rounded as the input files write them; a protrusion within
#  `PROTRUSION_TOLERANCE` times `R` is round-off). `np_inclusion` repeats
#  the check, with the messages of `report_protrusions()` and the type 1
#  check of `compact_types()` (`check_inclusion()` in
#  `src/libnptm/Configuration.cpp`, `INCLUSION_PROTRUSION_TOLERANCE`): keep
#  them identical.
#
#  \param scatterer: `dict` The scatterer configuration.
#  \param geometry: `dict` The geometry configuration.
#  \return protrusions: `dict` `radius` (of the coating, meters, 0 if the
#  model is not an inclusion) and `spheres`, the list of (sphere,
#  protrusion) with 1-based sphere numbers and the protrusion in meters.
def find_protrusions(scatterer, geometry):
    result = {'radius': 0.0, 'spheres': []}
    if (scatterer['application'] != "INCLUSION"):
        return result
    nsph = int(scatterer['nsph'])
    host = int(scatterer['vec_types'][0]) - 1
    radius = float("%.7E"%scatterer['ros'][host]) * float("%.7E"%scatterer['rcf'][host][int(scatterer['nshl'][host])])
    result['radius'] = radius
    zeros = [0.0] * nsph
    for i in range(nsph):
        r = float("%.7E"%scatterer['ros'][int(scatterer['vec_types'][i]) - 1])
        x = float("%.8E"%geometry.get('vec_sph_x', zeros)[i])
        y = float("%.8E"%geometry.get('vec_sph_y', zeros)[i])
        z = float("%.8E"%geometry.get('vec_sph_z', zeros)[i])
        excess = math.sqrt(x * x + y * y + z * z) + r - radius
        if (excess > PROTRUSION_TOLERANCE * radius):
            result['spheres'].append((i + 1, excess))
    return result

## \brief Report the spheres of an inclusion that are not inside its coating.
#
#  \param protrusions: `dict` The result of `find_protrusions()`.
#  \param log: `callable` Function receiving the messages, as `log(level, text)` (optional).
#  \param limit: `int` Largest number of spheres listed (optional).
def report_protrusions(protrusions, log=print_message, limit=10):
    spheres = protrusions['spheres']
    if not spheres:
        return
    log("ERROR", "%d sphere%s of the inclusion protrude%s from the external coating (radius %.3e m, "
        "centred in the origin), which must include all of them."%(
            len(spheres), "s" if len(spheres) > 1 else "", "" if len(spheres) > 1 else "s",
            protrusions['radius']))
    for i, excess in spheres[:limit]:
        log("ERROR", "sphere %d protrudes by %.3e m."%(i, excess))
    if len(spheres) > limit:
        log("ERROR", "... and %d more spheres."%(len(spheres) - limit))

## \brief Whether the particle of a built model can be computed.
#
#  \param overlaps: `dict` The result of `find_overlaps()`.
#  \param protrusions: `dict` The result of `find_protrusions()`.
#  \return valid: `bool` True if no spheres overlap by more than the
#  tolerance and none protrudes from the coating of an inclusion.
def geometry_valid(overlaps, protrusions):
    return not overlaps['pairs'] and not protrusions['spheres']

## \brief Random sequences of a random particle: positions and types.
#
#  Two independent sequences from the same seed, so that the positions do
#  not depend on whether the types are random: a particle whose types are
#  fixed to the ones drawn before keeps its positions (the GUI fixes them in
#  this way), and the sequence of the global `random` module is not used.
#
#  \param seed: `int` The seed of the configuration (`rnd_seed`).
#  \return generators: `tuple(random.Random, random.Random)` The sequences of
#  the positions and of the types.
def random_sequences(seed):
    return (random.Random(seed), random.Random("types-%d"%int(seed)))

## \brief Draw random sphere types, if the configuration does not give them.
#
#  The types are drawn one per sphere in the order of the spheres, so that
#  the first spheres keep their types when spheres are added.
#
#  \param scatterer: `dict` Scatterer configuration dictionary (gets modified).
#  \param count: `int` Number of spheres.
#  \param types_random: `random.Random` The sequence of the types.
def draw_random_types(scatterer, count, types_random):
    if (0 not in scatterer['vec_types'][:count]):
        return
    # Random types: 1 to n_types, or 2 to n_types for the spheres of an
    # inclusion (type 1 is the host sphere).
    n_types = scatterer['configurations']
    tincrement = 1 if scatterer['application'] != "INCLUSION" else 2
    for ti in range(count):
        itype = tincrement + int((n_types + 1 - tincrement) * types_random.random())
        scatterer['vec_types'][ti] = itype
    if (scatterer['application'] == "INCLUSION"):
        scatterer['vec_types'][0] = 1

## \brief Generate a random cluster aggregate from YAML configuration options.
#
#  This function generates a random aggregate of spheres using radial ejection
#  in random directions of new spheres until they become tangent to the
#  outermost sphere existing in that direction. The result of the generated
#  model is directly saved in the parameters of the scatterer and geometry
#  configuration dictionaries.
#
#  \param[in,out] scatterer: `dict` Scatterer configuration dictionary.
#  \param[in,out] geometry: `dict` Geometry configuration dictionary.
#  \param[in] seed: `int` Seed for the random sequence generation.
#  \param[in] max_rad: `float` Maximum allowed radial extension of the aggregate.
#  \param[in] max_attempts: `int` Maximum number of attempts to place a particle in any direction
#  (optional, defaults to 100).
#  \param[in] bbox: `tuple(float, float, float)` Particle's bounding box in meters (optional).
#  \return result: `int` The number of spheres placed.
def random_aggregate(scatterer, geometry, seed, max_rad, max_attempts=100, bbox=(0.0, 0.0, 0.0)):
    result = 0
    positions_random, types_random = random_sequences(seed)
    nsph = scatterer['nsph']
    n_core = geometry['n_core']
    vec_thetas = [0.0 for i in range(nsph)]
    vec_phis = [0.0 for i in range(nsph)]
    vec_rads = [0.0 for i in range(nsph)]
    vec_types = []
    draw_random_types(scatterer, nsph, types_random)
    sph_type_index = scatterer['vec_types'][0] - 1
    vec_spheres = [{'itype': sph_type_index + 1, 'x': 0.0, 'y': 0.0, 'z': 0.0}]
    vec_rads[0] = scatterer['ros'][sph_type_index]
    vec_types.append(sph_type_index + 1)
    placed_spheres = 1
    # Bounding box placement
    max_x = max_rad
    min_x = -max_rad
    max_y = max_rad
    min_y = -max_rad
    max_z = max_rad
    min_z = -max_rad
    if (bbox[0] > 0.0):
        max_x = bbox[0] / 2.0
        min_x = -bbox[0] / 2.0
        max_y = bbox[1] / 2.0
        min_y = -bbox[1] / 2.0
        max_z = bbox[2] / 2.0
        min_z = -bbox[2] / 2.0
        sph_type_index = scatterer['vec_types'][1] - 1
        vec_rads[1] = scatterer['ros'][sph_type_index]
        rho = vec_rads[0] + vec_rads[1]
        vec_spheres.append({'itype': sph_type_index + 1, 'x': rho, 'y': 0.0, 'z': 0.0})
        vec_types.append(sph_type_index + 1)
        placed_spheres += 1
        if (placed_spheres <= n_core):
            recenter_aggregate(vec_spheres)
    # End of bounding box placement
    attempts = 0
    for i in range(placed_spheres, nsph):
        sph_type_index = scatterer['vec_types'][i] - 1
        vec_rads[i] = scatterer['ros'][sph_type_index]
        is_placed = False
        while (not is_placed):
            if (attempts > max_attempts):
                result += 1
                break # while(not is_placed)
            u = positions_random.random()
            v = positions_random.random()
            phi = 2.0 * math.pi * u
            theta = math.acos(2.0 * v - 1.0)
            vec_thetas[i] = theta
            vec_phis[i] = phi
            rho = vec_rads[0] + vec_rads[i]
            # Direction of the ejection (unit vector)
            ux = math.sin(theta) * math.cos(phi)
            uy = math.sin(theta) * math.sin(phi)
            uz = math.cos(theta)
            collision_found = True
            inner_loop_attempts = 0
            while collision_found and inner_loop_attempts < i + 10:
                collision_found = False
                inner_loop_attempts += 1
                for j in range(len(vec_spheres)):
                    sj = vec_spheres[j]
                    rj = vec_rads[j]
                    ri = vec_rads[i]
                    # Centre of sphere j
                    xj, yj, zj = sj['x'], sj['y'], sj['z']
                    # Projection of the centre of j on the line (OH)
                    OH = xj * ux + yj * uy + zj * uz
                    # Squared distance of the centre of j from the line (JH^2)
                    dist_sq = (xj**2 + yj**2 + zj**2) - OH**2
                    JH = math.sqrt(max(0, dist_sq)) # max against rounding errors
                    JInew = rj + ri
                    # If JH < JInew, sphere j crosses the path of the new sphere
                    if JH < 0.9999 * JInew:
                        # Distance needed along the line (HInew)
                        cosbeta = math.sqrt(JInew**2 - JH**2)
                        rho_needed = OH + cosbeta
                        # If the new distance is larger than the current one, push the sphere out
                        if rho_needed > rho:
                            rho = rho_needed
                            collision_found = True
                            # Check all the spheres again with the new rho
                            break # j loop
            # end of while collision_found loop
            # Final coordinates
            x = rho * ux
            y = rho * uy
            z = rho * uz
            # Check the limits
            if (rho + vec_rads[i] > max_rad) or (x + vec_rads[i] > max_x) or (x - vec_rads[i] < min_x):
                attempts += 1
                continue # while not is_placed loop
            if ((y + vec_rads[i] > max_y) or (y - vec_rads[i] < min_y)):
                attempts += 1
                continue # while not is_placed loop
            if ((z + vec_rads[i] > max_z) or (z - vec_rads[i] < min_z)):
                attempts += 1
                continue # while not is_placed loop
            # Sphere placed
            vec_spheres.append({'itype': sph_type_index + 1, 'x': x, 'y': y, 'z': z})
            is_placed = True
            placed_spheres += 1
            vec_types.append(sph_type_index + 1)
            attempts = 0
            if (placed_spheres <= n_core):
                recenter_aggregate(vec_spheres)
        # end while loop not is placed loop
    # end for i loop
    # The spheres keep the order of their placement (the scatterer file
    # describes the types in any order), so that adding spheres keeps the
    # first ones.
    scatterer['vec_types'] = vec_types
    for sph_index, sphere in enumerate(vec_spheres):
        geometry['vec_sph_x'][sph_index] = sphere['x']
        geometry['vec_sph_y'][sph_index] = sphere['y']
        geometry['vec_sph_z'][sph_index] = sphere['z']
    result = placed_spheres
    return result

## \brief Size of the box of the lattice of the COMPACT generator.
#
#  \param max_rad: `float` Maximum radius of the particle.
#  \param radius: `float` Radius of the spheres.
#  \return size: `tuple(int, int, int)` Number of cells along x, y and z.
def compact_box(max_rad, radius):
    x_size = len(np.arange(-1.0 * max_rad + 2.0 * radius, max_rad, 2.0 * radius))
    y_size = int(2.0 * max_rad / ((1.0 + math.sqrt(3.0) / 3.0) * radius))
    z_size = int(2.0 * max_rad / ((1.0 + 2.0 * math.sqrt(6.0) / 3.0) * radius))
    return (x_size, y_size, z_size)

## \brief Whether a sphere is inside a bounding box centred on the origin.
#
#  \param x: `float` x coordinate of the centre.
#  \param y: `float` y coordinate of the centre.
#  \param z: `float` z coordinate of the centre.
#  \param radius: `float` Radius of the sphere.
#  \param bbox: `tuple(float, float, float)` Sizes of the box along x, y and z
#  (None, or a first size of 0, for no box).
#  \return inside: `bool` True if the sphere is entirely inside the box.
def in_box(x, y, z, radius, bbox):
    if (bbox is None or bbox[0] <= 0.0):
        return True
    return (abs(x) + radius <= bbox[0] / 2.0 and abs(y) + radius <= bbox[1] / 2.0
            and abs(z) + radius <= bbox[2] / 2.0)

## \brief Centres of the lattice that the COMPACT generator erodes.
#
#  A compact (hexagonal) packing of spheres of the given radius, keeping
#  those that are entirely within the maximum radius and, if one is given,
#  within the bounding box centred on the origin. Its length tells how much
#  work the generator does (the erosion goes through all of them).
#
#  \param max_rad: `float` Maximum radius of the particle.
#  \param radius: `float` Radius of the spheres.
#  \param bbox: `tuple(float, float, float)` Sizes of the bounding box along
#  x, y and z (optional: none, or zeros).
#  \return centres: `list(tuple(float, float, float))` The centres.
def compact_lattice(max_rad, radius, bbox=None):
    x_count = compact_box(max_rad, radius)[0]
    centres = []
    k = 0
    z = -max_rad + radius
    while (z < max_rad - radius):
        j = 0
        y = -max_rad + radius
        while (y < max_rad - radius):
            for i in range(x_count):
                x = (2 * (i + 1) + (j + k) % 2) * radius - max_rad
                extent = radius + math.sqrt(x * x + y * y + z * z)
                if (extent < max_rad and in_box(x, y, z, radius, bbox)):
                    centres.append((x, y, z))
            j += 1
            y = math.sqrt(3.0) * (j + (k % 2) / 3.0) * radius - max_rad + radius
        k += 1
        z = 2.0 / 3.0 * math.sqrt(6.0) * k * radius - max_rad + radius
    return centres

## \brief Generate a random compact cluster from YAML configuration options.
#
#  This function generates a random aggregate of spheres using the maximum
#  compactness packaging to fill a spherical volume with given maximum radius,
#  then it proceeds by subtracting random spheres from the outer layers, until
#  the aggregate is reduced to the desired number of spheres. The function
#  can only be used if all sphere types have the same radius. The result of the
#  generated model is directly saved in the parameters of the scatterer and
#  geometry configuration dictionaries.
#
#  \param scatterer: `dict` Scatterer configuration dictionary (gets modified)
#  \param geometry: `dict` Geometry configuration dictionary (gets modified)
#  \param seed: `int` Seed for the random sequence generation
#  \param max_rad: `float` Maximum allowed radial extension of the aggregate
#  \param log: `callable` Function receiving the messages, as `log(level, text)` (optional).
#  \param bbox: `tuple(float, float, float)` Sizes of the bounding box along
#  x, y and z, centred on the origin (optional: none, or zeros): the lattice
#  keeps the spheres inside it too.
#  \return result: `int` Number of spheres placed, or a negative error code
#  (-1: the sphere types have different radii; -2: the spheres are larger than
#  `max_rad`).
def random_compact(scatterer, geometry, seed, max_rad, log=print_message, bbox=None):
    result = 0
    positions_random, types_random = random_sequences(seed)
    nsph = scatterer['nsph']
    n_types = scatterer['configurations']
    radius = scatterer['ros'][0]
    # Return an error code if types have different radii
    if (max(scatterer['ros']) != min(scatterer['ros'])):
        result = -1
    elif (radius > max_rad):
        # Requested spheres are larger than the maximum allowed volume.
        # End function with error code -2.
        result = -2
    else:
        x_size, y_size, z_size = compact_box(max_rad, radius)
        n_cells = x_size * y_size * z_size
        log("INFO", "the cubic space would contain %d spheres."%n_cells)
        tmp_spheres = [
            {'itype': 1, 'x': x, 'y': y, 'z': z} for x, y, z in compact_lattice(max_rad, radius, bbox)
        ]
        current_n = len(tmp_spheres)
        log("INFO", "before erosion there are %d spheres in use."%current_n)
        if (current_n < nsph):
            log("WARNING", "the volume holds only %d spheres."%current_n)
        # Erosion: a random point far away removes the closest sphere left.
        # The erosion goes on to the last sphere, so that the order of
        # removal, reversed, orders the spheres: the particle of N spheres
        # is the one of N + 1 spheres without its last sphere, and adding
        # spheres keeps the first ones. The removals down to the requested
        # number are the same as before.
        rho = 10.0 * max_rad
        centres = np.array([[sphere['x'], sphere['y'], sphere['z']] for sphere in tmp_spheres])
        alive = np.ones(current_n, dtype=bool)
        removed = []
        for step in range(current_n - 1):
            theta = math.pi * positions_random.random()
            phi = 2.0 * math.pi * positions_random.random()
            x0 = rho * math.sin(theta) * math.cos(phi)
            y0 = rho * math.sin(theta) * math.sin(phi)
            z0 = rho * math.cos(theta)
            dx = centres[:, 0] - x0
            dy = centres[:, 1] - y0
            dz = centres[:, 2] - z0
            distance = np.sqrt(dx * dx + dy * dy + dz * dz)
            distance[~alive] = np.inf
            closest_index = int(np.argmin(distance))
            alive[closest_index] = False
            removed.append(closest_index)
        order = [int(np.flatnonzero(alive)[0])] + removed[::-1] if current_n > 0 else []
        current_n = min(nsph, current_n)
        draw_random_types(scatterer, current_n, types_random)
        for sph_index in range(current_n):
            sphere = tmp_spheres[order[sph_index]]
            geometry['vec_sph_x'][sph_index] = sphere['x']
            geometry['vec_sph_y'][sph_index] = sphere['y']
            geometry['vec_sph_z'][sph_index] = sphere['z']
        result = current_n
    return result

## \brief Adjust a growing aggregate around its geometric center.
#
#  The spheres are moved so that the average of their centres is the origin.
#
#  \param vec_spheres: `list` A list of sphere position dictionaries.
#  \return result: `int` Function exit code (0 for success)
def recenter_aggregate(vec_spheres):
    result = 0
    vec_size = len(vec_spheres)
    avg_x = 0.
    avg_y = 0.
    avg_z = 0.
    for i1 in range(vec_size):
        avg_x += vec_spheres[i1]['x']
        avg_y += vec_spheres[i1]['y']
        avg_z += vec_spheres[i1]['z']
    avg_x /= vec_size
    avg_y /= vec_size
    avg_z /= vec_size
    for i2 in range(vec_size):
        vec_spheres[i2]['x'] -= avg_x
        vec_spheres[i2]['y'] -= avg_y
        vec_spheres[i2]['z'] -= avg_z
    return result

## \brief Estimate the resources that a model needs.
#
#  The estimates of the code (see `nptm_estimates`): for one thread of a
#  LAPACK build on the host, and of a MAGMA build on the GPU, compared with
#  the memory declared in the configuration (`system_settings:max_host_ram`
#  and `max_gpu_ram`, written as `HOST_RAM_GB` and `GPU_RAM_GB`).
#  `guess_resources.py` gives them for other builds, threads and processes.
#
#  \param model: `dict` The model configuration.
#  \param gconf: `dict` Geometry configuration dictionary.
#  \param sconf: `dict` Scatterer configuration dictionary.
#  \return estimates: `dict` Sizes in bytes: `matrix` (T-matrix, 0 if not
#  computed), `per_thread` and `output` (host), `gpu_per_thread` (GPU);
#  `max_host_ram` and `max_gpu_ram` (GiB, 0 if not declared); `host_threads`
#  and `gpu_threads` (threads that fit, None if no memory is declared);
#  `inv_mode`, `refine`, `quad` and `cpu_count`.
def estimate_resources(model, gconf, sconf):
    emodel = estimate_model(sconf, gconf)
    needs = est.memory_needs(emodel, "lapack", 1)
    gpu_needs = est.memory_needs(emodel, "magma", 1)
    gib = est.GIB
    system_settings = model.get('system_settings', None) or {}
    max_host_ram = float(system_settings.get('max_host_ram', 0.0))
    max_gpu_ram = float(system_settings.get('max_gpu_ram', 0.0))
    per_thread = needs['iteration_data'] + needs['workspace']
    result = {
        'matrix': needs['matrix'] if needs['matrix_order'] > 0 else 0,
        'per_thread': per_thread,
        'output': needs['output'],
        'gpu_per_thread': gpu_needs['device_per_thread'],
        'max_host_ram': max_host_ram,
        'max_gpu_ram': max_gpu_ram,
        'host_threads': None,
        'gpu_threads': None,
        'inv_mode': emodel['inv_mode'],
        'refine': emodel['refine'],
        'quad': emodel['quad'],
        'cpu_count': multiprocessing.cpu_count()
    }
    if (max_host_ram > 0.0):
        # Threads of one MPI process: output + T x (thread data) + (T - 1) x one scale.
        room = max_host_ram * gib - needs['output'] + needs['scale_output']
        result['host_threads'] = int(room / (per_thread + needs['scale_output'])) if room > 0 else 0
    if (gpu_needs['device_per_thread'] > 0 and max_gpu_ram > 0.0):
        # max_gpu_ram is written as GPU_RAM_GB, which the programs use as
        # it is (the 90% margin applies only to the measured free memory),
        # less a fixed overhead per process.
        room = max_gpu_ram * gib - est.GPU_PROCESS_OVERHEAD
        result['gpu_threads'] = int(room / gpu_needs['device_per_thread']) if room > 0 else 0
    return result

## \brief Report the resources of a model, as `model_maker.py` prints them.
#
#  \param estimates: `dict` The result of `estimate_resources()`.
#  \param log: `callable` Function receiving the messages, as `log(level, text)` (optional).
def report_resources(estimates, log=print_message):
    gib = est.GIB
    if (estimates['matrix'] > 0):
        log("INFO", "estimated matrix size is {0:.3g} GiB.".format(estimates['matrix'] / gib))
    log("INFO", "each thread needs {0:.3g} GiB of host memory; the output needs {1:.3g} GiB.".format(
        estimates['per_thread'] / gib, estimates['output'] / gib))
    if (estimates['max_host_ram'] > 0.0):
        if (estimates['host_threads'] > 0):
            log("INFO", "the host memory supports up to %d thread(s) in one MPI process."%estimates['host_threads'])
        else:
            log("WARNING", "the model needs more than the declared host memory!")
    else:
        log("INFO", "no host RAM declared.")
    if (estimates['gpu_per_thread'] > 0):
        if (estimates.get('quad', False)):
            log("INFO", "each thread needs {0:.3g} GiB on the GPU for the double-double inversion (USE_QUADRUPLE=1).".format(
                estimates['gpu_per_thread'] / gib))
        else:
            log("INFO", "each thread needs {0:.3g} GiB on the GPU with MAGMA ({1:s} inversion, refinement {2:s}).".format(
                estimates['gpu_per_thread'] / gib, estimates['inv_mode'], "on" if estimates['refine'] else "off"))
        if (estimates['max_gpu_ram'] > 0.0):
            if (estimates['gpu_threads'] > 0):
                log("INFO", "the GPU memory supports up to %d thread(s) on each GPU."%estimates['gpu_threads'])
            else:
                log("WARNING", "estimated inversion size is larger than available GPU memory!")
        else:
            log("INFO", "no GPU RAM declared.")
    log("INFO", "the number of detected CPUs is %d."%estimates['cpu_count'])
    log("INFO", "guess_resources.py gives the estimates for other builds and MPI set-ups.")

## \brief Write the geometry configuration dictionary to legacy format.
#
#  \param conf: `dict` Geometry configuration dictionary.
#  \return result: `int` An exit code (0 if successful).
def write_legacy_gconf(conf):
    result = 0
    out_file = str(conf['out_file'])
    nsph = conf['nsph']
    str_line = "INIT"
    # Write legacy output
    output = open(out_file, 'w')
    if (conf['application'] == "SPHERE"):
        str_line = " {0:4d} {1:4d} {2:4d} {3:4d} {4:4d} {5:4d}\n".format(
            nsph, conf['li'], conf['inpol'], conf['npnt'], conf['npntts'], conf['isam']
        )
        output.write(str_line)
    else:
        mxndm = 2 * nsph * conf['li'] * (conf['li'] + 2)
        str_line = " {0:4d} {1:4d} {2:4d} {3:4d} {4:4d} {5:4d} {6:4d} {7:4d} {8:4d}\n".format(
            nsph, conf['li'], conf['le'], mxndm, conf['inpol'],
            conf['npnt'], conf['npntts'], conf['iavm'], conf['isam']
        )
        output.write(str_line)
        for si in range(nsph):
            str_line = " {0:15.8E} {1:15.8E} {2:15.8E}\n".format(
                conf['vec_sph_x'][si], conf['vec_sph_y'][si], conf['vec_sph_z'][si]
            )
            output.write(str_line)
    # As read by the code (and the FORTRAN READ TH,THSTP,THLST,THS,THSSTP,THSLST):
    # incident and scattered theta on the first line, phi on the second.
    str_line = " {0:7.2E}  {1:7.2E}  {2:7.2E}  {3:7.2E}  {4:7.2E}  {5:7.2E}\n".format(
        conf['th'], conf['thstp'], conf['thlst'],
        conf['ths'], conf['thsstp'], conf['thslst']
    )
    output.write(str_line)
    str_line = " {0:7.2E}  {1:7.2E}  {2:7.2E}  {3:7.2E}  {4:7.2E}  {5:7.2E}\n".format(
        conf['ph'], conf['phstp'], conf['phlst'],
        conf['phs'], conf['phsstp'], conf['phslst']
    )
    output.write(str_line)
    str_line = " {0:d}\n0\n".format(conf['jwtm'])
    output.write(str_line)
    if (conf['use_refinement']):
        str_line = "USE_REFINEMENT=1\n"
    else:
        str_line = "USE_REFINEMENT=0\n"
    output.write(str_line)
    if (conf['debug_am']):
        str_line = "DEBUG_AM=1\n"
    else:
        str_line = "DEBUG_AM=0\n"
    output.write(str_line)
    if (conf['dyn_orders']):
        str_line = "USE_DYN_ORDERS=1\n"
    else:
        str_line = "USE_DYN_ORDERS=0\n"
    output.write(str_line)
    if (conf['use_offload']):
        str_line = "USE_OFFLOAD=1\n"
    else:
        str_line = "USE_OFFLOAD=0\n"
    output.write(str_line)
    if (conf.get('use_quadruple', False)):
        output.write("USE_QUADRUPLE=1\n")
    if (conf['tolerance'] != 0.0):
        str_line = "TOLERANCE={0:.5e}\n".format(conf['tolerance'])
        output.write(str_line)
    if (conf['inv_mode'] != "LU"):
        str_line = "INVERSION={0:s}\n".format(conf['inv_mode'])
        output.write(str_line)
    if (conf['inv_accuracy'] != 1.0e-07):
        str_line = "INV_ACCURACY={0:.5E}\n".format(conf['inv_accuracy'])
        output.write(str_line)
    if (conf['ref_iters'] != 5):
        str_line = "REF_ITERS={0:d}\n".format(conf['ref_iters'])
        output.write(str_line)
    max_host_ram_gb = conf['max_host_ram_gb']
    if (max_host_ram_gb > 0.0):
        str_line = "HOST_RAM_GB={0:.3f}\n".format(max_host_ram_gb)
        output.write(str_line)
    max_gpu_ram_gb = conf['max_gpu_ram_gb']
    if (max_gpu_ram_gb > 0.0):
        str_line = "GPU_RAM_GB={0:.3f}\n".format(max_gpu_ram_gb)
        output.write(str_line)
    if (conf.get('memory_policy', "STOP") != "STOP"):
        str_line = "MEMORY_POLICY={0:s}\n".format(conf['memory_policy'])
        output.write(str_line)
    if (conf.get('device_policy', "STOP") != "STOP"):
        str_line = "DEVICE_POLICY={0:s}\n".format(conf['device_policy'])
        output.write(str_line)
    output.close()
    return result

## \brief Write the scatterer configuration dictionary to legacy format.
#
#  \param conf: `dict` Scatterer configuration dictionary.
#  \return result: `int` An exit code (0 if successful).
def write_legacy_sconf(conf):
    result = 0
    out_file = str(conf['out_file'])
    nsph = conf['nsph']
    ies = conf['ies']
    exdc = conf['exdc']
    wp = conf['wp']
    xip = conf['xip']
    idfc = conf['idfc']
    instpc = conf['instpc']
    xi_flag = 3
    nxi = conf['nxi']
    # Write legacy output
    output = open(out_file, 'w')
    str_line = " {0:3d}{1:3d}\n".format(nsph, ies)
    output.write(str_line)
    str_line = " {0:12.7E} {1:12.7E} {2:12.7E} {3:2d} {4:4d} {5:4d} {6:3d}\n".format(
        exdc, wp, xip, idfc, nxi, instpc, xi_flag
    )
    output.write(str_line)
    if (instpc == 0):
        for ixi in range(nxi):
            str_line = "{0:.3E}\n".format(conf['vec_xi'][ixi])
            output.write(str_line)
    else:
        str_line = "{0:.3E}  {1:.3E}\n".format(conf['xi_start'], conf['xi_step'])
        output.write(str_line)
    # IOG: for each sphere, the first sphere of its type (the types are
    # numbered in the order of their first sphere by compact_types()).
    sphere_line_count = 0
    first_sphere = {}
    for si in range(nsph):
        sph_type = conf['vec_types'][si]
        if sph_type not in first_sphere:
            first_sphere[sph_type] = si + 1
        str_line = "{0:5d}".format(first_sphere[sph_type])
        output.write(str_line)
        sphere_line_count += 1
        if (sphere_line_count == 16):
            output.write("\n")
            sphere_line_count = 0
    if (sphere_line_count != 0):
        output.write("\n")
    for ci in range(conf['configurations']):
        layers = conf['nshl'][ci]
        str_line = "{0:3d}   {1:15.7E}\n".format(layers, conf['ros'][ci])
        output.write(str_line)
        if (conf['application'] == "INCLUSION" and ci == 0):
            layers += 1
        for cj in range(layers):
            str_line = " {0:.7E}\n".format(conf['rcf'][ci][cj])
            output.write(str_line)
    # Dielectric constants: one for each material of each type (the odd
    # layers, and the external coating of an inclusion), for every scale with
    # tabulated constants or for the reference scale only (IDFC < 0).
    scales = conf['nxi'] if conf['idfc'] == 0 else 1
    for xk in range(scales):
        for xi in range(conf['configurations']):
            for xj in range(material_count(conf, xi)):
                rdc0 = conf['rdc0'][xj][xi][xk]
                idc0 = conf['idc0'][xj][xi][xk]
                str_line = "({0:11.5E},{1:11.5E})\n".format(rdc0, idc0)
                output.write(str_line)
    output.write("0\n")
    output.close()
    return result

## \brief Export the model to a set of OBJ files for 3D visualization.
#
#  This function exports the model as a single OBJ file, containing the
#  information to visualize the particle with 3D software tools. The model
#  file is associated with a MTL material libray file, used to assign colors
#  to spheres of different type. It requires `pyvista`.
#
#  \param scatterer: `dict` Scatterer configuration dictionary.
#  \param geometry: `dict` Geometry configuration dictionary.
#  \param max_rad: `float` Length unit of the exported model (the maximum radius of the particle).
def write_obj(scatterer, geometry, max_rad):
    import pyvista as pv
    out_dir = scatterer['out_file'].absolute().parent
    out_model_path = Path(str(geometry['out_file']) + ".obj")
    out_material_path = Path(str(geometry['out_file']) + ".mtl")
    # The following color scale is obtained from the normalized
    # RGB values of colors divided by 2.
    color_strings = [
        "0.50 0.50 0.50\n", # white
        "0.30 0.00 0.00\n", # red
        "0.00 0.00 0.30\n", # blue
        "0.00 0.30 0.00\n", # green
        "0.35 0.35 0.00\n", # yellow
        "0.21 0.03 0.34\n", # purple
        "0.00 0.49 0.49\n", # cyan
        "0.27 0.16 0.08\n", # brown
        "0.19 0.21 0.09\n", # olive
        "0.50 0.00 0.50\n", # magenta
        "0.16 0.38 0.37\n", # turquoise
        "0.25 0.25 0.25\n", # gray
        "0.50 0.36 0.38\n", # pink
        "0.50 0.32 0.00\n", # orange
        "0.48 0.45 0.34\n", # vanilla
        "0.16 0.39 0.24\n", # emerald
    ]
    color_names = [
        "white", "red", "blue", "green", "yellow", "purple", "cyan", "brown",
        "olive", "magenta", "turquoise", "gray", "pink", "orange", "vanilla",
        "emerald"
    ]
    num_colors = len(color_names)
    used_strings = []
    used_names = []
    for ui in range(scatterer['configurations']):
        used_strings.append(color_strings[ui % (num_colors - 1) + 1])
        used_names.append(color_names[ui % (num_colors - 1) + 1])
    mtl_file = open(str(out_material_path), "w")
    for mi in range(len(used_strings)):
        mtl_line = "newmtl "  + used_names[mi] + "\n"
        mtl_file.write(mtl_line)
        color_line = used_strings[mi]
        mtl_file.write("   Ka " + color_line)
        mtl_file.write("   Ks " + color_line)
        mtl_file.write("   Kd " + color_line)
        mtl_file.write("   Ns 100.0\n")
        mtl_file.write("   d 1.0\n")
        mtl_file.write("   illum 2\n\n")
    if (scatterer['application'] == 'INCLUSION'):
        mtl_line = "newmtl coating\n"
        mtl_file.write(mtl_line)
        color_line = "0.16 0.38 0.37\n" # coating colour is always transparent turquoise
        mtl_file.write("   Ka " + color_line)
        mtl_file.write("   Ks " + color_line)
        mtl_file.write("   Kd " + color_line)
        mtl_file.write("   Ns 100.0\n")
        mtl_file.write("   d 0.5\n")
        mtl_file.write("   illum 2\n\n")
    mtl_file.close()
    pl = pv.Plotter()
    for si in range(scatterer['nsph']):
        sph_type_index = scatterer['vec_types'][si]
        radius = scatterer['ros'][sph_type_index - 1] / max_rad
        x = geometry['vec_sph_x'][si] / max_rad
        y = geometry['vec_sph_y'][si] / max_rad
        z = geometry['vec_sph_z'][si] / max_rad
        mesh = pv.Sphere(radius, (x, y, z))
        pl.add_mesh(mesh, color=None)
    if (scatterer['application'] == 'INCLUSION'):
        factor = scatterer['rcf'][0][scatterer['nshl'][0]]
        radius = factor * scatterer['ros'][0] / max_rad
        x = 0.0
        y = 0.0
        z = 0.0
        mesh = pv.Sphere(radius, (x, y, z))
        pl.add_mesh(mesh, color=None)
    pl.export_obj(str(Path(str(out_dir), "TMP_MODEL.obj")))
    tmp_model_file = open(str(Path(str(out_dir), "TMP_MODEL.obj")), "r")
    out_model_file = open(str(out_model_path), "w")
    mtl_line = "mtllib {0:s}\n".format(out_material_path.name)
    sph_index = 0
    sph_type_index = 0
    old_sph_type_index = 0
    str_line = tmp_model_file.readline()
    while (str_line != ""):
        if (str_line.startswith("mtllib")):
            str_line = mtl_line
        elif (str_line.startswith("g ")):
            sph_index += 1
            if (sph_index <= len(scatterer['vec_types'])):
                sph_type_index = scatterer['vec_types'][sph_index - 1]
                if (sph_type_index == old_sph_type_index):
                    str_line = tmp_model_file.readline()
                    str_line = tmp_model_file.readline()
                else: # sphere type change
                    old_sph_type_index = sph_type_index
                    color_index = (sph_type_index - 1) % len(used_names)
                    str_line = "g grp{0:04d}\n".format(sph_type_index - 1)
                    out_model_file.write(str_line)
                    str_line = tmp_model_file.readline()
                    str_line = "usemtl {0:s}\n".format(used_names[color_index])
            else:
                if (scatterer['application'] == 'INCLUSION'):
                    str_line = "g grpcoating\n"
                    out_model_file.write(str_line)
                    str_line = tmp_model_file.readline()
                    str_line = "usemtl coating\n"
        out_model_file.write(str_line)
        str_line = tmp_model_file.readline()
    out_model_file.close()
    tmp_model_file.close()
    os.remove(str(Path(str(out_dir), "TMP_MODEL.obj")))
    os.remove(str(Path(str(out_dir), "TMP_MODEL.mtl")))

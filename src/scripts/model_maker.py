#!/usr/bin/env python3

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

## @package model_maker
#  \ingroup python_tools
#  \brief Script to build models from YAML configuration files.
#
#  Script to assist in the creation of model input files starting
#  from a YAML descriptor. The model is built by the `nptm_model` module,
#  which the model builder GUI uses too.
#
#  The script requires python3, `numpy` and `yaml`; the 3D export of the
#  model (`make_3D`) also requires `pyvista`.

from sys import argv

## \cond
from nptm_version import __version__
## \endcond

import nptm_model
from nptm_model import ModelError

## \brief Main execution code.
#
# `main()` is the function that handles the creation of the code configuration.
# It returns an integer value as exit code, using 0 to signal successful execution.
#
# \returns result: `int` Exit code (0 = SUCCESS).
def main():
    result = 0
    allow_3d = nptm_model.pyvista_available()
    if (not allow_3d):
        print("WARNING: pyvista not found!")
    config = parse_arguments()
    if config['version_mode']:
        print("model_maker.py v%s."%__version__)
        return 0
    elif (config['help_mode'] or config['yml_file_name'] == ""):
        print_help()
    else:
        sconf, gconf = load_model(config['yml_file_name'], allow_3d)
        if (sconf is not None) and (gconf is not None):
            result = nptm_model.write_legacy_sconf(sconf)
            if (result == 0):
                result += nptm_model.write_legacy_gconf(gconf)
            if (result == 0):
                nptm_model.report_summary(sconf, gconf)
        else:
            print("ERROR: could not create configuration.")
            result = 1
    return result

## \brief Create the calculation configuration structure from YAML input.
#
#  The model is built by `nptm_model.build_model()`; the function also exports
#  the 3D model, if requested, and reports the estimated resources.
#
#  \param model_file: `str` Full path to the YAML input file.
#  \param allow_3d: `bool` Whether the 3D export (`pyvista`) is available.
#  \return sconf, gconf: `tuple` A dictionary tuple for scatterer and
#                        geometric configurations (None, None on errors).
def load_model(model_file, allow_3d):
    try:
        model = nptm_model.read_config(model_file)
    except ModelError as ex:
        print("ERROR: " + str(ex))
        print("ERROR: could not parse " + model_file + "!")
        return (None, None)
    make_3d = nptm_model.wants_3d(model)
    if (make_3d and not allow_3d):
        print("WARNING: 3D visualization of models is not available. Disabling.")
        make_3d = False
    try:
        sconf, gconf = nptm_model.build_model(model)
    except ModelError as ex:
        print("ERROR: " + str(ex))
        return (None, None)
    if (make_3d):
        max_rad = gconf['max_rad']
        if (max_rad == 0.0):
            max_rad = 20.0 * max(sconf['ros'])
        nptm_model.write_obj(sconf, gconf, max_rad)
    nptm_model.report_resources(nptm_model.estimate_resources(model, gconf, sconf))
    overlaps = nptm_model.find_overlaps(sconf, gconf)
    protrusions = nptm_model.find_protrusions(sconf, gconf)
    nptm_model.report_overlaps(overlaps)
    nptm_model.report_protrusions(protrusions)
    if not nptm_model.geometry_valid(overlaps, protrusions):
        print("ERROR: the particle cannot be computed: the input files were not written.")
        return (None, None)
    return (sconf, gconf)

## \brief Parse the command line arguments.
#
#  The script behaviour can be modified through a set of optional arguments.
#  The purpose of this function is to parse the command line in search for
#  such arguments and prepare the execution accordingly.
#
#  \returns config: `dict` A dictionary containing the script configuration.
def parse_arguments():
    config = {
        'yml_file_name': "",
        'help_mode': False,
        'version_mode': False
    }
    yml_set = False
    for arg in argv[1:]:
        if (arg.startswith("--help")):
            config['help_mode'] = True
        elif (arg.startswith("--version")):
            config['version_mode'] = True
        elif (not yml_set):
            if (not arg.startswith("--")):
                config['yml_file_name'] = arg
                yml_set = True
        else:
            raise Exception("Unrecognized argument \'{0:s}\'".format(arg))
    return config

## \brief Print a command-line help summary.
def print_help():
    print("###############################################           ")
    print("#                                             #           ")
    print("#           NP_TMcode MODEL_MAKER             #           ")
    print("#                                             #           ")
    print("###############################################           ")
    print("                                                          ")
    print("Create input files for FORTRAN and C++ code.              ")
    print("                                                          ")
    print("Usage: \"./model_maker.py CONFIG [OPTIONS]\"              ")
    print("                                                          ")
    print("CONFIG must be a valid YAML configuration file.           ")
    print("                                                          ")
    print("Valid options are:                                        ")
    print("--help                Print this help and exit.           ")
    print("--version             Print script version and exit.      ")
    print("                                                          ")

## \cond
if __name__ == "__main__":
    exit(main())
## \endcond

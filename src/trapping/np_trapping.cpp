/* Copyright (C) 2025   INAF - Osservatorio Astronomico di Cagliari

   This program is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.
   
   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.
   
   A copy of the GNU General Public License is distributed along with
   this program in the COPYING file. If not, see: <https://www.gnu.org/licenses/>.
 */

/*! \file np_trapping.cpp
 *
 * \brief Trapping problem handler.
 * \ingroup prog_trapping
 */
#include <chrono>
#include <cstdio>
#include <string>

#ifndef INCLUDE_LOGGING_H_
#include "../include/logging.h"
#endif

#ifndef INCLUDE_ERRORS_H_
#include "../include/errors.h"
#endif

#ifndef INCLUDE_UTILS_H_
#include "../include/utils.h"
#endif

#ifndef INCLUDE_TRAPPING_H_
#include "../include/trapping.h"
#endif

using namespace std;

/*! \brief Main program execution body.
 *
 * \param argc: `int`
 * \param argv: `char **`
 * \return result: `int`
 */
int main(int argc, char **argv) {
  int ierr = 0;
  chrono::time_point<chrono::high_resolution_clock> t_start = chrono::high_resolution_clock::now();
  chrono::duration<double> elapsed;
  string frfme_data_file = "../../test_data/trapping/DFRFME";
  string lffft_data_file = "../../test_data/trapping/DLFFFT";
  string output_path = ".";
  const string usage = "usage: np_trapping [FRFME_INPUT LFFFT_INPUT OUTPUT_FOLDER]";
  FILE *timing_file = NULL;
  // Errors stop the program with the exit status of their category (see
  // errors.h).
  try {
    if (argc == 2) {
      string arg = argv[1];
      if (arg.compare("--version") == 0) {
	printf("np_trapping v%s.\n", NPTM_VERSION);
      } else {
	throw UsageError("unrecognized argument \"" + arg + "\"; " + usage);
      }
    } else {
      if (argc == 4) {
	frfme_data_file = string(argv[1]);
	lffft_data_file = string(argv[2]);
	output_path = string(argv[3]);
      } else if (argc != 1) {
	throw UsageError("wrong number of arguments; " + usage);
      }
      check_input_file(frfme_data_file, "FRFME input");
      check_input_file(lffft_data_file, "LFFFT input");
      check_output_folder(output_path);
      Logger logger(LOG_DEBG);
      // Check what LFFFT needs before FRFME, the long stage: its input file
      // and the T-matrix of a previous run (the field expansion is checked
      // by FRFME, which writes it or reads a pre-computed one).
      LffftSettings lffft_settings = lffft_read_settings(lffft_data_file);
      check_input_file(
	output_path + "/c_TTMS.hd5",
	"T-matrix (written by a previous np_sphere, np_cluster or np_inclusion run)"
      );
      if (lffft_settings.jss == 1) {
	check_input_file(output_path + "/c_TWS", "field data (JSS = 1)");
      }
      // The timing log, as in the other programs: sizes, memory
      // requirements and times of the two stages.
      const string timing_name = output_path + "/c_timing.log";
      timing_file = fopen(timing_name.c_str(), "w");
      if (timing_file == NULL) {
	throw OutputError("cannot create the timing log \"" + timing_name + "\"");
      }
      Logger time_logger(LOG_DEBG, timing_file);
      time_logger.log("np_trapping v" + string(NPTM_VERSION) + ": FRFME input \"" + frfme_data_file
		      + "\", LFFFT input \"" + lffft_data_file + "\"\n");
      string field_file = frfme(frfme_data_file, output_path, &time_logger);
      lffft(lffft_settings, field_file, output_path, &time_logger);
      elapsed = chrono::high_resolution_clock::now() - t_start;
      const string message = "Calculation lasted " + to_string(elapsed.count()) + "s.\n";
      logger.log(message);
      time_logger.log(message);
    }
  } catch (const std::exception &ex) {
    ierr = report_stopping_error(ex, NULL);
  }
  if (timing_file != NULL) fclose(timing_file);
  return ierr;
}

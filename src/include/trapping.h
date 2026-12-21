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

/*! \file trapping.h
 *
 * \brief The two stages of `np_trapping`: FRFME and LFFFT.
 *
 * `np_trapping` reads the LFFFT input and checks the files that LFFFT needs
 * before running FRFME, the long stage, so that an input problem stops the
 * program at once.
 */

#ifndef INCLUDE_TRAPPING_H_
#define INCLUDE_TRAPPING_H_

#include <string>

class Logger;

/*! \brief Settings of the LFFFT stage, read from its input file.
 */
struct LffftSettings {
  //! \brief Output selection of the forces and torques (`JFT`).
  int jft;
  //! \brief Source of the field data (`JSS`): 1 reads `c_TWS`, otherwise the FRFME data.
  int jss;
  //! \brief Whether to write the plain text outputs (`JTW`).
  int jtw;
  //! \brief Host memory available to the calculation in GiB (0: detect it).
  double host_ram_gb;
  //! \brief What to do when the memory is not enough (`MEMORY_POLICY`).
  short memory_policy;
};

/*! \brief C++ implementation of FRFME.
 *
 * Computes the field expansion on the grid and writes it to `c_TFRFME.hd5`
 * in the output folder, unless the input file gives a pre-computed file
 * with `PRECOMPUTED=`. Malformed values in the input file are reported as a
 * `ParseError` that names the file and the line; missing files as an
 * `InputError`.
 *
 * \param data_file: `std::string` Name of the input data file.
 * \param output_path: `std::string` Directory to write the output files in.
 * \param time_logger: `Logger *` Logger of the timing file (`c_timing.log`),
 * which receives the sizes, the memory requirements and the times of the
 * stage (NULL for none).
 * \return field_file: `std::string` The file of the field expansion that
 * LFFFT reads (the computed or the pre-computed one).
 */
std::string frfme(std::string data_file, std::string output_path, Logger *time_logger);

/*! \brief Read the input file of LFFFT.
 *
 * Malformed values and unrecognized options are reported as a
 * `ParseError` that names the file and the line.
 *
 * \param data_file: `std::string` Name of the input data file.
 * \return settings: `LffftSettings` The settings of the LFFFT stage.
 */
LffftSettings lffft_read_settings(std::string data_file);

/*! \brief C++ implementation of LFFFT.
 *
 * \param settings: `const LffftSettings &` The settings read by `lffft_read_settings()`.
 * \param field_file: `std::string` The file of the field expansion (from `frfme()`).
 * \param output_path: `std::string` Directory to write the output files in.
 * \param time_logger: `Logger *` Logger of the timing file (`c_timing.log`),
 * which receives the sizes, the memory requirements and the times of the
 * stage (NULL for none).
 */
void lffft(const LffftSettings& settings, std::string field_file, std::string output_path, Logger *time_logger);

#endif // INCLUDE_TRAPPING_H_

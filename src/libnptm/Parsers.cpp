/*! \file Parsers.cpp
 *
 * \brief Implementation of the parsing functions.
 * \ingroup io
 */

#include <exception>
#include <fstream>
#include <string>

#ifndef INCLUDE_ERRORS_H_
#include "../include/errors.h"
#endif

#ifndef INCLUDE_LIST_H_
#include "../include/List.h"
#endif

#ifndef INCLUDE_PARSERS_H_
#include "../include/Parsers.h"
#endif

std::string *load_file(const std::string& file_name, int *count = 0) {
  std::fstream input_file(file_name.c_str(), std::ios::in);
  List<std::string> *file_lines = new List<std::string>();
  std::string line;
  if (input_file.is_open()) {
    // Files with Windows line ends (CRLF) keep a '\r' at the end of each
    // line: drop it, so that the values and the options compare correctly.
    getline(input_file, line);
    if (!line.empty() && line.back() == '\r') line.pop_back();
    file_lines->set(0, line);
    while (getline(input_file, line)) {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      file_lines->append(line);
    }
    input_file.close();
  } else {
    throw InputError("cannot open file \"" + file_name + "\"");
  }
  std::string *array_lines = file_lines->to_array();
  if (count != 0) *count = file_lines->length();
  delete file_lines;
  return array_lines;
}

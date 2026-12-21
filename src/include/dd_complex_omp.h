/* Copyright (C) 2026   INAF - Osservatorio Astronomico di Cagliari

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

/*! \file dd_complex_omp.h
 *
 * \brief Double-double complex numbers for host and OpenMP device code.
 *
 * A `dd_complex` has `dd_real` real and imaginary parts (32 bytes), as
 * used by the double-double matrix inversion of `USE_QUADRUPLE=1` (see
 * `matrix_inverse_omp.h`).
 * \ingroup linalg
 */

#ifndef DD_COMPLEX_OMP_H
#define DD_COMPLEX_OMP_H

#include "dd_real_omp.h"

#pragma omp begin declare target device_type(any)
/*! \brief A double-double complex number.
 */
struct alignas(32) dd_complex {
  //! \brief Real part.
  dd_real re;
  //! \brief Imaginary part.
  dd_real im;

  /*! \brief Uninitialized number.
   */
  dd_complex() noexcept { }
  /*! \brief Number from double parts.
   *
   * \param rval: `double` The real part.
   * \param ival: `double` The imaginary part.
   */
  dd_complex(double rval, double ival) noexcept : re(rval), im(ival) { }
  /*! \brief Number from double-double parts.
   *
   * \param rval: `dd_real` The real part.
   * \param ival: `dd_real` The imaginary part.
   */
  dd_complex(dd_real rval, dd_real ival) noexcept : re(rval), im(ival) { }
  /*! \brief Sum.
   *
   * \param rhs: `dd_complex` The second operand.
   * \return sum: `dd_complex` The sum.
   */
  inline dd_complex operator+(dd_complex rhs) const noexcept;
  /*! \brief Add to this number.
   *
   * \param rhs: `dd_complex` The number to add.
   * \return self: `dd_complex &` This number.
   */
  inline dd_complex& operator+=(dd_complex rhs) noexcept;
  /*! \brief Opposite.
   *
   * \return opposite: `dd_complex` The opposite number.
   */
  inline dd_complex operator-() const noexcept;
  /*! \brief Difference.
   *
   * \param rhs: `dd_complex` The number to subtract.
   * \return difference: `dd_complex` The difference.
   */
  inline dd_complex operator-(dd_complex rhs) const noexcept;
  /*! \brief Subtract from this number.
   *
   * \param rhs: `dd_complex` The number to subtract.
   * \return self: `dd_complex &` This number.
   */
  inline dd_complex& operator-=(dd_complex rhs) noexcept;
  /*! \brief Product.
   *
   * \param rhs: `dd_complex` The second factor.
   * \return product: `dd_complex` The product.
   */
  inline dd_complex operator*(dd_complex rhs) const noexcept;
  /*! \brief Multiply this number.
   *
   * \param rhs: `dd_complex` The factor.
   * \return self: `dd_complex &` This number.
   */
  inline dd_complex& operator*=(dd_complex rhs) noexcept;
  /*! \brief Quotient (through the squared modulus of the divisor).
   *
   * \param rhs: `dd_complex` The divisor.
   * \return quotient: `dd_complex` The quotient.
   */
  inline dd_complex operator/(dd_complex rhs) const;
  /*! \brief Divide this number.
   *
   * \param rhs: `dd_complex` The divisor.
   * \return self: `dd_complex &` This number.
   */
  inline dd_complex& operator/=(dd_complex rhs);

  /*! \brief Equality of all the parts.
   *
   * \param rhs: `dd_complex` The number to compare with.
   * \return equal: `bool` True if the real and imaginary parts are equal.
   */
  inline bool operator==(dd_complex rhs) const noexcept;
};

inline dd_complex dd_complex::operator+(dd_complex rhs) const noexcept {
  return dd_complex(re + rhs.re, im + rhs.im);
}

inline dd_complex& dd_complex::operator+=(dd_complex rhs) noexcept {
  re += rhs.re;
  im += rhs.im;
  return *this;
}

inline dd_complex dd_complex::operator-() const noexcept {
  return dd_complex(-re, -im);
}

inline dd_complex dd_complex::operator-(dd_complex rhs) const noexcept {
  return dd_complex(re - rhs.re, im - rhs.im);
}

inline dd_complex& dd_complex::operator-=(dd_complex rhs) noexcept {
  re -= rhs.re;
  im -= rhs.im;
  return *this;
}

inline dd_complex dd_complex::operator*(dd_complex rhs) const noexcept {
  dd_real rpart = (re * rhs.re) - (im * rhs.im);
  dd_real ipart = (re * rhs.im) + (im * rhs.re);
  return dd_complex(rpart, ipart);
}

inline dd_complex& dd_complex::operator*=(dd_complex rhs) noexcept {
  dd_real rpart = (re * rhs.re) - (im * rhs.im);
  dd_real ipart = (re * rhs.im) + (im * rhs.re);
  re = rpart;
  im = ipart;
  return *this;
}

inline dd_complex dd_complex::operator/(dd_complex rhs) const {
  dd_real denom = (rhs.re * rhs.re) + (rhs.im * rhs.im);
  dd_real rpart = ((re * rhs.re) + (im * rhs.im)) / denom;
  dd_real ipart = ((im * rhs.re) - (re * rhs.im)) / denom;
  return dd_complex(rpart, ipart);
}

inline dd_complex& dd_complex::operator/=(dd_complex rhs) {
  dd_real denom = (rhs.re * rhs.re) + (rhs.im * rhs.im);
  dd_real rpart = ((re * rhs.re) + (im * rhs.im)) / denom;
  dd_real ipart = ((im * rhs.re) - (re * rhs.im)) / denom;
  re = rpart;
  im = ipart;
  return *this;
}

inline bool dd_complex::operator==(dd_complex rhs) const noexcept {
  return (re == rhs.re && im == rhs.im);
}

/*! \brief Squared modulus.
 *
 * \param z: `dd_complex` The number.
 * \return modulus: `dd_real` The squared modulus.
 */
inline dd_real dd_abs_squared(dd_complex z) noexcept {
  return dd_real((z.re * z.re) + (z.im * z.im));
}

/*! \brief Modulus, with the precision of `dd_sqrt()`.
 *
 * \param z: `dd_complex` The number.
 * \return modulus: `dd_real` The modulus.
 */
inline dd_real dd_abs(dd_complex z) noexcept {
  return dd_sqrt(dd_abs_squared(z));
}
#pragma omp end declare target
#endif // DD_COMPLEX_OMP_H

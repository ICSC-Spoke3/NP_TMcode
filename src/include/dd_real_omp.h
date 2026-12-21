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

/*! \file dd_real_omp.h
 *
 * \brief Double-double real numbers for host and OpenMP device code.
 *
 * A `dd_real` represents a real number as the unevaluated sum of two
 * doubles, `hi + lo` with `|lo| <= ulp(hi) / 2`: about 106 bits of
 * mantissa (32 significant digits), with the exponent range of a double
 * (the magnitudes still overflow above about 1e308). The input option
 * `USE_QUADRUPLE=1` uses them to invert the matrices (see
 * `matrix_inverse_omp.h`). The operations are declared for the host and
 * the OpenMP devices. The addition is the fast ("sloppy") one, which can
 * lose accuracy when the operands nearly cancel.
 * \ingroup linalg
 */

#ifndef DD_REAL_OMP_H
#define DD_REAL_OMP_H
#include <cmath> // fma, sqrt
#pragma omp begin declare target device_type(any)
/*! \brief A double-double real number, `hi + lo`.
 */
struct alignas(16) dd_real {
  //! \brief Leading part (the double nearest to the value).
  double hi;
  //! \brief Trailing part (the rounding error of `hi`).
  double lo;

  /*! \brief Uninitialized number (as a `double`).
   */
  dd_real() noexcept { }
  /*! \brief Number equal to a double.
   *
   * \param val: `double` The value.
   */
  dd_real(double val) noexcept : hi(val), lo(0.0) { }
  /*! \brief Number from its two parts.
   *
   * \param val_hi: `double` The leading part.
   * \param val_lo: `double` The trailing part.
   */
  dd_real(double val_hi, double val_lo) noexcept : hi(val_hi), lo(val_lo) { }
  /*! \brief Sum.
   *
   * \param rhs: `dd_real` The second operand.
   * \return sum: `dd_real` The sum.
   */
  inline dd_real operator+(dd_real rhs) const noexcept;
  /*! \brief Add to this number.
   *
   * \param rhs: `dd_real` The number to add.
   * \return self: `dd_real &` This number.
   */
  inline dd_real& operator+=(dd_real rhs) noexcept;
  /*! \brief Opposite.
   *
   * \return opposite: `dd_real` The opposite number.
   */
  inline dd_real operator-() const noexcept;
  /*! \brief Difference.
   *
   * \param rhs: `dd_real` The number to subtract.
   * \return difference: `dd_real` The difference.
   */
  inline dd_real operator-(dd_real rhs) const noexcept;
  /*! \brief Subtract from this number.
   *
   * \param rhs: `dd_real` The number to subtract.
   * \return self: `dd_real &` This number.
   */
  inline dd_real& operator-=(dd_real rhs) noexcept;
  /*! \brief Product (with `fma()` for the exact product of the leading parts).
   *
   * \param rhs: `dd_real` The second factor.
   * \return product: `dd_real` The product.
   */
  inline dd_real operator*(dd_real rhs) const noexcept;
  /*! \brief Multiply this number.
   *
   * \param rhs: `dd_real` The factor.
   * \return self: `dd_real &` This number.
   */
  inline dd_real& operator*=(dd_real rhs) noexcept;
  /*! \brief Quotient.
   *
   * \param rhs: `dd_real` The divisor.
   * \return quotient: `dd_real` The quotient.
   */
  inline dd_real operator/(dd_real rhs) const;
  /*! \brief Divide this number.
   *
   * \param rhs: `dd_real` The divisor.
   * \return self: `dd_real &` This number.
   */
  inline dd_real& operator/=(dd_real rhs);

  /*! \brief Equality of both parts.
   *
   * \param rhs: `dd_real` The number to compare with.
   * \return equal: `bool` True if both parts are equal.
   */
  inline bool operator==(dd_real rhs) const noexcept;
  /*! \brief Greater or equal (leading parts first, then trailing parts).
   *
   * \param rhs: `dd_real` The number to compare with.
   * \return result: `bool` The comparison result.
   */
  inline bool operator>=(dd_real rhs) const noexcept;
  /*! \brief Less or equal (leading parts first, then trailing parts).
   *
   * \param rhs: `dd_real` The number to compare with.
   * \return result: `bool` The comparison result.
   */
  inline bool operator<=(dd_real rhs) const noexcept;
  /*! \brief Greater (leading parts first, then trailing parts).
   *
   * \param rhs: `dd_real` The number to compare with.
   * \return result: `bool` The comparison result.
   */
  inline bool operator>(dd_real rhs) const noexcept;
  /*! \brief Less (leading parts first, then trailing parts).
   *
   * \param rhs: `dd_real` The number to compare with.
   * \return result: `bool` The comparison result.
   */
  inline bool operator<(dd_real rhs) const noexcept;
};

inline dd_real dd_real::operator+(dd_real rhs) const noexcept {
  double s = hi + rhs.hi;
  double v = s - hi;
  double t = ((rhs.hi - v) + (hi - (s - v))) + lo + rhs.lo;
  
  return dd_real(s + t, t - (s + t - s));
}

inline dd_real& dd_real::operator+=(dd_real rhs) noexcept {
  double s = hi + rhs.hi;
  double v = s - hi;
  double t = ((rhs.hi - v) + (hi - (s - v))) + lo + rhs.lo;
  
  hi = s + t;
  lo = t - (s + t - s);
  return *this;
}

inline dd_real dd_real::operator-() const noexcept {
  return dd_real(-hi, -lo);
}

inline dd_real dd_real::operator-(dd_real rhs) const noexcept {
  return (*this + (-rhs));
}

inline dd_real& dd_real::operator-=(dd_real rhs) noexcept {
  dd_real result = (*this - rhs);
  hi = result.hi;
  lo = result.lo;
  
  return *this;
}

inline dd_real dd_real::operator*(dd_real rhs) const noexcept {
  double p = hi * rhs.hi;
  double e = fma(hi, rhs.hi, -p) + hi * rhs.lo + lo * rhs.hi;
  return dd_real(p + e, e - (p + e - p));
}

inline dd_real& dd_real::operator*=(dd_real rhs) noexcept {
  double p = hi * rhs.hi;
  double e = fma(hi, rhs.hi, -p) + hi * rhs.lo + lo * rhs.hi;
  hi = p + e;
  lo = e - (p + e - p);
  return *this;
}

inline dd_real dd_real::operator/(dd_real rhs) const {
  double q1 = hi / rhs.hi;
  dd_real qb = dd_real(q1);
  dd_real prod = qb * rhs;
  dd_real r = *this - prod;
  double q2 = r.hi / rhs.hi;
  double rhi = q1 + q2;
  double rlo = q2 - (rhi - q1);
  return dd_real(rhi, rlo);
}

inline dd_real& dd_real::operator/=(dd_real rhs) {
  double q1 = hi / rhs.hi;
  dd_real qb = dd_real(q1);
  dd_real prod = qb * rhs;
  dd_real r = *this - prod;
  double q2 = r.hi / rhs.hi;
  hi = q1 + q2;
  lo = q2 - (hi - q1);
  return *this;
}

inline bool dd_real::operator==(dd_real rhs) const noexcept {
  return (hi == rhs.hi && lo == rhs.lo);
}

inline bool dd_real::operator>=(dd_real rhs) const noexcept {
  bool result = true;
  if (hi < rhs.hi) result = false;
  else {
    if (hi == rhs.hi) {
      if (lo < rhs.lo) result = false;
    }
  }
  return result;
}

inline bool dd_real::operator<=(dd_real rhs) const noexcept {
  bool result = true;
  if (hi > rhs.hi) result = false;
  else {
    if (hi == rhs.hi) {
      if (lo > rhs.lo) result = false;
    }
  }
  return result;
}

inline bool dd_real::operator>(dd_real rhs) const noexcept {
  bool result = true;
  if (hi < rhs.hi) result = false;
  else {
    if (hi == rhs.hi) {
      if (lo <= rhs.lo) result = false;
    }
  }
  return result;
}

inline bool dd_real::operator<(dd_real rhs) const noexcept {
  bool result = true;
  if (hi > rhs.hi) result = false;
  else {
    if (hi == rhs.hi) {
      if (lo >= rhs.lo) result = false;
    }
  }
  return result;
}

/*! \brief Square root, in double precision only.
 *
 * \param value: `dd_real` The number.
 * \return root: `dd_real` The square root of the leading part (trailing part 0).
 */
inline dd_real dd_sqrt(dd_real value) { return dd_real(sqrt(value.hi)); }
#pragma omp end declare target
#endif // DD_REAL_OMP_H

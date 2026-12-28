/*
 * Software License Agreement (BSD License)
 *
 *  Copyright (c) 2011-2014, Willow Garage, Inc.
 *  Copyright (c) 2014-2015, Open Source Robotics Foundation
 *  All rights reserved.
 *
 *  Redistribution and use in source and binary forms, with or without
 *  modification, are permitted provided that the following conditions
 *  are met:
 *
 *   * Redistributions of source code must retain the above copyright
 *     notice, this list of conditions and the following disclaimer.
 *   * Redistributions in binary form must reproduce the above
 *     copyright notice, this list of conditions and the following
 *     disclaimer in the documentation and/or other materials provided
 *     with the distribution.
 *   * Neither the name of Open Source Robotics Foundation nor the names of its
 *     contributors may be used to endorse or promote products derived
 *     from this software without specific prior written permission.
 *
 *  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 *  "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 *  LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
 *  FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
 *  COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
 *  INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
 *  BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 *  LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
 *  CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 *  LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
 *  ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 *  POSSIBILITY OF SUCH DAMAGE.
 */

/** \author Jia Pan */

#include "coal/BV/AABB.h"
#include "coal/shape/geometric_shapes.h"
#include "coal/collision_data.h"

#include <cmath>
#include <limits>

namespace coal {

AABB::AABB()
    : min_(Vec3s::Constant((std::numeric_limits<Scalar>::max)())),
      max_(Vec3s::Constant(-(std::numeric_limits<Scalar>::max)())) {}

bool AABB::overlap(const AABB& other, const CollisionRequest& request,
                   Scalar& sqrDistLowerBound) const {
  const Scalar break_distance_squared =
      request.break_distance * request.break_distance;

  sqrDistLowerBound =
      (min_ - other.max_ - Vec3s::Constant(request.security_margin))
          .array()
          .max(Scalar(0))
          .matrix()
          .squaredNorm();
  if (sqrDistLowerBound > break_distance_squared) return false;

  sqrDistLowerBound =
      (other.min_ - max_ - Vec3s::Constant(request.security_margin))
          .array()
          .max(Scalar(0))
          .matrix()
          .squaredNorm();
  if (sqrDistLowerBound > break_distance_squared) return false;

  return true;
}

Scalar AABB::distance(const AABB& other, Vec3s* P, Vec3s* Q) const {
  Scalar result = 0;
  for (Eigen::DenseIndex i = 0; i < 3; ++i) {
    const Scalar& amin = min_[i];
    const Scalar& amax = max_[i];
    const Scalar& bmin = other.min_[i];
    const Scalar& bmax = other.max_[i];

    if (amin > bmax) {
      Scalar delta = bmax - amin;
      result += delta * delta;
      if (P && Q) {
        (*P)[i] = amin;
        (*Q)[i] = bmax;
      }
    } else if (bmin > amax) {
      Scalar delta = amax - bmin;
      result += delta * delta;
      if (P && Q) {
        (*P)[i] = amax;
        (*Q)[i] = bmin;
      }
    } else {
      if (P && Q) {
        if (bmin >= amin) {
          Scalar t = Scalar(0.5) * (amax + bmin);
          (*P)[i] = t;
          (*Q)[i] = t;
        } else {
          Scalar t = Scalar(0.5) * (amin + bmax);
          (*P)[i] = t;
          (*Q)[i] = t;
        }
      }
    }
  }

  return std::sqrt(result);
}

Scalar AABB::distance(const AABB& other) const {
  Scalar result = 0;
  for (Eigen::DenseIndex i = 0; i < 3; ++i) {
    const Scalar& amin = min_[i];
    const Scalar& amax = max_[i];
    const Scalar& bmin = other.min_[i];
    const Scalar& bmax = other.max_[i];

    if (amin > bmax) {
      Scalar delta = bmax - amin;
      result += delta * delta;
    } else if (bmin > amax) {
      Scalar delta = amax - bmin;
      result += delta * delta;
    }
  }

  return std::sqrt(result);
}

bool overlap(const Matrix3s& R0, const Vec3s& T0, const AABB& b1,
             const AABB& b2) {
  AABB bb1(translate(rotate(b1, R0), T0));
  return bb1.overlap(b2);
}

bool overlap(const Matrix3s& R0, const Vec3s& T0, const AABB& b1,
             const AABB& b2, const CollisionRequest& request,
             Scalar& sqrDistLowerBound) {
  AABB bb1(translate(rotate(b1, R0), T0));
  return bb1.overlap(b2, request, sqrDistLowerBound);
}

namespace {
// Is n.x - d - radius strictly positive? A rounded dot product can lose
// a tangent corner when large projections cancel. Use the usual floating
// point evaluation away from the boundary and determine the sign of the
// roundoff terms too when the comparison is uncertain.
bool beyondSlab(const Vec3s& n, const Vec3s& x, Scalar d, Scalar radius) {
  const Scalar gap = (n.dot(x) - d) - radius;
  // A zero gap in the narrow phase is a contact, even if normalization
  // rounded the stored normal and offset in slightly different directions.
  if (gap <= 0) return false;
  const Scalar scale = n.cwiseAbs().dot(x.cwiseAbs()) + std::abs(d) + radius;
  // Three products and four additions. Eight epsilons also cover rounding
  // in the scale itself. This selects the calculation, not a contact margin.
  const Scalar bound = 8 * std::numeric_limits<Scalar>::epsilon() * scale;
  // Near the exponent limits, scale all lengths by the same power of two.
  // Leave room for the five summands at the top and the low product bits
  // at the bottom. This also handles a sum that overflowed above.
  constexpr int digits = std::numeric_limits<Scalar>::digits;
  constexpr Scalar low = (std::numeric_limits<Scalar>::min)() /
                         std::numeric_limits<Scalar>::epsilon();
  if (scale >= low && gap > bound) return true;
  const int shift = !std::isfinite(scale) ? -3 : (scale < low ? 2 * digits : 0);

  // Grow an expansion with TwoSum. At most two terms per product, then
  // the offset and radius. The last nonzero component carries the sign.
  Scalar terms[8];
  int size = 0;
  auto add = [&](Scalar value) {
    int count = 0;
    for (int i = 0; i < size; ++i) {
      const Scalar sum = value + terms[i];
      const Scalar part = sum - value;
      const Scalar error = (value - (sum - part)) + (terms[i] - part);
      if (error != 0) terms[count++] = error;
      value = sum;
    }
    if (value != 0) terms[count++] = value;
    size = count;
  };
  for (int axis = 0; axis < 3; ++axis) {
    if (n[axis] == 0) continue;
    const Scalar coordinate = shift ? std::scalbn(x[axis], shift) : x[axis];
    const Scalar product = n[axis] * coordinate;
    add(std::fma(n[axis], coordinate, -product));
    add(product);
  }
  add(shift ? std::scalbn(-d, shift) : -d);
  add(shift ? std::scalbn(-radius, shift) : -radius);
  return size != 0 && terms[size - 1] > 0;
}
}  // namespace

bool AABB::overlap(const Plane& p) const {
  if ((min_.array() > max_.array()).any()) return false;
  // Select the extreme corners directly to preserve the stored bounds at
  // tangency. The box overlaps if its signed distances intersect the closed
  // slab [-radius, radius], even when the box lies wholly inside it.
  const Vec3s lower = (p.n.array() > 0).select(min_, max_);
  const Vec3s upper = (p.n.array() > 0).select(max_, min_);
  const Scalar radius = p.getSweptSphereRadius();
  return !beyondSlab(p.n, lower, p.d, radius) &&
         !beyondSlab(-p.n, upper, -p.d, radius);
}

bool AABB::overlap(const Halfspace& hs) const {
  // Convert AABB to a (box, transform) representation and compute the support
  // points in the direction -normal.
  // If the support is below the plane defined by the halfspace, there is an
  // overlap between the AABB and the halfspace. Otherwise, there is no
  // overlap.
  Vec3s halfside = (this->max_ - this->min_) / 2;
  Vec3s center = (this->max_ + this->min_) / 2;
  Vec3s support = ((-hs.n).array() > 0).select(halfside, -halfside) + center;
  return (hs.signedDistance(support) < 0);
}

}  // namespace coal

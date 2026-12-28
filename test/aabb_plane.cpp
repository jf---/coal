/*
 * Software License Agreement (BSD License)
 *
 *  Copyright (c) 2026, Jelle Feringa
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

#define BOOST_TEST_MODULE COAL_AABB_PLANE
#include <boost/test/included/unit_test.hpp>

#include <cmath>
#include <limits>

#include "coal/BV/AABB.h"
#include "coal/shape/geometric_shapes.h"

using namespace coal;

namespace {
AABB box(Scalar low, Scalar high) {
  return AABB(Vec3s(-2, 1, low), Vec3s(4, 3, high));
}
}  // namespace

BOOST_AUTO_TEST_CASE(plane_includes_both_tangent_faces) {
  // Both normals describe z = 3. Touching a closed box counts on either side.
  for (const Scalar sign : {-1, 1}) {
    const Plane plane(0, 0, sign, 3 * sign);
    BOOST_CHECK(box(2, 3).overlap(plane));
    BOOST_CHECK(box(3, 4).overlap(plane));
    BOOST_CHECK(box(3, 3).overlap(plane));
    BOOST_CHECK(box(2, 4).overlap(plane));
    BOOST_CHECK(!box(2, std::nextafter(Scalar(3), Scalar(2))).overlap(plane));
    BOOST_CHECK(!box(std::nextafter(Scalar(3), Scalar(4)), 4).overlap(plane));
  }
}

BOOST_AUTO_TEST_CASE(box_inside_or_touching_plane_slab) {
  // Inflating z = 3 by 1 gives the closed slab 2 <= z <= 4.
  for (const Scalar sign : {-1, 1}) {
    Plane slab(0, 0, sign, 3 * sign);
    slab.setSweptSphereRadius(1);
    BOOST_CHECK(box(2.25, 2.75).overlap(slab));
    BOOST_CHECK(box(3.25, 3.75).overlap(slab));
    BOOST_CHECK(box(1, 2).overlap(slab));
    BOOST_CHECK(box(4, 5).overlap(slab));
    BOOST_CHECK(box(1, 5).overlap(slab));
    BOOST_CHECK(!box(1, std::nextafter(Scalar(2), Scalar(1))).overlap(slab));
    BOOST_CHECK(!box(std::nextafter(Scalar(4), Scalar(5)), 5).overlap(slab));
  }
}

BOOST_AUTO_TEST_CASE(oblique_plane_uses_extreme_corners) {
  // On this box 3x - 4y ranges from 5 to 12, but at the two input corners
  // it is only 9 and 8. The extreme corners mix lower and upper coordinates.
  const AABB bounds(Vec3s(3, 0, -1), Vec3s(4, 1, 1));
  for (const Scalar sign : {-1, 1}) {
    BOOST_CHECK(bounds.overlap(Plane(3 * sign, -4 * sign, 0, 10 * sign)));
    Plane slab(3 * sign, -4 * sign, 0, 14 * sign);
    BOOST_CHECK(!bounds.overlap(slab));
    // The nearest corner is (14 - 12) / 5 = 0.4 units from the plane.
    slab.setSweptSphereRadius(0.5);
    BOOST_CHECK(bounds.overlap(slab));
  }
}

BOOST_AUTO_TEST_CASE(oblique_tangency_after_cancellation) {
  // The upper corner (22,-21,1) lies on x+y=1. Comparing the rounded
  // projections of 22 and -21 can put that corner outside the slab.
  const Vec3s lower(18, -22, -1);
  for (const Scalar sign : {-1, 1}) {
    for (const Scalar width : {0, 1}) {
      Plane plane(sign, sign, 0, (1 + width) * sign);
      plane.setSweptSphereRadius(width * std::abs(plane.n.x()));
      const auto touches = [&](Scalar x) {
        return AABB(lower, Vec3s(x, -21, 1)).overlap(plane);
      };
      BOOST_CHECK(!touches(std::nextafter(Scalar(22), Scalar(21))));
      BOOST_CHECK(touches(22));
      BOOST_CHECK(touches(std::nextafter(Scalar(22), Scalar(23))));
    }
  }
}

BOOST_AUTO_TEST_CASE(plane_keeps_narrow_phase_tangency) {
  // Normalizing the equation can round the offset and coefficients in
  // different directions. The broad phase must keep a narrow-phase hit.
  const Vec3s corner(1, 1, 1);
  const AABB bounds(corner, Vec3s(2, 2, 2));
  for (const Scalar sign : {-1, 1}) {
    const Plane plane(sign, 2 * sign, 2 * sign, 5 * sign);
    BOOST_CHECK_EQUAL(plane.signedDistance(corner), 0);
    BOOST_CHECK(bounds.overlap(plane));
  }
}

BOOST_AUTO_TEST_CASE(plane_at_exponent_limits) {
  const Scalar large = std::numeric_limits<Scalar>::max();
  const Scalar small = std::numeric_limits<Scalar>::min();
  for (const Scalar sign : {-1, 1}) {
    const Plane diagonal(sign, sign, 0, 0);
    BOOST_CHECK(!AABB().overlap(diagonal));
    const Vec3s outside(large, large, 0);
    BOOST_CHECK(!AABB(outside, outside).overlap(diagonal));
    const Vec3s tangent(small, small, -2 * small);
    BOOST_CHECK(AABB(tangent, tangent).overlap(Plane(sign, sign, sign, 0)));
  }
}

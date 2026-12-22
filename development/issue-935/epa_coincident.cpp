// coal#935, Joris's EPA remark: two identical cylinders at the same pose, EPA
// iterations with and without the cylinder inflate. Exact oracle: separating
// coincident identical cylinders takes min(2r, 2h) (radial or axial
// translation; any other direction needs more). Through the public
// coal::distance, EPA cap raised so convergence, not the cap, ends EPA.
#include <coal/distance.h>
#include <coal/narrowphase/narrowphase.h>
#include <coal/shape/geometric_shapes.h>

#include <cstdio>
#include <random>

using namespace coal;

constexpr size_t kEpaCap = 1000;  // far above the default 64
constexpr std::uint64_t kSeed = 935;

int main() {
  std::mt19937_64 g(kSeed);
  auto u = [&] { return Scalar(g() >> 11) * Scalar(1.0 / 9007199254740992.0); };
  std::printf("r,h_half,pose,epa_status,epa_iter,depth,exact,err\n");
  const Scalar dims[][2] = {
      {0.3, 0.5}, {0.5, 0.3}, {0.2, 0.2}, {0.0006, 0.00066311986743083982}};
  for (const auto& d : dims) {
    const Scalar r = d[0], hh = d[1];
    Cylinder c(r, 2 * hh);
    for (int k = 0; k < 6; ++k) {
      Transform3s tf;
      if (k > 0) {
        const Scalar a = u(), b = 2 * M_PI * u(), cc = 2 * M_PI * u();
        tf.setQuatRotation(
            Quats(std::sqrt(a) * std::cos(cc), std::sqrt(1 - a) * std::sin(b),
                  std::sqrt(1 - a) * std::cos(b), std::sqrt(a) * std::sin(cc)));
        tf.setTranslation(Vec3s(u(), u(), u()));
      }
      GJKSolver solver;
      solver.epa_max_iterations = kEpaCap;
      Vec3s p1, p2, n;
      const Scalar dist = solver.shapeDistance(c, tf, c, tf, true, p1, p2, n);
      const Scalar exact = std::min(2 * r, 2 * hh);
      std::printf("%g,%g,%s,%d,%zu,%.12g,%.12g,%.3e\n", r, hh,
                  k ? "random" : "identity", int(solver.epa.status),
                  solver.epa.getNumIterations(), -dist, exact,
                  std::abs(-dist - exact));
    }
  }
}

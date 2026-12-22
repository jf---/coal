// coal#935: does removing the cylinder support inflate change GJK/EPA results?
//
// Built twice, against devel and against devel minus the cylinder inflate; same
// seed, same cases.
//
// Part A, support invariant. GJK assumes the support function is the support of
// ONE convex set S:
//   for all unit d, d':  d . s(d) >= d . s(d')            (s(d) maximises d . x
//   over S)
// Inflating S for some directions only breaks this. Measured for Box, Cone,
// Cylinder on a direction set dense around the branch thresholds
// (+-dummy_precision, exact zeros).
//
// Part B, GJK/EPA sweep. Every result is checked against an oracle that shares
// no code with Coal: closed-form support values h_X(n) = max_{x in X} n . x of
// the true (uninflated) shapes.
//   separated (d > 0), witnesses p1, p2, unit normal n:
//     LB = -h_B(-n) - h_A(n)  <=  d*  <=  UB = |p1 - p2| + out_A(p1) +
//     out_B(p2) err = distance outside [LB, UB]; gap = UB - LB (how tight
//     Coal's own certificate is).
//   penetrating (d = -delta < 0), normal n:
//     overlap(n) = h_A(n) + h_B(-n) >= delta*;  consistency = delta -
//     overlap(n); excess = delta - min_n overlap(n) over a refined direction
//     sample (EPA optimality).
//   sphere vs cylinder: exact signed distance, err = |d - d_exact|.
// Output: one CSV row per (case, config): the base/patch comparison is done
// case by case.

#include <coal/narrowphase/narrowphase.h>
#include <coal/narrowphase/support_functions.h>
#include <coal/shape/convex.h>
#include <coal/shape/geometric_shapes.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <vector>

using namespace coal;

namespace {

constexpr std::uint64_t kSeed = 935;
// Part A: a correct support function violates the invariant only by dot-product
// rounding: three products and two sums, each <= eps relative, on |x| <=
// extent. 16 eps leaves margin.
constexpr Scalar kSupportRoundoffUlps = 16;
// Part B: "gross" = an answer wrong by more than 1000x the default GJK/EPA
// tolerance (1e-6), relative to the pair's size: not a tolerance argument, a
// wrong answer.
constexpr Scalar kGrossRelative = 1e-3;
// Penetration oracle: Fibonacci directions, then pattern-search refinement to
// this step.
constexpr int kOracleDirections = 2000;
constexpr Scalar kOracleRefineStep = 1e-13;
// At steps near kOracleRefineStep, rounding alone can make a move "improve" f
// by an ulp, so the search can crawl without end. Capping it only loosens the
// oracle (min overlap is an upper bound on the true depth either way); every
// cap hit is reported on stderr.
constexpr long kOracleMaxMoves = 100000;
long g_oracle_cap_hits = 0;

// ---------------------------------------------------------------- portable RNG
// (no std dists)
struct Rng {
  std::mt19937_64 g{kSeed};
  Scalar u() {
    return Scalar(g() >> 11) * Scalar(1.0 / 9007199254740992.0);
  }  // [0,1)
  Scalar u(Scalar a, Scalar b) { return a + (b - a) * u(); }
  Vec3s dir() {
    const Scalar z = u(-1, 1), t = u(0, 2 * M_PI), s = std::sqrt(1 - z * z);
    return Vec3s(s * std::cos(t), s * std::sin(t), z);
  }
  Matrix3s rot() {  // Shoemake uniform quaternion
    const Scalar a = u(), b = u(0, 2 * M_PI), c = u(0, 2 * M_PI);
    Quats q(std::sqrt(a) * std::cos(c), std::sqrt(1 - a) * std::sin(b),
            std::sqrt(1 - a) * std::cos(b), std::sqrt(a) * std::sin(c));
    return q.toRotationMatrix();
  }
};

Matrix3s axisAngle(const Vec3s& axis, Scalar angle) {
  return Eigen::AngleAxis<Scalar>(angle, axis.normalized()).toRotationMatrix();
}

// ---------------------------------------------------------------- shapes with
// independent oracles
enum class Kind { Sphere, Box, Capsule, Cone, Cylinder, Polytope };

struct Shape {
  Kind kind;
  std::string name;
  std::shared_ptr<ShapeBase> geom;
  Scalar r = 0, hh = 0;  // radius, half length
  Vec3s hs = Vec3s::Zero();
  std::vector<Vec3s> verts;  // polytope
  std::vector<std::array<unsigned, 3>> tris;
  Scalar size = 0;  // circumradius, for relative error

  Scalar hLocal(const Vec3s& n) const {  // max_{x in shape} n . x, closed form
    const Scalar nxy = std::hypot(n[0], n[1]);
    switch (kind) {
      case Kind::Sphere:
        return r * n.norm();
      case Kind::Box:
        return hs.dot(n.cwiseAbs());
      case Kind::Capsule:
        return hh * std::abs(n[2]) + r * n.norm();
      case Kind::Cylinder:
        return r * nxy + hh * std::abs(n[2]);
      case Kind::Cone:
        return std::max(hh * n[2], -hh * n[2] + r * nxy);
      case Kind::Polytope: {
        Scalar m = -std::numeric_limits<Scalar>::infinity();
        for (const auto& v : verts) m = std::max(m, n.dot(v));
        return m;
      }
    }
    return NAN;
  }
  Scalar h(const Transform3s& tf, const Vec3s& n) const {
    return n.dot(tf.getTranslation()) +
           hLocal(tf.getRotation().transpose() * n);
  }
  // Distance from p to the shape (0 inside). Polytope: max face violation
  // (exact on faces).
  Scalar outLocal(const Vec3s& p) const {
    switch (kind) {
      case Kind::Sphere:
        return std::max(p.norm() - r, Scalar(0));
      case Kind::Box:
        return (p.cwiseAbs() - hs).cwiseMax(0).norm();
      case Kind::Capsule: {
        const Vec3s c(0, 0, std::clamp(p[2], -hh, hh));
        return std::max((p - c).norm() - r, Scalar(0));
      }
      case Kind::Cylinder: {
        const Scalar a = std::max(std::hypot(p[0], p[1]) - r, Scalar(0));
        const Scalar b = std::max(std::abs(p[2]) - hh, Scalar(0));
        return std::hypot(a, b);
      }
      case Kind::Cone: {  // 2D (rho, z) triangle (0,hh) (r,-hh) (0,-hh), rho >=
                          // 0
        const Scalar rho = std::hypot(p[0], p[1]), z = p[2];
        const Scalar ex = r, ez = -2 * hh, len = std::hypot(ex, ez);
        const Scalar side =
            ((rho - 0) * (-ez) - (z - hh) * (-ex)) / len;  // >0 outside slant
        if (z >= -hh && side <= 0) return 0;
        auto segd = [](Scalar px, Scalar pz, Scalar ax, Scalar az, Scalar bx,
                       Scalar bz) {
          const Scalar dx = bx - ax, dz = bz - az;
          const Scalar t = std::clamp(
              ((px - ax) * dx + (pz - az) * dz) / (dx * dx + dz * dz),
              Scalar(0), Scalar(1));
          return std::hypot(px - ax - t * dx, pz - az - t * dz);
        };
        return std::min(segd(rho, z, 0, hh, r, -hh),
                        segd(rho, z, 0, -hh, r, -hh));
      }
      case Kind::Polytope: {
        if (tris.size() == 1) {  // flat triangle: exact point-triangle distance
          const Vec3s &a = verts[0], &b = verts[1], &c = verts[2];
          const Vec3s nn = (b - a).cross(c - a).normalized();
          const Vec3s q = p - nn.dot(p - a) * nn;
          const Scalar u = (b - a).cross(q - a).dot(nn),
                       v = (c - b).cross(q - b).dot(nn),
                       w = (a - c).cross(q - c).dot(nn);
          if (u >= 0 && v >= 0 && w >= 0) return std::abs(nn.dot(p - a));
          auto sd = [&](const Vec3s& x, const Vec3s& y) {
            const Scalar t =
                std::clamp((p - x).dot(y - x) / (y - x).squaredNorm(),
                           Scalar(0), Scalar(1));
            return (p - x - t * (y - x)).norm();
          };
          return std::min({sd(a, b), sd(b, c), sd(c, a)});
        }
        Scalar m = 0;
        for (const auto& t : tris) {
          const Vec3s &a = verts[t[0]], &b = verts[t[1]], &c = verts[t[2]];
          const Vec3s nn = (b - a).cross(c - a).normalized();
          m = std::max(m, nn.dot(p - a));
        }
        return m;
      }
    }
    return NAN;
  }
  Scalar out(const Transform3s& tf, const Vec3s& p) const {
    return outLocal(tf.getRotation().transpose() * (p - tf.getTranslation()));
  }
};

Shape makeCylinder(Scalar r, Scalar hh) {
  Shape s{Kind::Cylinder, "cylinder", std::make_shared<Cylinder>(r, 2 * hh)};
  s.r = r, s.hh = hh, s.size = std::hypot(r, hh);
  return s;
}
Shape makeSphere(Scalar r) {
  Shape s{Kind::Sphere, "sphere", std::make_shared<Sphere>(r)};
  s.r = r, s.size = r;
  return s;
}
Shape makeBox(const Vec3s& hs) {
  Shape s{Kind::Box, "box", std::make_shared<Box>(2 * hs)};
  s.hs = hs, s.size = hs.norm();
  return s;
}
Shape makeCapsule(Scalar r, Scalar hh) {
  Shape s{Kind::Capsule, "capsule", std::make_shared<Capsule>(r, 2 * hh)};
  s.r = r, s.hh = hh, s.size = r + hh;
  return s;
}
Shape makeCone(Scalar r, Scalar hh) {
  Shape s{Kind::Cone, "cone", std::make_shared<Cone>(r, 2 * hh)};
  s.r = r, s.hh = hh, s.size = std::hypot(r, hh);
  return s;
}
Shape makePolytope(const std::string& name, std::vector<Vec3s> v,
                   std::vector<std::array<unsigned, 3>> t) {
  auto pts = std::make_shared<std::vector<Vec3s>>(v);
  auto polys = std::make_shared<std::vector<Triangle32>>();
  for (const auto& f : t) polys->emplace_back(f[0], f[1], f[2]);
  Shape s{Kind::Polytope, name,
          std::make_shared<Convex<Triangle32>>(pts, unsigned(v.size()), polys,
                                               unsigned(t.size()))};
  s.verts = std::move(v), s.tris = std::move(t);
  for (const auto& p : s.verts) s.size = std::max(s.size, p.norm());
  return s;
}
// Icosphere (vertices on the unit sphere, so the triangulation is the hull),
// anisotropically scaled: an affine map keeps it convex with the same faces.
// Level 3 = 642 vertices, past Coal's 32-vertex threshold, so Coal uses hill
// climbing on it, as on the #935 robot hull.
Shape makeIcosphere(int level, const Vec3s& scale) {
  const Scalar t = (1 + std::sqrt(Scalar(5))) / 2;
  std::vector<Vec3s> v = {{-1, t, 0}, {1, t, 0}, {-1, -t, 0}, {1, -t, 0},
                          {0, -1, t}, {0, 1, t}, {0, -1, -t}, {0, 1, -t},
                          {t, 0, -1}, {t, 0, 1}, {-t, 0, -1}, {-t, 0, 1}};
  for (auto& p : v) p.normalize();
  std::vector<std::array<unsigned, 3>> f = {
      {0, 11, 5}, {0, 5, 1},  {0, 1, 7},   {0, 7, 10}, {0, 10, 11},
      {1, 5, 9},  {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8},
      {3, 9, 4},  {3, 4, 2},  {3, 2, 6},   {3, 6, 8},  {3, 8, 9},
      {4, 9, 5},  {2, 4, 11}, {6, 2, 10},  {8, 6, 7},  {9, 8, 1}};
  for (int l = 0; l < level; ++l) {
    std::map<std::pair<unsigned, unsigned>, unsigned> mid;
    auto m = [&](unsigned a, unsigned b) {
      auto k = std::minmax(a, b);
      auto it = mid.find(k);
      if (it != mid.end()) return it->second;
      v.push_back((v[a] + v[b]).normalized());
      return mid[k] = unsigned(v.size() - 1);
    };
    std::vector<std::array<unsigned, 3>> nf;
    for (const auto& tr : f) {
      const unsigned a = m(tr[0], tr[1]), b = m(tr[1], tr[2]),
                     c = m(tr[2], tr[0]);
      nf.push_back({tr[0], a, c}), nf.push_back({tr[1], b, a}),
          nf.push_back({tr[2], c, b}), nf.push_back({a, b, c});
    }
    f = std::move(nf);
  }
  for (auto& p : v) p = p.cwiseProduct(scale);
  return makePolytope("icosphere642", v, f);
}

// Exact signed distance sphere(center c, radius R) to the solid cylinder, in
// the cylinder frame.
Scalar sphereCylinderExact(const Shape& cyl, const Vec3s& c, Scalar R) {
  const Scalar dxy = std::hypot(c[0], c[1]) - cyl.r,
               dz = std::abs(c[2]) - cyl.hh;
  const Scalar outside =
      std::hypot(std::max(dxy, Scalar(0)), std::max(dz, Scalar(0)));
  const Scalar inside = std::min(std::max(dxy, dz), Scalar(0));
  return outside + inside - R;
}

// min_n overlap(n): Fibonacci sample, then pattern search on the sphere around
// the best few.
Scalar minOverlap(const Shape& A, const Transform3s& ta, const Shape& B,
                  const Transform3s& tb) {
  auto ov = [&](const Vec3s& n) { return A.h(ta, n) + B.h(tb, -n); };
  std::vector<std::pair<Scalar, Vec3s>> cand;
  const Scalar ga = M_PI * (3 - std::sqrt(Scalar(5)));
  for (int i = 0; i < kOracleDirections; ++i) {
    const Scalar z = 1 - 2 * (i + Scalar(0.5)) / kOracleDirections,
                 s = std::sqrt(1 - z * z);
    const Vec3s n(s * std::cos(ga * i), s * std::sin(ga * i), z);
    cand.emplace_back(ov(n), n);
  }
  // the axes and their neighbourhood matter most for cylinders: add them
  // exactly
  for (int a = 0; a < 3; ++a)
    for (Scalar sg : {Scalar(1), Scalar(-1)}) {
      Vec3s e = Vec3s::Zero();
      e[a] = sg;
      for (const Transform3s* tf : {&ta, &tb}) {
        const Vec3s n = tf->getRotation() * e;
        cand.emplace_back(ov(n), n);
      }
    }
  std::partial_sort(
      cand.begin(), cand.begin() + 8, cand.end(),
      [](const auto& x, const auto& y) { return x.first < y.first; });
  Scalar best = cand[0].first;
  for (int k = 0; k < 8; ++k) {
    Vec3s n = cand[k].second;
    Scalar f = cand[k].first;
    long moves = 0;
    for (Scalar step = 0.05; step > kOracleRefineStep;) {
      if (moves++ == kOracleMaxMoves) {
        ++g_oracle_cap_hits;
        break;
      }
      bool moved = false;
      const Vec3s t1 = n.unitOrthogonal(), t2 = n.cross(t1);
      for (const Vec3s& d : {t1, Vec3s(-t1), t2, Vec3s(-t2)}) {
        const Vec3s m = (n + step * d).normalized();
        const Scalar fm = ov(m);
        if (fm < f) f = fm, n = m, moved = true;
      }
      if (!moved) step /= 2;
    }
    best = std::min(best, f);
  }
  return best;
}

// ---------------------------------------------------------------- Part A
void partA(Rng& rng) {
  std::vector<Vec3s> dirs;
  const Scalar dp = Eigen::NumTraits<Scalar>::dummy_precision();
  const std::vector<Scalar> small = {0,       dp / 4, dp / 2, dp,  2 * dp,
                                     10 * dp, 1e-10,  1e-8,   1e-6};
  for (Scalar a : small)
    for (Scalar b : small)
      for (Scalar sa : {1, -1})
        for (Scalar sb : {1, -1}) {
          for (int k = 0; k < 6; ++k) {
            const Vec3s u = rng.dir();
            dirs.push_back(Vec3s(u[0], u[1], sa * a));  // z ~ 0
            dirs.push_back(
                Vec3s(sa * a, sb * b, u[2] >= 0 ? 1 : -1));  // xy ~ 0
            dirs.push_back(Vec3s(sa * a, u[1], u[2]));       // one ~0 comp
          }
          dirs.push_back(Vec3s(sa * a, sb * b, 1));
          dirs.push_back(Vec3s(1, sa * a, sb * b));
        }
  for (int k = 0; k < 2000; ++k) dirs.push_back(rng.dir());
  for (auto& d : dirs)
    if (d.norm() > 0) d.normalize();

  const Shape* oracle = nullptr;
  auto run = [&](const std::string& name, const ShapeBase& shape,
                 Scalar extent) {
    std::vector<Vec3s> sup(dirs.size());
    int hint = 0;
    details::ShapeSupportData data;
    for (size_t i = 0; i < dirs.size(); ++i) {
      if (name == "box")
        details::getShapeSupport(static_cast<const Box*>(&shape), dirs[i],
                                 sup[i], hint, data);
      else if (name == "cone")
        details::getShapeSupport(static_cast<const Cone*>(&shape), dirs[i],
                                 sup[i], hint, data);
      else
        details::getShapeSupport(static_cast<const Cylinder*>(&shape), dirs[i],
                                 sup[i], hint, data);
    }
    const Scalar tol =
        kSupportRoundoffUlps * std::numeric_limits<Scalar>::epsilon() * extent;
    Scalar worst = 0;
    long long bad = 0, n = 0;
    for (size_t i = 0; i < dirs.size(); ++i) {
      const Scalar own = dirs[i].dot(sup[i]);
      for (size_t j = 0; j < dirs.size(); ++j, ++n) {
        const Scalar v = dirs[i].dot(sup[j]) - own;
        worst = std::max(worst, v);
        bad += v > tol;
      }
    }
    // Against the closed-form true shape: is s(d) IN the shape (out = 0), and
    // how far is d . s(d) from h(d)? beyond > 0: s(d) lies past the true
    // support plane (outside); subopt > 0: s(d) is inside but not the farthest
    // point (an epsilon-support).
    Scalar max_out = 0, max_beyond = 0, max_subopt = 0;
    for (size_t i = 0; i < dirs.size(); ++i) {
      max_out = std::max(max_out, oracle->outLocal(sup[i]));
      const Scalar e = dirs[i].dot(sup[i]) - oracle->hLocal(dirs[i]);
      max_beyond = std::max(max_beyond, e);
      max_subopt = std::max(max_subopt, -e);
    }
    std::printf("A,%s,%zu,%lld,%lld,%.3e,%.3e,%.3e,%.3e,%.3e\n", name.c_str(),
                dirs.size(), n, bad, worst, worst / extent, max_out, max_beyond,
                max_subopt);
  };
  std::printf(
      "A,shape,ndirs,npairs,violations,max_violation,max_violation_rel,max_"
      "outside,"
      "max_beyond_true_support,max_suboptimality\n");
  Box box(1.0, 0.6, 0.4);
  Cone cone(0.3, 1.0);
  Cylinder cyl(0.3, 1.0);
  Cylinder cyl935(0.0006, 0.0013262397348616796);
  const Shape obox = makeBox(Vec3s(0.5, 0.3, 0.2)), ocone = makeCone(0.3, 0.5),
              ocyl = makeCylinder(0.3, 0.5),
              ocyl935 = makeCylinder(0.0006, 0.0013262397348616796 / 2);
  oracle = &obox;
  run("box", box, Vec3s(0.5, 0.3, 0.2).norm());
  oracle = &ocone;
  run("cone", cone, std::hypot(0.3, 0.5));
  oracle = &ocyl;
  run("cylinder", cyl, std::hypot(0.3, 0.5));
  oracle = &ocyl935;
  run("cylinder935", cyl935, std::hypot(0.0006, 0.0013262397348616796 / 2));
}

// ---------------------------------------------------------------- Part B
struct Config {
  GJKVariant var;
  GJKConvergenceCriterion crit;
  GJKConvergenceCriterionType type;
  GJKInitialGuess guess;
  Scalar tol;  // gjk_tolerance
  const char* tname;
};

struct Case {
  std::string family;
  const Shape* A;
  Transform3s ta;
  const Shape* B;
  Transform3s tb;
  Vec3s cached;  // for CachedGuess
  bool exact;    // sphere-cylinder
};

const char* vname(GJKVariant v) {
  return v == DefaultGJK             ? "default"
         : v == NesterovAcceleration ? "nesterov"
                                     : "polyak";
}
const char* cname(GJKConvergenceCriterion c) {
  return c == Default ? "default" : c == DualityGap ? "dualitygap" : "hybrid";
}
const char* gname(GJKInitialGuess g) {
  return g == DefaultGuess ? "default" : g == CachedGuess ? "cached" : "bv";
}

void partB(Rng& rng) {
  std::vector<Shape> others;
  others.push_back(makeSphere(0.2));
  others.push_back(makeSphere(0));  // a point
  others.back().name = "point";
  others.push_back(makeBox(Vec3s(0.4, 0.25, 0.15)));
  others.push_back(makeCapsule(0.1, 0.3));
  others.push_back(makeCone(0.25, 0.4));
  others.push_back(makeCylinder(0.2, 0.35));
  others.push_back(makePolytope("tetra",
                                {{0.3, 0, -0.1},
                                 {-0.15, 0.26, -0.1},
                                 {-0.15, -0.26, -0.1},
                                 {0.02, 0.01, 0.35}},
                                {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}}));
  others.push_back(makeIcosphere(3, Vec3s(0.45, 0.3, 0.2)));
  for (auto& s : others) s.geom->computeLocalAABB();
  Shape cyl = makeCylinder(0.3, 0.5);
  cyl.geom->computeLocalAABB();

  // #935 verbatim (issue body)
  Shape tri935 = makePolytope(
      "tri935",
      {{0.071612167673166499, -0.098815775128517566, 0.028276658370454941},
       {0.075209718813117624, -0.094144943961545463, 0.02320984675065442},
       {0.075513737219310678, -0.093835275596884329, 0.022416558062705844}},
      {{0, 1, 2}});
  Shape cyl935 = makeCylinder(0.0006, 0.0013262397348616796 / 2);
  tri935.geom->computeLocalAABB(), cyl935.geom->computeLocalAABB();
  Matrix3s R935;
  R935 << -0.085356967483832813, -0.98247349064573508, -0.16571067642233836,
      -0.26308991606633853, 0.18263961727635336, -0.94732595565906164,
      0.96098797295604643, -0.037264062842532072, -0.27406843206450637;
  const Vec3s t935(0.55819949706529115, -0.21848451122505469,
                   0.15957978001308581);
  const Vec3s g935(-0.55260999327038263, 0.21698201969129843,
                   -0.20886628335786006);

  std::vector<Case> cases;
  auto add = [&](const std::string& fam, const Shape& A, const Transform3s& ta,
                 const Shape& B, const Transform3s& tb, bool exact) {
    cases.push_back({fam, &A, ta, &B, tb, rng.dir(), exact});
    cases.push_back(
        {fam, &B, tb, &A, ta, rng.dir(), exact});  // both argument orders
  };
  // #935 and its neighbourhood
  {
    add("i935", tri935, Transform3s(), cyl935, Transform3s(R935, t935), false);
    cases[cases.size() - 2].cached = g935, cases.back().cached = -g935;
    for (int k = 0; k < 200; ++k) {
      const Scalar eps = std::pow(Scalar(10), rng.u(-12, -4));
      const Matrix3s R = axisAngle(rng.dir(), eps * rng.u(0, 1)) * R935;
      const Vec3s t = t935 + eps * Scalar(0.01) * rng.dir();
      add("i935_near", tri935, Transform3s(), cyl935, Transform3s(R, t), false);
      cases[cases.size() - 2].cached =
          (g935 + eps * rng.dir()).normalized() * g935.norm();
    }
  }
  const std::vector<Scalar> gaps = {1e-1,  1e-3,  1e-6,  1e-9, 0,
                                    -1e-9, -1e-6, -1e-3, -5e-2};
  const std::vector<Scalar> tilts = {0, 1e-14, 1e-12, 1e-11, 1e-10, 1e-8, 1e-5};
  for (const Shape& B : others) {
    const bool exact = B.kind == Kind::Sphere;
    // random poses, mixing separated and penetrating
    for (int k = 0; k < 150; ++k) {
      const Transform3s ta(rng.rot(), rng.dir() * rng.u(0, 0.2));
      const Transform3s tb(rng.rot(),
                           ta.getTranslation() +
                               rng.dir() * rng.u(0, 1.5) * (cyl.size + B.size));
      add("random", cyl, ta, B, tb, exact);
    }
    // contact normal near the cylinder axis (cap) / near its equator (side) /
    // at the rim: the directions where the inflate branches fire. B is placed
    // along n at a target gap measured with the oracle supports, so the
    // separation is exact for the true shapes.
    for (int region = 0; region < 3; ++region)
      for (Scalar tilt : tilts)
        for (Scalar gap : gaps)
          for (int k = 0; k < 2; ++k) {
            const Matrix3s Ra = axisAngle(rng.dir(), tilt);
            const Transform3s ta(Ra, Vec3s::Zero());
            const Scalar phi = rng.u(0, 2 * M_PI);
            Vec3s nl = region == 0 ? Vec3s(0, 0, k ? 1 : -1)
                       : region == 1
                           ? Vec3s(std::cos(phi), std::sin(phi), 0)
                           : Vec3s(std::cos(phi), std::sin(phi), (k ? 1 : -1))
                                 .normalized();
            const Vec3s n = Ra * nl;
            const Matrix3s Rb = rng.rot();
            // translation so that h_A(n) + h_B(-n) - n.(tb) = -gap along n
            const Transform3s tb0(Rb, Vec3s::Zero());
            const Scalar along = cyl.h(ta, n) + B.h(tb0, -n) + gap;
            add(region == 0   ? "cap"
                : region == 1 ? "side"
                              : "rim",
                cyl, ta, B, Transform3s(Rb, along * n), exact);
          }
  }
  // coincident and near-coincident cylinders (Joris: EPA 60 -> 70 iterations)
  {
    const Shape& c2 = others[5];
    for (Scalar off :
         {Scalar(0), Scalar(1e-12), Scalar(1e-9), Scalar(1e-6), Scalar(1e-3)})
      for (int k = 0; k < 8; ++k) {
        const Transform3s ta(rng.rot(), rng.dir() * 0.1);
        add("coincident_same", cyl, ta, cyl,
            Transform3s(ta.getRotation(),
                        ta.getTranslation() + off * rng.dir()),
            false);
        add("coincident_other", cyl, ta, c2,
            Transform3s(ta.getRotation(),
                        ta.getTranslation() + off * rng.dir()),
            false);
      }
  }

  std::vector<Config> configs;
  for (auto v : {DefaultGJK, NesterovAcceleration, PolyakAcceleration})
    for (auto c : {Default, DualityGap, Hybrid})
      for (auto t : {Relative, Absolute})
        for (auto g : {DefaultGuess, CachedGuess, BoundingVolumeGuess})
          configs.push_back({v, c, t, g, GJK_DEFAULT_TOLERANCE,
                             t == Relative ? "rel" : "abs"});

  std::printf(
      "B,case,family,A,B,variant,criterion,type,guess,dist,finite,gjk_status,"
      "epa_status,"
      "gjk_iter,epa_iter,scale,exact_err,sep_err,sep_gap,pen_consistency,pen_"
      "excess\n");
  std::vector<Scalar> minov(cases.size(), NAN);
  for (size_t ci = 0; ci < cases.size(); ++ci) {
    const Case& c = cases[ci];
    const Scalar scale = c.A->size + c.B->size;
    for (const Config& cf : configs) {
      GJKSolver solver;
      solver.gjk_variant = cf.var;
      solver.gjk_convergence_criterion = cf.crit;
      solver.gjk_convergence_criterion_type = cf.type;
      solver.gjk_initial_guess = cf.guess;
      solver.gjk_tolerance = cf.tol;
      solver.cached_guess = c.cached;
      Vec3s p1, p2, n;
      const Scalar d = solver.shapeDistance(*c.A->geom, c.ta, *c.B->geom, c.tb,
                                            true, p1, p2, n);
      const bool finite =
          std::isfinite(d) && p1.allFinite() && p2.allFinite() && n.allFinite();
      const bool epa_ran = solver.gjk.status == details::GJK::Collision;
      Scalar exact_err = NAN, sep_err = NAN, sep_gap = NAN, pen_cons = NAN,
             pen_exc = NAN;
      if (finite && c.exact) {
        const Shape& cy = c.A->kind == Kind::Cylinder ? *c.A : *c.B;
        const Shape& sp = c.A->kind == Kind::Cylinder ? *c.B : *c.A;
        const Transform3s& tc = c.A->kind == Kind::Cylinder ? c.ta : c.tb;
        const Transform3s& ts = c.A->kind == Kind::Cylinder ? c.tb : c.ta;
        const Vec3s cl = tc.getRotation().transpose() *
                         (ts.getTranslation() - tc.getTranslation());
        exact_err = std::abs(d - sphereCylinderExact(cy, cl, sp.r));
      }
      if (finite && d > 0) {
        const Vec3s u =
            (p2 - p1).norm() > 0 ? Vec3s((p2 - p1).normalized()) : n;
        const Scalar LB = -c.B->h(c.tb, -u) - c.A->h(c.ta, u);
        const Scalar UB =
            (p1 - p2).norm() + c.A->out(c.ta, p1) + c.B->out(c.tb, p2);
        sep_err = std::max({LB - d, d - UB, Scalar(0)});
        sep_gap = UB - LB;
      } else if (finite && d <= 0) {
        const Scalar delta = -d;
        const Vec3s un = n.normalized();
        pen_cons = delta - (c.A->h(c.ta, un) + c.B->h(c.tb, -un));
        if (std::isnan(minov[ci]))
          minov[ci] = minOverlap(*c.A, c.ta, *c.B, c.tb);
        pen_exc = delta - minov[ci];
      }
      std::printf(
          "B,%zu,%s,%s,%s,%s,%s,%s,%s,%.17g,%d,%d,%d,%zu,%zu,%.6g,%.6e,%.6e,%."
          "6e,%.6e,%.6e\n",
          ci, c.family.c_str(), c.A->name.c_str(), c.B->name.c_str(),
          vname(cf.var), cname(cf.crit), cf.tname, gname(cf.guess), d,
          int(finite), int(solver.gjk.status),
          epa_ran ? int(solver.epa.status) : -99, solver.gjk.getNumIterations(),
          epa_ran ? solver.epa.getNumIterations() : 0, scale, exact_err,
          sep_err, sep_gap, pen_cons, pen_exc);
    }
  }
}

}  // namespace

int main(int argc, char** argv) {
  const std::string part = argc > 1 ? argv[1] : "all";
  Rng rng;
  if (part == "A" || part == "all") partA(rng);
  Rng rngB;  // Part B independent of Part A's draws
  if (part == "B" || part == "all") partB(rngB);
  (void)kGrossRelative;
  std::fprintf(stderr, "oracle refinement cap hits: %ld\n", g_oracle_cap_hits);
  return 0;
}

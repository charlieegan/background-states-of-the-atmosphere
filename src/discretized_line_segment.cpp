
#include "discretized_line_segment.hpp"

template class discretized_line_segment<double>;
template class discretized_line_segment<long double>;

#define DLS discretized_line_segment<T>

template <typename T>
DLS::discretized_line_segment(const Eigen::Ref<const DLS::Vector2> &zeta_s,
                              const Eigen::Ref<const DLS::Vector2> &zeta_e,
                              std::shared_ptr<physical_parameters> phys,
                              const simulation_parameters &sim,
                              const T &curve) :
  start(zeta_s), end(zeta_e), direction((zeta_e - zeta_s).normalized()), curve(curve),
  phys(phys), 
  max_resolution(sim.max_line_resolution), aspect(std::min((T)sim.spmax(1), (T)phys->p00) - sim.spmin(1), sim.spmax(0) - sim.spmin(0)),
  lams(sim.min_line_resolution), x(sim.min_line_resolution, 2),
  errb(0), area(0) {

  // handle length 0 
  if (zeta_s == zeta_e) {
    lams.resize(2);
    x.resize(2, 2);
    t.resize(2, 2);
    s.resize(2 - 1, 2);

    lams(0) = 0;
    lams(1) = 1;
    s.row(0) = x.row(0) = x.row(1) = get_x(0);
    t.array() = 0;
    return;
  }
  
  // calculate initial positions
  for (int i = 0; i < sim.min_line_resolution; ++i) {
    T lam = i / (T)(sim.min_line_resolution - 1);
    lams(i) = lam;
    x.row(i) = get_x(lam);
  }

  // refine (this also calculates t and s)
  refine(sim.min_line_resolution);

  // continue refining while tolerance is not reached
  while (size() < sim.max_line_resolution && errb > sim.line_tolerance)
    refine();
}

template <typename T>
DLS::Vector2 DLS::get_z(const T &lam) const {
  DLS::Vector2 z = start * (1 - lam) + end * lam;
  if (curve != 0)
    z += DLS::Vector2(0, curve * (1. / z[0] - (1 - lam) / start[0] - lam / end[0]));
  return z;
}

template <typename T>
DLS::Vector2 DLS::get_x(const T &lam) const {
  return phys->itf<T>(get_z(lam));
}

template <typename T>
DLS::Vector2 DLS::get_t(const T &lam) const {
  DLS::Vector2 z = get_z(lam);
  DLS::Vector2 d = end - start;
  if (curve != 0)
    d += DLS::Vector2(0, curve * (-d[0] / sqr(z[0]) + 1. / start[0] - 1 / end[0]));
  DLS::Vector2 t = phys->ditf<T>(z).array() * d.array();
  if (std::isinf(t(0)))
    return DLS::Vector2((t(0) < 0 ? -1 : 1), 0);
  if (std::isinf(t(1)))
    return DLS::Vector2(0, (t(1) < 0 ? -1 : 1));
  return t;
}

template <typename T>
void DLS::refine(int newlen) {
  // don't refine length 0 segment (since it is already exact and would lead to NaNs)
  if (start == end)
    return;
  
  int oldlen = size();
  
  // if no new length is given, double current (split every current segment in half)
  if (newlen < 2) {
    newlen = std::min(oldlen * 2 - 1, max_resolution);
    if (newlen <= oldlen)
      return;
  }

  // calculate path length
  VectorX lens(oldlen);
  lens(0) = 0;
  for (int i = 1; i < oldlen; ++i) {
    T len = ((x.row(i) - x.row(i - 1)).transpose().array() * aspect.array()).matrix().norm();
    lens(i) = lens(i - 1) + len;
  }
  T totlen = lens(oldlen - 1);

  // don't refine extremely short paths
  if (totlen < 1e-16)
    return;

  // calculate new lam positions to be approx evenly spaced in s-p-coords
  VectorX oldlams = lams;
  lams.resize(newlen);
  for (int i = 0, j = 1; j < newlen - 1; ++j) {
    T oj = totlen * j / (newlen - 1); // evenly spaced position along length
    while (i + 2 < oldlen && oj > lens(i + 1)) ++i; // find index i s.t. lens[i] <= oj < lens[i+1]
    T sl = (oldlams(i + 1) - oldlams(i)) / (lens(i + 1) - lens(i)); // (inverse) slope of length-line-segment
    lams(j) = (oj - lens(i)) * sl + oldlams(i);
  }
  lams(0) = (T)0.0;
  lams(newlen - 1) = (T)1.0;
  
  // make new resized arrays, reset values
  x.resize(newlen, 2);
  t.resize(newlen, 2);
  s.resize(newlen - 1, 2);
  errb = 0;
  area = 0;

  // calculate x, t for new points
  for (int i = 0; i < newlen; ++i) {
    T lam = lams(i);
    x.row(i) = get_x(lam);
    t.row(i) = get_t(lam);
  }
  // calculate s, area and errb for new points.
  //
  // Sub-segment x0 = x(i-1) -> x1 = x(i), chord b = x1 - x0, tangents t0, t1 (along increasing lam). The tangent lines
  // meet at s = x0 + l t0 = x1 - m t1. The curvature of a diagram edge never changes sign, so the arc lies between
  // the chord and the tangents, in the triangle (x0, s, x1) of signed area E = cross(b, s - x0)/2: the area between arc
  // and chord is between 0 and E (same sign). The area integral (int y dx, the trapezoid term along the chord) is
  // corrected by E/2 with error bound |E|/2. (Green: an arc to the left of b, E > 0, raises int y dx above the chord's.)
  // In floating point the computed tangents can be parallel (c == 0) or meet behind an end point (l <= 0 or m <= 0)
  // when the arc is straight to rounding. Such a sub-segment gets no correction and the bound |B| (d0 + d1)/2, d_k the
  // distance of the far end of the chord from the tangent line at x_k, in coordinates scaled by aspect (zero for a
  // straight segment), instead of a triangle from a clamped intersection, which can be too small.
  std::vector<T> E(newlen - 1), flagged_errb(newlen - 1);
  std::vector<int> ok(newlen - 1);
  for (int i = 1; i < newlen; ++i) {
      Vector2 b = (x.row(i) - x.row(i-1)).transpose();
      Vector2 t0 = t.row(i-1).transpose(), t1 = t.row(i).transpose();
      T c = t1.cross(t0);                              // = -cross(t0, t1)
      T u = std::abs(t1.dot(b) / t1.dot(t1));
      T l_raw = (c == 0) ? (T)0 : t1.cross(b) / c;      // l t0 + m t1 = b
      T m_raw = (c == 0) ? (T)0 : -t0.cross(b) / c;
      bool good = c != 0 && l_raw > 0 && m_raw > 0 && std::isfinite(l_raw) && std::isfinite(m_raw);
      T l = good ? l_raw : ((c == 0) ? (T)0.5 * u : std::clamp(l_raw, (T)0, u));
      s.row(i-1) = x.row(i-1) + l * t.row(i-1);

      E[i-1] = good ? (T)0.5 * b.cross((s.row(i-1) - x.row(i-1)).transpose()) : (T)0;
      ok[i-1] = good;

      Vector2 B = b.array() * aspect.array(), T0 = t0.array() * aspect.array(), T1 = t1.array() * aspect.array();
      T d0 = (T0.norm() > 0) ? std::abs(B.cross(T0)) / T0.norm() : B.norm();
      T d1 = (T1.norm() > 0) ? std::abs(B.cross(T1)) / T1.norm() : B.norm();
      flagged_errb[i-1] = (T)0.5 * B.norm() * (d0 + d1) / (aspect(0) * aspect(1));
  }
  for (int k = 0; k < newlen - 1; ++k) {
      int i = k + 1;
      area += 0.5 * ((x(i,0) - x(i-1,0)) * (x(i,1) + x(i-1,1)));
      if (ok[k]) {
        area += 0.5 * E[k];
        errb += 0.5 * std::abs(E[k]);
      } else {
        errb += std::max(flagged_errb[k], (T)0.5 * std::abs(E[k]));
      }
  }

  //py::print(FORMAT("res {}, area {}, errb {}", newlen, area, errb));
}

template <typename T>
int DLS::size() const {
  return x.rows();
}

template <typename T>
std::string DLS::repr() const {
  return FORMAT("DiscretizedLineSegment(size = {})", size());
}

template <typename T>
void DLS::bind(py::module_ &m) {
  py::class_<DLS>(m, ("DiscretizedLineSegment_" + type_name<T>::value()).c_str())
    .def(py::init<const Eigen::Ref<const DLS::Vector2> &,
         const Eigen::Ref<const DLS::Vector2> &,
         std::shared_ptr<physical_parameters>,
         const simulation_parameters &,
         const T &>())
    .def_readonly("start", &DLS::start)
    .def_readonly("end", &DLS::end)
    .def_readonly("direction", &DLS::direction)
    .def_readonly("curve", &DLS::curve)
    // .def_readonly("z", &DLS::z)
    .def_readonly("lams", &DLS::lams)
    .def_readonly("x", &DLS::x)
    .def_readonly("t", &DLS::t)
    .def_readonly("s", &DLS::s)
    .def("get_z", &DLS::get_z)
    .def("get_x", &DLS::get_x)
    .def("get_t", &DLS::get_t)
    .def("refine", &DLS::refine)
    .def("size", &DLS::size)
    .def("__repr__", &DLS::repr)
    .def_readonly("area", &DLS::area)
    .def_readonly("errb", &DLS::errb);

}

#undef DLS

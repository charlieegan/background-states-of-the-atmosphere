#ifndef SIMULATION_PARAMETERS_HPP
#define SIMULATION_PARAMETERS_HPP

#include "common.hpp"

struct simulation_parameters
{
  Eigen::Vector2d spmin; //!< lower bounds of s and p in a single vector
  Eigen::Vector2d spmax; //!< upper bounds of s and p in a single vector

  int boundary_res; //!< number of cells to divide top cell into (i.e. resolution of top boundary); set negative for automatic / error controlled boundary
  double area_tolerance; //!< relative area error to try to reach with discretization
  int max_refine_steps; //!< maximal number of times to refine to try to reach error
  double line_tolerance; //!< area error bound (absolute, in s-p units) to try to reach for every single discretized line
  int min_line_resolution; //!< minimal number of points to use per line (as long as the length is > 0)
  int max_line_resolution; //!< maximal number of points to use per line (unless it is manually overridden)
  double negative_area_scaling; //!< EXPERIMENTAL - factor to use for negative areas (set <= 0 to not allow negative areas)
  int refine_vertices; //!< if nonzero, recompute the diagram vertices from difference equations of their planes in a cancellation-free form and solve the ground-intersection quadratic with the numerically stable root formula (see laguerre_diagram::refine_vertices and do_hs_intersect); 0 restores the previous behaviour
  int robust_jacobian; //!< if nonzero, integrate 1/|grad of cost difference| along nearly straight-gradient segments with the trapezoidal rule instead of the ill-conditioned closed form (edge line integrals in laguerre_diagram::extract_diagram); 0 restores the previous behaviour

  /*! Construct simulation parameters from given values.
   * \param smin lower bound for s
   * \param smax upper bound for s
   * \param pmin lower bound for p
   * \param pmax upper bound for p
   * \param boundary_res number of cells to divide top cell into (i.e. resolution of top boundary); set negative for automatic / error controlled boundary
   * \param area_tolerance relative area error to try to reach with discretization
   * \param max_refine_steps maximal number of times to refine to try to reach error
   * \param line_tolerance area error bound (absolute, in s-p units) to try to reach for every single discretized line
   * \param min_line_resolution minimal number of points to use per line (as long as the length is > 0)
   * \param max_line_resolution maximal number of points to use per line (unless it is manually overridden)
   * \param negative_area_scaling EXPERIMENTAL - factor to use for negative areas (set <= 0 to not allow negative areas)
   * \param robust_jacobian if nonzero, use the well-conditioned form for the Jacobian line integrals (0: previous behaviour)
   * \param refine_vertices if nonzero, refine the diagram vertices in a cancellation-free form (0: previous behaviour)
   */
  simulation_parameters(double smin = 0.1747087883522576,
                        double smax = 0.9809294113733709,
                        double pmin = 7300,
                        double pmax = 141855,
                        int boundary_res = -1,
                        double area_tolerance = 1e-4,
                        int max_refine_steps = 1000,
                        double line_tolerance = 1e-3,
                        int min_line_resolution = 4,
                        int max_line_resolution = 100,
                        double negative_area_scaling = 0.0,
                        int refine_vertices = 1,
                        int robust_jacobian = 1) :
    spmin(smin, pmin), spmax(smax, pmax), boundary_res(boundary_res),
    area_tolerance(area_tolerance), max_refine_steps(max_refine_steps),
    line_tolerance(line_tolerance), min_line_resolution(min_line_resolution), max_line_resolution(max_line_resolution),
    negative_area_scaling(negative_area_scaling), refine_vertices(refine_vertices), robust_jacobian(robust_jacobian) {}

  void set_smin(const double &v) { spmin[0] = v; }
  void set_smax(const double &v) { spmax[0] = v; }
  void set_pmin(const double &v) { spmin[1] = v; }
  void set_pmax(const double &v) { spmax[1] = v; }
  double get_smin() const { return spmin[0]; }
  double get_smax() const { return spmax[0]; }
  double get_pmin() const { return spmin[1]; }
  double get_pmax() const { return spmax[1]; }

  /*! Return human-readable string representation of stored parameters (mainly for python). */
  std::string repr() const {
    std::stringstream ss;
    ss << "smin = " << spmin(0)
       << ", smax = " << spmax(0)
       << ", pmin = " << spmin(1)
       << ", pmax = " << spmax(1)
       << ", boundary_res = " << boundary_res
       << ", area_tolerance = " << area_tolerance
       << ", max_refine_steps = " << max_refine_steps
       << ", line_tolerance = " << line_tolerance
       << ", min_line_resolution = " << min_line_resolution
       << ", max_line_resolution = " << max_line_resolution
       << ", negative_area_scaling = " << negative_area_scaling
       << ", refine_vertices = " << refine_vertices
       << ", robust_jacobian = " << robust_jacobian;
    return ss.str();
  }

  /*! Convert to python tuple for pickling support.  */
  static py::tuple pickle(const simulation_parameters &s) {
    return py::make_tuple(s.spmin[0], s.spmax[0], s.spmin[1], s.spmax[1], 
                          s.boundary_res, s.area_tolerance, s.max_refine_steps,
                          s.line_tolerance, s.min_line_resolution, s.max_line_resolution,
                          s.negative_area_scaling, s.refine_vertices, s.robust_jacobian);
  }

  /*! Convert from python tuple for pickling support.  */
  static simulation_parameters unpickle(py::tuple t) {
    if (t.size() < 11 || t.size() > 13)
      throw std::runtime_error("invalid state in simulation_parameters::unpickle");

    return simulation_parameters(t[0].cast<double>(),
                                 t[1].cast<double>(),
                                 t[2].cast<double>(),
                                 t[3].cast<double>(),
                                 t[4].cast<int>(),
                                 t[5].cast<double>(), 
                                 t[6].cast<int>(), 
                                 t[7].cast<double>(), 
                                 t[8].cast<int>(), 
                                 t[9].cast<int>(),
                                 t[10].cast<double>(),
                                 t.size() >= 12 ? t[11].cast<int>() : 0,
                                 t.size() >= 13 ? t[12].cast<int>() : 0);
  }

  /*! Add python bindings for this to given module m */
  static void bind(py::module_ &m) {
    py::class_<simulation_parameters>(m, "SimulationParameters")
      .def(py::init<double, double, double, double,
           int, double, int, double, int, int, double, int, int>(),
           py::arg("smin") = 0.1747087883522576, py::arg("smax") = 0.9809294113733709,
           py::arg("pmin") = 7300., py::arg("pmax") = 141855.,
           py::arg("boundary_res") = -1,
           py::arg("area_tolerance") = 1e-4,
           py::arg("max_refine_steps") = 1000,
           py::arg("line_tolerance") = 1e-3,
           py::arg("min_line_resolution") = 4,
           py::arg("max_line_resolution") = 100,
           py::arg("negative_area_scaling") = 0.0,
           py::arg("refine_vertices") = 1,
           py::arg("robust_jacobian") = 1)
      .def_readwrite("spmin", &simulation_parameters::spmin)
      .def_readwrite("spmax", &simulation_parameters::spmax)
      .def_property("smin", &simulation_parameters::get_smin, &simulation_parameters::set_smin)
      .def_property("smax", &simulation_parameters::get_smax, &simulation_parameters::set_smax)
      .def_property("pmin", &simulation_parameters::get_pmin, &simulation_parameters::set_pmin)
      .def_property("pmax", &simulation_parameters::get_pmax, &simulation_parameters::set_pmax)
      .def_readwrite("boundary_res", &simulation_parameters::boundary_res)
      .def_readwrite("area_tolerance", &simulation_parameters::area_tolerance)
      .def_readwrite("max_refine_steps", &simulation_parameters::max_refine_steps)
      .def_readwrite("line_tolerance", &simulation_parameters::line_tolerance)
      .def_readwrite("min_line_resolution", &simulation_parameters::min_line_resolution)
      .def_readwrite("max_line_resolution", &simulation_parameters::max_line_resolution)
      .def_readwrite("negative_area_scaling", &simulation_parameters::negative_area_scaling)
      .def_readwrite("refine_vertices", &simulation_parameters::refine_vertices)
      .def_readwrite("robust_jacobian", &simulation_parameters::robust_jacobian)
      .def(py::pickle(&simulation_parameters::pickle, &simulation_parameters::unpickle))
      .def("__repr__", &simulation_parameters::repr);
  }
};

#endif

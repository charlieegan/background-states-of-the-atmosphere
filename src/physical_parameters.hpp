#ifndef PHYSICAL_PARAMETERS_HPP
#define PHYSICAL_PARAMETERS_HPP

#include "common.hpp"

struct physical_parameters : public std::enable_shared_from_this<physical_parameters>
{
  double a;      //!< earth radius [m]
  double Omega;  //!< earth angular velocity [rad/s]
  double p00;    //!< standard atmosphere pressure [Pa]
  double kappa;  //!< Poisson constant for diatomic ideal gas
  double cp;     //!< specific heat capacity at constant pressure [J/kgK]
  
  double ikappa; //!< 1 / kappa (for more efficient internal usage)

  // Defaults match the earlier pipeline steps (enm interpolation/integrals, IDL): a = 6371299 m,
  // Omega = 7.292e-5 rad/s, p00 = 1e5 Pa, kappa = 2/7, cp = rdgas/kappa = 287/(2/7) J/kgK.
  // In Python these are normally set from the physical_params dictionary
  // (atmosphere_bgs.physical_params.make_pp).
  physical_parameters(double a = 6371299.,
                      double Omega = 7.292e-05,
                      double p00 = 1.e5,
                      double kappa = 2. / 7.,
                      double cp = 287. * 7. / 2.) :
    a(a), Omega(Omega), p00(p00), kappa(kappa), cp(cp),
    ikappa(1. / kappa) {}

  /*!
   * Transform a point linearized coords -> physical s-p-coords
   * \param zeta linear coord point
   * \return zeta transformed to s-p-coords
   */
  template <typename T>
  Eigen::Vector2<T> itf(const Eigen::Ref<const Eigen::Vector2<T>> &zeta) const {
    return Eigen::Vector2<T>(std::sqrt(std::max((T)0., (T)1. - 1. / zeta(0))),
                             p00 * std::pow(std::max((T)0., zeta(1)), ikappa));
  }

  /*!
   * Derivative (diagonal of Jacobian, off-diagonal is 0) of transform linearized coords -> physical s-p-coords
   * \param zeta linear coord point
   * \return derivative of itf at zeta
   */
  template <typename T>
  Eigen::Vector2<T> ditf(const Eigen::Ref<const Eigen::Vector2<T>> &zeta) const {
    return Eigen::Vector2<T>(0.5 / (std::sqrt(std::max((T)0., (T)1. - 1. / zeta(0))) * zeta(0) * zeta(0)),
                             p00 * ikappa * std::pow(std::max((T)0., (T)zeta(1)), ikappa - 1));
  }

  /*!
   * Transform a point physical s-p-coords -> linearized coords
   * \param x point in s-p-coords
   * \return x transformed to linearized coords
   */
  template <typename T>
  Eigen::Vector2<T> tf(const Eigen::Ref<const Eigen::Vector2<T>> &x) const {
    return Eigen::Vector2<T>(1. / (1. - x[0] * x[0]),
                             std::pow(x[1] / p00, kappa));
  }
  
  /*!
   * Derivative (diagonal of Jacobian, off-diagonal is 0) of transform physical s-p-coords -> linearized coords
   * \param x point in s-p-coords
   * \return derivative of tf at x
   */
  template <typename T>
  Eigen::Vector2<T> dtf(const Eigen::Ref<const Eigen::Vector2<T>> &x) const {
    return Eigen::Vector2<T>(2. * x[0] / ((1. - x[0] * x[0]) * (1. - x[0] * x[0])),
                             kappa / std::pow(p00, kappa) * std::pow(x[1], kappa - 1));
  }

  /*!
   * Return string representation (esp. for python)
   */
  std::string repr() const {
    std::stringstream ss;
    ss << "a = " << a
       << ", Omega = " << Omega
       << ", p00 = " << p00
       << ", kappa = " << kappa
       << ", cp = " << cp;
    return ss.str();
  }

  /*!
   * Convert into a python tuple for pickling
   * \param s physical_parameters instance to pickle
   * \return py::tuple containing relevant values of s
   */
  static py::tuple pickle(std::shared_ptr<physical_parameters> s) {
    return py::make_tuple(s->a, s->Omega, s->p00, s->kappa, s->cp);
  }

  /*!
   * Construct physical_parameters from python tuple for unpickling
   * \param t py::tuple containing values defining physical_parameters
   * \return physical_parameters defined by given tuple
   */
  static std::shared_ptr<physical_parameters> unpickle(py::tuple t) {
    if (t.size() != 5)
      throw std::runtime_error("invalid state in physical_parameters::unpickle");

    return std::make_shared<physical_parameters>(t[0].cast<double>(),
                                                 t[1].cast<double>(),
                                                 t[2].cast<double>(),
                                                 t[3].cast<double>(),
                                                 t[4].cast<double>());
  }
  
  /*!
   * Bind class to pybind11 module
   * \param m module to bind to
   */
  static void bind(py::module_ &m) {
    py::class_<physical_parameters, std::shared_ptr<physical_parameters>>(m, "PhysicalParameters")
      .def(py::init<double, double, double, double, double>(),
           py::arg("a") = 6371299., py::arg("Omega") = 7.292e-05,
           py::arg("p00") = 1.e5, py::arg("kappa") = 2. / 7., py::arg("cp") = 287. * 7. / 2.)
      .def(py::pickle(&physical_parameters::pickle, &physical_parameters::unpickle))
      .def("__repr__", &physical_parameters::repr)
      .def("itf", &physical_parameters::itf<double>, py::arg("zeta"))
      .def("tf", &physical_parameters::tf<double>, py::arg("x"))
      .def_readwrite("a", &physical_parameters::a)
      .def_readwrite("Omega", &physical_parameters::Omega)
      .def_readwrite("p00", &physical_parameters::p00)
      // kappa via a property so that the cached 1/kappa (ikappa) is updated as well
      .def_property("kappa",
                    [](const physical_parameters &s) { return s.kappa; },
                    [](physical_parameters &s, double kappa) { s.kappa = kappa; s.ikappa = 1. / kappa; })
      .def_readwrite("cp", &physical_parameters::cp);
  }
};

#endif

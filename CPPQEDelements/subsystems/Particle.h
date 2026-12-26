// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \file
/// The motional degree of freedom: a particle on a ring, in the momentum representation
/**
 * The particle moves along one axis, in fields that are periodic along it (a standing or a running wave), so its
 * momentum changes in units of the wavenumber, and its states are the momentum eigenstates |k_j⟩ of a grid. In this
 * basis
 * - the kinetic energy, ω_rec k², is diagonal: it is what the exact propagator takes;
 * - e^{inKx} is a shift of the grid by n points: an operator of a single diagonal, and a mode function, a finite
 *   Fourier series, one of few diagonals.
 *
 * Momentum is in units of ħK and position in units of 1/K, where K is the spacing of the grid (Spatial::deltaK
 * times the unit wavenumber): [x,k] = i. The recoil frequency ω_rec = ħK²/2m is the kinetic energy of one unit of
 * momentum.
 */
#pragma once

#include "ExpectationValues.h"
#include "InteractionPicture.h"
#include "Liouvillian.h"

#include <multidiagonal/MultiDiagonal.h>

#include "Pars.h"

#include <istream>
#include <map>
#include <numbers>
#include <ostream>
#include <vector>


namespace particle {

using namespace ::quantumdynamics;
using MultiDiagonal = ::quantumoperator::MultiDiagonal<1> ;


/// The momentum grid of 2^fin points, and the position grid that belongs to it
/**
 * k_j = j Δk − k_max runs from −k_max to k_max − Δk with k_max = 2^fin Δk/2, so for Δk = 1 the momenta are the
 * integers from −2^(fin−1). The particle then lives on a ring of circumference 2π/Δk: x_j = j Δx − x_max with
 * x_max = π/Δk, and the two grids are the two sides of a discrete Fourier transform.
 */
struct Spatial
{
  size_t fin;
  double deltaK=1.;

  size_t dimension() const {return size_t{1}<<fin;}

  double kMax() const {return deltaK*double(dimension())/2;}
  double xMax() const {return std::numbers::pi/deltaK;}
  double deltaX() const {return 2*xMax()/double(dimension());}

  double k(size_t j) const {return double(j)*deltaK-kMax();}
  double x(size_t j) const {return double(j)*deltaX()-xMax();}
};


/// A function of the position that is a finite Fourier series, f(x) = Σ_n c_n e^{inKx}: a mode function, or a product of such
/**
 * The algebra is that of the functions: in a product the wavenumbers add and the coefficients multiply, exactly.
 * This is what v2 had a table for (`mfComposition`), restricted to pairs of equal wavenumber.
 *
 * It is not the algebra of the operators on a grid. There e^{inKx} is a shift that loses the n outermost states, so
 * the product of the operators of two functions differs from the operator of their product at the edges of the
 * grid: `op(cosNKX(1),dim)*op(cosNKX(1),dim)` has ¼ instead of ½ on the main diagonal for the outermost state at either
 * end, the state that the first factor would have to take off the grid and the second bring back. What the
 * Hamiltonians mean is the function, |f(x)|², so they are built from `op` of the product (as v2’s were).
 */
class ModeFunction
{
public:
  using Coefficients = std::map<ptrdiff_t,dcomp>;

  ModeFunction() = default; ///< zero

  explicit ModeFunction(Coefficients c) : coefficients_{std::move(c)} {prune();}

  const Coefficients& coefficients() const {return coefficients_;}

  /// f(x)
  dcomp operator()(double x) const
  {
    dcomp res=0;
    for (const auto& [n,c] : coefficients_) res+=c*std::exp(dcomp{0.,double(n)*x});
    return res;
  }

  friend ModeFunction operator*(const ModeFunction& f, const ModeFunction& g)
  {
    Coefficients res;
    for (const auto& [m,a] : f.coefficients_) for (const auto& [n,b] : g.coefficients_) res[m+n]+=a*b;
    return ModeFunction{std::move(res)};
  }

  friend ModeFunction operator+(const ModeFunction& f, const ModeFunction& g)
  {
    Coefficients res{f.coefficients_};
    for (const auto& [n,b] : g.coefficients_) res[n]+=b;
    return ModeFunction{std::move(res)};
  }

  friend ModeFunction operator*(dcomp v, const ModeFunction& f)
  {
    Coefficients res{f.coefficients_};
    for (auto& [n,c] : res) c*=v;
    return ModeFunction{std::move(res)};
  }

  /// f*(x): the coefficient of e^{inKx} is the conjugate of that of e^{−inKx}
  friend ModeFunction conj(const ModeFunction& f)
  {
    Coefficients res;
    for (const auto& [n,c] : f.coefficients_) res[-n]=std::conj(c);
    return ModeFunction{std::move(res)};
  }

private:
  /// drops the coefficients that cancelled (sin² + cos² is 1, without a term at 2K)
  void prune() {std::erase_if(coefficients_,[] (const auto& nc) {return std::abs(nc.second)<1e-15;});}

  Coefficients coefficients_;
};

inline ModeFunction absSqr(const ModeFunction& f) {return conj(f)*f;}

ModeFunction expINKX(ptrdiff_t n); ///< e^{inKx}, a running wave
ModeFunction cosNKX(ptrdiff_t n);  ///< cos(nKx)
ModeFunction sinNKX(ptrdiff_t n);  ///< sin(nKx)

/// The mode functions by name, for parameters: sin(nKx), cos(nKx), and the running waves e^{inKx} and e^{−inKx}
enum class ModeFunctionType {sin, cos, plus, minus};

ModeFunction modeFunction(ModeFunctionType type, size_t n);

std::istream& operator>>(std::istream&, ModeFunctionType&); ///< reads sin, cos, plus or minus
std::ostream& operator<<(std::ostream&, ModeFunctionType);

void tag_invoke(json::value_from_tag, json::value&, ModeFunctionType);


/// The operator of a function on a momentum grid of `dim` points: c_n on the diagonal of offset −n
/**
 * e^{inKx}|k_j⟩ = |k_{j+n}⟩ raises the index, as σ⁺ and a† do, so it is a lower diagonal. (At +n it would be
 * e^{−inKx}: a cosine would not notice, a sine would change sign.) The states that it would take off the grid are lost.
 */
MultiDiagonal op(const ModeFunction& f, size_t dim);


/// The Hamiltonian of the particle as H/i: the kinetic energy ω_rec k², and the potential V|f(x)|² of a classical field
/**
 * V < 0 is a field detuned to the red, whose antinodes attract. The potential is that of the function |f(x)|², with
 * its constant part (for a standing wave, V/2).
 */
MultiDiagonal hamiltonian(const Spatial& space, double omrec, double vClass=0., const ModeFunction& f={});


/// ⟨k⟩, ⟨k²⟩, ⟨x⟩ and ⟨x²⟩
/**
 * Each is linear in the density operator, so the average of trajectories is that of the ensemble; variances are for
 * what evaluates the output. The position is that of the ring, between −x_max and x_max: it means what it says as
 * long as the particle is localized away from ±x_max.
 *
 * The moments of the position take a double sum over the grid, ρ in the position representation being
 * P(x_j) = (1/N) Σ ρ_ab e^{i(k_a−k_b)x_j}: work of the square of the dimension at each instant of output.
 */
class ExpectationValues
{
public:
  explicit ExpectationValues(const Spatial& space);

  auto operator()(lazy_density_operator<1> auto rho) const
  {
    const size_t dim=k_.size();
    double k=0, kk=0;
    dcomp x=0, xx=0;
    for (size_t a=0; a<dim; ++a) {
      const double p=_(rho,a);
      k+=k_[a]*p; kk+=k_[a]*k_[a]*p;
      x+=weightX_[0]*p; xx+=weightXX_[0]*p;
      for (size_t b=0; b<a; ++b) { // the element and its mirror image give twice the real part
        const dcomp r{_(rho,a,b)};
        x+=2.*real(r*weightX_[a-b]); xx+=2.*real(r*weightXX_[a-b]);
      }
    }
    return hana::make_tuple(slv<"momentum">(k),slv<"momentum square">(kk),slv<"position">(real(x)),slv<"position square">(real(xx)));
  }

private:
  std::vector<double> k_;
  std::vector<dcomp> weightX_, weightXX_; ///< (1/N) Σ_j x_j e^{i d Δk x_j} and the same with x_j², for d = 0 … N−1
};


/// Returns (dimension, Hamiltonian, Liouvillian, expectation values, exact propagator, description)
/**
 * The Hamiltonian is that of `hamiltonian` above, split for the picture (cf. quantumdynamics::inPicture). In the
 * interaction picture the exact propagator has the kinetic energy, U(τ) = diag(e^{−iω_rec k_j² τ}), and the ODE is
 * left with the potential. Without one, nothing is left to it. The spectrum is quadratic, so the frequency of a term
 * changes along its diagonals. There is no decay, so the picture and its unitary part are the same, and there are no
 * jumps: the Liouvillian is empty.
 */
inline auto make(const Spatial& space, double omrec, double vClass, const ModeFunction& f, json::object descr, Picture picture=Picture::interaction)
{
  auto [ha,ex]=inPicture(hamiltonian(space,omrec,vClass,f),picture);

  return std::make_tuple( space.dimension(), std::move(ha), Liouvillian<1>{}, ExpectationValues{space}, std::move(ex), std::move(descr) );
}


struct Pars : ::parameters::JSONizable
{
  size_t fin, kPart;
  double omrec, vClass, x0, k0, sig;
  int hoInitn;
  ModeFunctionType modePart;
  std::string picture;

  /// `defaultPicture` is the default of the option `--picture`
  Pars(popl::OptionParser& op, std::string mod="", std::string defaultPicture="IP")
  {
    using namespace ::parameters;
    add(mod,op,tjc,"Particle",
      _("fin","resolution: the momentum grid has 2^fin points",6,fin),
      _("omrec","recoil frequency",1.,omrec),
      _("vClass","depth of the potential of a classical field, vClass |f(x)|^2 (0: none)",0.,vClass),
      _("kPart","wavenumber of the classical field",1,kPart),
      _("modePart","mode function of the classical field: sin, cos, plus or minus",ModeFunctionType::sin,modePart),
      _("picture","what the exact propagator takes: IP or UIP (the kinetic energy), or Sch (nothing)",defaultPicture,picture),
      _("x0","initial position, in units of pi (the ring is from -1 to 1)",-.5,x0,noJSON),
      _("k0","initial momentum",0.,k0,noJSON),
      _("sig","initial width in position (0: that of the ground state of a well of the classical field)",.1,sig,noJSON),
      _("hoInitn","initial condition: the n-th state of a harmonic oscillator of that ground-state width, or -1 for the wave packet",-1,hoInitn,noJSON));
  }

};


inline auto make(const Pars& p)
{
  return make(Spatial{p.fin},p.omrec,p.vClass,modeFunction(p.modePart,p.kPart),p.jsonize(),parsePicture(p.picture));
}


/// A Gaussian wave packet at x0 with the momentum k0, of the width `sig` in position: |ψ(x)|² has the variance sig²
/** In the momentum representation it is a Gaussian as well, of variance 1/(4 sig²), which the grid has to hold. */
StateVector<1> wavePacket(const Spatial& space, double x0, double k0, double sig);

/// The n-th eigenstate of a harmonic oscillator centred at x0, whose ground state is the wave packet of width `sig`
StateVector<1> hoState(const Spatial& space, size_t n, double x0, double sig);

/// The width of the ground state of a well of the potential V|f(x)|² of a standing wave of wavenumber n: (ω_rec/|V|n²)^¼/√2
/** Near a minimum the potential is |V|n²x², and with the kinetic energy ω_rec k² that is a harmonic oscillator of the frequency 2n√(|V|ω_rec). */
double groundStateWidth(double omrec, double vClass, size_t n=1);

/// Dispatcher for the initial condition: `x0` is in units of π
StateVector<1> init(const Pars&);

} // particle

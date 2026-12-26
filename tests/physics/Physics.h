// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \file
/// What the physics tests share (#52): trajectories, ensembles of them and the master equation run in memory, and a
/// reference that is the master equation with dense matrices, built from the definitions alone, independently of the
/// framework’s operators, of its non-Hermitian Hamiltonians and of its composition.
#pragma once

#include "InteractionPicture.h"
#include "Master.h"
#include "QuantumJumpMonteCarlo.h"
#include "Schrödinger.h"

#include "pcg_random.hpp"

#include <Eigen/Eigenvalues>

#include <cmath>
#include <functional>
#include <numbers>
#include <vector>


namespace physics {

using namespace cppqedutils; using namespace quantumdata; using namespace quantumdynamics; using namespace quantumtrajectory;


/// The values that a trajectory streams, as plain numbers: a complex one as its real and its imaginary part
template <slv_ns::fs L> void flatten(const slv_ns::_<L,double>& v, std::vector<double>& out) {out.push_back(v.value);}

template <slv_ns::fs L> void flatten(const slv_ns::_<L,dcomp>& v, std::vector<double>& out) {out.push_back(v.value.real()); out.push_back(v.value.imag());}

void flatten(const temporal_data_point auto& tdp, std::vector<double>& out) {hana::for_each(tdp, [&] (const auto& v) {flatten(v,out);});}


/// The parameters of a run in memory: streamed at intervals Dt up to T
struct Run
{
  using Pars=trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating,pcg64>>;

  /// The tolerances of the ODE engine default to tight ones, for comparisons with closed formulas
  Run(double T, double Dt, double epsRel=1e-10, double epsAbs=1e-14) {p.T=T; p.dc=0; p.Dt=Dt; p.epsRel=epsRel; p.epsAbs=epsAbs;}

  popl::OptionParser op{optionParser()};
  Pars p{op};
};


/// What a single trajectory streamed
struct Sampled
{
  std::vector<double> times;
  std::vector<std::vector<double>> values; ///< for each time, the streamed values in the order of the output columns
  size_t jumps;
};


/// `ex` is the exact propagator in whose picture `ha` is, here and below
template <size_t RANK>
Sampled sample(const auto& ha, const Liouvillian<RANK>& li, const auto& ev, const auto& ex, StateVector<RANK> psi, const Run& r)
{
  auto traj{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},std::move(psi),r.p)};
  Sampled res;
  for (const auto& [t,dtDid,tdp] : run(traj,r.p,false,true)) {
    res.times.push_back(t);
    flatten(tdp,res.values.emplace_back());
  }
  res.jumps=logOutro(traj).at("QJMC").as_object().at("Jump trajectory").as_array().size();
  return res;
}


/// The average of an ensemble of trajectories, with the standard error of each value
struct Averaged
{
  std::vector<double> times;
  std::vector<std::vector<double>> mean, error;
  size_t jumps=0; ///< of all the trajectories together
};


/// Trajectories with the stream ordinals `firstStream` … `firstStream`+nTraj−1 of the random number generator, each run by itself, one after the other
template <size_t RANK>
Averaged ensemble(const auto& ha, const Liouvillian<RANK>& li, const auto& ev, const auto& ex, const StateVector<RANK>& psi, Run& r, size_t nTraj, unsigned long firstStream=1)
{
  Averaged res;
  std::vector<std::vector<double>> sumSqr;

  for (size_t i=0; i<nTraj; ++i) {
    r.p.prngStream=firstStream+i;
    const Sampled s{sample<RANK>(ha,li,ev,ex,StateVector<RANK>{copy(psi)},r)};
    if (!i) {
      res.times=s.times;
      res.mean.assign(s.values.size(),std::vector<double>(s.values.front().size(),0.));
      sumSqr=res.mean;
    }
    for (size_t k=0; k<s.values.size(); ++k) for (size_t j=0; j<s.values[k].size(); ++j) {
      res.mean[k][j]+=s.values[k][j]; sumSqr[k][j]+=sqr(s.values[k][j]);
    }
    res.jumps+=s.jumps;
  }

  res.error=res.mean;
  for (size_t k=0; k<res.mean.size(); ++k) for (size_t j=0; j<res.mean[k].size(); ++j) {
    const double mean=(res.mean[k][j]/=nTraj);
    res.error[k][j]=std::sqrt(std::max(0.,sumSqr[k][j]/nTraj-sqr(mean))/(nTraj-1));
  }

  return res;
}


/// An ensemble of `nTraj` trajectories as the framework runs it in one process (#59), in the run with the ordinal `prngStream`:
/// what it streams, which is calculated from the density operator of the ensemble, and the jumps of all its trajectories
template <size_t RANK>
Sampled ensembleInProcess(const auto& ha, const Liouvillian<RANK>& li, const auto& ev, const auto& ex, const StateVector<RANK>& psi, Run& r, size_t nTraj, unsigned long prngStream)
{
  r.p.nTraj=nTraj; r.p.prngStream=prngStream;
  auto e{qjmc::makeEnsemble<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},psi,r.p)};
  Sampled res;
  for (const auto& [t,dtDid,tdp] : run(e,r.p,false,true)) {
    res.times.push_back(t);
    flatten(tdp,res.values.emplace_back());
  }
  res.jumps=0;
  const LogTree outro{logOutro(e)};
  for (const auto& ofTrajectory : outro.at("Ensemble").as_array()) res.jumps+=ofTrajectory.as_object().at("QJMC").as_object().at("Jump trajectory").as_array().size();
  return res;
}


/// The lowering operator of a system of `dim` levels with a ladder of them: a of a mode, and, for two levels, σ = |0⟩⟨1| of a qubit
inline CMatrix lowering(size_t dim)
{
  CMatrix res{CMatrix::Zero(dim,dim)};
  for (size_t n=0; n+1<dim; ++n) res(n,n+1)=std::sqrt(double(n+1));
  return res;
}

inline CMatrix identity(size_t dim) {return CMatrix::Identity(dim,dim);}

/// A ⊗ B, with the index of B the fast one
/**
 * A state of two subsystems has the index of axis 0 as its fast one, so an operator on axis 0 is kron(1,A),
 * and one on axis 1 is kron(B,1).
 */
inline CMatrix kron(const CMatrix& A, const CMatrix& B)
{
  CMatrix res(A.rows()*B.rows(),A.cols()*B.cols());
  for (Eigen::Index i=0; i<A.rows(); ++i) for (Eigen::Index j=0; j<A.cols(); ++j) res.block(i*B.rows(),j*B.cols(),B.rows(),B.cols())=A(i,j)*B;
  return res;
}


/// The Hamiltonian of a driven, detuned system with a ladder of levels, as Mode and Qbit define theirs: −δ a†a + i(η a† − η* a)
inline CMatrix ladderHamiltonian(const CMatrix& a, double delta, dcomp eta) {return -delta*a.adjoint()*a+1i*(eta*a.adjoint()-std::conj(eta)*a);}

/// The coupling of JaynesCummings.h between a lowering operator σ and a mode a: i(g* σa† − g σ†a)
inline CMatrix coupling(const CMatrix& sigma, const CMatrix& a, dcomp g) {return 1i*(std::conj(g)*sigma*a.adjoint()-g*sigma.adjoint()*a);}


/// |i⟩⟨j| in a system of `dim` levels
inline CMatrix ketBra(size_t dim, size_t i, size_t j)
{
  CMatrix res{CMatrix::Zero(dim,dim)};
  res(i,j)=1.;
  return res;
}

/// The Hamiltonian of a system of levels as MultiLevel defines it: −Σ δ_k|k⟩⟨k| + i Σ (η|j⟩⟨i| − η*|i⟩⟨j|) over the drives (i,j,η)
/** `drives` is any range of triplets, so that the reference needs nothing of the framework’s. */
inline CMatrix levelsHamiltonian(const std::vector<double>& deltas, const auto& drives)
{
  const size_t dim=deltas.size();
  CMatrix res{CMatrix::Zero(dim,dim)};
  for (size_t k=0; k<dim; ++k) res(k,k)=-deltas[k];
  for (const auto& [i,j,eta] : drives) res+=1i*(dcomp{eta}*ketBra(dim,j,i)-std::conj(dcomp{eta})*ketBra(dim,i,j));
  return res;
}

/// The jump operators √(2γ)|i⟩⟨j| of the decays (i,j,γ) of a system of `dim` levels, those of nonzero rate
inline std::vector<CMatrix> levelsJumps(size_t dim, const auto& decays)
{
  std::vector<CMatrix> res;
  for (const auto& [i,j,gamma] : decays) if (gamma) res.push_back(std::sqrt(2.*gamma)*ketBra(dim,i,j));
  return res;
}

/// The momentum of a particle on a grid of `dim` points, as Particle has it for Δk = 1: the integers from −dim/2
inline CMatrix momentum(size_t dim)
{
  CMatrix res{CMatrix::Zero(dim,dim)};
  for (size_t j=0; j<dim; ++j) res(j,j)=double(j)-double(dim)/2;
  return res;
}

/// The operator of a function f(x) of period 2π on that grid, from its definition: the element between the momenta
/// k_a and k_b is the Fourier coefficient of f at a − b, which is calculated here by quadrature
/** The states that the function would take off the grid are lost: this is the truncation of the function’s operator. */
inline CMatrix multiplicationOperator(size_t dim, const std::function<dcomp(double)>& f)
{
  const size_t points=4*dim; // exact for the wavenumbers below 2·dim
  std::vector<dcomp> c(2*dim-1,0.); // the coefficients at −(dim−1) … dim−1
  for (size_t m=0; m<points; ++m) {
    const double x=2*std::numbers::pi*double(m)/double(points);
    const dcomp value{f(x)};
    for (size_t n=0; n<c.size(); ++n) c[n]+=value*std::exp(dcomp{0.,-(double(n)-double(dim-1))*x})/double(points);
  }
  CMatrix res(dim,dim);
  for (size_t a=0; a<dim; ++a) for (size_t b=0; b<dim; ++b) res(a,b)=c[a+dim-1-b];
  return res;
}

/// The position of a particle on the ring, and its square, in the momentum representation: the points
/// x_j = 2πj/dim − π of the position grid, each with its projector, |x_j⟩ having the amplitudes e^{−ik_a x_j}/√dim
inline CMatrix position(size_t dim, int power=1)
{
  CMatrix res{CMatrix::Zero(dim,dim)};
  for (size_t j=0; j<dim; ++j) {
    const double x=2*std::numbers::pi*double(j)/double(dim)-std::numbers::pi;
    CVector ket(dim);
    for (size_t a=0; a<dim; ++a) ket(a)=std::exp(dcomp{0.,-(double(a)-double(dim)/2)*x})/std::sqrt(double(dim));
    res+=std::pow(x,power)*ket*ket.adjoint();
  }
  return res;
}

/// ψ(t) = e^{−iHt}ψ(0) of a closed system at the given times, from the eigenvalues and eigenvectors of the Hermitian H
inline std::vector<CVector> closedEvolution(const CMatrix& H, const CVector& psi, const std::vector<double>& times)
{
  const Eigen::SelfAdjointEigenSolver<CMatrix> eigen{H};
  const CVector c{eigen.eigenvectors().adjoint()*psi};
  std::vector<CVector> res;
  for (double t : times) res.push_back(eigen.eigenvectors()*((dcomp{0.,-t}*eigen.eigenvalues().cast<dcomp>().array()).exp()*c.array()).matrix());
  return res;
}

/// The phase flips √(2γ)(1 − 2|i⟩⟨i|) of the levels of a system of `dim` levels, those of nonzero rate; `dephasing` has γ for each level
inline std::vector<CMatrix> levelsPhaseFlips(size_t dim, const auto& dephasing)
{
  std::vector<CMatrix> res;
  size_t i=0;
  for (double gamma : dephasing) {
    if (gamma) res.push_back(std::sqrt(2.*gamma)*(identity(dim)-2.*ketBra(dim,i,i)));
    ++i;
  }
  return res;
}

/// An operator of one subsystem in a system with the given dimensions: Kronecker products with identities, axis 0 fastest
inline CMatrix onAxis(const std::vector<size_t>& dims, size_t axis, const CMatrix& op)
{
  CMatrix res{axis==0 ? op : identity(dims[0])};
  for (size_t k=1; k<dims.size(); ++k) res=kron(k==axis ? op : identity(dims[k]),res);
  return res;
}


/// The master equation dρ/dt = −i[H,ρ] + Σ (JρJ† − ½{J†J,ρ}) with dense matrices
struct MasterEquation
{
  CMatrix H;
  std::vector<CMatrix> J;

  /// K = −iH − ½ΣJ†J: what the framework’s non-Hermitian Hamiltonian adds to dψ/dt
  CMatrix nonHermitian() const
  {
    CMatrix K{-1i*H};
    for (const CMatrix& j : J) K-=.5*j.adjoint()*j;
    return K;
  }

  /// ρ at the given times, from the pure state `psi` (normalized here) at the first of them
  /**
   * Fourth-order Runge–Kutta with steps of at most `h`: with rates up to about 5, accurate to 1e-7.
   *
   * The equation is integrated as dρ/dt = Kρ + ρK† + Σ JρJ† with K = −iH − ½ΣJ†J, which is the same equation with
   * fewer matrix products. ρK† is not replaced by (Kρ)†, although the two are equal for a Hermitian ρ: with that
   * shortcut the part of ρ that rounding makes anti-Hermitian is not damped, and grows without bound.
   */
  std::vector<CMatrix> evolve(const CVector& psi, const std::vector<double>& times, double h=4e-3) const
  {
    const CMatrix K{nonHermitian()}, Kdagger{K.adjoint()};
    std::vector<CMatrix> Jdagger;
    for (const CMatrix& j : J) Jdagger.push_back(j.adjoint());

    const auto derivative = [&] (const CMatrix& rho) {
      CMatrix res{K*rho+rho*Kdagger};
      for (size_t i=0; i<J.size(); ++i) res+=J[i]*rho*Jdagger[i];
      return res;
    };

    CMatrix rho{psi*psi.adjoint()/psi.squaredNorm()};
    std::vector<CMatrix> res{rho};
    for (size_t k=1; k<times.size(); ++k) {
      const size_t n=std::ceil((times[k]-times[k-1])/h);
      const double dt=(times[k]-times[k-1])/n;
      for (size_t i=0; i<n; ++i) {
        const CMatrix k1{derivative(rho)}, k2{derivative(rho+.5*dt*k1)}, k3{derivative(rho+.5*dt*k2)}, k4{derivative(rho+dt*k3)};
        rho+=(dt/6.)*(k1+2.*k2+2.*k3+k4);
      }
      res.push_back(rho);
    }
    return res;
  }

};

/// ⟨O⟩ = Tr(ρO)
inline dcomp expectation(const CMatrix& rho, const CMatrix& O) {return (rho*O).trace();}

/// The amplitudes of a state as a vector: the index of axis 0 is the fast one
template <size_t RANK>
CVector amplitudes(const StateVector<RANK>& psi) {return Eigen::Map<const CVector>{psi.dataStorage().data(),Eigen::Index(psi.dataStorage().size())};}


/// The matrix of a linear map on the states of the given extents, column by column from the images of the basis states
/** `map` takes a StateVector by value and returns its image. The index of axis 0 is the fast one, as for `kron`. */
template <size_t RANK>
CMatrix matrixOf(Extents<RANK> extents, const auto& map)
{
  const size_t dim=multiarray::calculateExtent(extents);
  CMatrix res(dim,dim);
  for (size_t i=0; i<dim; ++i) {
    StateVector<RANK> basisState{extents,multiarray::zeroInit<dcomp>};
    basisState.dataStorage()[i]=1.;
    res.col(i)=amplitudes(map(std::move(basisState)));
  }
  return res;
}

/// The three pictures, for tests that run in each
inline constexpr std::array pictures{Picture::interaction,Picture::unitaryInteraction,Picture::schrödinger};

/// The name of a picture as a parameter, for what a failing test prints
inline std::string pictureName(Picture p) {return p==Picture::interaction ? "IP" : p==Picture::unitaryInteraction ? "UIP" : "Sch";}

/// The matrix that a Hamiltonian adds to dψ/dt at the time t since the instant at which its picture coincided with the
/// Schrödinger picture. In the Schrödinger picture this is H/i, which for a non-Hermitian one is −iH − ½ΣJ†J
template <size_t RANK>
CMatrix matrixOfHamiltonian(Extents<RANK> extents, const auto& ha, double t=0.)
{
  return matrixOf(extents, [&] (StateVector<RANK> psi) {
    StateVector<RANK> dpsidt{psi.extents,multiarray::zeroInit<dcomp>};
    applyHamiltonian<RANK>(ha,t,psi,dpsidt.mutableView(),0.);
    return dpsidt;
  });
}

template <size_t RANK>
CMatrix matrixOfJump(Extents<RANK> extents, const Lindblad<RANK>& l, double t=0.)
{
  return matrixOf(extents, [&] (StateVector<RANK> psi) {applyJump<RANK>(l.jump,t,psi.mutableView()); return psi;});
}

/// The largest element of a matrix in absolute value
inline double largest(const CMatrix& m) {return m.cwiseAbs().maxCoeff();}

/// The factors by which an exact propagator multiplies the amplitudes over the time t: the diagonal of U(t)
template <size_t RANK>
CVector factorsOf(Extents<RANK> extents, const auto& ex, double t)
{
  StateVector<RANK> ones{extents,multiarray::zeroInit<dcomp>};
  for (dcomp& v : ones.dataStorage()) v=1.;
  applyPropagator<RANK>(ex,t,ones.mutableView(),0.);
  return amplitudes(ones);
}

/// What the free evolutions of the given spectra, one for each axis (empty: none), add to dψ/dt: −λ on the diagonal
inline CMatrix freeGenerator(const std::vector<size_t>& dims, const std::vector<Spectrum>& spectra)
{
  size_t dim=1; for (size_t d : dims) dim*=d;
  CMatrix res{CMatrix::Zero(dim,dim)};
  for (size_t axis=0; axis<dims.size(); ++axis) if (!spectra[axis].empty()) {
    CMatrix lambda{CMatrix::Zero(dims[axis],dims[axis])};
    for (size_t k=0; k<dims[axis]; ++k) lambda(k,k)=spectra[axis][k];
    res-=onAxis(dims,axis,lambda);
  }
  return res;
}


/// A density operator as a matrix: the row index, like the column index, has the index of axis 0 as its fast one
template <size_t RANK>
CMatrix matrix(const DensityOperator<RANK>& rho)
{
  const Eigen::Index dim=multiarray::calculateExtent(getDimensions(rho));
  return Eigen::Map<const CMatrix>{rho.dataStorage().data(),dim,dim};
}

/// The density operator of a system of the given extents from a matrix
template <size_t RANK>
DensityOperator<RANK> densityOperator(Extents<RANK> extents, const CMatrix& m)
{
  DensityOperator<RANK> rho{extents,multiarray::zeroInit<dcomp>};
  std::copy_n(m.data(),m.size(),rho.dataStorage().begin());
  return rho;
}

/// The matrix that a superoperator adds to dρ/dt at the given ρ: JρJ† for that of a Lindblad
template <size_t RANK>
CMatrix superoperatorOn(Extents<RANK> extents, const Lindblad<RANK>& l, const CMatrix& rho, double t=0.)
{
  const DensityOperator<RANK> in{densityOperator(extents,rho)};
  DensityOperator<RANK> out{extents,multiarray::zeroInit<dcomp>};
  applySuperoperator<RANK>(l.superoperator,t,in,out.mutableView());
  return matrix(out);
}


/// The parameters of a run in memory without random numbers (the master equation, the Schrödinger equation): streamed at intervals Dt up to T
struct DeterministicRun
{
  DeterministicRun(double T, double Dt, double epsRel=1e-10, double epsAbs=1e-14) {p.T=T; p.dc=0; p.Dt=Dt; p.epsRel=epsRel; p.epsAbs=epsAbs;}

  popl::OptionParser op{optionParser()};
  trajectory::Pars<master::Pars> p{op};
};

/// What Master streamed, the density operator it arrived at, and what it logged of the defects of ρ after its steps
struct Integrated
{
  std::vector<double> times;
  std::vector<std::vector<double>> values;
  CMatrix rho;
  double maxNonHermiticity, maxTraceDeviation;
};

template <size_t RANK>
Integrated integrate(const auto& ha, const Liouvillian<RANK>& li, const auto& ev, const auto& ex, DensityOperator<RANK> rho, const DeterministicRun& r)
{
  auto traj{master::make<ODE_EngineBoost>(ha,li,ev,ex,json::object{},std::move(rho),r.p)};
  Integrated res;
  for (const auto& [t,dtDid,tdp] : run(traj,r.p,false,true)) {
    res.times.push_back(t);
    flatten(tdp,res.values.emplace_back());
  }
  res.rho=matrix(traj.rho);
  const auto log{logOutro(traj).at("Master").as_object()};
  res.maxNonHermiticity=log.at("maxNonHermiticity").as_double(); res.maxTraceDeviation=log.at("maxTraceDeviation").as_double();
  return res;
}


/// What the Schrödinger equation streamed, and the squared norm of the state it arrived at
struct Evolved
{
  std::vector<double> times;
  std::vector<std::vector<double>> values;
  double normSqr;
};

template <size_t RANK>
Evolved evolveClosed(const auto& ha, const auto& ev, const auto& ex, StateVector<RANK> psi, const DeterministicRun& r)
{
  auto traj{schrödinger::make<ODE_EngineBoost>(ha,ev,ex,json::object{},std::move(psi),r.p)};
  Evolved res;
  for (const auto& [t,dtDid,tdp] : run(traj,r.p,false,true)) {
    res.times.push_back(t);
    flatten(tdp,res.values.emplace_back());
  }
  res.normSqr=normSqr(traj.psi);
  return res;
}


/// The largest deviation of an ensemble average from the reference, in units of its standard error (plus a floor for
/// the values that hardly fluctuate), and the largest standard error
struct Deviation {double inErrors=0, error=0;};

inline Deviation deviation(const Averaged& a, const std::vector<std::vector<double>>& reference, double floor=1e-3)
{
  Deviation res;
  for (size_t k=0; k<a.mean.size(); ++k) for (size_t j=0; j<a.mean[k].size(); ++j) {
    res.inErrors=std::max(res.inErrors,std::abs(a.mean[k][j]-reference[k][j])/(a.error[k][j]+floor));
    res.error=std::max(res.error,a.error[k][j]);
  }
  return res;
}


/// x(t) of dx/dt = −Mx + b from x(0) = x0, from the eigenvalues and eigenvectors of M
/** For the coupled linear equations that the amplitudes of a system obey far from saturation. */
inline CVector linearRelaxation(const CMatrix& M, const CVector& b, const CVector& x0, double t)
{
  const Eigen::ComplexEigenSolver<CMatrix> eigen{M};
  const CVector steady{M.fullPivLu().solve(b)}, c{eigen.eigenvectors().fullPivLu().solve(x0-steady)};
  return steady+eigen.eigenvectors()*((-t*eigen.eigenvalues()).array().exp()*c.array()).matrix();
}

} // physics

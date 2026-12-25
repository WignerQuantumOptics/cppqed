// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \file
/// What the physics tests share (#52): trajectories and ensembles of them run in memory, and a reference that is the
/// master equation with dense matrices, built from the definitions alone, independently of the framework’s operators,
/// of its non-Hermitian Hamiltonians and of its composition.
#pragma once

#include "QuantumJumpMonteCarlo.h"

#include "pcg_random.hpp"

#include <Eigen/Eigenvalues>

#include <cmath>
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


template <size_t RANK>
Sampled sample(const auto& ha, const Liouvillian<RANK>& li, const auto& ev, StateVector<RANK> psi, const Run& r)
{
  auto traj{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,json::object{},std::move(psi),r.p)};
  Sampled res;
  for (const auto& [t,dtDid,tdp] : run(traj,r.p,trajectory::observerNoOp,false,true)) {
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


/// Trajectories with the stream ordinals 1 … nTraj of the random number generator, one after the other
template <size_t RANK>
Averaged ensemble(const auto& ha, const Liouvillian<RANK>& li, const auto& ev, const StateVector<RANK>& psi, Run& r, size_t nTraj)
{
  Averaged res;
  std::vector<std::vector<double>> sumSqr;

  for (size_t i=0; i<nTraj; ++i) {
    r.p.prngStream=i+1;
    const Sampled s{sample<RANK>(ha,li,ev,StateVector<RANK>{copy(psi)},r)};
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

/// The matrix that a Hamiltonian adds to dψ/dt: H/i, which for a non-Hermitian one is −iH − ½ΣJ†J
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


/// x(t) of dx/dt = −Mx + b from x(0) = x0, from the eigenvalues and eigenvectors of M
/** For the coupled linear equations that the amplitudes of a system obey far from saturation. */
inline CVector linearRelaxation(const CMatrix& M, const CVector& b, const CVector& x0, double t)
{
  const Eigen::ComplexEigenSolver<CMatrix> eigen{M};
  const CVector steady{M.fullPivLu().solve(b)}, c{eigen.eigenvectors().fullPivLu().solve(x0-steady)};
  return steady+eigen.eigenvectors()*((-t*eigen.eigenvalues()).array().exp()*c.array()).matrix();
}

} // physics

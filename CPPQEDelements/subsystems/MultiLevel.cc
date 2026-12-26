// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#include "MultiLevel.h"

#include <cmath>
#include <stdexcept>
#include <string>


using namespace cppqedutils; using namespace quantumdynamics;

namespace md = ::quantumoperator::multidiagonal;

namespace {

/// A transition of a system of `levels` levels has to name levels that exist
template <typename T>
void checkLevels(size_t levels, const multilevel::Transition<T>& t, const std::string& what)
{
  if (t.i>=levels || t.j>=levels)
    throw std::out_of_range("MultiLevel: the "+what+" ("+std::to_string(t.i)+","+std::to_string(t.j)+") names a level that a system of "
                            +std::to_string(levels)+" levels doesn’t have (they count from 0)");
}

} // anonymous


multilevel::MultiDiagonal multilevel::sigma(size_t levels, size_t i, size_t j)
{
  if (i>=levels || j>=levels) throw std::out_of_range("multilevel::sigma: level "+std::to_string(std::max(i,j))+" of "+std::to_string(levels));
  // |i⟩⟨j| has its element in row i and column j: on the diagonal of offset j − i, at the position of the smaller index
  std::vector<dcomp> values(levels-(i>j ? i-j : j-i),0.);
  values[std::min(i,j)]=1.;
  return md::diagonal(ptrdiff_t(j)-ptrdiff_t(i),std::move(values));
}


multilevel::MultiDiagonal multilevel::hamiltonian(const std::vector<dcomp>& z, const Transitions<dcomp>& drives)
{
  const size_t levels=z.size();

  std::vector<dcomp> diagonal(levels);
  for (size_t k=0; k<levels; ++k) diagonal[k]=-z[k];
  MultiDiagonal ham{md::diagonal(0,std::move(diagonal))};

  for (const auto& t : drives) {
    checkLevels(levels,t,"drive");
    if (t.i==t.j) throw std::invalid_argument("MultiLevel: the drive ("+std::to_string(t.i)+","+std::to_string(t.j)+") needs two levels");
    // H = i(η σ† − η* σ) with σ = |i⟩⟨j|, as for a qubit and a mode: H/i = η|j⟩⟨i| − η*|i⟩⟨j|
    if (t.value!=0.) ham+=twoITimesImagPartOf(t.value*sigma(levels,t.j,t.i));
  }

  return ham;
}


multilevel::MultiDiagonal multilevel::hamiltonian(const std::vector<double>& deltas, const Transitions<dcomp>& drives, const Transitions<double>& decays)
{
  const size_t levels=deltas.size();

  std::vector<dcomp> z(levels);
  for (size_t k=0; k<levels; ++k) z[k]=dcomp{0.,-deltas[k]};
  for (const auto& t : decays) {
    checkLevels(levels,t,"decay");
    z[t.j]+=t.value; // ½J†J = γ|j⟩⟨j|
  }

  return hamiltonian(z,drives);
}


Lindblad<1> multilevel::decay(size_t levels, Transition<double> t)
{
  checkLevels(levels,t,"decay");
  if (t.value<0.) throw std::invalid_argument("MultiLevel: the decay ("+std::to_string(t.i)+","+std::to_string(t.j)+") has a negative rate");

  const size_t i=t.i, j=t.j;
  const double rate=2.*t.value;

  return {
    .label{i==j ? "dephasing "+std::to_string(i) : "decay "+std::to_string(j)+"->"+std::to_string(i)},
    .jump{ [=] (StateVectorView<1> psi) {
      const dcomp moved{std::sqrt(rate)*psi(j)};
      for (size_t k=0; k<psi.extents[0]; ++k) psi(k)=0.;
      psi(i)=moved;
    }},
    .rate{ [=] (StateVectorConstView<1> psi) {return rate*sqrAbs(psi(j));} },
    .superoperator{ [=] (DensityOperatorConstView<1> rho, DensityOperatorView<1> drhodt) {drhodt(i,i)+=rate*rho(j,j);} } // JρJ† = 2γ ρ_jj |i⟩⟨i|
  };
}


Liouvillian<1> multilevel::liouvillian(size_t levels, const Transitions<double>& decays)
{
  Liouvillian<1> res;
  for (const auto& t : decays) {
    Lindblad<1> l{decay(levels,t)}; // checks the transition also when its rate is zero
    if (t.value) res.push_back(std::move(l));
  }
  return res;
}


StateVector<1> multilevel::init(const std::vector<dcomp>& amplitudes)
{
  StateVector<1> res({amplitudes.size()},noInit);
  for (size_t k=0; k<amplitudes.size(); ++k) res(k)=amplitudes[k];
  return res;
}


StateVector<1> multilevel::level(size_t k, size_t levels)
{
  if (k>=levels) throw std::out_of_range("multilevel::level: level "+std::to_string(k)+" of "+std::to_string(levels));
  StateVector<1> res({levels},zeroInit);
  res(k)=1.;
  return res;
}

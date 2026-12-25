// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// Broadcaster in a system of three subsystems (#35), and a composite nested in another one (#36):
// every lifted descriptor against the leaf descriptor applied slice by slice, with the slices built by hand.
// And that a lifted descriptor owns what it is made from (#37).
#include "Composite.h"
#include "Mode.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>

using namespace cppqedutils; using namespace quantumdata;

namespace {

constexpr double tol = 1e-12;

/// Subsystem A on axis 0, and two modes, B and C, on axes 1 and 2
struct ThreeSubsystems
{
  static constexpr Extents<3> ext{2,3,4};
  static constexpr size_t dim=2*3*4;
  const Extents<3> strides{multiarray::calculateStrides(ext)};

  MultiArray<dcomp,3> psi{ext,[] (size_t e) {
    std::vector<dcomp> res(e); for (size_t k=0; k<e; ++k) res[k]=dcomp{std::cos(0.3*k),std::sin(0.7*k)}; return res;}};

  /// The slice of a rank-3 array along `axis`, at the indices `i` and `j` of the other two axes (in increasing order)
  template <typename T>
  MultiArrayView<T,1> slice(std::span<T> data, size_t axis, size_t i, size_t j) const
  {
    const size_t d0=(axis==0 ? 1 : 0), d1=(axis==2 ? 1 : 2);
    return {{ext[axis]},{strides[axis]},i*strides[d0]+j*strides[d1],data};
  }

  /// Calls `f(i,j)` for all indices of the two axes other than `axis`
  void forDummies(size_t axis, auto&& f) const
  {
    const size_t d0=(axis==0 ? 1 : 0), d1=(axis==2 ? 1 : 2);
    for (size_t i=0; i<ext[d0]; ++i) for (size_t j=0; j<ext[d1]; ++j) f(i,j);
  }

  auto zeros() const {return MultiArray<dcomp,3>{ext,multiarray::zeroInit<dcomp>};}
};


double distance(const auto& a, const auto& b)
{
  double res=0;
  for (auto&& [x,y] : std::views::zip(a.dataStorage(),b.dataStorage())) res=std::max(res,std::abs(x-y));
  return res;
}


/// A Hermitian and a non-Hermitian part, several diagonals
auto term(size_t cutoff, double f) {return f*mode::aOp(cutoff)+2.*mode::aDagOp(cutoff)+dcomp{0.3,f}*mode::nOp(cutoff);}


/// What a Hamiltonian acting on `axis` has to add, slice by slice
auto expectedHamiltonian(const ThreeSubsystems& s, const auto& h, size_t axis, MultiArray<dcomp,3>& dpsidt)
{
  s.forDummies(axis, [&] (size_t i, size_t j) {
    h(0., s.slice(s.psi.dataView,axis,i,j), s.slice(std::span<dcomp>{dpsidt.dataStorage()},axis,i,j));
  });
}


/// The descriptors of mode C lifted to three subsystems, from leaves that are gone, like the Broadcaster, when this returns
auto liftedFromLocals()
{
  Broadcaster<3,2> bC{ThreeSubsystems::ext};
  auto [cutoff,ha,li,ev,ex,descr]=mode::make(ThreeSubsystems::ext[2],-1.,0.,dcomp{.5,.2},.7,.5,json::object{});
  return std::tuple{bC(ha),bC(li),bC(ev),bC(term(ThreeSubsystems::ext[2],1.))}; // an owner, a Liouvillian, a functional, and a temporary
}

} // anonymous


TEST_CASE("Broadcaster: what it returns owns its copy of the leaf — #37", "[composite]")
{
  const ThreeSubsystems s;
  const auto [h,li,ev,hOfTemporary]=liftedFromLocals();

  // the same leaves again, applied slice by slice
  const auto [cutoff,ha,liC,evC,ex,descr]=mode::make(s.ext[2],-1.,0.,dcomp{.5,.2},.7,.5,json::object{});

  auto dpsidt{s.zeros()}, expected{s.zeros()};
  h(0.,s.psi,dpsidt.mutableView(),0.);
  expectedHamiltonian(s,ha,2,expected);
  CHECK(distance(dpsidt,expected)<tol);

  dpsidt=s.zeros(); expected=s.zeros();
  hOfTemporary(0.,s.psi,dpsidt.mutableView(),0.);
  expectedHamiltonian(s,term(s.ext[2],1.),2,expected);
  CHECK(distance(dpsidt,expected)<tol);

  for (size_t k=0; k<liC.size(); ++k) {
    double rate=0;
    s.forDummies(2, [&] (size_t i, size_t j) {rate+=calculateRate<1>(liC[k].rate,0.,s.slice(s.psi.dataView,2,i,j));});
    CHECK(std::abs(calculateRate<3>(li[k].rate,0.,s.psi)-rate)<tol*rate);
  }

  double nC=0;
  for (size_t a=0; a<s.ext[0]; ++a) for (size_t b=0; b<s.ext[1]; ++b) for (size_t c=0; c<s.ext[2]; ++c) nC+=c*sqrAbs(s.psi(a,b,c));
  CHECK(std::abs(hana::at_c<0>(calculateExpectationValues<3>(ev,0.,LDO<StateVector,3>{s.psi.constView()})).value-nC)<tol*nC);

}


TEST_CASE("Broadcaster: what it returns doesn’t follow the leaf when that changes afterwards — #37", "[composite]")
{
  const ThreeSubsystems s;
  const auto liC{std::get<2>(mode::make(s.ext[2],0.,0.,0.,.7,.5,json::object{}))};

  Broadcaster<3,2> bC{s.ext};
  auto leaf{term(s.ext[2],1.)};
  auto lindblad{liC[0]};
  const auto lifted{bC(leaf)};
  const auto liftedLindblad{bC(lindblad)};
  const double rateBefore=calculateRate<3>(liftedLindblad.rate,0.,s.psi);

  leaf*=3.;
  lindblad.rate=TimeIndependentRate<1>{[] (StateVectorConstView<1>) {return 0.;}};

  auto dpsidt{s.zeros()}, expected{s.zeros()};
  lifted(0.,s.psi,dpsidt.mutableView(),0.);
  expectedHamiltonian(s,term(s.ext[2],1.),2,expected);
  CHECK(distance(dpsidt,expected)<tol);
  CHECK(calculateRate<3>(liftedLindblad.rate,0.,s.psi)==rateBefore);
}


TEST_CASE("Broadcaster in a system of three subsystems: the rate and the jump of a Lindblad of one of them — #35", "[composite]")
{
  const ThreeSubsystems s;
  const auto liC{std::get<2>(mode::make(s.ext[2],0.,0.,0.,.7,.5,json::object{}))}; // photon loss and gain of mode C

  Broadcaster<3,2> bC{s.ext};
  const auto li{bC(liC)};

  for (size_t k=0; k<liC.size(); ++k) {
    CAPTURE(liC[k].label);

    double rate=0;
    auto jumped{copy(s.psi)}, expected{copy(s.psi)};
    s.forDummies(2, [&] (size_t i, size_t j) {
      rate+=calculateRate<1>(liC[k].rate,0.,s.slice(s.psi.dataView,2,i,j));
      applyJump<1>(liC[k].jump,0.,s.slice(std::span<dcomp>{expected.dataStorage()},2,i,j));
    });

    CHECK(std::abs(calculateRate<3>(li[k].rate,0.,s.psi)-rate)<tol*rate);

    applyJump<3>(li[k].jump,0.,jumped.mutableView());
    CHECK(distance(jumped,expected)<tol);
  }
}


TEST_CASE("Broadcaster nested in a Broadcaster: the Hamiltonian of a composite of two modes, lifted to three subsystems — #36", "[composite]")
{
  const ThreeSubsystems s;
  const auto hB{term(s.ext[1],1.)}, hC{term(s.ext[2],-.5)};

  // the composite of B and C, as a system of its own …
  Broadcaster<2,0> bB{{s.ext[1],s.ext[2]}};
  Broadcaster<2,1> bC{{s.ext[1],s.ext[2]}};
  const auto liftedB{bB(hB)};
  const auto liftedC{bC(hC)};
  const auto hBC{hana::make_tuple(liftedB,liftedC)};

  // … nested in the system of three: its Broadcasters now meet slices with the strides of the rank-3 state
  Broadcaster<3,1,2> bBC{s.ext};
  const auto h{bBC(hBC)};

  auto dpsidt{s.zeros()}, expected{s.zeros()};
  h(0.,s.psi,dpsidt.mutableView(),0.);
  expectedHamiltonian(s,hB,1,expected);
  expectedHamiltonian(s,hC,2,expected);
  CHECK(distance(dpsidt,expected)<tol);

  // the same Hamiltonian applied again (the offsets of the slices are kept between calls), and to a whole rank-2 state after the slices
  h(0.,s.psi,dpsidt.mutableView(),0.);
  for (dcomp& v : expected.dataStorage()) v*=2.;
  CHECK(distance(dpsidt,expected)<tol);

  MultiArray<dcomp,2> psi2{{s.ext[1],s.ext[2]},[] (size_t e) {std::vector<dcomp> res(e); for (size_t k=0; k<e; ++k) res[k]=dcomp{1.+k,-.5*k}; return res;}},
                      dpsidt2{psi2.extents,multiarray::zeroInit<dcomp>}, expected2{psi2.extents,multiarray::zeroInit<dcomp>};
  hana::at_c<0>(hBC)(0.,psi2,dpsidt2.mutableView(),0.); // the very functional that was called with the slices
  for (size_t j=0; j<s.ext[2]; ++j)
    hB(0., MultiArrayConstView<dcomp,1>{{s.ext[1]},{1},j*s.ext[1],psi2.dataView}, MultiArrayView<dcomp,1>{{s.ext[1]},{1},j*s.ext[1],std::span<dcomp>{expected2.dataStorage()}});
  CHECK(distance(dpsidt2,expected2)<tol);
}


TEST_CASE("Broadcaster nested in a Broadcaster: rate, jump and expectation values — #35, #36", "[composite]")
{
  const ThreeSubsystems s;
  const auto liC{std::get<2>(mode::make(s.ext[2],0.,0.,0.,.7,.5,json::object{}))};

  Broadcaster<2,0> bB{{s.ext[1],s.ext[2]}};
  Broadcaster<2,1> bC{{s.ext[1],s.ext[2]}};
  const auto liBC{bC(liC)};

  Broadcaster<3,1,2> bBC{s.ext};
  const auto li{bBC(liBC)};

  for (size_t k=0; k<liC.size(); ++k) {
    CAPTURE(liC[k].label);

    double rate=0;
    auto jumped{copy(s.psi)}, expected{copy(s.psi)};
    s.forDummies(2, [&] (size_t i, size_t j) {
      rate+=calculateRate<1>(liC[k].rate,0.,s.slice(s.psi.dataView,2,i,j));
      applyJump<1>(liC[k].jump,0.,s.slice(std::span<dcomp>{expected.dataStorage()},2,i,j));
    });

    CHECK(std::abs(calculateRate<3>(li[k].rate,0.,s.psi)-rate)<tol*rate);

    applyJump<3>(li[k].jump,0.,jumped.mutableView());
    CHECK(distance(jumped,expected)<tol);
  }

  // the photon numbers of the two modes, from the state vector and from the density operator |ψ⟩⟨ψ|
  const auto evB{bB(mode::expectationValues)};
  const auto evC{bC(mode::expectationValues)};
  const auto evBC{hana::make_tuple(evB,evC)};
  const auto ev{bBC(evBC)};

  double nB=0, nC=0;
  for (size_t a=0; a<s.ext[0]; ++a) for (size_t b=0; b<s.ext[1]; ++b) for (size_t c=0; c<s.ext[2]; ++c) {
    nB+=b*sqrAbs(s.psi(a,b,c)); nC+=c*sqrAbs(s.psi(a,b,c));
  }

  const auto fromPsi{calculateExpectationValues<3>(ev,0.,LDO<StateVector,3>{s.psi.constView()})};
  CHECK(std::abs(hana::at_c<0>(hana::at_c<0>(fromPsi)).value-nB)<tol*nB);
  CHECK(std::abs(hana::at_c<0>(hana::at_c<1>(fromPsi)).value-nC)<tol*nC);

  const MultiArray<dcomp,6> rho{concatenate(s.ext,s.ext),[&] (size_t e) {
    std::vector<dcomp> res(e); for (size_t k=0; k<e; ++k) res[k]=s.psi.dataView[k%s.dim]*std::conj(s.psi.dataView[k/s.dim]); return res;}};

  const auto fromRho{calculateExpectationValues<3>(ev,0.,LDO<DensityOperator,3>{rho.constView()})};
  CHECK(std::abs(hana::at_c<0>(hana::at_c<0>(fromRho)).value-nB)<tol*nB);
  CHECK(std::abs(hana::at_c<0>(hana::at_c<1>(fromRho)).value-nC)<tol*nC);
}


TEST_CASE("Broadcaster: the superoperator of a Lindblad of one subsystem, lifted directly and through a nested composite — #36", "[composite]")
{
  const ThreeSubsystems s;
  const auto liC{std::get<2>(mode::make(s.ext[2],0.,0.,0.,.7,.5,json::object{}))};

  const Extents<6> ext6{concatenate(s.ext,s.ext)}, strides6{multiarray::calculateStrides(ext6)};
  const MultiArray<dcomp,6> rho{ext6,[] (size_t e) {
    std::vector<dcomp> res(e); for (size_t k=0; k<e; ++k) res[k]=dcomp{std::cos(0.11*k),std::sin(0.23*k)}; return res;}};

  Broadcaster<3,2> flat{s.ext};
  const auto liFlat{flat(liC)};

  Broadcaster<2,1> bC{{s.ext[1],s.ext[2]}};
  const auto liBC{bC(liC)};
  Broadcaster<3,1,2> bBC{s.ext};
  const auto liNested{bBC(liBC)};

  for (size_t k=0; k<liC.size(); ++k) {
    CAPTURE(liC[k].label);

    // the leaf superoperator on every block (a,b;a′,b′) of ρ, a matrix in the indices of mode C
    MultiArray<dcomp,6> expected{ext6,multiarray::zeroInit<dcomp>};
    for (size_t a=0; a<s.ext[0]; ++a) for (size_t b=0; b<s.ext[1]; ++b) for (size_t ap=0; ap<s.ext[0]; ++ap) for (size_t bp=0; bp<s.ext[1]; ++bp) {
      const size_t o=a*strides6[0]+b*strides6[1]+ap*strides6[3]+bp*strides6[4];
      MultiArrayView<dcomp,2> block{{s.ext[2],s.ext[2]},{strides6[2],strides6[5]},o,std::span<dcomp>{expected.dataStorage()}};
      applySuperoperator<1>(liC[k].superoperator,0.,MultiArrayConstView<dcomp,2>{{s.ext[2],s.ext[2]},{strides6[2],strides6[5]},o,rho.dataView},block);
    }

    for (const auto* li : {&liFlat,&liNested}) {
      MultiArray<dcomp,6> drhodt{ext6,multiarray::zeroInit<dcomp>};
      auto view{drhodt.mutableView()};
      applySuperoperator<3>((*li)[k].superoperator,0.,rho.constView(),view);
      CHECK(distance(drhodt,expected)<tol);
    }
  }
}

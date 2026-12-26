// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The multilevel system (#101): its lists of transitions as parameters that are given at run time, its operators
// against dense matrices, what it streams, and what it refuses.
#include "JaynesCummings.h"
#include "MultiLevel.h"

#include <catch2/catch_test_macros.hpp>

#include <sstream>

using namespace cppqedutils; using namespace quantumdata; using namespace quantumdynamics;
using multilevel::Transition, multilevel::Transitions, multilevel::PerLevel;

namespace {

constexpr double tol = 1e-14;

/// What a parameter of type T is read as, the way the option parser reads it: whole, or not at all
template <typename T>
std::optional<T> read(const std::string& text)
{
  std::istringstream is{text};
  T res{};
  is>>res;
  if (is.fail()) return std::nullopt;
  REQUIRE(is.eof()); // nothing is left for a second value
  return res;
}

template <typename T>
std::string written(const T& t) {std::ostringstream os; os<<t; return os.str();}

/// The oracle: probe with unit vectors
CMatrix densify(const quantumoperator::MultiDiagonal<1>& md, size_t dim)
{
  CMatrix res{CMatrix::Zero(dim,dim)};
  for (size_t k=0; k<dim; ++k) {
    StateVector<1> psi{{dim},multiarray::zeroInit<dcomp>}, dpsidt{{dim},multiarray::zeroInit<dcomp>};
    psi(k)=1.;
    md(0.,psi,dpsidt.mutableView());
    for (size_t i=0; i<dim; ++i) res(i,k)=dpsidt(i);
  }
  return res;
}

/// |i⟩⟨j|
CMatrix ketBra(size_t dim, size_t i, size_t j) {CMatrix res{CMatrix::Zero(dim,dim)}; res(i,j)=1.; return res;}

} // anonymous


TEST_CASE("MultiLevel: lists of transitions and values for each level as parameters, read whole and written back — #101", "[multilevel][pars]")
{
  SECTION("transitions") {
    const auto drives{read<Transitions<dcomp>>("(0,2,(6,5)),(1,2,(-3,2))")};
    REQUIRE(drives);
    CHECK(*drives==Transitions<dcomp>{{0,2,{6.,5.}},{1,2,{-3.,2.}}});
    CHECK(written(*drives)=="(0,2,(6,5)),(1,2,(-3,2))");

    // without commas between them, with spaces, with a real value for a complex one
    CHECK(read<Transitions<double>>("(0,2,1.5)(1,2,.25)")==Transitions<double>{{0,2,1.5},{1,2,.25}});
    CHECK(read<Transitions<double>>(" ( 0 , 2 , 1.5 ) , (1,2,0.25) ")==Transitions<double>{{0,2,1.5},{1,2,.25}});
    CHECK(read<Transitions<dcomp>>("(3,1,2)")==Transitions<dcomp>{{3,1,{2.,0.}}});

    // no transition at all has a name, since an option cannot be given an empty value
    CHECK(read<Transitions<double>>("none")==Transitions<double>{});
    CHECK(written(Transitions<dcomp>{})=="none");
    CHECK(read<Transitions<dcomp>>(written(Transitions<dcomp>{{0,1,{.5,-1.}}}))==Transitions<dcomp>{{0,1,{.5,-1.}}});

    for (const char* malformed : {"(0,2,1.5", "(0,2)", "0,2,1.5", "(0,2,1.5),", "(0,2,1.5) x", "(a,2,1.5)", "(0,-1,1.5)", "(0,2,1.5))", "nonsense", "none (0,2,1.5)", "(0,2,1.5),,(1,2,1)"}) {
      CAPTURE(malformed);
      CHECK_FALSE(read<Transitions<double>>(malformed));
    }

    // what cannot be read leaves the parameter as it was
    Transitions<double> kept{{0,1,2.}};
    std::istringstream is{"(0,2,1.5),(1,2"};
    is>>kept;
    CHECK(is.fail());
    CHECK(kept==Transitions<double>{{0,1,2.}});
  }

  SECTION("a value for each level") {
    const auto deltas{read<PerLevel<double,3>>("0,0,-1e3")};
    REQUIRE(deltas);
    CHECK((*deltas)[2]==-1000.);
    CHECK(written(*deltas)=="0,0,-1000");

    const auto amplitudes{read<PerLevel<dcomp,3>>("1,(0,1), 0")};
    REQUIRE(amplitudes);
    CHECK((*amplitudes)[1]==dcomp{0.,1.});

    // as many as there are levels, no fewer and no more
    for (const char* malformed : {"0,0", "0,0,1,2", "0,0,", "0 0 1", "0,0,x"}) {
      CAPTURE(malformed);
      CHECK_FALSE(read<PerLevel<double,3>>(malformed));
    }
  }

  SECTION("through the option parser, and into the description of the system") {
    auto op=optionParser();
    multilevel::Pars<3> p{op,"A"};

    // the defaults: no detuning, no drive, no decay, and the lowest level
    CHECK(p.etas.empty()); CHECK(p.gammas.empty()); CHECK(p.init[0]==1.); CHECK(p.init[1]==0.); CHECK(p.deltas[2]==0.);

    const char* const argv[]{"test","--deltasA","0,0,-1000","--etasA","(0,2,(6,5)),(1,2,(-3,2))","--gammasA","(0,2,.01)(1,2,.005)","--gamma_parallelA","0,.05,.1","--initA","0,(0,1),0","--pictureA","UIP"};
    parse(op,std::size(argv),argv);

    CHECK(p.deltas[2]==-1000.);
    CHECK(p.etas==Transitions<dcomp>{{0,2,{6.,5.}},{1,2,{-3.,2.}}});
    CHECK(p.gammas==Transitions<double>{{0,2,.01},{1,2,.005}});
    CHECK(p.gamma_parallel[2]==.1);
    CHECK(p.init[1]==dcomp{0.,1.});

    // the initial condition is not part of the description
    CHECK(json::serialize(p.jsonize())==R"({"######":"MultiLevel","deltas":[0E0,0E0,-1E3],"etas":[[0,2,[6E0,5E0]],[1,2,[-3E0,2E0]]],"gammas":[[0,2,1E-2],[1,2,5E-3]],"gamma_parallel":[0E0,5E-2,1E-1],"picture":"UIP"})");

    const auto [levels,ha,li,ev,ex,descr]=multilevel::make(p);
    CHECK(levels==3);
    REQUIRE(li.size()==4); // the two decays, and the phase flips of the two levels that dephase
    CHECK(li[2].label=="phase flip 1");
    CHECK(ex.spectrum.size()==3);
    CHECK(multilevel::init(p).extents[0]==3);
  }

  SECTION("a list that cannot be read stops the parsing") {
    auto op=optionParser();
    multilevel::Pars<3> p{op};
    const char* const argv[]{"test","--etas","(0,2,(6,5)"};
    CHECK_THROWS(parse(op,std::size(argv),argv));
  }
}


TEST_CASE("MultiLevel: σ_ij = |i⟩⟨j|, and the Hamiltonian from the detunings, drives and decays, against dense matrices — #101", "[multilevel][operators]")
{
  const size_t levels=5;
  for (size_t i=0; i<levels; ++i) for (size_t j=0; j<levels; ++j) {
    CAPTURE(i,j);
    CHECK((densify(multilevel::sigma(levels,i,j),levels)-ketBra(levels,i,j)).norm()<tol);
  }

  // drives between neighbouring levels and far ones, written from either side; decays in both directions, two from
  // the same level, two with the same offset (which share a diagonal); and three levels that dephase
  const std::vector<double> deltas{0.,.7,-1.3,2.1,-.4}, dephasing{0.,.05,.15,0.,.1};
  const Transitions<dcomp> drives{{0,2,{.6,-.3}},{3,1,{-.2,.9}},{3,4,{.5,.5}},{1,2,{.1,.8}}};
  const Transitions<double> decays{{0,2,.4},{1,2,.3},{4,3,.25},{1,3,.2}};

  CMatrix H{CMatrix::Zero(levels,levels)}, halfSumJdaggerJ{CMatrix::Zero(levels,levels)};
  for (size_t k=0; k<levels; ++k) H(k,k)=-deltas[k];
  for (const auto& [i,j,eta] : drives) H+=1i*(eta*ketBra(levels,j,i)-std::conj(eta)*ketBra(levels,i,j));
  for (const auto& [i,j,gamma] : decays) halfSumJdaggerJ+=gamma*ketBra(levels,j,j); // J = √(2γ)|i⟩⟨j|
  for (double gamma : dephasing) halfSumJdaggerJ+=gamma*CMatrix::Identity(levels,levels); // J = √(2γ)(1 − 2|i⟩⟨i|), whose square is 2γ

  CHECK((H-H.adjoint()).norm()<tol);
  CHECK((densify(multilevel::hamiltonian(deltas,drives,decays,dephasing),levels)-(-1i*H-halfSumJdaggerJ)).norm()<tol);
}


TEST_CASE("MultiLevel: the populations of the levels are streamed, each under the number of its level — #101", "[multilevel]")
{
  constexpr size_t N=12; // two digits in the labels of the last levels
  StateVector<1> psi({N},multiarray::zeroInit<dcomp>);
  for (size_t k=0; k<N; ++k) psi(k)=std::polar(1./(1.+k),.4*k*k);
  renorm(psi);

  const auto tdp{multilevel::expectationValues<N>(LDO<StateVector,1>{psi.constView()})};
  static_assert(temporal_data_point<std::decay_t<decltype(tdp)>>);
  CHECK(size_t(hana::size(tdp))==N);

  const json::array labels=jsonizeTDP_labels(tdp);
  CHECK(labels[0].as_string()=="population0");
  CHECK(labels[9].as_string()=="population9");
  CHECK(labels[10].as_string()=="population10");
  CHECK(labels[11].as_string()=="population11");

  double sum=0; size_t k=0;
  hana::for_each(tdp,[&] (const auto& v) {CHECK(std::abs(v.value-sqrAbs(psi(k)))<tol); sum+=v.value; ++k;});
  CHECK(std::abs(sum-1.)<tol);

  // of a density operator as well
  const DensityOperator<1> rho{psi};
  const auto fromRho{multilevel::expectationValues<N>(LDO<DensityOperator,1>{rho.constView()})};
  CHECK(std::abs(hana::at_c<3>(fromRho).value-sqrAbs(psi(3)))<tol);
}


TEST_CASE("MultiLevel: a transition that names a level the system doesn’t have, and a decay of negative rate, are refused — #101", "[multilevel]")
{
  const PerLevel<double,3> deltas{};

  CHECK_THROWS_AS(multilevel::make<3>(deltas,{{0,3,{1.,0.}}},{},json::object{}),std::out_of_range);
  CHECK_THROWS_AS(multilevel::make<3>(deltas,{},{{3,0,1.}},json::object{}),std::out_of_range);
  CHECK_THROWS_AS(multilevel::make<3>(deltas,{},{{0,3,0.}},json::object{}),std::out_of_range); // also with a rate of zero
  CHECK_THROWS_AS(multilevel::make<3>(deltas,{{1,1,{1.,0.}}},{},json::object{}),std::invalid_argument); // a drive needs two levels
  CHECK_THROWS_AS(multilevel::make<3>(deltas,{},{{0,2,-1.}},json::object{}),std::invalid_argument);
  CHECK_THROWS_AS(multilevel::sigma(3,0,3),std::out_of_range);
  CHECK_THROWS_AS(multilevel::level(3,3),std::out_of_range);

  // a decay of zero rate is no jump, and a drive of zero strength no term
  const auto [levels,ha,li,ev,ex,descr]=multilevel::make<3>(deltas,{{0,2,{0.,0.}}},{{0,2,0.},{1,2,.5}},json::object{},Picture::schrödinger);
  CHECK(li.size()==1);
  CHECK(li[0].label=="decay 2->1");

  // a decay needs two levels: the dephasing of a level is a phase flip, with a rate for each level
  CHECK_THROWS_AS(multilevel::decay(3,{1,1,.5}),std::invalid_argument);
  CHECK(multilevel::phaseFlip(3,1,.5).label=="phase flip 1");
  CHECK_THROWS_AS(multilevel::phaseFlip(3,3,.5),std::out_of_range);
  CHECK_THROWS_AS(multilevel::make<3>(deltas,{},{},{{0.,-.1,0.}},json::object{}),std::invalid_argument);
  CHECK_THROWS_AS(multilevel::liouvillian(3,{},{.1,.2}),std::invalid_argument); // a value for each level

  // the coupling to a mode checks its pairs of levels the same way, and the propagator it is given
  const auto [cutoff,haM,liM,evM,exM,descrM]=mode::make(4,0.,0.,0.,1.,0.,json::object{});
  CHECK_THROWS_AS(jaynescummings::hamiltonian(3,cutoff,{{0,3,{1.,0.}}},ex,exM),std::out_of_range);
  CHECK_THROWS_AS(jaynescummings::hamiltonian(3,cutoff,{{2,2,{1.,0.}}},ex,exM),std::invalid_argument);
  CHECK_THROWS_AS(jaynescummings::hamiltonian(4,cutoff,{{0,2,{1.,0.}}},UnaryDiagonalPropagator{Spectrum(3)},exM),std::runtime_error);
}

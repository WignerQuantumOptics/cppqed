// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// What a continued run relies on: a log that comes back from the state file as it went in (#95),
// and stream instants that are the multiples of Dt (#96). And autostop (#60): when two streamed lines agree, when a
// run stops by itself, and that it doesn’t take an oscillation for a steady state.
#include "Trajectory.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <sstream>

using namespace cppqedutils;

namespace {

/// A trajectory with a closed form, as plain as the concepts allow: x relaxes to 1 at the rate 1, z turns around while its radius relaxes to 2
struct Relaxation
{
  double time=0.;

  friend double getTime(const Relaxation& r) {return r.time;}
  friend double getDtDid(const Relaxation&) {return 0.;}
  friend LogTree logIntro(const Relaxation&) {return {};}
  friend LogTree logOutro(const Relaxation&) {return {};}
  friend LogTree advance(Relaxation& r, double deltaT) {r.time+=deltaT; return {};}

  friend auto temporalDataPoint(const Relaxation& r)
  {
    const double decayed=std::exp(-r.time);
    return hana::make_tuple(slv<"x">(1.-decayed),hana::make_tuple(slv<"z">(std::polar(2.+decayed,3.*decayed))));
  }

  friend iarchive& readFromArrayOnlyArchive(Relaxation& r, iarchive& iar) {return iar & r.time;}

  template <typename Archive>
  friend Archive& stateIO(Relaxation& r, Archive& ar) {return ar & r.time;}
};

using Line=decltype(temporalDataPoint(Relaxation{}));

Line lineAt(double t) {return temporalDataPoint(Relaxation{t});}

} // anonymous

template <>
struct cppqedutils::trajectory::MakeSerializationMetadata<Relaxation>
{
  static auto _() {return SerializationMetadata{"double","Relaxation",1};}
};

TEST_CASE("LogTree: the doubles of a log come back from an archive bit for bit — #95", "[trajectory]")
{
  // the jump time of the issue, and a thousand more doubles with all their digits in use
  json::array times{1.0304782648572821};
  for (size_t k=1; k<=1000; ++k) times.push_back(std::sqrt(double(k))*1.0304782648572821);
  LogTree log{{"Jump trajectory",times},{"maxDev",1./3.}}, back;

  std::ostringstream oss(std::ios_base::binary);
  {
    oarchive oar(oss);
    oar & log;
  }
  std::istringstream iss(oss.str(),std::ios_base::binary);
  {
    iarchive iar(iss);
    iar & back;
  }

  size_t changed=0;
  for (size_t k=0; k<times.size(); ++k) changed+=( back.at("Jump trajectory").as_array()[k].as_double()!=times[k].as_double() );
  CHECK(changed==0);
  CHECK(back.at("maxDev").as_double()==1./3.);
}


TEST_CASE("The multiples of Dt: a time within rounding of one counts as that one — #96", "[trajectory]")
{
  using trajectory::gridIndex, trajectory::onGrid;

  CHECK(gridIndex(0.,.1)==0);
  CHECK(gridIndex(.25,.1)==2);     CHECK(!onGrid(.25,.1));
  CHECK(gridIndex(.3,.1)==3);      CHECK(onGrid(.3,.1));           // 3·0.1 is 0.30000000000000004 in floating point
  CHECK(gridIndex(3*.1,.1)==3);
  CHECK(gridIndex(.9999999999999999,.1)==10);                      // ten times 0.1 added up
  CHECK(gridIndex(1.-1e-6,.1)==9); CHECK(!onGrid(1.-1e-6,.1));

  // every multiple, calculated as k·Dt, is found again, also far out and for a Dt that is no round number
  for (double Dt : {.1,.3,1e-3,7.,1./3.}) {
    size_t missed=0;
    for (long k=0; k<=1000000; k+=(k<1000 ? 1 : 997)) missed+=( gridIndex(k*Dt,Dt)!=k || !onGrid(k*Dt,Dt) );
    CAPTURE(Dt);
    CHECK(missed==0);
  }
}


TEST_CASE("Streamed lines agree if each of their values does, a complex one as a complex number — #60", "[trajectory][autostop]")
{
  using Nested=hana::tuple<slv_ns::_<"n",double>,hana::tuple<slv_ns::_<"a",dcomp>,slv_ns::_<"p",double>>>;
  const auto line = [] (double n, dcomp a, double p) {return Nested{slv<"n">(n),hana::make_tuple(slv<"a">(a),slv<"p">(p))};};

  const Nested reference{line(2.,{1.,0.},.5)};

  CHECK( agreeTDP(reference,reference,0.,0.));
  CHECK( agreeTDP(reference,line(2.+1e-7,{1.,0.},.5),1e-6,0.));
  CHECK(!agreeTDP(reference,line(2.+1e-5,{1.,0.},.5),1e-6,0.));
  // a value deep in the nesting counts as any other
  CHECK(!agreeTDP(reference,line(2.,{1.,0.},.5+1e-5),1e-6,0.));
  CHECK(!agreeTDP(reference,line(2.,{1.+1e-5,0.},.5),1e-6,0.));

  // The imaginary part of ⟨a⟩ is zero up to noise here. Part by part it would never agree in relative terms;
  // as a part of a complex number of size 1 it doesn’t matter
  CHECK( agreeTDP(reference,line(2.,{1.,3e-9},.5),1e-6,0.));
  CHECK( agreeTDP(line(2.,{1.,-2e-9},.5),line(2.,{1.,3e-9},.5),1e-6,0.));
  CHECK(!agreeTDP(reference,line(2.,{1.,3e-5},.5),1e-6,0.));

  // the absolute tolerance is for values around zero
  CHECK(!agreeTDP(line(1e-14,{1.,0.},0.),line(-3e-14,{1.,0.},2e-14),1e-6,0.));
  CHECK( agreeTDP(line(1e-14,{1.,0.},0.),line(-3e-14,{1.,0.},2e-14),1e-6,1e-12));

  // a value that is not a number agrees with nothing, so it never stops a run
  const double nan=std::numeric_limits<double>::quiet_NaN();
  CHECK(!agreeTDP(line(nan,{1.,0.},.5),line(nan,{1.,0.},.5),1e-6,1e-12));
}


TEST_CASE("Autostop: the run stops at the first line that agrees with each of the N lines before it — #60", "[trajectory][autostop]")
{
  const double Dt=.5, epsRel=1e-4;
  const unsigned repetition=3;

  // the rule, from its definition
  size_t expected=repetition;
  const auto reached = [&] (size_t k) {
    for (size_t earlier=k-repetition; earlier<k; ++earlier) if (!agreeTDP(lineAt(earlier*Dt),lineAt(k*Dt),epsRel,0.)) return false;
    return true;
  };
  while (!reached(expected)) ++expected;
  REQUIRE(expected>10); REQUIRE(expected<40);
  // … which here means that the line three intervals back is within the tolerance, and the one before the stop was not yet
  CHECK( agreeTDP(lineAt((expected-3)*Dt),lineAt(expected*Dt),epsRel,0.));
  CHECK(!agreeTDP(lineAt((expected-4)*Dt),lineAt((expected-1)*Dt),epsRel,0.));

  // the handler alone
  {
    trajectory::AutostopHandlerGeneric<Line> handler{epsRel,0.,repetition};
    size_t k=0;
    for (; k<100; ++k) {
      try {handler(lineAt(k*Dt));} catch (const trajectory::StoppingCriterionReachedException&) {break;}
    }
    CHECK(k==expected);
  }

  // through run(), without an observer: the parameters of the run make the handler
  auto op=optionParser();
  trajectory::Pars<> p{op};
  p.dc=0; p.Dt=Dt; p.T=100.; p.autoStopEpsilonRel=epsRel; p.autoStopEpsilonAbs=0.; p.autoStopRepetition=repetition;
  {
    Relaxation r;
    const auto stream{run(r,p,false,true)};
    CHECK(stream.size()==expected+1);
    CHECK(getTime(r)==expected*Dt);
    CHECK(std::get<0>(stream.back())==expected*Dt);
  }

  // no repetition asked for: the run goes to its end
  p.autoStopRepetition=0;
  {
    Relaxation r;
    CHECK(run(r,p,false,true).size()==201);
    CHECK(getTime(r)==100.);
  }

  // an observer takes the place of autostop: it sees every line, and the run goes to its end
  p.autoStopRepetition=repetition; p.T=20.;
  {
    Relaxation r;
    size_t seen=0;
    double last=0;
    run(r,p,[&] (const Line& line) {++seen; last=hana::at_c<0>(line).value;},false,true);
    CHECK(seen==41);
    CHECK(last==1.-std::exp(-20.));
    CHECK(getTime(r)==20.);
  }
  {
    Relaxation r;
    run(r,p,trajectory::observerNoOp,false,true);
    CHECK(getTime(r)==20.);
  }

  // an observer can stop the run as autostop does
  {
    Relaxation r;
    run(r,p,[] (const Line& line) {if (hana::at_c<0>(line).value>.9) throw trajectory::StoppingCriterionReachedException{};},false,true);
    CHECK(getTime(r)==2.5); // 1 − e^{−2.5} = 0.918 is the first value above 0.9 at a multiple of 0.5
  }
}


TEST_CASE("Autostop: an oscillation is not taken for a steady state where it passes through its average — #60", "[trajectory][autostop]")
{
  using Line=hana::tuple<slv_ns::_<"x",double>>;
  constexpr unsigned period=8;

  // A value that oscillates with a period of 8 lines. The average of any 8 consecutive lines is 1, and every fourth
  // line is at 1 itself, to rounding: a rule that compares a line with the average of those before it stops there.
  const auto line = [] (size_t k) {return Line{slv<"x">(1.+std::sin(2*std::numbers::pi*k/period))};};

  for (unsigned repetition : {1u,2u,period,3*period}) {
    trajectory::AutostopHandlerGeneric<Line> handler{1e-6,1e-12,repetition};
    bool stopped=false;
    for (size_t k=0; k<1000 && !stopped; ++k) {
      try {handler(line(k));} catch (const trajectory::StoppingCriterionReachedException&) {stopped=true;}
    }
    CAPTURE(repetition);
    CHECK(!stopped);
  }

  // … and once the oscillation has died out, the run does stop
  const auto damped = [] (size_t k) {return Line{slv<"x">(1.+std::exp(-.05*k)*std::sin(2*std::numbers::pi*k/period))};};
  trajectory::AutostopHandlerGeneric<Line> handler{1e-6,1e-12,period};
  size_t k=0;
  for (; k<1000; ++k) {
    try {handler(damped(k));} catch (const trajectory::StoppingCriterionReachedException&) {break;}
  }
  CHECK(k>200); CHECK(k<400); // e^{−0.05k} is 1e-6 at k = 276
}

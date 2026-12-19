// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// What a continued run relies on: a log that comes back from the state file as it went in (#95),
// and stream instants that are the multiples of Dt (#96).
#include "Trajectory.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <sstream>

using namespace cppqedutils;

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

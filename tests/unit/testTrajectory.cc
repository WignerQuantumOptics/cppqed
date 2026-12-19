// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// What a continued run relies on: a log that comes back from the state file as it went in (#95).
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


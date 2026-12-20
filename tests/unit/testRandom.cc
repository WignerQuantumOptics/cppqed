// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The random number generators of the trajectories (#52): streams that are independent of each other, for pcg64 and
// for Xoshiro256++, and states that come back from an archive.
#include "Random.h"

#include "Archive.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <random>
#include <sstream>
#include <vector>

using namespace cppqedutils;

namespace {

constexpr size_t n=100000;

/// Numbers uniform in [0,1) from an engine
std::vector<double> draw(auto& engine, size_t howMany=n)
{
  std::uniform_real_distribution<double> uniform{};
  std::vector<double> res(howMany);
  for (double& v : res) v=uniform(engine);
  return res;
}

/// The correlation coefficient of x[i] and y[i+lag], with the mean ½ and the variance 1/12 of the uniform distribution
double correlation(const std::vector<double>& x, const std::vector<double>& y, long lag)
{
  double sum=0; size_t terms=0;
  for (long i=std::max(0l,-lag); i<long(x.size()) && i+lag<long(y.size()); ++i, ++terms) sum+=(x[i]-.5)*(y[i+lag]-.5);
  return 12*sum/terms;
}

/// The largest correlation of two sequences over lags of up to 8 either way, in units of the 1/√n expected of independent ones
double largestCorrelation(const std::vector<double>& x, const std::vector<double>& y)
{
  double res=0;
  for (long lag=-8; lag<=8; ++lag) res=std::max(res,std::abs(correlation(x,y,lag))*std::sqrt(double(x.size())));
  return res;
}

double mean(const std::vector<double>& x) {double sum=0; for (double v : x) sum+=v; return sum/x.size();}

/// An engine through an archive and back, after it has been used for a while
template <typename Engine>
bool continuesAfterArchive(Engine engine)
{
  draw(engine,1000);

  std::ostringstream oss(std::ios_base::binary);
  {
    oarchive oar(oss);
    oar & engine;
  }
  Engine restored{};
  std::istringstream iss(oss.str(),std::ios_base::binary);
  {
    iarchive iar(iss);
    iar & restored;
  }

  return draw(engine,1000)==draw(restored,1000);
}

} // anonymous


TEST_CASE("pcg64: a seed and a stream ordinal give one sequence, and other ordinals give sequences independent of it — #52", "[random]")
{
  using Engine=randomutils::EngineWithParameters<pcg64>;

  Engine first{1001,1}, again{1001,1}, second{1001,2}, third{1001,3}, otherSeed{1002,1};
  const auto x{draw(first.engine)}, y{draw(second.engine)}, z{draw(third.engine)}, w{draw(otherSeed.engine)};

  CHECK(x==draw(again.engine));
  CHECK(x!=y); CHECK(x!=w);

  // each stream is uniform: the mean of n numbers is ½ within 5 standard deviations …
  const double fiveSigma=5/std::sqrt(12.*n);
  CHECK(std::abs(mean(x)-.5)<fiveSigma); CHECK(std::abs(mean(y)-.5)<fiveSigma); CHECK(std::abs(mean(z)-.5)<fiveSigma);

  // … and the streams are uncorrelated, also when shifted against each other, while a stream is of course correlated with itself
  CHECK(largestCorrelation(x,y)<5); CHECK(largestCorrelation(y,z)<5); CHECK(largestCorrelation(x,z)<5); CHECK(largestCorrelation(x,w)<5);
  CHECK(std::abs(correlation(x,x,0)-1)<.05);
}


TEST_CASE("Xoshiro256++: jump() gives streams independent of each other — #52", "[random]")
{
  // the framework doesn’t yet make trajectories with this engine (#59); this is the property their streams will rest on
  using Engine=XoshiroCpp::Xoshiro256PlusPlus;

  Engine first{1001}, again{1001}, second{1001}, third{1001};
  second.jump(); third.jump(); third.jump();
  const auto x{draw(first)}, y{draw(second)}, z{draw(third)};

  CHECK(x==draw(again));
  CHECK(x!=y); CHECK(y!=z);

  const double fiveSigma=5/std::sqrt(12.*n);
  CHECK(std::abs(mean(x)-.5)<fiveSigma); CHECK(std::abs(mean(y)-.5)<fiveSigma); CHECK(std::abs(mean(z)-.5)<fiveSigma);

  CHECK(largestCorrelation(x,y)<5); CHECK(largestCorrelation(y,z)<5); CHECK(largestCorrelation(x,z)<5);
}


TEST_CASE("Random engines: the state comes back from an archive, and the sequence goes on as it would have — #52", "[random]")
{
  CHECK(continuesAfterArchive(pcg64{1001,7}));
  CHECK(continuesAfterArchive(std::mt19937_64{1001}));
  CHECK(continuesAfterArchive(XoshiroCpp::Xoshiro256PlusPlus{1001}));
}

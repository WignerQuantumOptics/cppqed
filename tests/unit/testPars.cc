// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The aggregates of parameters are bound to the option parser by the addresses of their members (#50).
#include "Mode.h"
#include "Qbit.h"
#include "QuantumJumpMonteCarlo.h"

#include "pcg_random.hpp"

#include <catch2/catch_test_macros.hpp>

#include <type_traits>

using namespace cppqedutils; using namespace quantumtrajectory;

namespace {

using TrajectoryPars=trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating,pcg64>>;

// A copy, or an object moved elsewhere, would be left behind by the parser and keep its defaults: neither is possible
template <typename P> constexpr bool bound = !std::is_copy_constructible_v<P> && !std::is_move_constructible_v<P> &&
                                             !std::is_copy_assignable_v<P> && !std::is_move_assignable_v<P> ;

static_assert(bound<mode::Pars>);
static_assert(bound<qbit::Pars>);
static_assert(bound<ode::Pars<>>);
static_assert(bound<randomutils::Pars<pcg64,ode::Pars<>>>);
static_assert(bound<TrajectoryPars>);

} // anonymous


TEST_CASE("Pars: parsing writes into the objects the options were registered from — #50", "[pars]")
{
  auto op=optionParser();
  TrajectoryPars pt{op};
  qbit::Pars pq{op,"q"};
  mode::Pars pm{op,"m"};

  CHECK(pm.cutoff==10); CHECK(pt.T==1.); CHECK(pq.gamma_m==10.); // the defaults

  const char* const argv[]{"test","--cutoffm","20","--T","5","--gamma_mq","0.5","--seed","7"};
  parse(op,std::size(argv),argv);

  CHECK(pm.cutoff==20); CHECK(pt.T==5.); CHECK(pq.gamma_m==.5); CHECK(pt.seed==7);
  CHECK(pm.jsonize().at("cutoff").to_number<size_t>()==20); // the JSON converters refer to the members, too
}

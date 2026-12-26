// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#ifndef CPPQEDCORE_UTILS_RANDOM_H_REENTRANT

#ifndef CPPQEDCORE_UTILS_RANDOM_H_INCLUDED
#define CPPQEDCORE_UTILS_RANDOM_H_INCLUDED

#include "Pars.h"

#include "pcg_random.hpp"
#include "XoshiroCpp.hpp"

#include <boost/serialization/string.hpp>
#include <boost/serialization/array.hpp>

#include <memory>
#include <optional>
#include <random>
#include <stdexcept>
#include <sstream>


namespace randomutils {

template<std::uniform_random_bit_generator Engine, typename BASE>
struct Pars;


template<typename Distribution,
         typename Engine,
         std::ranges::forward_range Array>
requires ( std::uniform_random_bit_generator<std::decay_t<Engine>> )
auto fill(Array&& a, Engine&& re, auto&&... dp)
{
  Distribution d{dp...};
  return std::ranges::generate(a, [ & ] {return d(re);} );
}


template<typename Distribution,
         std::uniform_random_bit_generator Engine,
         std::ranges::forward_range Array>
auto fill(Array&& a, unsigned long seed, auto&&... dp)
{
  return fill<Distribution>(a,Engine{seed},dp...);
}


template<std::uniform_random_bit_generator Engine>
constexpr auto EngineID_v = std::nullopt;

template<>
inline const std::string EngineID_v<std::mt19937_64> = "STD_MT19937_64";

template<>
inline const std::string EngineID_v<pcg64> = "PCG64";

template<>
inline const std::string EngineID_v<XoshiroCpp::Xoshiro256PlusPlus> = "Xoshiro256pp";


template<std::uniform_random_bit_generator RE>
struct EngineWithParameters
{
  using Engine = RE;

  EngineWithParameters(unsigned long s, unsigned long p) : engine{s,p}, seed{s}, prngStream{p} {}
  
  friend ::cppqedutils::LogTree logIntro(const EngineWithParameters& e)
  {
    return {{EngineID_v<Engine>,{{"seed",e.seed},{"streamOrdo",e.prngStream}}}};
  }

  Engine engine;
  const unsigned long seed, prngStream;

};


template<typename BASE>
struct Pars<pcg64,BASE> : BASE
{
  unsigned long seed, prngStream; ///< PCG64 generator seed and ordinal of independent stream

  /// The option parser keeps the addresses of the members: a copy would be left with its defaults (#50)
  Pars(const Pars&) = delete; Pars& operator=(const Pars&) = delete;

  Pars(popl::OptionParser& op) : BASE{op}
  {
    add(op,"Random number generator",
      ::parameters::_("prngStream","Ordinal of the run among those with independent random numbers (the tasks of a job array)",1,prngStream),
      ::parameters::_("seed","Random number generator seed",1001,seed)
      );
  }
};


/// The ordinal of the stream of random numbers that trajectory `i` of an ensemble of `nTraj` trajectories takes, in the run with the ordinal `prngStream` (#59)
/**
 * It is `prngStream·nTraj + i`. Runs with different ordinals and ensembles of the same size never share a stream, so the
 * tasks of a job array are numbered one after the other, with ensembles as with single trajectories. A single
 * trajectory is an ensemble of one (`nTraj` 0 or 1): its stream is `prngStream` itself.
 *
 * This is the one place where the ordinals of runs and trajectories become streams. A stream is the second argument of
 * the engine’s constructor, as pcg64 has it: for an engine with streams of another kind (Xoshiro256++, by `jump()`)
 * EngineWithParameters has to be extended first.
 */
constexpr unsigned long streamOrdinal(unsigned long prngStream, size_t nTraj, size_t i) {return prngStream*(nTraj ? nTraj : 1)+i;}


} // randomutils


namespace boost { namespace serialization {


template<typename Ar>
void load(Ar& ar, XoshiroCpp::Xoshiro256PlusPlus& xpp, unsigned) {
  XoshiroCpp::Xoshiro256PlusPlus::state_type state{};
  ar & state;
  xpp.deserialize(state);
}

template<typename Ar>
void save(Ar& ar, XoshiroCpp::Xoshiro256PlusPlus const& xpp, unsigned) {
  auto state{xpp.serialize()};
  ar & state;
}

template<typename Ar>
void serialize(Ar& ar, XoshiroCpp::Xoshiro256PlusPlus& xpp, unsigned version) {
  if (typename Ar::is_saving())
    save(ar, xpp, version);
  else
    load(ar, xpp, version);
}


#define CPPQEDCORE_UTILS_RANDOM_H_REENTRANT
#define CPPQEDCORE_UTILS_RANDOM_H_RANDOMENGINE std::mt19937_64
#define CPPQEDCORE_UTILS_RANDOM_H_STRING "mersenne_twister_engine state"

#include "Random.h"

#define CPPQEDCORE_UTILS_RANDOM_H_REENTRANT
#define CPPQEDCORE_UTILS_RANDOM_H_RANDOMENGINE pcg64
#define CPPQEDCORE_UTILS_RANDOM_H_STRING "pcg64 state"

#include "Random.h"
  
} } // boost::serialization

#endif // CPPQEDCORE_UTILS_RANDOM_H_INCLUDED


#else // CPPQEDCORE_UTILS_RANDOM_H_REENTRANT


template<typename Ar>
void load(Ar& ar, CPPQEDCORE_UTILS_RANDOM_H_RANDOMENGINE& randomEngine, unsigned) {
  std::string text;
  ar & text;
  std::istringstream iss(text);

  if (!(iss >> randomEngine))
    throw std::invalid_argument(CPPQEDCORE_UTILS_RANDOM_H_STRING);
}

template<typename Ar>
void save(Ar& ar, CPPQEDCORE_UTILS_RANDOM_H_RANDOMENGINE const& randomEngine, unsigned) {
  std::ostringstream oss;
  if (!(oss << randomEngine))
    throw std::invalid_argument(CPPQEDCORE_UTILS_RANDOM_H_STRING);
  std::string text = oss.str();
  ar & text;
}

template<typename Ar>
void serialize(Ar& ar, CPPQEDCORE_UTILS_RANDOM_H_RANDOMENGINE& randomEngine, unsigned version) {
  if (typename Ar::is_saving())
    save(ar, randomEngine, version);
  else
    load(ar, randomEngine, version);
}

#undef CPPQEDCORE_UTILS_RANDOM_H_STRING
#undef CPPQEDCORE_UTILS_RANDOM_H_RANDOMENGINE
#undef CPPQEDCORE_UTILS_RANDOM_H_REENTRANT

#endif // CPPQEDCORE_UTILS_RANDOM_H_REENTRANT

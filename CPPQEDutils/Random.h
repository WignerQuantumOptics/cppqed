// Copyright András Vukics 2006–2023. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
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


// template<>
// inline std::list<pcg64> independentPRNG_Streams<pcg64>(size_t n, pcg64::result_type seed, pcg64::result_type ordoStream)
// {
//   std::list<pcg64> res;
//   for (size_t i=0; i<n; ++i) res.emplace_back(seed,1001+ordoStream+i);
//   return res;
// }

template<typename BASE>
struct Pars<pcg64,BASE> : BASE
{
  unsigned long seed, prngStream; ///< PCG64 generator seed and ordinal of independent stream

  /// The option parser keeps the addresses of the members: a copy would be left with its defaults (#50)
  Pars(const Pars&) = delete; Pars& operator=(const Pars&) = delete;

  Pars(popl::OptionParser& op) : BASE{op}
  {
    add(op,"Random number generator",
      ::parameters::_("prngStream","Random number generator independent stream ordinal",1,prngStream),
      ::parameters::_("seed","Random number generator seed",1001,seed)
      );
  }
};


/// TODO: implement nextStream optionally from previousState
template<typename BASE>
pcg64 streamOfOrdo(const Pars<pcg64,BASE>& p/*, std::optional<EngineState> previousState = std::nullopt*/)
{
  return pcg64{p.seed,1001+p.prngStream};
}


template<typename BASE>
void incrementForNextStream(Pars<pcg64,BASE>& p) {++p.prngStream;}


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

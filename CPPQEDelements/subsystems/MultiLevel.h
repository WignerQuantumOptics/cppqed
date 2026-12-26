// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \file
/// A system of N levels with drives and decays between pairs of them: an atom or ion of any level scheme
/**
 * In the frame in which its drives don’t depend on time (cf. the Developer Guide), the Hamiltonian is
 *
 *     H = −Σ_k δ_k |k⟩⟨k| + i Σ_drives ( η |j⟩⟨i| − η* |i⟩⟨j| )
 *
 * and each decay is a jump operator √(2γ) |i⟩⟨j|. A level can dephase as well: a phase flip, the jump operator
 * √(2γ)(1 − 2|i⟩⟨i|). With two levels this is the qubit of Qbit.h: δ₀ = 0, a drive (0,1,η), a loss (0,1,γ₋),
 * a gain (1,0,γ₊), and its dephasing as the phase flip of level 1.
 *
 * - **The number of levels is a compile-time parameter**, `N` of `make`, `Pars` and `expectationValues`: it is what the
 *   level scheme is, and it is the dimension of an axis that can become a compile-time one (#65). What is streamed
 *   depends on it already: one population for each level.
 * - **Which pairs of levels are driven and which decay is given at run time**, as lists of transitions. (v2 had them
 *   as compile-time lists of types.) A pair that is not in a list costs nothing.
 */
#pragma once

#include "ExpectationValues.h"
#include "InteractionPicture.h"
#include "Liouvillian.h"

#include <multidiagonal/MultiDiagonal.h>

#include "Pars.h"

#include <array>
#include <istream>
#include <ostream>
#include <vector>


namespace multilevel {

using namespace ::quantumdynamics;
using MultiDiagonal = ::quantumoperator::MultiDiagonal<1> ;


/// A pair of levels with a value that belongs to it: a drive, a decay rate, a coupling
/**
 * The pair (i,j) stands for the operator σ_ij = |i⟩⟨j|, which takes level j to level i: a decay (i,j) goes from j to i,
 * and for a drive or a coupling i is the level that the transition is lowered to (for a qubit, (0,1)).
 *
 * As a parameter it is written `(i,j,value)`, a complex value as usual: `(0,2,(6,5))`.
 */
template <typename T>
struct Transition
{
  size_t i, j;
  T value;

  friend bool operator==(const Transition&, const Transition&) = default;
};

/// Transitions as a parameter: `(i,j,value),(i,j,value)…`, or `none`
template <typename T> using Transitions = std::vector<Transition<T>>;


/// A value for each of the N levels. As a parameter: `v0,v1,…`, exactly N of them
template <typename T, size_t N>
struct PerLevel : std::array<T,N> {};


namespace details {

/// The next character that is not white space, if it is `c`; otherwise the stream fails
inline std::istream& expect(std::istream& is, char c)
{
  char read;
  if (is>>read && read!=c) is.setstate(std::ios_base::failbit);
  return is;
}

/// Whether only white space is left; the stream is at its end afterwards, as the option parser expects of a value read whole
inline bool exhausted(std::istream& is)
{
  if (!is.eof()) is>>std::ws; // at the end already, this would count as a failed read
  return is.eof();
}

} // details


template <typename T>
std::istream& operator>>(std::istream& is, Transition<T>& t)
{
  long long i=0, j=0; // read as signed: an unsigned one would take −1 for a very large number
  T value{};
  details::expect(is,'(') >> i; details::expect(is,',') >> j; details::expect(is,',') >> value; details::expect(is,')');
  if (is && (i<0 || j<0)) is.setstate(std::ios_base::failbit);
  if (is) t={size_t(i),size_t(j),value};
  return is;
}

template <typename T>
std::ostream& operator<<(std::ostream& os, const Transition<T>& t) {return os<<'('<<t.i<<','<<t.j<<','<<t.value<<')';}


/// Reads the whole of the stream: a parameter is one list
template <typename T>
std::istream& operator>>(std::istream& is, Transitions<T>& ts)
{
  Transitions<T> res;
  std::string word;
  if ((is>>std::ws).peek()=='n') { // none
    if (is>>word && word!="none") is.setstate(std::ios_base::failbit);
  }
  else for (bool first=true; is && !details::exhausted(is); first=false) {
    if (!first && is.peek()==',') is.get();
    Transition<T> t;
    if (is>>t) res.push_back(t);
  }
  if (!is.fail()) {
    if (details::exhausted(is)) {ts=std::move(res); is.clear(std::ios_base::eofbit);}
    else is.setstate(std::ios_base::failbit);
  }
  return is;
}

template <typename T>
std::ostream& operator<<(std::ostream& os, const Transitions<T>& ts)
{
  if (ts.empty()) return os<<"none";
  for (size_t k=0; k<ts.size(); ++k) os<<(k ? "," : "")<<ts[k];
  return os;
}


/// Reads the whole of the stream, which has to hold N values
template <typename T, size_t N>
std::istream& operator>>(std::istream& is, PerLevel<T,N>& p)
{
  PerLevel<T,N> res{};
  for (size_t k=0; k<N && is; ++k) {
    if (k) details::expect(is,',');
    is>>res[k];
  }
  if (!is.fail()) {
    if (details::exhausted(is)) {p=res; is.clear(std::ios_base::eofbit);}
    else is.setstate(std::ios_base::failbit);
  }
  return is;
}

template <typename T, size_t N>
std::ostream& operator<<(std::ostream& os, const PerLevel<T,N>& p)
{
  for (size_t k=0; k<N; ++k) os<<(k ? "," : "")<<p[k];
  return os;
}


/// In the description of a system: [i,j,value]
template <typename T>
void tag_invoke(json::value_from_tag, json::value& jv, const Transition<T>& t) {jv=json::array{t.i,t.j,json::value_from(t.value)};}

template <typename T, size_t N>
void tag_invoke(json::value_from_tag, json::value& jv, const PerLevel<T,N>& p)
{
  json::array res;
  for (const T& v : p) res.push_back(json::value_from(v));
  jv=std::move(res);
}


/// σ_ij = |i⟩⟨j| in a system of `levels` levels: a single diagonal with a single element
MultiDiagonal sigma(size_t levels, size_t i, size_t j);


/// The non-Hermitian Hamiltonian as H/i: −z_k on level k, and η|j⟩⟨i| − η*|i⟩⟨j| for each drive (i,j,η)
/** Throws if a drive names a level that doesn’t exist, or the same level twice. */
MultiDiagonal hamiltonian(const std::vector<dcomp>& z, const Transitions<dcomp>& drives);

/// The same from the detunings, the decays and the dephasing: z_k = −iδ_k + Σ γ of the decays that leave level k + Σ γ of all the phase flips
/**
 * This is the full ½ΣJ†J of the jump operators, which the integrating quantum-jump algorithm relies on
 * (d‖ψ‖²/dt = −Σ‖Jψ‖², #32): a decay (i,j,γ) has J†J = 2γ|j⟩⟨j|, and a phase flip of the rate γ has J†J = 2γ on
 * every level. `dephasing` has a value for each level, or is empty.
 */
MultiDiagonal hamiltonian(const std::vector<double>& deltas, const Transitions<dcomp>& drives, const Transitions<double>& decays,
                          const std::vector<double>& dephasing={});


/// The jump √(2γ)|i⟩⟨j| of the decay (i,j,γ) from level j to level i
/** Throws for a level that doesn’t exist, for i = j (the dephasing of a level is `phaseFlip`), and for a negative rate. */
Lindblad<1> decay(size_t levels, Transition<double> t);

/// The dephasing of level i as v2 had it: the jump √(2γ)(1 − 2|i⟩⟨i|), which flips the sign of the level’s amplitude
/**
 * It leaves every population as it is, on each trajectory, and takes the coherence between level i and any other
 * level to zero at the rate 4γ. Its rate, 2γ‖ψ‖², doesn’t depend on the state. (The jump √(8γ)|i⟩⟨i| would give the
 * same master equation, but a trajectory that a jump takes to level i for good.)
 */
Lindblad<1> phaseFlip(size_t levels, size_t i, double gamma);

/// One Lindblad for each decay, then one for each phase flip, of those with a nonzero rate
/** `dephasing` has the rate of the phase flip of each level, or is empty. Throws as `decay` and `phaseFlip` do. */
Liouvillian<1> liouvillian(size_t levels, const Transitions<double>& decays, const std::vector<double>& dephasing={});


namespace details {

/// "population" followed by the number of the level, as the label of a streamed value
template <size_t K>
inline constexpr auto populationLabel = [] {
  constexpr size_t digits = K<10 ? 1 : K<100 ? 2 : K<1000 ? 3 : 4;
  static_assert(K<10000);
  char chars[10+digits+1]{"population"};
  for (size_t d=0, k=K; d<digits; ++d, k/=10) chars[10+digits-1-d]=char('0'+k%10);
  return ::cppqedutils::slv_ns::fs<10+digits>{chars};
} ();

} // details


/// The population of each of the N levels
template <size_t N>
inline constexpr auto expectationValues = [] (lazy_density_operator<1> auto rho)
{
  return [&] <size_t... K> (std::index_sequence<K...>) {
    return hana::make_tuple( slv<details::populationLabel<K>>(double(_(rho,K)))... );
  } (std::make_index_sequence<N>{});
};


/// Returns (number of levels, Hamiltonian, Liouvillian, expectation values, exact propagator, description)
/**
 * The Hamiltonian is that of `hamiltonian` above, split for the picture (cf. quantumdynamics::inPicture): in the
 * interaction picture the exact propagator takes the detunings and the decay of each level, and the ODE is left with
 * the drives; in its unitary part, the detunings. The spectrum of the levels has no regularity, so each drive gets a
 * frequency of its own.
 */
template <size_t N>
auto make(const PerLevel<double,N>& deltas, const Transitions<dcomp>& drives, const Transitions<double>& decays, const PerLevel<double,N>& dephasing,
          json::object descr, Picture picture=Picture::interaction)
{
  const std::vector<double> flips(dephasing.begin(),dephasing.end());
  auto [ha,ex]=inPicture(hamiltonian(std::vector<double>(deltas.begin(),deltas.end()),drives,decays,flips),picture);

  return std::make_tuple( N, std::move(ha), liouvillian(N,decays,flips), expectationValues<N>, std::move(ex), std::move(descr) );
}

/// Without dephasing
template <size_t N>
auto make(const PerLevel<double,N>& deltas, const Transitions<dcomp>& drives, const Transitions<double>& decays, json::object descr, Picture picture=Picture::interaction)
{
  return make<N>(deltas,drives,decays,PerLevel<double,N>{},std::move(descr),picture);
}


template <size_t N>
struct Pars : ::parameters::JSONizable
{
  PerLevel<double,N> deltas, gamma_parallel;
  Transitions<dcomp> etas;
  Transitions<double> gammas;
  PerLevel<dcomp,N> init;
  std::string picture;

  /// `defaultPicture` is the default of the option `--picture`: `IP` suits a trajectory, `UIP` the master equation (benchmarks/picture)
  Pars(popl::OptionParser& op, std::string mod="", std::string defaultPicture="IP")
  {
    using namespace ::parameters;
    PerLevel<dcomp,N> lowest{}; lowest[0]=1.;
    add(mod,op,tjc,"MultiLevel",
      _("deltas","detuning of each level: d0,d1,...",PerLevel<double,N>{},deltas),
      _("etas","drives: (i,j,eta),... for H = i(eta|j><i| - h.c.), or none",Transitions<dcomp>{},etas),
      _("gammas","decays: (i,j,gamma),... for the jump sqrt(2 gamma)|i><j| from level j to level i, or none",Transitions<double>{},gammas),
      _("gamma_parallel","dephasing of each level, as a phase flip: g0,g1,...",PerLevel<double,N>{},gamma_parallel),
      _("picture","what the exact propagator takes: IP (detunings and decay), UIP (detunings) or Sch (nothing)",defaultPicture,picture),
      _("init","initial amplitude of each level: c0,c1,... (normalized by the trajectory)",lowest,init,noJSON));
  }

};


template <size_t N>
auto make(const Pars<N>& p)
{
  return make<N>(p.deltas,p.etas,p.gammas,p.gamma_parallel,p.jsonize(),parsePicture(p.picture));
}


/// The state with the given amplitudes of the levels, as they are: the trajectories normalize their initial state
StateVector<1> init(const std::vector<dcomp>& amplitudes);

template <size_t N>
StateVector<1> init(const Pars<N>& p) {return init(std::vector<dcomp>(p.init.begin(),p.init.end()));}

/// Level k of a system of `levels` levels
StateVector<1> level(size_t k, size_t levels);

} // multilevel

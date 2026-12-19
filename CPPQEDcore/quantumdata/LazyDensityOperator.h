// Copyright András Vukics 2006–2023. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \briefFileDefault
#pragma once

#include "DensityOperator.h"

#include "SliceIterator.h"

namespace quantumdata {


template <template<size_t> typename TAG, size_t RANK>
struct LDO : MultiArrayConstView<dcomp,multiArrayRank_v<TAG<RANK>>>
{
  template <typename ... A>
  LDO(A&& ... a) : MultiArrayConstView<dcomp,multiArrayRank_v<TAG<RANK>>>{FWD(a)...} {}
};


/// Common interface for calculating quantum averages from StateVector, DensityOperator (and potentially their non-orthogonal counterparts)
/**
 * Relies on the formula
 * \f[\avr{A}=\Tr{A\rho}\f]
 * (\f$A\f$ is an observable, and \f$\rho\f$ the density operator of the system).
 * 
 * \f$\rho\f$ is simply the dyad of the state vector in the pure-state case, which is however treated lazily (usually not all the matrix elements of \f$\rho\f$ are needed for calculating the average, 
 * plus for large dimensionality, we may not be able to store the full \f$\ket\Psi\bra\Psi\f$).
 * 
 * The solution adopted for this problem in the framework is represented by LazyDensityOperator, which provides a common interface 
 * for all the four cases , to calculate quantum averages from their data.
 * The “laziness” amounts to that in the case of state vectors, only those elements of the density operator are calculated that are actually asked for.
 * 
 * Immutable class. Should be passed by value.
 */


/// lazy_density_operator-style indexing

inline dcomp _(LDO<StateVector,1> psi, size_t i, size_t j) {return psi(i)*std::conj(psi(j));}

inline double _(LDO<StateVector,1> psi, size_t i) {return sqrAbs(psi(i));}

inline dcomp _(LDO<DensityOperator,1> rho, size_t i, size_t j) {return rho(i,j);}

inline double _(LDO<DensityOperator,1> rho, size_t i) {return real(rho(i,i));}

template <size_t RANK>
dcomp _(LDO<StateVector,RANK> psi, Extents<RANK> i, Extents<RANK> j) {return psi(i)*std::conj(psi(j));}

template <size_t RANK>
double _(LDO<StateVector,RANK> psi, Extents<RANK> i) {return sqrAbs(psi(i));}

template <size_t RANK>
dcomp _(LDO<DensityOperator,RANK> rho, Extents<RANK> i, Extents<RANK> j) {return rho(concatenate(i,j));}

template <size_t RANK>
double _(LDO<DensityOperator,RANK> rho, Extents<RANK> i) {return real(rho(concatenate(i,i)));}



template <typename T, size_t RANK>
concept lazy_density_operator = requires (T t, Extents<RANK> i, Extents<RANK> j)
{
  {_(t,i,j)} -> std::convertible_to<dcomp>;
  {_(t,i)} -> std::convertible_to<double>;
};



/// The primary tool for performing slice iteration of LazyDensityOperator#s
/**
 * On higher levels of the framework (BinarySystem, Composite), this function is used exclusively for performing LazyDensityOperator slice iteration.
 *
 * `function` is a callable with signature `T(LazyDensityOperator<hana::size(retainedAxes)>)`, where T is an arithmetic type
 */
template<auto retainedAxes, size_t RANK>
auto partialTrace(LDO<StateVector,RANK> matrix, const std::vector<size_t>& offsets, auto&& function, auto plus)
{
  return std::ranges::fold_left_first(
    sliceRange<retainedAxes>(matrix,offsets) |
    std::views::transform([] (auto slice) {return LDO<StateVector,size(retainedAxes)>{slice};} ) |
    std::views::transform(function), plus ).value();
}


/// The same with the offsets of the slices calculated from the extents and strides of `matrix`, which may hence be a slice of a larger state (#36)
template<auto retainedAxes, size_t RANK>
auto partialTrace(LDO<StateVector,RANK> matrix, auto&& function, auto plus)
{
  return partialTrace<retainedAxes,RANK>(matrix,slice_iterator::calculateSlicesOffsets<retainedAxes>(matrix.extents,matrix.strides),FWD(function),plus);
}


/// The slices of a density operator are diagonal in the dummy indices
/**
 * A step along a dummy axis therefore moves by the stride of its row index plus that of its column index.
 * The offsets follow from the extents and strides of `matrix`, which may be a slice of a larger density operator (#36).
 */
template<auto retainedAxes, size_t RANK>
auto partialTrace(LDO<DensityOperator,RANK> matrix, auto&& function, auto plus)
{
  Extents<RANK> extents, diagonalStrides;
  for (size_t i=0; i<RANK; ++i) {extents[i]=matrix.extents[i]; diagonalStrides[i]=matrix.strides[i]+matrix.strides[i+RANK];}

  const auto diagonalOffsets{slice_iterator::calculateSlicesOffsets<retainedAxes>(extents,diagonalStrides)};

  return std::ranges::fold_left_first(
    sliceRange<extendedAxes<retainedAxes,RANK>>(matrix,diagonalOffsets) |
    std::views::transform([] (auto slice) {return LDO<DensityOperator,size(retainedAxes)>{slice};} ) |
    std::views::transform(function), plus ).value();

}


/// Turns the data of a LazyDensityOperator into a real 1D array
/**
 * The result is an array starting with the diagonals (real) of the matrix, optionally followed by the off-diagonals (real & imaginary) of the upper triangle.
 * For this to make sense, the matrix is assumed to be Hermitian.
 * 
 * \param offDiagonals governs whether the upper triangle of the (multi-)matrix is included in the result
 *//*
template<size_t RANK>
const DArray<1> deflate(const LazyDensityOperator<RANK>& matrix, bool offDiagonals)
{
  using cppqedutils::sqr;
  
  const size_t dim=matrix.getTotalDimension();
  
  DArray<1> res(offDiagonals ? sqr(dim) : dim);
  
  typedef cppqedutils::MultiIndexIterator<RANK> Iterator;
  const Iterator etalon(matrix.getDimensions()-1,cppqedutils::mii::begin);
  
  size_t idx=0;

  for (Iterator i(etalon); idx<dim; ++i)
    res(idx++)=matrix(*i);
  
  if (offDiagonals)
    for (Iterator i(etalon); idx<sqr(dim); ++i)
      for (Iterator j=++Iterator(i); j!=etalon.getEnd(); ++j) {
        dcomp matrixElement(matrix(*i)(*j));
        res(idx++)=real(matrixElement);
        res(idx++)=imag(matrixElement);
      }

  return res;

}
*/

/** \class LazyDensityOperator
 * 
 * \Semantics
 * 
 * - *Unary system*: Assume a mode represented in Fock basis with ladder-operator \f$a\f$. To calculate the quantum expectation value
 * \f[\avr{a^2}=\Tr{a^2\rho}=\sum_i\sqrt{i(i-1)}\,\rho_{i;i-2},\f] one can write the following function:
 *   ~~~
 *   include "LazyDensityOperator.h"
 *   
 *   const dcomp calculateASqr(const LazyDensityOperator<1>& matrix)
 *   {
 *     dcomp res;
 *     for (int i=2; i<matrix.getTotalDimension(); ++i) res+=sqrt(i*(i-1))*matrix(i,i-2);
 *     return res;
 *   }
 *   ~~~
 * 
 * - *Binary system*: Assume two modes represented in Fock bases with ladder-operators \f$a\f$ and \f$b\f$, respectively.
 *   To calculate the quantum expectation value\f[\avr{a^\dag b}=\Tr{a^\dag b\rho}=\sum_{i,j}\sqrt{(i+1)j}\,\rho_{(i,j);(i+1,j-1)},\f]
 *   one can write the following function:
 *   ~~~ 
 *   include "LazyDensityOperator.h"
 * 
 *   const dcomp calculateADaggerB(const LazyDensityOperator<2>& matrix)
 *   {
 *     const LazyDensityOperator<2>::Dimensions dim(matrix.getDimensions());
 * 
 *     dcomp res;
 *     for (int i=0; i<dim[0]-1; ++i) for (int j=1; j<dim[1]; ++j) res+=sqrt((i+1)*j)*matrix(i,j)(i+1,j-1);
 *     return res;
 *   }
 *   ~~~
 * 
 */

/** \fn template<typename V, typename T, size_t RANK, typename F> const T partialTrace(const LazyDensityOperator<RANK>&, F function)
 * 
 * \Semantics
 * 
 * The function iterates through all the combinations of the dummy indices, for each slice it takes the value returned by the functor `function`, and accumulates these values.
 * In the following we give some instructive examples of usage.
 * 
 * - *Calculating the full partial density operator of a unary subsystem*: 
 *   The partial density operator of any unary subsystem of a system of any rank may be calculated as follows (e.g. from a StateVector):
 *   ~~~
 *   template<int SUBSYSTEM, size_t RANK> // for the subsystem indexed by the index SUBSYSTEM
 *   const DensityOperator<1>
 *   partialTraceOfUnarySubsystem(const StateVector<RANK>& psi)
 *   {
 *     return partialTrace<tmptools::Vector<SUBSYSTEM>,DensityOperator<1> >(psi,densityOperatorize<1>);
 *   }
 *   ~~~
 * 
 * - *Calculating correlations for two harmonic-oscillator modes*: Assume having the function `calculateADaggerB` as defined @ LazyDensityOperator.
 *   Then, if these modes are embedded at index positions 3 and 1 (note that the order might be important) in a larger system of arity larger than 3,
 *   we can write the following function:
 *   ~~~
 *   template<size_t RANK> // RANK>3
 *   const dcomp
 *   calculateADaggerB_atPositions3and1(const LazyDensityOperator<RANK>& matrix)
 *   {
 *     return partialTrace<tmptools::Vector<3,1>,dcomp>(matrix,calculateADaggerB);
 *   }
 *   ~~~
 *   This will calculate \f$\avr{a^\dag b}\f$ (now \f$b\f$ and \f$a\f$ being the ladder operators of the modes at position 1 and 3, respectively)
 *   for the partial density operator of the embedded system (but without explicitly calculating this partial density operator).
 *
 * - *Accumulating an arbitrary set of quantum averages*: An arbitrary set of real or complex numbers can be stored in a DArray<1> or CArray<1>
 *   (or even `std::valarray`s), as these types fulfill all the requirements on type `T`. The former was used to define the abstract interface quantumdynamics::Averaged
 *   one of its implementations being :class:`Mode`. E.g. a function for a harmonic-oscillator mode calculating \f$\avr{a^\dag a}\f$, \f$\avr{\lp a^\dag a\rp^2}\f$,
 *   and the real and imaginary parts of \f$\avr{a}\f$, may be defined as
 *   ~~~
 *   typedef DArray<1> Averages;
 *
 *   const Averages
 *   calculateModeAverages(const LazyDensityOperator<1>& matrix)
 *   {
 *     Averages averages(4); averages=0;
 *
 *     for (int n=1; n<int(matrix.getDimension()); n++) {
 *       double diag=matrix(n);
 *       averages(0)+=  n*diag;
 *       averages(1)+=n*n*diag;
 *
 *       double sqrtn=sqrt(n);
 *       dcomp offdiag(matrix(n,n-1));
 *       averages(2)+=sqrtn*real(offdiag);
 *       averages(3)+=sqrtn*imag(offdiag);
 *     }
 *
 *     return averages;
 *
 *   }
 *   ~~~
 *   Then the following function will calculate these averages for a mode embedded in a larger system at index position `MODE_POSITION`:
 *   ~~~
 *   template<size_t RANK, int MODE_POSITION> // for the subsystem indexed by the index MODE_POSITION
 *   const Averages
 *   calculateEmbeddedModeAverages(const StateVector<RANK>& psi)
 *   {
 *     return partialTrace(psi,calculateModeAverages,tmptools::Vector<MODE_POSITION>(),Averages()); 
 *   }
 *   ~~~
 */

/** \page slicinganldo Slicing a LazyDensityOperator
 * 
 * \tableofcontents
 * 
 * Analogously to \ref multiarrayconcept "slicing state vectors", it is also necessary to slice LazyDensityOperator objects
 * because for calculating quantum expectation values of subsystem-observables (e.g. in Composite objects),
 * the partial-trace density operator is needed.
 * 
 * For the partial trace, however, only such elements of the full density operator are needed as are diagonal in the indices *not* belonging
 * to the given subsystem (dummy indices). This is the reason why the tool performing the iteration is called DiagonalIterator.
 *
 * Slicing is fully recursive, a sliced LazyDensityOperator (usually obtained by dereferencing a DiagonalIterator) can be further sliced.
 * 
 * Notes on implementation {#slicinganldoimplementation}
 * =======================
 * 
 * It is implemented in terms of a cppqedutils::SliceIterator, which is adapted to work with StateVector or DensityOperator (or their non-orthogonal counterparts). 
 * A runtime implementation selection occurs in partialTrace.
 * 
 */

} // quantumdata



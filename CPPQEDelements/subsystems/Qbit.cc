// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#include "Qbit.h"


using namespace cppqedutils; using namespace quantumdynamics;

namespace md = ::quantumoperator::multidiagonal;


TimeIndependentJump<1> qbit::sigmaJump(double gamma_m) { return [=] (StateVectorView<1> psi) {psi(0)=sqrt(2.*gamma_m)*psi(1); psi(1)=0;}; }

TimeIndependentJump<1> qbit::sigmaPlusJump(double gamma_p) { return [=] (StateVectorView<1> psi) {psi(1)=sqrt(2.*gamma_p)*psi(0); psi(0)=0;}; }

TimeIndependentJump<1> qbit::sigma_zJump(double gamma_phi) { return [=] (StateVectorView<1> psi) {double fact=sqrt(2.*gamma_phi); psi(0)*=fact; psi(1)*=-fact;}; }


TimeIndependentSuperoperator<1> qbit::sigmaSuperoperator(double gamma_m)
{
  return [=] (DensityOperatorConstView<1> rho, DensityOperatorView<1> drhodt) {drhodt(0,0)+=2.*gamma_m*rho(1,1);};
}

TimeIndependentSuperoperator<1> qbit::sigmaPlusSuperoperator(double gamma_p)
{
  return [=] (DensityOperatorConstView<1> rho, DensityOperatorView<1> drhodt) {drhodt(1,1)+=2.*gamma_p*rho(0,0);};
}


TimeIndependentRate<1> qbit::sigmaRate(double gamma_m) {return [=] (StateVectorConstView<1> psi) {return 2.*gamma_m*sqrAbs(psi(1));}; }


TimeIndependentRate<1> qbit::sigmaPlusRate(double gamma_p) {return [=] (StateVectorConstView<1> psi) {return 2.*gamma_p*sqrAbs(psi(0));}; }


TimeIndependentRate<1> qbit::sigma_zRate(double gamma_phi) {return [=] (StateVectorConstView<1> psi) {return 2.*gamma_phi*(sqrAbs(psi(0))+sqrAbs(psi(1)));}; }


/// Adds JρJ† of the phase flip: 2γ_φ ρ, with the sign of the two coherences changed
TimeIndependentSuperoperator<1> qbit::sigma_zSuperoperator(double gamma_phi)
{
  return [=] (DensityOperatorConstView<1> rho, DensityOperatorView<1> drhodt) {
    drhodt(0,0)+=2.*gamma_phi*rho(0,0); drhodt(1,1)+=2.*gamma_phi*rho(1,1);
    drhodt(0,1)-=2.*gamma_phi*rho(0,1); drhodt(1,0)-=2.*gamma_phi*rho(1,0);
  };
}



qbit::multidiagonal::MultiDiagonal qbit::multidiagonal::splus() {return md::diagonal(-1,{1.});} // σ⁺ = |1⟩⟨0|: lower

qbit::multidiagonal::MultiDiagonal qbit::multidiagonal::sminus() {return hermitianConjugateOf(splus());}

qbit::multidiagonal::MultiDiagonal qbit::multidiagonal::sx() {return (splus()+sminus())/2;}
qbit::multidiagonal::MultiDiagonal qbit::multidiagonal::sy() {return (splus()-sminus())/2i;}

qbit::multidiagonal::MultiDiagonal qbit::multidiagonal::sz() {return md::diagonal(0,{-.5,.5});} // as spin ½: |1⟩ is up (#87)


StateVector<1> qbit::init(dcomp psi1)
{
  StateVector<1> res({2},noInit);
  res(0)=sqrt(1-sqrAbs(psi1)); res(1)=psi1;
  return res;
}

// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#include "Subnormals.h"

#include <bit>
#include <cstdint>
#include <limits>

#if defined(__x86_64__)
#include <pmmintrin.h> // the modes of MXCSR by name; SSE2, which has both bits, is part of the x86-64 baseline
#endif


void cppqedutils::flushSubnormals([[maybe_unused]] bool flush)
{
#if defined(__x86_64__)

  _MM_SET_FLUSH_ZERO_MODE(flush ? _MM_FLUSH_ZERO_ON : _MM_FLUSH_ZERO_OFF); // FTZ: results
  _MM_SET_DENORMALS_ZERO_MODE(flush ? _MM_DENORMALS_ZERO_ON : _MM_DENORMALS_ZERO_OFF); // DAZ: operands

#elif defined(__aarch64__)

  // FZ, bit 24 of FPCR: results and operands. Compiled for AArch64, but not yet run on such a machine:
  // the unit test (testSubnormals.cc) tells there whether it is in effect.
  const std::uint64_t fz=std::uint64_t{1}<<24;
  std::uint64_t fpcr;
  __asm__ __volatile__("mrs %0, fpcr" : "=r"(fpcr));
  fpcr = flush ? (fpcr | fz) : (fpcr & ~fz);
  __asm__ __volatile__("msr fpcr, %0" : : "r"(fpcr));

#endif
}


bool cppqedutils::subnormalsAreFlushed()
{
  // volatile, for the compiler to leave the arithmetic to the processor
  volatile double smallestNormal=std::numeric_limits<double>::min(), smallestSubnormal=std::numeric_limits<double>::denorm_min(),
                  half=.5, large=0x1p1000;

  const double result=smallestNormal*half, // subnormal, unless results are flushed
               fromOperand=smallestSubnormal*large; // 5e-23, unless operands are flushed

  // The bits are looked at, since a comparison with zero would itself flush a subnormal operand
  return !std::bit_cast<std::uint64_t>(result) && !std::bit_cast<std::uint64_t>(fromOperand);
}


namespace {

// With the default priority, so after the check of the instruction set (InstructionSetCheck.cc). This file also defines what
// every run calls (subnormalsAreFlushed, for the intro), so a linker cannot leave it out of an executable.
[[gnu::constructor]] void flushSubnormalsAtStartup() {cppqedutils::flushSubnormals();}

} // anonymous

// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \file
/// Subnormal numbers, those below 2.2e-308 in magnitude, are flushed to zero in every executable that links the framework (#105).
///
/// Amplitudes that decay towards zero pass through that range: the upper levels of a decaying mode, and at a large cutoff
/// a band of levels all the time (with one photon, a coherent amplitude is below 1e-308 from about the 300th level on).
/// Arithmetic on such numbers is several times slower, by a factor that depends on the processor (up to 10 for an
/// evaluation of the right-hand side on an Intel one, up to 1.9 on an AMD one), so without flushing the speed of a run
/// depends on the node it lands on. With it, results change only where an amplitude is below 2.2e-308.
#ifndef CPPQEDUTILS_SUBNORMALS_H_INCLUDED
#define CPPQEDUTILS_SUBNORMALS_H_INCLUDED

namespace cppqedutils {

/// Has subnormal numbers flushed to zero from here on, as results and as operands; or, with `false`, kept, as in IEEE 754.
/**
 * The framework calls this before `main`, so an executable needs it only to switch flushing off, first thing in its `main`.
 * The setting is that of the calling thread, and a thread inherits it from the one that starts it.
 *
 * Implemented for x86-64 (the FTZ and DAZ bits of MXCSR) and AArch64 (the FZ bit of FPCR); elsewhere it does nothing,
 * and ::subnormalsAreFlushed tells.
 */
void flushSubnormals(bool flush=true);

/// Whether subnormal numbers are flushed to zero in the calling thread, both as results and as operands.
/** Found by calculating, not by reading a register, so it is what holds, on any architecture. A run states it in its intro. */
bool subnormalsAreFlushed();

} // cppqedutils

#endif // CPPQEDUTILS_SUBNORMALS_H_INCLUDED

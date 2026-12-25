/* Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)

   A tool of the benchmark, not part of C++QED: preloaded into a process (LD_PRELOAD), it has subnormal numbers kept
   there, as in IEEE 754. C++QED's executables flush them to zero at their start (CPPQEDutils/Subnormals.h, #105), so
   a session with this library preloaded, beside one without, shows what subnormal numbers would cost (run.py --preload).

     cc -O2 -shared -fPIC keepSubnormals.c -o keepSubnormals.so

   It relies on the loader calling the initialization of a preloaded library after that of the libraries the
   executable asks for, as glibc does. Whether it took effect is in the intro of a run ("Subnormal numbers are not
   flushed to zero"), which is where run.py and session.sh look.

   On x86-64 these are two bits of the MXCSR register. Elsewhere this file compiles to a library that does nothing
   but say so. */
#include <stdio.h>

#if defined(__x86_64__)

#include <xmmintrin.h>

__attribute__((constructor)) static void keepSubnormals(void)
{
  _mm_setcsr(_mm_getcsr() & ~0x8040u); /* FTZ (bit 15): results; DAZ (bit 6): operands */
}

#else

__attribute__((constructor)) static void keepSubnormals(void)
{
  fputs("keepSubnormals: not implemented for this architecture, nothing is changed\n", stderr);
}

#endif

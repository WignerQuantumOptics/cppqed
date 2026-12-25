/* Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)

   A tool of the benchmark, not part of C++QED: preloaded into a process (LD_PRELOAD), it makes subnormal numbers be
   flushed to zero there, both as results and as operands. So a session can show what subnormal numbers cost (run.py
   --preload).

     cc -O2 -shared -fPIC flushSubnormals.c -o flushSubnormals.so

   On x86-64 these are the two bits of the MXCSR register. Elsewhere this file compiles to a library that does nothing
   but say so. */
#include <stdio.h>

#if defined(__x86_64__)

#include <xmmintrin.h>

__attribute__((constructor)) static void flushSubnormals(void)
{
  _mm_setcsr(_mm_getcsr() | 0x8040); /* FTZ (bit 15): results; DAZ (bit 6): operands */
}

#else

__attribute__((constructor)) static void flushSubnormals(void)
{
  fputs("flushSubnormals: not implemented for this architecture, nothing is flushed\n", stderr);
}

#endif

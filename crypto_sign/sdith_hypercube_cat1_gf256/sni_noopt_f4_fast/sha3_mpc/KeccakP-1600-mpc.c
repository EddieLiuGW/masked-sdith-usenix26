#include "config.h"

#ifndef KECCAK_MASK_NONE













#if defined(__arm__) && defined(__GNUC__) && \
    (defined(__ARM_ARCH_7M__) || defined(__ARM_ARCH_7EM__))
#include "keccak/KeccakP-1600-inplace-32bi-armv7m-le-gcc-mpc.c.i"
#else
#include "randomness.h"
#include "keccak/KeccakP-1600-ref-mpc.c.i"
#endif

#endif

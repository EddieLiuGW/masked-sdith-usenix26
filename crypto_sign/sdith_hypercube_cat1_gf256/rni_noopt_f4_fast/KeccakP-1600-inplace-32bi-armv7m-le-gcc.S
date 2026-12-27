#include "config.h"













#if defined(__arm__) && defined(__GNUC__) && \
    (defined(__ARM_ARCH_7M__) || defined(__ARM_ARCH_7EM__))
#include "sha3_mpc/keccak/KeccakP-1600-inplace-32bi-armv7m-le-gcc.S.i"
#ifndef KECCAK_MASK_NONE
#include "sha3_mpc/keccak/KeccakP-1600-inplace-32bi-armv7m-le-gcc-mpc.S.i"
#endif
#endif

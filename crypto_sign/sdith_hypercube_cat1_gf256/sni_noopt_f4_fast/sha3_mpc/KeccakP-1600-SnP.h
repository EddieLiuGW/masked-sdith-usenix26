



#ifndef SDITH_SHA3_MPC_KECCAKP_1600_SNP_H
#define SDITH_SHA3_MPC_KECCAKP_1600_SNP_H

#include "config.h"
#include "KeccakP-1600-SnP-mpc.h"

#if defined(__arm__) && defined(__GNUC__) && (defined(__ARM_ARCH_7M__) || defined(__ARM_ARCH_7EM__))
#include "keccak/KeccakP-1600-SnP-armv7m.h"
#elif defined(AVX2)
#include "../sha3/avx2/KeccakP-1600-SnP.h"
#else
#include "../sha3/opt64/KeccakP-1600-SnP.h"
#endif

#endif

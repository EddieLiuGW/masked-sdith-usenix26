#include "config.h"









#if !(defined(__arm__) && defined(__GNUC__) && \
      (defined(__ARM_ARCH_7M__) || defined(__ARM_ARCH_7EM__)))
#define SDITH_RNI_OPT_FORCE_OPT64 1
#include "sha3/opt64/KeccakP-1600-opt64.c"
#endif

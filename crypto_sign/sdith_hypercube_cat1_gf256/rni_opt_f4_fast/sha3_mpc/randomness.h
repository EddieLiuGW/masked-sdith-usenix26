



#ifndef SDITH_SHA3_MPC_RANDOMNESS_H
#define SDITH_SHA3_MPC_RANDOMNESS_H

#include <stddef.h>
#include <stdint.h>

int rand_bytes(uint8_t* dst, size_t len);


static inline int rand_mask(uint8_t* dst, size_t len) { return rand_bytes(dst, len); }

#endif

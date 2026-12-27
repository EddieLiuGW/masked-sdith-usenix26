#ifndef GF2P32_commonshares_H_
#define GF2P32_commonshares_H_

#include "gf256_commonshares.h"

#include <stdint.h>


#define SDITH_IRRED_CST_GF2P16 0x20
#define SDITH_IRRED_CST_GF2P32 0x2000



uint16_t gf2p16_mul_naive_commonshares(uint16_t x, uint16_t y);


uint32_t gf2p32_mul_naive_commonshares(uint32_t x, uint32_t y);
#endif
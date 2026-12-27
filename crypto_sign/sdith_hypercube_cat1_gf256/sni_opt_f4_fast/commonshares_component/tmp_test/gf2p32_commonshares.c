#include "gf2p32_commonshares.h"
#include "gf256_commonshares.h"

uint16_t gf2p16_mul_naive_commonshares(uint16_t x, uint16_t y) {
  uint8_t* xx = (uint8_t*)&x;
  uint8_t* yy = (uint8_t*)&y;
  uint16_t a0 = mul_gf256_naive_commonshares(xx[0], yy[0]);
  uint16_t a1 = mul_gf256_naive_commonshares(xx[0], yy[1]) ^ mul_gf256_naive_commonshares(xx[1], yy[0]);
  uint16_t a2 = mul_gf256_naive_commonshares(xx[1], yy[1]);
  a1 ^= a2;
  a0 ^= mul_gf256_naive_commonshares(SDITH_IRRED_CST_GF2P16, a2);
  return (a1 << 8) | a0;
}


uint32_t gf2p32_mul_naive_commonshares(uint32_t x, uint32_t y) {
  uint16_t* xx = (uint16_t*)&x;
  uint16_t* yy = (uint16_t*)&y;
  uint32_t a0 = gf2p16_mul_naive_commonshares(xx[0], yy[0]);
  uint32_t a1 = gf2p16_mul_naive_commonshares(xx[0], yy[1]) ^ gf2p16_mul_naive_commonshares(xx[1], yy[0]);
  uint32_t a2 = gf2p16_mul_naive_commonshares(xx[1], yy[1]);
  a1 ^= a2;
  a0 ^= gf2p16_mul_naive_commonshares(SDITH_IRRED_CST_GF2P32, a2);
  return (a1 << 16u) | a0;
}


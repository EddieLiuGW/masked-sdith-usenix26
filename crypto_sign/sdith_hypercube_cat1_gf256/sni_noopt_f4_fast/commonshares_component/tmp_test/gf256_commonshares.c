#include "gf256_commonshares.h"
#include <stdint.h>

uint8_t mul_gf256_naive_commonshares(uint8_t x, uint8_t y) {
  const uint16_t B = 0x11b;
  uint16_t xx = x;
  uint16_t r = 0;
  for (uint8_t i=0; i<8; ++i)
    r ^= (-(uint16_t)((y>>i)&1u)) & (xx << i);
  for (int i=15; i>=8; --i)
    r ^= (-(uint16_t)((r>>i)&1u)) & (B << (i-8));
  return (uint8_t)r;
}

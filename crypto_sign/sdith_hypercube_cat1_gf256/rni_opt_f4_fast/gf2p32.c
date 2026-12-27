#include "gf2p32.h"

#include "assertions.h"

#if defined(SDITH_CS_USE_ARMV7M_GF2P32) && defined(__arm__) && defined(__GNUC__) && \
    (defined(__ARM_ARCH_7M__) || defined(__ARM_ARCH_7EM__))
extern uint32_t cs_gf2p32_mul_armv7m(uint32_t x, uint32_t y);
#define SDITH_HAVE_ARMV7M_GF2P32 1
#else
#define SDITH_HAVE_ARMV7M_GF2P32 0
#endif

















uint16_t gf2p16_mul_naive(uint16_t x, uint16_t y) {
  uint8_t *xx = (uint8_t *)&x;
  uint8_t *yy = (uint8_t *)&y;
  uint16_t a0 = mul_gf256_naive(xx[0], yy[0]);
  uint16_t a1 = mul_gf256_naive(xx[0], yy[1]) ^ mul_gf256_naive(xx[1], yy[0]);
  uint16_t a2 = mul_gf256_naive(xx[1], yy[1]);
  a1 ^= a2;
  a0 ^= mul_gf256_naive(SDITH_IRRED_CST_GF2P16, a2);
  return (uint16_t)((a1 << 8) | a0);
}


uint32_t gf2p32_mul_naive(uint32_t x, uint32_t y) {
  uint16_t *xx = (uint16_t *)&x;
  uint16_t *yy = (uint16_t *)&y;
  uint32_t a0 = gf2p16_mul_naive(xx[0], yy[0]);
  uint32_t a1 = gf2p16_mul_naive(xx[0], yy[1]) ^ gf2p16_mul_naive(xx[1], yy[0]);
  uint32_t a2 = gf2p16_mul_naive(xx[1], yy[1]);
  a1 ^= a2;
  a0 ^= gf2p16_mul_naive(SDITH_IRRED_CST_GF2P32, a2);
  return (uint32_t)((a1 << 16u) | a0);
}


uint32_t gf2p32_pow_naive(uint32_t x, uint64_t n) {
  uint32_t y = x;
  uint32_t z = 1;

  while (n != 0) {
    if ((n & 1u) != 0u) {
      z = gf2p32_mul_naive(z, y);
    }
    y = gf2p32_mul_naive(y, y);
    n >>= 1u;
  }
  return z;
}

uint32_t gf2p32_dlog(const uint32_t x) {
  (void)x;
  ASSERT_DRAMATICALLY(0, "gf2p32_dlog() is unavailable in the tableless pqm4 build");
  return 0xFFFFFFFFu;
}

uint32_t gf2p32_dexp(const uint32_t x) {
  if (x == 0xFFFFFFFFu) {
    return 0;
  }
  return gf2p32_pow_naive(SDITH_GEN_GF2P32, x);
}

void create_gf2p32_log_tables(void) {

}

uint32_t gf2p32_dlog_pow_l32(uint32_t logx, uint32_t p) {
  if (logx == 0xFFFFFFFFu) {
    return 0xFFFFFFFFu;
  }
  return (uint32_t)(((uint64_t)p * (uint64_t)logx) % 0xFFFFFFFFu);
}

uint32_t gf2p32_dlog_mul_l32_l32(uint32_t logx, uint32_t logy) {
  if (logx == 0xFFFFFFFFu || logy == 0xFFFFFFFFu) {
    return 0xFFFFFFFFu;
  }
  static const uint32_t order = 0xFFFFFFFFu;
  uint64_t l = (uint64_t)logx + (uint64_t)logy;
  if (l >= order) {
    l -= order;
  }
  return (uint32_t)l;
}

uint32_t gf2p32_mul_table(uint32_t x, uint32_t y) {
  (void)x;
  (void)y;
  return gf2p32_mul_naive(x, y);
}

uint32_t (*gf2p32_mul_ct)(uint32_t x, uint32_t y) = 0;
uint32_t (*gf2p32_mul)(uint32_t x, uint32_t y) = 0;

EXPORT void gf2p32_mul_init(void) {
  gf256_create_log_tables();
#if SDITH_HAVE_ARMV7M_GF2P32
  gf2p32_mul_ct = cs_gf2p32_mul_armv7m;
  gf2p32_mul = cs_gf2p32_mul_armv7m;
#else
  gf2p32_mul_ct = gf2p32_mul_naive;
  gf2p32_mul = gf2p32_mul_naive;
#endif
}

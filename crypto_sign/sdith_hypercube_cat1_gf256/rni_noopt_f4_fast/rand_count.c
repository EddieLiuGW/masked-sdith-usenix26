#include "rand_count.h"

#include <string.h>
#include "randombytes.h"






static uint64_t g_sdith_rand_bytes[SDITH_RAND_NDOMAINS];

void sdith_rand_reset(void) {
  memset(g_sdith_rand_bytes, 0, sizeof(g_sdith_rand_bytes));
}

void sdith_rand_add(sdith_rand_domain_t dom, uint64_t n) {
  if ((unsigned)dom >= (unsigned)SDITH_RAND_NDOMAINS) {
    return;
  }
  g_sdith_rand_bytes[dom] += n;
}

uint64_t sdith_rand_get(sdith_rand_domain_t dom) {
  if ((unsigned)dom >= (unsigned)SDITH_RAND_NDOMAINS) {
    return 0;
  }
  return g_sdith_rand_bytes[dom];
}

uint64_t sdith_rand_get_total(void) {
  uint64_t acc = 0;
  for (unsigned i = 0; i < (unsigned)SDITH_RAND_NDOMAINS; ++i) {
    acc += g_sdith_rand_bytes[i];
  }
  return acc;
}

static inline int sdith_randombytes_domain(sdith_rand_domain_t dom,
                                          unsigned char *x,
                                          size_t xlen) {
  sdith_rand_add(dom, (uint64_t)xlen);
  return randombytes(x, xlen);
}

int sdith_randombytes_scheme(unsigned char *x, size_t xlen) {
  return sdith_randombytes_domain(SDITH_RAND_SCHEME, x, xlen);
}

int sdith_randombytes_mask(unsigned char *x, size_t xlen) {
  return sdith_randombytes_domain(SDITH_RAND_MASK, x, xlen);
}

int sdith_randombytes_keccak_split(unsigned char *x, size_t xlen) {
  return sdith_randombytes_domain(SDITH_RAND_KECCAK_SPLIT, x, xlen);
}

int sdith_randombytes_keccak_mpc(unsigned char *x, size_t xlen) {
  return sdith_randombytes_domain(SDITH_RAND_KECCAK_MPC, x, xlen);
}

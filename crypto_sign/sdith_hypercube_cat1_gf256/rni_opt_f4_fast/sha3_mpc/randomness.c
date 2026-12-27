#include "randomness.h"

#include "rand_count.h"







int rand_bytes(uint8_t *dst, size_t len) {
  (void)sdith_randombytes_keccak_mpc(dst, (size_t)len);
  return 0;
}

#ifndef SDITH_RAND_COUNT_H
#define SDITH_RAND_COUNT_H

#include <stdint.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {

  SDITH_RAND_SCHEME = 0,

  SDITH_RAND_MASK = 1,

  SDITH_RAND_KECCAK_SPLIT = 2,

  SDITH_RAND_KECCAK_MPC = 3,
  SDITH_RAND_NDOMAINS = 4
} sdith_rand_domain_t;


void sdith_rand_reset(void);


void sdith_rand_add(sdith_rand_domain_t dom, uint64_t n);


uint64_t sdith_rand_get(sdith_rand_domain_t dom);
uint64_t sdith_rand_get_total(void);






int sdith_randombytes_scheme(unsigned char *x, size_t xlen);
int sdith_randombytes_mask(unsigned char *x, size_t xlen);
int sdith_randombytes_keccak_split(unsigned char *x, size_t xlen);
int sdith_randombytes_keccak_mpc(unsigned char *x, size_t xlen);

#ifdef __cplusplus
}
#endif

#endif

#ifndef RNG_MASKED_H
#define RNG_MASKED_H

#include "rng.h"
#include "sdith.h"
#include "sha3_mpc/KeccakMPCHash.h"
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
















typedef struct HASH_MASKED_struct {
#ifdef SDITH_KECCAK_SELECTIVE
  KeccakMPC_HashInstance inst;
#else
  HASH_CTX* plain;
#endif
  size_t outlen;
  uint8_t in_use;
} HASH_CTX_MASKED;


EXPORT XOF_CTX *sdith_rng_create_xof_ctx_masked(void *in, int inBytes);
EXPORT XOF_CTX *sdith_rng_create_xof_ctx_masked_shares(const uint8_t *s0, const uint8_t *s1, int inBytes);
EXPORT void sdith_rng_free_xof_ctx_masked(XOF_CTX *ctx);
EXPORT void sdith_xof_next_bytes_masked(XOF_CTX *ctx, void *out, int outLen);
EXPORT void sdith_xof_next_bytes_shares_masked(XOF_CTX *ctx, void **outShares,
											   int outLen);
EXPORT void sdith_xof_next_bytes_mod251_masked(XOF_CTX *ctx, void *out, int outLen);

EXPORT XOF4_CTX *sdith_rng_create_xof4_ctx_masked(void **in, int inBytes);
EXPORT void sdith_rng_free_xof4_ctx_masked(XOF4_CTX *ctx);
EXPORT void sdith_xof4_next_bytes_masked(XOF4_CTX *ctx, void **out, int outLen);
EXPORT void sdith_xof4_next_bytes_shares_masked(XOF4_CTX *ctx, void **out0,
												void **out1, int outLen);
EXPORT void sdith_xof4_next_bytes_mod251_masked(XOF4_CTX *ctx, void **out, int outLen);

void sdith_make_2shares_u8(const uint8_t *in, size_t n,
                                 uint8_t *s0, uint8_t *s1);
void sdith_make_random_2shares_u8(const uint8_t *in, size_t n,
                                  uint8_t *s0, uint8_t *s1);
void sdith_make_public_2shares_u16_le(uint16_t v,
                                                    uint8_t s0[2], uint8_t s1[2]);
void sdith_reconstruct_2shares_u8(uint8_t *out, const uint8_t *s0,
                                        const uint8_t *s1, size_t n);

void sdith_hash_free_hash_ctx_masked(HASH_CTX_MASKED* ctx);
void sdith_hash_final_masked(HASH_CTX_MASKED* ctx, void* dest) ;
void sdith_hash_digest_update_masked(HASH_CTX_MASKED* ctx,
                                     void const* in_s0,
                                     void const* in_s1,
                                     int inBytes);
HASH_CTX_MASKED* sdith_hash_create_hash_ctx_masked(uint8_t prefix);

#ifdef __cplusplus
}
#endif

#endif

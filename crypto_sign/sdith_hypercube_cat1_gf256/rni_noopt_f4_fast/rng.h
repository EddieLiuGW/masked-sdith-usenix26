#ifndef SIMPLE_EXAMPLE_RNG_H
#define SIMPLE_EXAMPLE_RNG_H

#include "param.h"
#include "types.h"
#include <stdint.h>

#define EXPORT

#define HASH_COM 0
#define HASH_H1 1
#define HASH_H2 2
#define HASH_TREE 3


typedef struct HASH_struct HASH_CTX;
HASH_CTX *sdith_hash_create_hash_ctx(uint8_t prefix);
void sdith_hash_free_hash_ctx(HASH_CTX *ctx);
void sdith_hash_digest_update(HASH_CTX *ctx, void const *in, int inBytes);
void sdith_hash_final(HASH_CTX *ctx, void *dest);
void sdith_hash(uint8_t prefix, void *dest, void const *data, int dataBytes);

typedef struct HASH4_struct HASH4_CTX;
HASH4_CTX *sdith_hash_create_hash4_ctx(uint8_t prefix);
void sdith_hash_free_hash4_ctx(HASH4_CTX *ctx);
void sdith_hash4_digest_update(HASH4_CTX *ctx, void **in, int inBytes);
void sdith_hash4_final(HASH4_CTX *ctx, void **dest);
void sdith_hash4(uint8_t prefix, void **dest, void **data, int dataBytes);


typedef struct XOF_struct XOF_CTX;

EXPORT XOF_CTX *sdith_rng_create_xof_ctx(void *in, int inBytes);

EXPORT void sdith_rng_free_xof_ctx(XOF_CTX *ctx);

EXPORT void sdith_xof_next_bytes(XOF_CTX *ctx, void *out, int outLen);


EXPORT void sdith_xof_next_bytes_mod251(XOF_CTX *ctx, void *out, int outLen);


typedef struct XOF4_struct XOF4_CTX;

EXPORT XOF4_CTX *sdith_rng_create_xof4_ctx(void **in, int inBytes);

EXPORT void sdith_rng_free_xof4_ctx(XOF4_CTX *ctx);

EXPORT void sdith_xof4_next_bytes(XOF4_CTX *ctx, void **out, int outLen);


EXPORT void sdith_xof4_next_bytes_mod251(XOF4_CTX *ctx, void **out, int outLen);


typedef struct TREE_PRG_struct TREE_PRG_CTX;


EXPORT void sdith_tree_prg_seed_expand(TREE_PRG_CTX *key, void *out,
                                       const void *in,
                                       const uint16_t first_tweak,
                                       const uint16_t iteration, uint64_t n);

EXPORT TREE_PRG_CTX *sdith_create_tree_prg_ctx(void const *const root_salt);

EXPORT void sdith_free_tree_prg_ctx(TREE_PRG_CTX *key);

EXPORT void sdith_tree_prg_leaf_expand(TREE_PRG_CTX *key, seed_t in_seed,
                                       seed_t out_seed,
                                       uint8_t out_rho[PARAM_rho_size]);

EXPORT void sdith_tree_prg_leaf_expand4(TREE_PRG_CTX *key, seed_t *in_seed,
                                        seed_t *out_seed, uint8_t **out_rho);

#endif

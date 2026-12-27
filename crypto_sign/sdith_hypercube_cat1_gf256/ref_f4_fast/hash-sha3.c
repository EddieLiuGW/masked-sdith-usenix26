#include <stdint.h>
#include <string.h>

#include "assertions.h"
#include "fips202.h"
#include "param.h"
#if defined(STM32F4)
#define SDITH_F4_CCM __attribute__((section(".ccmram"), aligned(32)))
#else
#define SDITH_F4_CCM
#endif
#include "rng.h"

typedef struct HASH_struct {
#if defined(CAT_1)
  sha3_256incctx inst;
#elif defined(CAT_3)
  sha3_384incctx inst;
#else
  sha3_512incctx inst;
#endif
  uint8_t in_use;
} hash_ctx_impl_t;

typedef struct HASH4_struct {
#if defined(CAT_1)
  sha3_256incctx inst[4];
#elif defined(CAT_3)
  sha3_384incctx inst[4];
#else
  sha3_512incctx inst[4];
#endif
  uint8_t in_use;
} hash4_ctx_impl_t;

#define SDITH_HASH_CTX_POOL_SIZE 2
#define SDITH_HASH4_CTX_POOL_SIZE 1

static hash_ctx_impl_t hash_ctx_pool[SDITH_HASH_CTX_POOL_SIZE] SDITH_F4_CCM;
static hash4_ctx_impl_t hash4_ctx_pool[SDITH_HASH4_CTX_POOL_SIZE] SDITH_F4_CCM;
static uint8_t hash_pools_initialized = 0;

static void ensure_hash_pools_initialized(void) {
  if (!hash_pools_initialized) {
    memset(hash_ctx_pool, 0, sizeof(hash_ctx_pool));
    memset(hash4_ctx_pool, 0, sizeof(hash4_ctx_pool));
    hash_pools_initialized = 1;
  }
}

static hash_ctx_impl_t *alloc_hash_ctx(void) {
  ensure_hash_pools_initialized();
  for (size_t i = 0; i < SDITH_HASH_CTX_POOL_SIZE; ++i) {
    if (!hash_ctx_pool[i].in_use) {
      hash_ctx_pool[i].in_use = 1;
      memset(&hash_ctx_pool[i].inst, 0, sizeof(hash_ctx_pool[i].inst));
      return &hash_ctx_pool[i];
    }
  }
  ASSERT_DRAMATICALLY(0, "HASH_CTX pool exhausted");
  return NULL;
}

static hash4_ctx_impl_t *alloc_hash4_ctx(void) {
  ensure_hash_pools_initialized();
  for (size_t i = 0; i < SDITH_HASH4_CTX_POOL_SIZE; ++i) {
    if (!hash4_ctx_pool[i].in_use) {
      hash4_ctx_pool[i].in_use = 1;
      memset(&hash4_ctx_pool[i].inst, 0, sizeof(hash4_ctx_pool[i].inst));
      return &hash4_ctx_pool[i];
    }
  }
  ASSERT_DRAMATICALLY(0, "HASH4_CTX pool exhausted");
  return NULL;
}

static void init_hash_instance(
#if defined(CAT_1)
    sha3_256incctx *inst,
#elif defined(CAT_3)
    sha3_384incctx *inst,
#else
    sha3_512incctx *inst,
#endif
    uint8_t prefix) {
#if defined(CAT_1)
  sha3_256_inc_init(inst);
  sha3_256_inc_absorb(inst, &prefix, sizeof(prefix));
#elif defined(CAT_3)
  sha3_384_inc_init(inst);
  sha3_384_inc_absorb(inst, &prefix, sizeof(prefix));
#else
  sha3_512_inc_init(inst);
  sha3_512_inc_absorb(inst, &prefix, sizeof(prefix));
#endif
}

HASH_CTX *sdith_hash_create_hash_ctx(uint8_t prefix) {
  hash_ctx_impl_t *ctx = alloc_hash_ctx();
  init_hash_instance(&ctx->inst, prefix);
  return (HASH_CTX *)ctx;
}

void sdith_hash_free_hash_ctx(HASH_CTX *ctx) {
  if (ctx == NULL) {
    return;
  }
  sdith_secure_zero(ctx, sizeof(hash_ctx_impl_t));
}

void sdith_hash_digest_update(HASH_CTX *ctx, void const *in, int inBytes) {
#if defined(CAT_1)
  sha3_256_inc_absorb(&((hash_ctx_impl_t *)ctx)->inst, (const uint8_t *)in,
                      (size_t)inBytes);
#elif defined(CAT_3)
  sha3_384_inc_absorb(&((hash_ctx_impl_t *)ctx)->inst, (const uint8_t *)in,
                      (size_t)inBytes);
#else
  sha3_512_inc_absorb(&((hash_ctx_impl_t *)ctx)->inst, (const uint8_t *)in,
                      (size_t)inBytes);
#endif
}

void sdith_hash_final(HASH_CTX *ctx, void *dest) {
#if defined(CAT_1)
  sha3_256_inc_finalize((uint8_t *)dest, &((hash_ctx_impl_t *)ctx)->inst);
#elif defined(CAT_3)
  sha3_384_inc_finalize((uint8_t *)dest, &((hash_ctx_impl_t *)ctx)->inst);
#else
  sha3_512_inc_finalize((uint8_t *)dest, &((hash_ctx_impl_t *)ctx)->inst);
#endif
}

void sdith_hash(uint8_t prefix, void *dest, void const *data, int dataBytes) {
  HASH_CTX *ctx = sdith_hash_create_hash_ctx(prefix);
  sdith_hash_digest_update(ctx, data, dataBytes);
  sdith_hash_final(ctx, dest);
  sdith_hash_free_hash_ctx(ctx);
}

HASH4_CTX *sdith_hash_create_hash4_ctx(uint8_t prefix) {
  hash4_ctx_impl_t *ctx = alloc_hash4_ctx();
  for (size_t i = 0; i < 4; ++i) {
    init_hash_instance(&ctx->inst[i], prefix);
  }
  return (HASH4_CTX *)ctx;
}

void sdith_hash_free_hash4_ctx(HASH4_CTX *ctx) {
  if (ctx == NULL) {
    return;
  }
  sdith_secure_zero(ctx, sizeof(hash4_ctx_impl_t));
}

void sdith_hash4_digest_update(HASH4_CTX *ctx, void **in, int inBytes) {
  hash4_ctx_impl_t *impl = (hash4_ctx_impl_t *)ctx;
  for (size_t i = 0; i < 4; ++i) {
#if defined(CAT_1)
    sha3_256_inc_absorb(&impl->inst[i], (const uint8_t *)in[i], (size_t)inBytes);
#elif defined(CAT_3)
    sha3_384_inc_absorb(&impl->inst[i], (const uint8_t *)in[i], (size_t)inBytes);
#else
    sha3_512_inc_absorb(&impl->inst[i], (const uint8_t *)in[i], (size_t)inBytes);
#endif
  }
}

void sdith_hash4_final(HASH4_CTX *ctx, void **dest) {
  hash4_ctx_impl_t *impl = (hash4_ctx_impl_t *)ctx;
  for (size_t i = 0; i < 4; ++i) {
#if defined(CAT_1)
    sha3_256_inc_finalize((uint8_t *)dest[i], &impl->inst[i]);
#elif defined(CAT_3)
    sha3_384_inc_finalize((uint8_t *)dest[i], &impl->inst[i]);
#else
    sha3_512_inc_finalize((uint8_t *)dest[i], &impl->inst[i]);
#endif
  }
}

void sdith_hash4(uint8_t prefix, void **dest, void **data, int dataBytes) {
  HASH4_CTX *ctx = sdith_hash_create_hash4_ctx(prefix);
  sdith_hash4_digest_update(ctx, data, dataBytes);
  sdith_hash4_final(ctx, dest);
  sdith_hash_free_hash4_ctx(ctx);
}

#include "rng.h"

#include <string.h>

#include "assertions.h"
#include "fips202.h"
#include "param.h"
#if defined(STM32F4)
#define SDITH_F4_CCM __attribute__((section(".ccmram"), aligned(32)))
#else
#define SDITH_F4_CCM
#endif

typedef struct XOF_struct {
#if defined(CAT_1)
  shake128incctx inst;
#else
  shake256incctx inst;
#endif
  uint8_t in_use;
} xof_ctx_impl_t;

typedef struct XOF4_struct {
#if defined(CAT_1)
  shake128incctx inst[4];
#else
  shake256incctx inst[4];
#endif
  uint8_t in_use;
} xof4_ctx_impl_t;

#define SDITH_XOF_CTX_POOL_SIZE 2
#define SDITH_XOF4_CTX_POOL_SIZE 1

static xof_ctx_impl_t xof_ctx_pool[SDITH_XOF_CTX_POOL_SIZE] SDITH_F4_CCM;
static xof4_ctx_impl_t xof4_ctx_pool[SDITH_XOF4_CTX_POOL_SIZE] SDITH_F4_CCM;
static uint8_t xof_pools_initialized = 0;

static void ensure_xof_pools_initialized(void) {
  if (!xof_pools_initialized) {
    memset(xof_ctx_pool, 0, sizeof(xof_ctx_pool));
    memset(xof4_ctx_pool, 0, sizeof(xof4_ctx_pool));
    xof_pools_initialized = 1;
  }
}

static xof_ctx_impl_t *alloc_xof_ctx(void) {
  ensure_xof_pools_initialized();
  for (size_t i = 0; i < SDITH_XOF_CTX_POOL_SIZE; ++i) {
    if (!xof_ctx_pool[i].in_use) {
      xof_ctx_pool[i].in_use = 1;
      memset(&xof_ctx_pool[i].inst, 0, sizeof(xof_ctx_pool[i].inst));
      return &xof_ctx_pool[i];
    }
  }
  ASSERT_DRAMATICALLY(0, "XOF_CTX pool exhausted");
  return NULL;
}

static xof4_ctx_impl_t *alloc_xof4_ctx(void) {
  ensure_xof_pools_initialized();
  for (size_t i = 0; i < SDITH_XOF4_CTX_POOL_SIZE; ++i) {
    if (!xof4_ctx_pool[i].in_use) {
      xof4_ctx_pool[i].in_use = 1;
      memset(&xof4_ctx_pool[i].inst, 0, sizeof(xof4_ctx_pool[i].inst));
      return &xof4_ctx_pool[i];
    }
  }
  ASSERT_DRAMATICALLY(0, "XOF4_CTX pool exhausted");
  return NULL;
}

static void init_xof_instance(
#if defined(CAT_1)
    shake128incctx *inst,
#else
    shake256incctx *inst,
#endif
    const void *in, int inBytes) {
#if defined(CAT_1)
  shake128_inc_init(inst);
  shake128_inc_absorb(inst, (const uint8_t *)in, (size_t)inBytes);
  shake128_inc_finalize(inst);
#else
  shake256_inc_init(inst);
  shake256_inc_absorb(inst, (const uint8_t *)in, (size_t)inBytes);
  shake256_inc_finalize(inst);
#endif
}

EXPORT XOF_CTX *sdith_rng_create_xof_ctx(void *in, int inBytes) {
  xof_ctx_impl_t *ctx = alloc_xof_ctx();
  init_xof_instance(&ctx->inst, in, inBytes);
  return (XOF_CTX *)ctx;
}

EXPORT void sdith_rng_free_xof_ctx(XOF_CTX *ctx) {
  if (ctx == NULL) {
    return;
  }
  sdith_secure_zero(ctx, sizeof(xof_ctx_impl_t));
}

EXPORT void sdith_xof_next_bytes(XOF_CTX *ctx, void *out, int outLen) {
#if defined(CAT_1)
  shake128_inc_squeeze((uint8_t *)out, (size_t)outLen,
                       &((xof_ctx_impl_t *)ctx)->inst);
#else
  shake256_inc_squeeze((uint8_t *)out, (size_t)outLen,
                       &((xof_ctx_impl_t *)ctx)->inst);
#endif
}

EXPORT void sdith_xof_next_bytes_mod251(XOF_CTX *ctx, void *out, int outLen) {
  uint8_t *out_buf = (uint8_t *)out;
  uint8_t buf[64];
  int counter = 0;
  while (counter < outLen) {
    sdith_xof_next_bytes(ctx, buf, (int)sizeof(buf));
    for (size_t i = 0; i < sizeof(buf) && counter < outLen; ++i) {
      if (buf[i] < 251) {
        out_buf[counter++] = buf[i];
      }
    }
  }
}

EXPORT XOF4_CTX *sdith_rng_create_xof4_ctx(void **in, int inBytes) {
  xof4_ctx_impl_t *ctx = alloc_xof4_ctx();
  for (size_t i = 0; i < 4; ++i) {
    init_xof_instance(&ctx->inst[i], in[i], inBytes);
  }
  return (XOF4_CTX *)ctx;
}

EXPORT void sdith_rng_free_xof4_ctx(XOF4_CTX *ctx) {
  if (ctx == NULL) {
    return;
  }
  sdith_secure_zero(ctx, sizeof(xof4_ctx_impl_t));
}

EXPORT void sdith_xof4_next_bytes(XOF4_CTX *ctx, void **out, int outLen) {
  xof4_ctx_impl_t *impl = (xof4_ctx_impl_t *)ctx;
  for (size_t i = 0; i < 4; ++i) {
#if defined(CAT_1)
    shake128_inc_squeeze((uint8_t *)out[i], (size_t)outLen, &impl->inst[i]);
#else
    shake256_inc_squeeze((uint8_t *)out[i], (size_t)outLen, &impl->inst[i]);
#endif
  }
}

EXPORT void sdith_xof4_next_bytes_mod251(XOF4_CTX *ctx, void **out, int outLen) {
  uint8_t buf[4][64];
  int bytes_counter[4] = {0, 0, 0, 0};
  while (bytes_counter[0] + bytes_counter[1] + bytes_counter[2] +
             bytes_counter[3] <
         outLen * 4) {
    void *bufs[4] = {buf[0], buf[1], buf[2], buf[3]};
    sdith_xof4_next_bytes(ctx, bufs, (int)sizeof(buf[0]));
    for (size_t i = 0; i < 4; ++i) {
      uint8_t *out_buf = (uint8_t *)out[i];
      for (size_t j = 0; j < sizeof(buf[i]) && bytes_counter[i] < outLen; ++j) {
        if (buf[i][j] < 251) {
          out_buf[bytes_counter[i]++] = buf[i][j];
        }
      }
    }
  }
}

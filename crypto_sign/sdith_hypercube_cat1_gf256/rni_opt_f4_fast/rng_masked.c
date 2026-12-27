#include "rng_masked.h"


#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <alloca.h>
#include "randombytes.h"

#include "rand_count.h"
#include "assertions.h"


typedef struct {
#ifdef SDITH_KECCAK_SELECTIVE
  KeccakMPC_HashInstance h;
  unsigned int shareCount;
#else
  XOF_CTX *plain;
#endif
  uint8_t in_use;
} sdith_xof_ctx_masked_impl;

#define SDITH_XOF_MASKED_POOL_SIZE 6
static sdith_xof_ctx_masked_impl g_xof_masked_pool[SDITH_XOF_MASKED_POOL_SIZE];
static sdith_xof_ctx_masked_impl *alloc_xof_masked_ctx(void) {
  for (size_t i = 0; i < SDITH_XOF_MASKED_POOL_SIZE; ++i) {
    if (!g_xof_masked_pool[i].in_use) {
      memset(&g_xof_masked_pool[i], 0, sizeof(g_xof_masked_pool[i]));
      g_xof_masked_pool[i].in_use = 1;
      return &g_xof_masked_pool[i];
    }
  }
  return NULL;
}

void sdith_make_2shares_u8(const uint8_t *in, size_t n,
                                 uint8_t *s0, uint8_t *s1) {
#ifdef KECCAK_MASK_PUBLIC
  sdith_randombytes_mask(s0, n);
  for (size_t i = 0; i < n; i++) {
    s1[i] = (uint8_t)(in[i] ^ s0[i]);
  }
#else

  memcpy(s0, in, n);
  memset(s1, 0, n);
#endif
}

void sdith_make_random_2shares_u8(const uint8_t *in, size_t n,
                                         uint8_t *s0, uint8_t *s1) {
  sdith_randombytes_keccak_split(s0, n);
  for (size_t i = 0; i < n; i++) {
    s1[i] = (uint8_t)(in[i] ^ s0[i]);
  }
}

void sdith_make_public_2shares_u16_le(uint16_t v,
                                                    uint8_t s0[2], uint8_t s1[2]) {
  uint8_t plain[2];
  plain[0] = (uint8_t)(v & 0xFF);
  plain[1] = (uint8_t)((v >> 8) & 0xFF);
  sdith_make_2shares_u8(plain, 2, s0, s1);
  memset(plain, 0, sizeof(plain));
}

void sdith_reconstruct_2shares_u8(uint8_t *out, const uint8_t *s0,
                                        const uint8_t *s1, size_t n) {
  for (size_t i = 0; i < n; i++) {
    out[i] = (uint8_t)(s0[i] ^ s1[i]);
  }
}

EXPORT XOF_CTX *sdith_rng_create_xof_ctx_masked_shares(const uint8_t *s0,
                                                       const uint8_t *s1,
                                                       int inBytes) {
  sdith_xof_ctx_masked_impl *impl = alloc_xof_masked_ctx();
  if (!impl) {
    return NULL;
  }
#ifdef SDITH_KECCAK_SELECTIVE
  impl->shareCount = MASKING_T;
  unsigned int rate, capacity;
  unsigned char suffix = 0x1F;
#if defined(CAT_1)
  rate = 1344;
  capacity = 256;
#else
  rate = 1088;
  capacity = 512;
#endif
  if (KeccakMPC_HashInitialize(&impl->h, rate, capacity, 0,
                              suffix, impl->shareCount) != KECCAKMPC_SUCCESS) {
    sdith_secure_zero(impl, sizeof(*impl));
    return NULL;
  }
  if (inBytes > 0 && s0 && s1) {
    uint8_t *shares[MASKING_T] = {(uint8_t *)s0, (uint8_t *)s1};
    (void)KeccakMPC_HashUpdate(&impl->h, (BitSequence **)shares,
                              (BitLength)((size_t)inBytes * 8));
  }
  {
    uint8_t dummy0 = 0, dummy1 = 0;
    uint8_t *outShares[MASKING_T] = {&dummy0, &dummy1};
    (void)KeccakMPC_HashFinal(&impl->h, (BitSequence **)outShares);
  }
#else
  uint8_t tmp[64];
  size_t n = (inBytes > 0 && inBytes <= (int)sizeof(tmp)) ? (size_t)inBytes : 0;
  for (size_t i = 0; i < n; ++i) tmp[i] = (uint8_t)(s0[i] ^ s1[i]);
  impl->plain = sdith_rng_create_xof_ctx(tmp, (int)n);
  sdith_secure_zero(tmp, sizeof(tmp));
  if (!impl->plain) {
    sdith_secure_zero(impl, sizeof(*impl));
    return NULL;
  }
#endif
  return (XOF_CTX *)impl;
}

EXPORT XOF_CTX *sdith_rng_create_xof_ctx_masked(void *in, int inBytes) {
#ifdef SDITH_KECCAK_SELECTIVE
  if (inBytes <= 0) {
    return sdith_rng_create_xof_ctx_masked_shares(NULL, NULL, 0);
  }
  if (inBytes <= 64) {
    uint8_t s0[64], s1[64];
    sdith_make_random_2shares_u8((const uint8_t *)in, (size_t)inBytes, s0, s1);
    XOF_CTX *ctx = sdith_rng_create_xof_ctx_masked_shares(s0, s1, inBytes);
    sdith_secure_zero(s0, (size_t)inBytes);
    sdith_secure_zero(s1, (size_t)inBytes);
    return ctx;
  }
  uint8_t *s0 = (uint8_t *)malloc((size_t)inBytes);
  uint8_t *s1 = (uint8_t *)malloc((size_t)inBytes);
  if (!s0 || !s1) {
    free(s0);
    free(s1);
    return NULL;
  }
  sdith_make_random_2shares_u8((const uint8_t *)in, (size_t)inBytes, s0, s1);
  XOF_CTX *ctx = sdith_rng_create_xof_ctx_masked_shares(s0, s1, inBytes);
  sdith_secure_zero(s0, (size_t)inBytes);
  sdith_secure_zero(s1, (size_t)inBytes);
  free(s0);
  free(s1);
  return ctx;
#else
  sdith_xof_ctx_masked_impl *impl = alloc_xof_masked_ctx();
  if (!impl) return NULL;
  impl->plain = sdith_rng_create_xof_ctx(in, inBytes);
  if (!impl->plain) {
    sdith_secure_zero(impl, sizeof(*impl));
    return NULL;
  }
  return (XOF_CTX *)impl;
#endif
}

EXPORT void sdith_rng_free_xof_ctx_masked(XOF_CTX *ctx) {
  if (!ctx)
    return;
  sdith_xof_ctx_masked_impl *impl = (sdith_xof_ctx_masked_impl *)ctx;
#ifndef SDITH_KECCAK_SELECTIVE
  if (impl->plain) {
    sdith_rng_free_xof_ctx(impl->plain);
    impl->plain = NULL;
  }
#endif
  /* Securely zeroize the 400-byte masked Keccak state before release. */
  sdith_secure_zero(impl, sizeof(*impl));
}

EXPORT void sdith_xof_next_bytes_masked(XOF_CTX *ctx, void *out, int outLen) {
  sdith_xof_ctx_masked_impl *impl = (sdith_xof_ctx_masked_impl *)ctx;
  if (!impl || !out || outLen <= 0)
    return;

#ifdef SDITH_KECCAK_SELECTIVE

  uint8_t *o0 = (uint8_t *)malloc((size_t)outLen);
  uint8_t *o1 = (uint8_t *)malloc((size_t)outLen);
  if (!o0 || !o1) {
    if (o0)
      free(o0);
    if (o1)
      free(o1);
    return;
  }

  uint8_t *outShares[MASKING_T] = {o0, o1};
  (void)KeccakMPC_HashSqueeze(&impl->h, (BitSequence **)outShares,
                             (BitLength)outLen * 8);

  sdith_reconstruct_2shares_u8((uint8_t *)out, o0, o1, (size_t)outLen);

  sdith_secure_zero(o0, (size_t)outLen);
  sdith_secure_zero(o1, (size_t)outLen);
  free(o0);
  free(o1);
#else

  sdith_xof_next_bytes(impl->plain, out, outLen);
#endif
}

EXPORT void sdith_xof_next_bytes_shares_masked(XOF_CTX *ctx, void **outShares,
                                               int outLen) {
  sdith_xof_ctx_masked_impl *impl = (sdith_xof_ctx_masked_impl *)ctx;
  if (!impl || !outShares || outLen <= 0)
    return;
  if (!outShares[0] || !outShares[1])
    return;

#ifdef SDITH_KECCAK_SELECTIVE
  (void)KeccakMPC_HashSqueeze(&impl->h, (BitSequence **)outShares,
                             (BitLength)outLen * 8);
#else




  uint8_t *s0 = (uint8_t *)outShares[0];
  uint8_t *s1 = (uint8_t *)outShares[1];

  sdith_xof_next_bytes(impl->plain, s0, outLen);
  sdith_randombytes_keccak_split(s1, (size_t)outLen);
  for (int i = 0; i < outLen; i++) {
    s0[i] = (uint8_t)(s0[i] ^ s1[i]);
  }
#endif
}

EXPORT void sdith_xof_next_bytes_mod251_masked(XOF_CTX *ctx, void *out,
                                              int outLen) {
  if (!out || outLen <= 0)
    return;

  int len = outLen + (outLen >> 5);
  uint8_t *buf = (uint8_t *)malloc((size_t)len);
  if (!buf)
    return;

  sdith_xof_next_bytes_masked(ctx, buf, len);

  int bytes_remaining = len;
  uint8_t *buf_ptr = buf;
  uint8_t *out_buf = (uint8_t *)out;
  int counter = 0;

  while (counter < outLen) {
    if (*buf_ptr < 251) {
      out_buf[counter++] = *buf_ptr;
    }
    buf_ptr++;
    bytes_remaining--;
    if (bytes_remaining == 0) {
      sdith_xof_next_bytes_masked(ctx, buf, len);
      bytes_remaining = len;
      buf_ptr = buf;
    }
  }

  memset(buf, 0, (size_t)len);
  free(buf);
}



typedef struct {
  XOF_CTX *lane[4];
  uint8_t in_use;
} sdith_xof4_ctx_masked_fallback;

static sdith_xof4_ctx_masked_fallback g_xof4_masked_pool[1];

EXPORT XOF4_CTX *sdith_rng_create_xof4_ctx_masked(void **in, int inBytes) {
  if (g_xof4_masked_pool[0].in_use) return NULL;
  sdith_xof4_ctx_masked_fallback *c = &g_xof4_masked_pool[0];
  memset(c, 0, sizeof(*c));
  c->in_use = 1;

  for (int i = 0; i < 4; i++) {
    c->lane[i] = sdith_rng_create_xof_ctx_masked(in[i], inBytes);
    if (!c->lane[i]) {
      for (int j = 0; j < 4; j++) {
        if (c->lane[j])
          sdith_rng_free_xof_ctx_masked(c->lane[j]);
      }
      sdith_secure_zero(c, sizeof(*c));
      return NULL;
    }
  }
  return (XOF4_CTX *)c;
}

EXPORT void sdith_rng_free_xof4_ctx_masked(XOF4_CTX *ctx) {
  if (!ctx)
    return;
  sdith_xof4_ctx_masked_fallback *c = (sdith_xof4_ctx_masked_fallback *)ctx;
  for (int i = 0; i < 4; i++) {
    if (c->lane[i])
      sdith_rng_free_xof_ctx_masked(c->lane[i]);
  }
  sdith_secure_zero(c, sizeof(*c));
}

EXPORT void sdith_xof4_next_bytes_masked(XOF4_CTX *ctx, void **out, int outLen) {
  if (!ctx || !out || outLen <= 0)
    return;
  sdith_xof4_ctx_masked_fallback *c = (sdith_xof4_ctx_masked_fallback *)ctx;
  for (int i = 0; i < 4; i++) {
    sdith_xof_next_bytes_masked(c->lane[i], out[i], outLen);
  }
}

EXPORT void sdith_xof4_next_bytes_shares_masked(XOF4_CTX *ctx, void **out0,
                                                void **out1, int outLen) {
  if (!ctx || !out0 || !out1 || outLen <= 0)
    return;
  sdith_xof4_ctx_masked_fallback *c = (sdith_xof4_ctx_masked_fallback *)ctx;
  for (int lane = 0; lane < 4; lane++) {
    void *shares[2] = {out0[lane], out1[lane]};
    sdith_xof_next_bytes_shares_masked(c->lane[lane], shares, outLen);
  }
}

EXPORT void sdith_xof4_next_bytes_mod251_masked(XOF4_CTX *ctx, void **out,
                                               int outLen) {
  if (!ctx || !out || outLen <= 0)
    return;

  int len = outLen + (outLen >> 5);
  uint8_t *buf = (uint8_t *)malloc((size_t)len * 4);
  if (!buf)
    return;

  uint8_t *bufs[4] = {&buf[0], &buf[len], &buf[len * 2], &buf[len * 3]};
  int bytes_counter[4] = {0};

  while (bytes_counter[0] + bytes_counter[1] + bytes_counter[2] +
             bytes_counter[3] <
         outLen * 4) {
    sdith_xof4_next_bytes_masked(ctx, (void **)bufs, len);
    for (uint64_t i = 0; i < 4; ++i) {
      uint8_t *buf_ptr = bufs[i];
      uint8_t *out_buf = (uint8_t *)out[i];
      int bytes_remaining = len;
      while (bytes_counter[i] < outLen) {
        if (*buf_ptr < 251) {
          out_buf[bytes_counter[i]++] = *buf_ptr;
        }
        buf_ptr++;
        bytes_remaining--;
        if (bytes_remaining == 0)
          break;
      }
    }
  }

  memset(buf, 0, (size_t)len * 4);
  free(buf);
}



static inline size_t sdith_hash_outlen(void) {
#if defined(CAT_1)
  return 32;
#elif defined(CAT_3)
  return 48;
#else
  return 64;
#endif
}

static inline void sdith_array_xor(uint8_t* out, const uint8_t* a, const uint8_t* b, size_t len) {
  for (size_t i = 0; i < len; i++) out[i] = (uint8_t)(a[i] ^ b[i]);
}

static HASH_CTX_MASKED g_hash_masked_pool[2];
static HASH_CTX_MASKED *alloc_hash_masked_ctx(void) {
  for (size_t i = 0; i < 2; ++i) {
    if (!g_hash_masked_pool[i].in_use) {
      memset(&g_hash_masked_pool[i], 0, sizeof(g_hash_masked_pool[i]));
      g_hash_masked_pool[i].in_use = 1;
      return &g_hash_masked_pool[i];
    }
  }
  return NULL;
}

HASH_CTX_MASKED* sdith_hash_create_hash_ctx_masked(uint8_t prefix) {
  HASH_CTX_MASKED* ctx = alloc_hash_masked_ctx();
  if (!ctx) return NULL;

  ctx->outlen = sdith_hash_outlen();

#ifdef SDITH_KECCAK_SELECTIVE

#if defined(CAT_1)
  (void)KeccakMPC_HashInitialize_2SHARE_SHA3_256(&ctx->inst);
#elif defined(CAT_3)
  (void)KeccakMPC_HashInitialize_2SHARE_SHA3_384(&ctx->inst);
#else
  (void)KeccakMPC_HashInitialize_2SHARE_SHA3_512(&ctx->inst);
#endif


  uint8_t p0 = prefix;
  uint8_t p1 = 0;
  uint8_t* shares[2] = { &p0, &p1 };
  (void)KeccakMPC_HashUpdate(&ctx->inst, (BitSequence**)shares, (BitLength)(sizeof(prefix) << 3));
  return ctx;
#else

  ctx->plain = sdith_hash_create_hash_ctx(prefix);
  if (!ctx->plain) {
    sdith_secure_zero(ctx, sizeof(*ctx));
    return NULL;
  }
  return ctx;
#endif
}

void sdith_hash_digest_update_masked(HASH_CTX_MASKED* ctx,
                                     void const* in_s0,
                                     void const* in_s1,
                                     int inBytes) {
  if (!ctx || !in_s0 || inBytes <= 0) return;

#ifdef SDITH_KECCAK_SELECTIVE
  if (in_s1) {
    uint8_t* shares[2] = { (uint8_t*)in_s0, (uint8_t*)in_s1 };
    (void)KeccakMPC_HashUpdate(&ctx->inst, (BitSequence**)shares, (BitLength)((size_t)inBytes << 3));
  } else {

    const uint8_t* p = (const uint8_t*)in_s0;
    uint8_t zeros[256] = {0};
    while (inBytes > 0) {
      int n = (inBytes > (int)sizeof(zeros)) ? (int)sizeof(zeros) : inBytes;
      uint8_t* shares[2] = { (uint8_t*)p, zeros };
      (void)KeccakMPC_HashUpdate(&ctx->inst, (BitSequence**)shares, (BitLength)((size_t)n << 3));
      p += n;
      inBytes -= n;
    }
  }
#else
  if (in_s1) {

    const uint8_t *p0 = (const uint8_t *)in_s0;
    const uint8_t *p1 = (const uint8_t *)in_s1;
    uint8_t buf[256];
    while (inBytes > 0) {
      int n = (inBytes > (int)sizeof(buf)) ? (int)sizeof(buf) : inBytes;
      sdith_array_xor(buf, p0, p1, (size_t)n);
      sdith_hash_digest_update(ctx->plain, buf, n);
      p0 += n;
      p1 += n;
      inBytes -= n;
    }
    memset(buf, 0, sizeof(buf));
  } else {

    sdith_hash_digest_update(ctx->plain, in_s0, inBytes);
  }
#endif
}

void sdith_hash_final_masked(HASH_CTX_MASKED* ctx, void* dest) {
  if (!ctx || !dest) return;

#ifdef SDITH_KECCAK_SELECTIVE
  uint8_t out0[64], out1[64];
  if (ctx->outlen > sizeof(out0)) return;
  memset(out0, 0, ctx->outlen);
  memset(out1, 0, ctx->outlen);

  uint8_t* outs[2] = { out0, out1 };
  (void)KeccakMPC_HashFinal(&ctx->inst, (BitSequence**)outs);

  sdith_array_xor((uint8_t*)dest, out0, out1, ctx->outlen);

  sdith_secure_zero(out0, ctx->outlen);
  sdith_secure_zero(out1, ctx->outlen);
#else
  sdith_hash_final(ctx->plain, dest);
#endif
}

void sdith_hash_free_hash_ctx_masked(HASH_CTX_MASKED* ctx) {
  if (!ctx) return;
#ifndef SDITH_KECCAK_SELECTIVE
  if (ctx->plain) {
    sdith_hash_free_hash_ctx(ctx->plain);
    ctx->plain = NULL;
  }
#endif
  sdith_secure_zero(ctx, sizeof(*ctx));
}

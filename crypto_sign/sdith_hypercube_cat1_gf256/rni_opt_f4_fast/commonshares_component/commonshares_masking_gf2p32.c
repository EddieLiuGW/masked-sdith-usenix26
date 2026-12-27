








#include "commonshares_masking_gf2p32.h"

#include "commonshares_backend_x86.h"

#include <string.h>
#include "assertions.h"

#if defined(SDITH_CS_USE_ARMV7M_GF2P32) && defined(__arm__) && defined(__GNUC__) && \
    (defined(__ARM_ARCH_7M__) || defined(__ARM_ARCH_7EM__))
#define SDITH_CS_HAVE_ARMV7M_GF2P32 1
extern uint32_t cs_gf2p32_mul_armv7m(uint32_t x, uint32_t y);
extern uint32_t sdith_gf2p32_rni_online_armv7m(const cs_gf2p32_offline_t *st,
                                               uint32_t a_hat, uint32_t b_hat);
#else
#define SDITH_CS_HAVE_ARMV7M_GF2P32 0
#endif


#ifndef SDITH_IRRED_CST_GF2P16
#define SDITH_IRRED_CST_GF2P16 0x20u
#endif

#ifndef SDITH_IRRED_CST_GF2P32
#define SDITH_IRRED_CST_GF2P32 0x2000u
#endif








static inline uint8_t gf256_mul(uint8_t a, uint8_t b) {
    return cs_mul_gf256_naive(a, b);
}

static inline uint16_t cs_gf2p16_mul(uint16_t x, uint16_t y) {
    const uint8_t x0 = (uint8_t)(x & 0xffu);
    const uint8_t x1 = (uint8_t)(x >> 8);
    const uint8_t y0 = (uint8_t)(y & 0xffu);
    const uint8_t y1 = (uint8_t)(y >> 8);

    uint8_t a0 = gf256_mul(x0, y0);
    uint8_t a1 = (uint8_t)(gf256_mul(x0, y1) ^ gf256_mul(x1, y0));
    uint8_t a2 = gf256_mul(x1, y1);

    a1 ^= a2;
    a0 ^= gf256_mul((uint8_t)SDITH_IRRED_CST_GF2P16, a2);
    return (uint16_t)(((uint16_t)a1 << 8) | (uint16_t)a0);
}

static inline uint32_t cs_gf2p32_mul_c(uint32_t x, uint32_t y) {
    const uint16_t x0 = (uint16_t)(x & 0xffffu);
    const uint16_t x1 = (uint16_t)(x >> 16);
    const uint16_t y0 = (uint16_t)(y & 0xffffu);
    const uint16_t y1 = (uint16_t)(y >> 16);

    uint16_t a0 = cs_gf2p16_mul(x0, y0);
    uint16_t a1 = (uint16_t)(cs_gf2p16_mul(x0, y1) ^ cs_gf2p16_mul(x1, y0));
    uint16_t a2 = cs_gf2p16_mul(x1, y1);

    a1 ^= a2;
    a0 ^= cs_gf2p16_mul((uint16_t)SDITH_IRRED_CST_GF2P32, a2);
    return ((uint32_t)a1 << 16) | (uint32_t)a0;
}

static inline uint32_t cs_gf2p32_mul(uint32_t x, uint32_t y) {
#if SDITH_CS_HAVE_ARMV7M_GF2P32
    return cs_gf2p32_mul_armv7m(x, y);
#else
    return cs_gf2p32_mul_c(x, y);
#endif
}


static uint32_t random_uniform_u32(cs_gf2p32_ctx_t *ctx) {
    uint32_t x = 0;
    ctx->rng((uint8_t *)&x, sizeof(x), ctx->rng_user);
    return x;
}

void cs_gf2p32_ctx_init(cs_gf2p32_ctx_t *ctx, cs_randombytes_fn rng, void *rng_user, uint8_t alpha_base) {
    ctx->rng = rng;
    ctx->rng_user = rng_user;
    ctx->alpha_base = alpha_base;
}

void cs_gf2p32_offline(cs_gf2p32_ctx_t *ctx, uint32_t a_v, uint32_t b_v, cs_gf2p32_offline_t *st) {
    const uint32_t r1 = random_uniform_u32(ctx);
    const uint32_t r2 = random_uniform_u32(ctx);
    const uint32_t r3 = random_uniform_u32(ctx);
    const uint32_t r4 = random_uniform_u32(ctx);

    uint32_t alpha = (uint32_t)ctx->alpha_base;
    if (alpha == 0) alpha = 1;

    const uint32_t sr   = cs_gf2p32_mul(r1, r2) ^ r3;
    const uint32_t r1a  = cs_gf2p32_mul(r1, alpha);
    const uint32_t r2a  = cs_gf2p32_mul(r2, alpha);
    const uint32_t r3a  = cs_gf2p32_mul(r3, alpha);
    const uint32_t hzd3 = cs_gf2p32_mul(alpha, r3a);
    const uint32_t sra  = cs_gf2p32_mul(sr, alpha);
    const uint32_t r4a  = cs_gf2p32_mul(r4, alpha);

    st->t_mul[0] = r1a ^ a_v;
    st->t_mul[1] = r2a ^ b_v;
    st->t_mul[2] = sra;
    st->t_mul[3] = r4a ^ hzd3;

    st->zs[0] = r1;
    st->zs[1] = r2;
    st->alpha = alpha;
    st->out_v = r4a;
}

uint32_t cs_gf2p32_online(const cs_gf2p32_offline_t *st, uint32_t a_hat, uint32_t b_hat) {
#if SDITH_CS_HAVE_ARMV7M_GF2P32
    return sdith_gf2p32_rni_online_armv7m(st, a_hat, b_hat);
#else
    const uint32_t a1 = a_hat ^ st->t_mul[0];
    const uint32_t b1 = b_hat ^ st->t_mul[1];

    uint32_t out = cs_gf2p32_mul(a1, b1);
    uint32_t tmp = sdith_sec_barrier_u32(st->t_mul[2] ^ cs_gf2p32_mul(a1, st->zs[1]));
    tmp = sdith_sec_barrier_u32(tmp ^ cs_gf2p32_mul(b1, st->zs[0]));
    out = sdith_sec_barrier_u32(out ^ cs_gf2p32_mul(tmp, st->alpha));
    out = sdith_sec_barrier_u32(out ^ st->t_mul[3]);
    return out;
#endif
}

void cs_gf2p32_mul_2share(cs_gf2p32_ctx_t *ctx,
                         uint32_t a_hat, uint32_t a_v,
                         uint32_t b_hat, uint32_t b_v,
                         uint32_t *out_hat, uint32_t *out_v) {
    cs_gf2p32_offline_t st;
    cs_gf2p32_offline(ctx, a_v, b_v, &st);
    *out_hat = cs_gf2p32_online(&st, a_hat, b_hat);
    *out_v   = st.out_v;
    sdith_secure_zero(&st, sizeof(st));
}

#ifdef SDITH_CS_GF2P32_SELFTEST
static void cs_selftest_rng(uint8_t *out, size_t outlen, void *user) {
    uint32_t *state = (uint32_t *)user;
    for (size_t i = 0; i < outlen; i++) {
        uint32_t x = *state;
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        if (x == 0) {
            x = 0x6d2b79f5u;
        }
        *state = x;
        out[i] = (uint8_t)(x >> 24);
    }
}

int cs_gf2p32_selftest(void) {
    static const uint32_t pairs[][2] = {
        {0x00000000u, 0x00000000u},
        {0x00000001u, 0x00000001u},
        {0xffffffffu, 0x00000001u},
        {0x12345678u, 0x9abcdef0u},
        {0x20000020u, 0x00002000u},
        {0xdeadbeefu, 0x0badf00du},
    };

    for (size_t i = 0; i < sizeof(pairs) / sizeof(pairs[0]); i++) {
        uint32_t c_ref = cs_gf2p32_mul_c(pairs[i][0], pairs[i][1]);
        uint32_t c_sel = cs_gf2p32_mul(pairs[i][0], pairs[i][1]);
        if (c_ref != c_sel) {
            return -1;
        }
    }

    uint32_t rng_state = 0x13579bdfu;
    for (size_t i = 0; i < 64; i++) {
        uint32_t a0, a1, b0, b1;
        cs_selftest_rng((uint8_t *)&a0, sizeof(a0), &rng_state);
        cs_selftest_rng((uint8_t *)&a1, sizeof(a1), &rng_state);
        cs_selftest_rng((uint8_t *)&b0, sizeof(b0), &rng_state);
        cs_selftest_rng((uint8_t *)&b1, sizeof(b1), &rng_state);

        uint32_t ref = cs_gf2p32_mul_c(a0 ^ a1, b0 ^ b1);
        cs_gf2p32_ctx_t ctx;
        cs_gf2p32_ctx_init(&ctx, cs_selftest_rng, &rng_state, 7);

        cs_gf2p32_offline_t st;
        cs_gf2p32_offline(&ctx, a1, b1, &st);
        uint32_t out0 = cs_gf2p32_online(&st, a0, b0);
        uint32_t out1 = st.out_v;
        memset(&st, 0, sizeof(st));
        if ((out0 ^ out1) != ref) {
            return -2;
        }
    }
    return 0;
}
#endif

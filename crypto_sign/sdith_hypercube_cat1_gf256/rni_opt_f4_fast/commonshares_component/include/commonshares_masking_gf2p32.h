#pragma once























#include <stdint.h>
#include <stddef.h>

#ifndef CS_ORDER
#define CS_ORDER 1
#endif

#if CS_ORDER != 1
#error "This component currently supports only CS_ORDER=1."
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef void (*cs_randombytes_fn)(uint8_t *out, size_t outlen, void *user);

typedef struct {
    cs_randombytes_fn rng;
    void *rng_user;




    uint8_t alpha_base;
} cs_gf2p32_ctx_t;

enum { CS_LenT_Mul = 4 };


typedef struct {

    uint32_t t_mul[CS_LenT_Mul];

    uint32_t alpha;

    uint32_t zs[2];

    uint32_t out_v;
} cs_gf2p32_offline_t;


void cs_gf2p32_ctx_init(cs_gf2p32_ctx_t *ctx, cs_randombytes_fn rng, void *rng_user, uint8_t alpha_base);


void cs_gf2p32_offline(cs_gf2p32_ctx_t *ctx, uint32_t a_v, uint32_t b_v, cs_gf2p32_offline_t *st);


uint32_t cs_gf2p32_online(const cs_gf2p32_offline_t *st, uint32_t a_hat, uint32_t b_hat);


void cs_gf2p32_mul_2share(cs_gf2p32_ctx_t *ctx,
                         uint32_t a_hat, uint32_t a_v,
                         uint32_t b_hat, uint32_t b_v,
                         uint32_t *out_hat, uint32_t *out_v);

#ifdef SDITH_CS_GF2P32_SELFTEST
int cs_gf2p32_selftest(void);
#endif

#ifdef __cplusplus
}
#endif

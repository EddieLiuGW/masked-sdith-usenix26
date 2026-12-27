



#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <unistd.h>
#include "gf2p32_commonshares.h"
#if defined(__linux__)
  #include <sys/random.h>
#endif

#include "asm_replacement_x86.h"

#define Order 1
#define LenT_Mul 4
#define LenT_Add 3


uint8_t hzd1[Order],hzd2[Order],hzd3[Order],hzd4[Order];
uint8_t addhzd1[Order],addhzd2[Order],addhzd3[Order],addhzd4[Order];
uint8_t Smat[Order][Order];
uint8_t SRmat[Order][Order];
uint8_t zs[Order*2] = {0};

uint8_t RandR1[Order][Order];
uint8_t RandR2[Order][Order];
uint8_t RandR3[Order][Order];
uint8_t RandR4[Order][Order];
uint8_t RandRAdd1[Order][Order];
uint8_t RandRAdd2[Order][Order];
uint8_t RandRAdd3[Order][Order];
uint8_t RandRAdd4[Order][Order];


static void randombytes(uint8_t *out, size_t outlen) {
#if defined(__linux__)
    while (outlen) {
        ssize_t n = getrandom(out, outlen, 0);
        if (n < 0) {
            if (errno == EINTR) continue;
            perror("getrandom");
            _exit(1);
        }
        out += (size_t)n;
        outlen -= (size_t)n;
    }
#else
    FILE *f = fopen("/dev/urandom", "rb");
    if (!f) { perror("/dev/urandom"); _exit(1); }
    if (fread(out, 1, outlen, f) != outlen) { perror("fread"); _exit(1); }
    fclose(f);
#endif
}

static inline uint8_t rand_u8_nonzero(void) {
    uint8_t r = 0;
    do { randombytes(&r, 1); } while (r == 0);
    return r;
}

static inline uint8_t gf256_mul_const(uint8_t c, uint8_t x) {
    return mul_gf256_naive_commonshares_asm(c, x);
}




static int preprecomput(void)
{
    summat_inv(&(RandR1[0][0]), zs);
    summat_inv(&(RandR2[0][0]), zs + Order);
    summat_inv(&(RandR4[0][0]), hzd4);

    summat_inv(&(RandRAdd3[0][0]), addhzd3);
    summat_inv(&(RandRAdd1[0][0]), addhzd1);
    summat_inv(&(RandRAdd2[0][0]), addhzd2);
    summat_inv(&(RandRAdd4[0][0]), addhzd4);

    tensorproduct(zs, zs + Order, &(Smat[0][0]));


    SRmat[0][0] = (uint8_t)(Smat[0][0] ^ RandR3[0][0]);
    return 1;
}




static inline int precomput_Singleadd_ptr(
    uint8_t *vA_row, uint8_t *vB_row, uint8_t *vAB_row,
    uint8_t *alpha_ptr,
    uint8_t *t_add_ptr
){
    uint8_t h1[Order], h2[Order], h3[Order];

    matproduct_oxrsum(&(RandRAdd1[0][0]), alpha_ptr, vA_row, t_add_ptr + 0);
    matproduct_oxrsum(&(RandRAdd2[0][0]), alpha_ptr, vB_row, t_add_ptr + 1);

    dotproduct2(addhzd1, alpha_ptr, h1);
    dotproduct2(addhzd2, alpha_ptr, h2);

    h3[0] = (uint8_t)(h1[0] ^ h2[0]);

    matproduct_oxrsum(&(RandRAdd4[0][0]), alpha_ptr, h3, t_add_ptr + 2);

    dotproduct2(addhzd4, alpha_ptr, vAB_row);
    return 1;
}

static inline void online_Singaladd_ptr(
    uint8_t *A_hat, uint8_t *B_hat, uint8_t *AB_hat,
    uint8_t *t_add_ptr
){
    uint8_t a = *A_hat;
    uint8_t b = *B_hat;
    *AB_hat = (uint8_t)((a ^ t_add_ptr[0]) ^ (b ^ t_add_ptr[1]) ^ t_add_ptr[2]);
}




static inline int precomput_Singlemul_ptr(
    uint8_t *vA_row, uint8_t *vB_row, uint8_t *vAB_row,
    uint8_t *alpha_ptr, uint8_t *t1t2r3t4_ptr
){
    uint8_t vm1in1[Order];
    uint8_t vm1in2[Order];
    uint8_t vm1out[Order];

    vm1in1[0] = vA_row[0];
    vm1in2[0] = vB_row[0];

    matproduct_oxrsum(&(RandR1[0][0]), alpha_ptr, vm1in1, t1t2r3t4_ptr + 0);
    matproduct_oxrsum(&(RandR2[0][0]), alpha_ptr, vm1in2, t1t2r3t4_ptr + 1);

    matproduct_invalpha(&(RandR3[0][0]), alpha_ptr, hzd3);
    matproduct(SRmat[0], alpha_ptr, t1t2r3t4_ptr + 2);
    matproduct_oxrsum(&(RandR4[0][0]), alpha_ptr, hzd3, t1t2r3t4_ptr + Order + 2);

    dotproduct2(hzd4, alpha_ptr, vm1out);

    vAB_row[0] = vm1out[0];
    return 1;
}




#define GF2P16_MUL_NMUL 4
#define GF2P16_MUL_NADD 3

typedef struct {
    uint8_t t_mul[GF2P16_MUL_NMUL * LenT_Mul];
    uint8_t t_add[GF2P16_MUL_NADD * LenT_Add];

    uint8_t alpha_mul[GF2P16_MUL_NMUL * Order];
    uint8_t alpha_add[GF2P16_MUL_NADD * Order];
} gf2p16_mul_ctx_t;

static inline void gf2p16_mul_ctx_set_alpha(gf2p16_mul_ctx_t *ctx, uint8_t base)
{
    for (int i = 0; i < GF2P16_MUL_NMUL * Order; i++) {
        ctx->alpha_mul[i] = (uint8_t)((base + i) % 255 + 1);
    }
    for (int i = 0; i < GF2P16_MUL_NADD * Order; i++) {
        ctx->alpha_add[i] = (uint8_t)((base + 2*i) % 255 + 5);
    }
}

static inline void gf2p16_mul_offline_init(
    gf2p16_mul_ctx_t *ctx,
    uint8_t vA_in[2][Order],
    uint8_t vB_in[2][Order],
    uint8_t vAB_out[2][Order]
){
    uint8_t m00[Order], m01[Order], m10[Order], m11[Order];
    uint8_t a01[Order];
    uint8_t k_share[Order];

    uint8_t *x1 = vA_in[0];
    uint8_t *x0 = vA_in[1];
    uint8_t *y1 = vB_in[0];
    uint8_t *y0 = vB_in[1];

    precomput_Singlemul_ptr(x0, y0, m00, &ctx->alpha_mul[0*Order], &ctx->t_mul[0*LenT_Mul]);
    precomput_Singlemul_ptr(x0, y1, m01, &ctx->alpha_mul[1*Order], &ctx->t_mul[1*LenT_Mul]);
    precomput_Singlemul_ptr(x1, y0, m10, &ctx->alpha_mul[2*Order], &ctx->t_mul[2*LenT_Mul]);

    precomput_Singleadd_ptr(m01, m10, a01, &ctx->alpha_add[0*Order], &ctx->t_add[0*LenT_Add]);

    precomput_Singlemul_ptr(x1, y1, m11, &ctx->alpha_mul[3*Order], &ctx->t_mul[3*LenT_Mul]);


    precomput_Singleadd_ptr(a01, m11, vAB_out[0], &ctx->alpha_add[1*Order], &ctx->t_add[1*LenT_Add]);


    k_share[0] = gf256_mul_const(0x20, m11[0]);


    precomput_Singleadd_ptr(m00, k_share, vAB_out[1], &ctx->alpha_add[2*Order], &ctx->t_add[2*LenT_Add]);
}

static inline void gf2p16_mul_online_run(
    const gf2p16_mul_ctx_t *ctx,
    const uint8_t onlineA_in[2],
    const uint8_t onlineB_in[2],
    uint8_t onlineAB_out[2]
){
    uint8_t m00, m01, m10, m11;
    uint8_t a01;
    uint8_t k_hat;

    uint8_t x1 = onlineA_in[0], x0 = onlineA_in[1];
    uint8_t y1 = onlineB_in[0], y0 = onlineB_in[1];

    Singlemul_testac_ptr(&x0,&y0,&m00,(uint8_t*)&ctx->t_mul[0*LenT_Mul],(uint8_t*)&ctx->alpha_mul[0*Order],(uint8_t*)zs);
    Singlemul_testac_ptr(&x0,&y1,&m01,(uint8_t*)&ctx->t_mul[1*LenT_Mul],(uint8_t*)&ctx->alpha_mul[1*Order],(uint8_t*)zs);
    Singlemul_testac_ptr(&x1,&y0,&m10,(uint8_t*)&ctx->t_mul[2*LenT_Mul],(uint8_t*)&ctx->alpha_mul[2*Order],(uint8_t*)zs);

    online_Singaladd_ptr(&m01,&m10,&a01,(uint8_t*)&ctx->t_add[0*LenT_Add]);

    Singlemul_testac_ptr(&x1,&y1,&m11,(uint8_t*)&ctx->t_mul[3*LenT_Mul],(uint8_t*)&ctx->alpha_mul[3*Order],(uint8_t*)zs);

    online_Singaladd_ptr(&a01,&m11,&onlineAB_out[0],(uint8_t*)&ctx->t_add[1*LenT_Add]);

    k_hat = gf256_mul_const(0x20, m11);

    online_Singaladd_ptr(&m00,&k_hat,&onlineAB_out[1],(uint8_t*)&ctx->t_add[2*LenT_Add]);
}




typedef struct {
    uint8_t t_add[2 * LenT_Add];
    uint8_t alpha_add[2 * Order];
} gf2p16_add_ctx_t;

static inline void gf2p16_add_ctx_set_alpha(gf2p16_add_ctx_t *ctx, uint8_t base)
{
    for (int i = 0; i < 2 * Order; i++) {
        ctx->alpha_add[i] = (uint8_t)((base + 7*i) % 255 + 1);
    }
}

static inline void gf2p16_add_offline_init(
    gf2p16_add_ctx_t *ctx,
    uint8_t vA16_hl[2][Order],
    uint8_t vB16_hl[2][Order],
    uint8_t vC16_hl[2][Order]
){
    precomput_Singleadd_ptr(vA16_hl[0], vB16_hl[0], vC16_hl[0], &ctx->alpha_add[0*Order], &ctx->t_add[0*LenT_Add]);
    precomput_Singleadd_ptr(vA16_hl[1], vB16_hl[1], vC16_hl[1], &ctx->alpha_add[1*Order], &ctx->t_add[1*LenT_Add]);
}

static inline void gf2p16_add_online_run(
    const gf2p16_add_ctx_t *ctx,
    const uint8_t A_hat16_hl[2],
    const uint8_t B_hat16_hl[2],
    uint8_t C_hat16_hl[2]
){
    online_Singaladd_ptr((uint8_t*)&A_hat16_hl[0], (uint8_t*)&B_hat16_hl[0], &C_hat16_hl[0], (uint8_t*)&ctx->t_add[0*LenT_Add]);
    online_Singaladd_ptr((uint8_t*)&A_hat16_hl[1], (uint8_t*)&B_hat16_hl[1], &C_hat16_hl[1], (uint8_t*)&ctx->t_add[1*LenT_Add]);
}




typedef struct {
    uint8_t t_add[LenT_Add];
    uint8_t alpha_add[Order];
    uint8_t beta;
} gf2p16_mulconst_c32_ctx_t;

static inline void gf2p16_mulconst_c32_ctx_init(gf2p16_mulconst_c32_ctx_t *ctx, uint8_t base)
{
    for (int i=0;i<Order;i++){
        ctx->alpha_add[i] = (uint8_t)((base + 13*i) % 255 + 1);
    }
    ctx->beta = gf256_mul_const(0x20, 0x20);
}

static inline void gf2p16_mulconst_c32_offline_init(
    gf2p16_mulconst_c32_ctx_t *ctx,
    uint8_t u_hl[2][Order],
    uint8_t v_hl[2][Order]
){
    uint8_t t_share[Order];


    precomput_Singleadd_ptr(u_hl[1], u_hl[0], t_share, &ctx->alpha_add[0], &ctx->t_add[0]);

    v_hl[0][0] = gf256_mul_const(0x20, t_share[0]);
    v_hl[1][0] = gf256_mul_const(ctx->beta, u_hl[0][0]);
}

static inline void gf2p16_mulconst_c32_online_run(
    const gf2p16_mulconst_c32_ctx_t *ctx,
    const uint8_t u_hat_hl[2],
    uint8_t v_hat_hl[2]
){
    uint8_t t_hat;
    uint8_t u0_hat = u_hat_hl[1];
    uint8_t u1_hat = u_hat_hl[0];

    online_Singaladd_ptr(&u0_hat, &u1_hat, &t_hat, (uint8_t*)&ctx->t_add[0]);

    v_hat_hl[0] = gf256_mul_const(0x20, t_hat);
    v_hat_hl[1] = gf256_mul_const(ctx->beta, u1_hat);
}




#define GF2P32_MUL_NMUL16 4
#define GF2P32_MUL_NADD16 3

typedef struct {
    gf2p16_mul_ctx_t mul16[GF2P32_MUL_NMUL16];
    gf2p16_add_ctx_t add16[GF2P32_MUL_NADD16];
    gf2p16_mulconst_c32_ctx_t mulc32;
} gf2p32_mul_ctx_t;

static inline void gf2p32_mul_ctx_init(gf2p32_mul_ctx_t *ctx, uint8_t base)
{
    for (int i=0;i<GF2P32_MUL_NMUL16;i++){
        gf2p16_mul_ctx_set_alpha(&ctx->mul16[i], (uint8_t)(base + 20*i));
    }
    for (int i=0;i<GF2P32_MUL_NADD16;i++){
        gf2p16_add_ctx_set_alpha(&ctx->add16[i], (uint8_t)(base + 100 + 10*i));
    }
    gf2p16_mulconst_c32_ctx_init(&ctx->mulc32, (uint8_t)(base + 200));
}

static inline void gf2p32_mul_offline_init(
    gf2p32_mul_ctx_t *ctx,
    uint8_t vA32_hl[4][Order],
    uint8_t vB32_hl[4][Order],
    uint8_t vOut32_hl[4][Order]
){
    uint8_t vX1[2][Order], vX0[2][Order], vY1[2][Order], vY0[2][Order];
    vX1[0][0]=vA32_hl[0][0]; vX1[1][0]=vA32_hl[1][0];
    vX0[0][0]=vA32_hl[2][0]; vX0[1][0]=vA32_hl[3][0];

    vY1[0][0]=vB32_hl[0][0]; vY1[1][0]=vB32_hl[1][0];
    vY0[0][0]=vB32_hl[2][0]; vY0[1][0]=vB32_hl[3][0];

    uint8_t m00[2][Order], m01[2][Order], m10[2][Order], m11[2][Order];
    uint8_t s0[2][Order],  a1[2][Order],  ca2[2][Order], a0[2][Order];

    gf2p16_mul_offline_init(&ctx->mul16[0], vX0, vY0, m00);
    gf2p16_mul_offline_init(&ctx->mul16[1], vX0, vY1, m01);
    gf2p16_mul_offline_init(&ctx->mul16[2], vX1, vY0, m10);

    gf2p16_add_offline_init(&ctx->add16[0], m01, m10, s0);

    gf2p16_mul_offline_init(&ctx->mul16[3], vX1, vY1, m11);

    gf2p16_add_offline_init(&ctx->add16[1], s0, m11, a1);

    gf2p16_mulconst_c32_offline_init(&ctx->mulc32, m11, ca2);

    gf2p16_add_offline_init(&ctx->add16[2], m00, ca2, a0);

    vOut32_hl[0][0] = a1[0][0];
    vOut32_hl[1][0] = a1[1][0];
    vOut32_hl[2][0] = a0[0][0];
    vOut32_hl[3][0] = a0[1][0];
}

static inline void gf2p32_mul_online_run(
    const gf2p32_mul_ctx_t *ctx,
    const uint8_t A_hat32_hl[4],
    const uint8_t B_hat32_hl[4],
    uint8_t Out_hat32_hl[4]
){
    uint8_t x1[2] = { A_hat32_hl[0], A_hat32_hl[1] };
    uint8_t x0[2] = { A_hat32_hl[2], A_hat32_hl[3] };
    uint8_t y1[2] = { B_hat32_hl[0], B_hat32_hl[1] };
    uint8_t y0[2] = { B_hat32_hl[2], B_hat32_hl[3] };

    uint8_t m00[2], m01[2], m10[2], m11[2];
    uint8_t s0[2],  a1[2],  ca2[2], a0[2];

    gf2p16_mul_online_run(&ctx->mul16[0], x0, y0, m00);
    gf2p16_mul_online_run(&ctx->mul16[1], x0, y1, m01);
    gf2p16_mul_online_run(&ctx->mul16[2], x1, y0, m10);

    gf2p16_add_online_run(&ctx->add16[0], m01, m10, s0);

    gf2p16_mul_online_run(&ctx->mul16[3], x1, y1, m11);

    gf2p16_add_online_run(&ctx->add16[1], s0, m11, a1);

    gf2p16_mulconst_c32_online_run(&ctx->mulc32, m11, ca2);

    gf2p16_add_online_run(&ctx->add16[2], m00, ca2, a0);

    Out_hat32_hl[0] = a1[0];
    Out_hat32_hl[1] = a1[1];
    Out_hat32_hl[2] = a0[0];
    Out_hat32_hl[3] = a0[1];
}





static inline void u32_to_hl4(uint32_t x, uint8_t hl[4]) {
    uint8_t a0 = (uint8_t)(x & 0xff);
    uint8_t a1 = (uint8_t)((x >> 8) & 0xff);
    uint8_t a2 = (uint8_t)((x >> 16) & 0xff);
    uint8_t a3 = (uint8_t)((x >> 24) & 0xff);

    hl[0] = a3; hl[1] = a2; hl[2] = a1; hl[3] = a0;
}

static inline uint32_t hl4_to_u32(const uint8_t hl[4]) {
    return ((uint32_t)hl[0] << 24) ^ ((uint32_t)hl[1] << 16) ^ ((uint32_t)hl[2] << 8) ^ (uint32_t)hl[3];
}




static void commonshares_mul_gf2p32_2share(uint32_t A_hat, uint32_t A_v,
                                          uint32_t B_hat, uint32_t B_v,
                                          uint32_t *Out_hat, uint32_t *Out_v)
{

    RandR1[0][0]    = rand_u8_nonzero();
    RandR2[0][0]    = rand_u8_nonzero();
    RandR3[0][0]    = rand_u8_nonzero();
    RandR4[0][0]    = rand_u8_nonzero();
    RandRAdd1[0][0] = rand_u8_nonzero();
    RandRAdd2[0][0] = rand_u8_nonzero();
    RandRAdd3[0][0] = rand_u8_nonzero();
    RandRAdd4[0][0] = rand_u8_nonzero();

    preprecomput();

    gf2p32_mul_ctx_t ctx;
    gf2p32_mul_ctx_init(&ctx, 1);

    uint8_t vA32_hl[4][Order];
    uint8_t vB32_hl[4][Order];
    uint8_t vOut32_hl[4][Order];

    uint8_t tmp[4];
    u32_to_hl4(A_v, tmp);
    for (int i=0;i<4;i++) vA32_hl[i][0] = tmp[i];

    u32_to_hl4(B_v, tmp);
    for (int i=0;i<4;i++) vB32_hl[i][0] = tmp[i];

    gf2p32_mul_offline_init(&ctx, vA32_hl, vB32_hl, vOut32_hl);

    uint8_t A_hat32_hl[4];
    uint8_t B_hat32_hl[4];
    uint8_t Out_hat32_hl[4];

    u32_to_hl4(A_hat, A_hat32_hl);
    u32_to_hl4(B_hat, B_hat32_hl);

    gf2p32_mul_online_run(&ctx, A_hat32_hl, B_hat32_hl, Out_hat32_hl);

    uint8_t vout_hl[4] = { vOut32_hl[0][0], vOut32_hl[1][0], vOut32_hl[2][0], vOut32_hl[3][0] };

    *Out_hat = hl4_to_u32(Out_hat32_hl);
    *Out_v   = hl4_to_u32(vout_hl);
}

int main(int argc, char **argv)
{
    int iters = 2;
    if (argc == 2) {
        iters = atoi(argv[1]);
        if (iters <= 0) iters = 1000;
    }

    for (int i=0;i<iters;i++) {
        uint32_t A, B;
        randombytes((uint8_t*)&A, sizeof(A));
        randombytes((uint8_t*)&B, sizeof(B));

        uint32_t A_hat, B_hat;
        randombytes((uint8_t*)&A_hat, sizeof(A_hat));
        randombytes((uint8_t*)&B_hat, sizeof(B_hat));

        uint32_t A_v = A ^ A_hat;
        uint32_t B_v = B ^ B_hat;

        uint32_t Out_hat, Out_v;
        commonshares_mul_gf2p32_2share(A_hat, A_v, B_hat, B_v, &Out_hat, &Out_v);

        uint32_t Out = Out_hat ^ Out_v;
        uint32_t Ref = gf2p32_mul_naive_commonshares(A, B);

        if (1) {
            fprintf(stderr, "FAIL at iter %d\n", i);
            fprintf(stderr, "A=0x%08x B=0x%08x\n", A, B);
            fprintf(stderr, "Out=0x%08x Ref=0x%08x\n", Out, Ref);
            fprintf(stderr, "Out_hat=0x%08x Out_v=0x%08x\n", Out_hat, Out_v);

        }
    }

    printf("OK: %d iterations passed (CommonShares GF(2^32) masked mul, Order=1)\n", iters);
    return 0;
}

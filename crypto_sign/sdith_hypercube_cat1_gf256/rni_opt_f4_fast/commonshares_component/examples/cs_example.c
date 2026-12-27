
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>

#include "commonshares_masking_gf2p32.h"


#if defined(__linux__)
  #include <sys/random.h>
static void cs_rng(uint8_t *out, size_t outlen, void *user) {
    (void)user;
    while (outlen) {
        ssize_t n = getrandom(out, outlen, 0);
        if (n < 0) {
            if (errno == EINTR) continue;
            perror("getrandom");
            exit(1);
        }
        out += (size_t)n;
        outlen -= (size_t)n;
    }
}
#else
static void cs_rng(uint8_t *out, size_t outlen, void *user) {
    (void)user;
    FILE *f = fopen("/dev/urandom", "rb");
    if (!f) { perror("fopen /dev/urandom"); exit(1); }
    if (fread(out, 1, outlen, f) != outlen) { perror("fread"); exit(1); }
    fclose(f);
}
#endif


static uint8_t gf256_mul_naive(uint8_t x, uint8_t y) {
    const uint16_t B = 0x11b;
    uint16_t xx = x;
    uint16_t r = 0;
    for (uint8_t i=0;i<8;i++) r ^= (-(uint16_t)((y>>i)&1u)) & (xx<<i);
    for (int i=15;i>=8;i--)  r ^= (-(uint16_t)((r>>i)&1u)) & (B<<(i-8));
    return (uint8_t)r;
}

#define SDITH_IRRED_CST_GF2P16 0x20
#define SDITH_IRRED_CST_GF2P32 0x2000

static uint16_t gf2p16_mul_naive(uint16_t x, uint16_t y) {
    uint8_t *xx = (uint8_t*)&x;
    uint8_t *yy = (uint8_t*)&y;
    uint16_t a0 = gf256_mul_naive(xx[0], yy[0]);
    uint16_t a1 = gf256_mul_naive(xx[0], yy[1]) ^ gf256_mul_naive(xx[1], yy[0]);
    uint16_t a2 = gf256_mul_naive(xx[1], yy[1]);
    a1 ^= a2;
    a0 ^= gf256_mul_naive(SDITH_IRRED_CST_GF2P16, (uint8_t)a2);
    return (uint16_t)((a1 << 8) | a0);
}
static uint32_t gf2p32_mul_naive(uint32_t x, uint32_t y) {
    uint16_t *xx = (uint16_t*)&x;
    uint16_t *yy = (uint16_t*)&y;
    uint32_t a0 = gf2p16_mul_naive(xx[0], yy[0]);
    uint32_t a1 = gf2p16_mul_naive(xx[0], yy[1]) ^ gf2p16_mul_naive(xx[1], yy[0]);
    uint32_t a2 = gf2p16_mul_naive(xx[1], yy[1]);
    a1 ^= a2;
    a0 ^= gf2p16_mul_naive(SDITH_IRRED_CST_GF2P32, (uint16_t)a2);
    return (a1 << 16u) | a0;
}

static uint32_t rand_u32(void) {
    uint32_t x;
    cs_rng((uint8_t*)&x, sizeof(x), NULL);
    return x;
}

int main(int argc, char **argv) {
    int iters = 200;
    if (argc > 1) iters = atoi(argv[1]);

    cs_gf2p32_ctx_t ctx;
    cs_gf2p32_ctx_init(&ctx, cs_rng, NULL, 7);

    for (int i=0;i<iters;i++) {
        uint32_t a = rand_u32();
        uint32_t b = rand_u32();

        uint32_t a_v = rand_u32();
        uint32_t b_v = rand_u32();
        uint32_t a_hat = a ^ a_v;
        uint32_t b_hat = b ^ b_v;

        cs_gf2p32_offline_t st;
        cs_gf2p32_offline(&ctx, a_v, b_v, &st);

        uint32_t out_hat = cs_gf2p32_online(&st, a_hat, b_hat);
        uint32_t out_v = st.out_v;
        uint32_t out = out_hat ^ out_v;

        uint32_t ref = gf2p32_mul_naive(a, b);
        if (out != ref) {
            printf("FAIL at %d\n", i);
            printf("a=%08x b=%08x\n", a, b);
            printf("out=%08x ref=%08x\n", out, ref);
            return 1;
        }
    }

    printf("OK: %d iterations passed (CommonShares GF(2^32) masked mul, Order=1)\n", iters);
    return 0;
}

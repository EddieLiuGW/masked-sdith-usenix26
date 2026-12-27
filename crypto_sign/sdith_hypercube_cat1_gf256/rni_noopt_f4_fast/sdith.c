#include "sdith.h"

#include <string.h>
#include <stdlib.h>
#include <assert.h>
#include "randombytes.h"
#if !defined(__x86_64__) && !defined(__i386__)

#ifndef aligned_alloc
#define aligned_alloc(alignment, size) malloc(size)
#endif
#endif

#include "assertions.h"
#include "gf256.h"
#include "gf2p32.h"
#include "param.h"
#include "rng.h"
#include "rand_count.h"
#if SDITH_PROFILE >= 10
#include "aes/aes128_ctrle.h"
#include "aes/aes_ansi_ref.h"
#include "aes/aes_ansi_masked.h"
#endif
#ifdef SDITH_USE_MASKED_SK
#include "rng_masked.h"
#include "sha3_mpc/KeccakMPCHash.h"
#if defined(SDITH_CS_USE_ARMV7M_GF2P32) && defined(__arm__) && defined(__GNUC__) && \
    (defined(__ARM_ARCH_7M__) || defined(__ARM_ARCH_7EM__))
extern void sdith_gf2p32_sni_mul_2share_armv7m(uint32_t a0, uint32_t a1,
                                               uint32_t b0, uint32_t b1,
                                               uint32_t r,
                                               uint32_t *c0, uint32_t *c1);
#define SDITH_HAVE_ARMV7M_GF2P32_COMPONENTS 1
#else
#define SDITH_HAVE_ARMV7M_GF2P32_COMPONENTS 0
#endif
#endif

#ifdef BENCHMARK
#include "timer.h"
sdith_bench_timer t0, t1, t2, t3, t4, t5, t6, t7;















sdith_bench_timer tl4_expandseed;
sdith_bench_timer tl5_treeprg;
sdith_bench_timer tl12_samplefe;
sdith_bench_timer tl20_samplefe_last;
sdith_bench_timer tl21_innerproducts;
sdith_bench_timer tl24_commit;
sdith_bench_timer tl25_hash1;
sdith_bench_timer tl26_expand_chal;
sdith_bench_timer tl29_plain_bcast;
sdith_bench_timer tl31_party_comp;
sdith_bench_timer tl34_hash2;
#endif

#ifdef NO_RANDOM
int randombytes(uint8_t *x, size_t xlen) {
  for (size_t i = 0; i < xlen; ++i) {
    x[i] = rand() & 0xff;
  }
  return 0;
}
#endif

extern uint8_t f_poly[];
extern uint8_t leading_coefficients_of_lj_for_S[];


void remove_one_degree_factor_from_monic(fpoly_t* out, const fpoly_t* in, fpoly_t in_degree, fpoly_t alpha) {
    out[in_degree-1] = 1;
    for(int i=in_degree-2; i>=0; i--)
        out[i] = in[i+1] ^ mul_gf256_naive(alpha, out[i+1]);
}

typedef struct isd_instance_struct {
  seed_t H_a_seed;
  ha_slice_t H_a[PAR_ha_nslice][PARAM_k] __attribute__((aligned (32)));
  fsd_t y[PAR_y_size];
  fpoly_t s_A[PARAM_k];
  fpoly_t q_poly[PARAM_d][PAR_wd];
  fpoly_t p_poly[PARAM_d][PAR_wd];
} isd_instance_t;

static void generate_inhomogeneous_sd_instance_into(sdith_compressed_key_t const* sk, isd_instance_t* reps) {
  memset(reps, 0, sizeof(*reps));
  ASSERT_DRAMATICALLY(((uint64_t) (reps->H_a[0])) % 32 == 0, "bug!");
  XOF_CTX *rng_ctx = sdith_rng_create_xof_ctx((void*)sk->m_seed, PARAM_seed_size);
  uint8_t* random_tape = (uint8_t*)aligned_alloc(32, 8192);
  REQUIRE_DRAMATICALLY(random_tape != NULL, "random_tape alloc failed");
  memset(random_tape, 0, 8192);
  sdith_xof_next_bytes(rng_ctx, random_tape, 8192);

#ifndef NDEBUG
  fprintf(stdout, "sk seed: %s\n", hexmem(sk->m_seed, 16));
  fprintf(stdout, "derived random_tape: %s\n", hexmem(random_tape, 64));
#endif

  uint8_t* random_tape_ptr = random_tape;


  fsd_t x[PARAM_d][PAR_md];
  memset(x, 0, sizeof(x));
  fpoly_t s[PARAM_d][PAR_md];
  memset(s, 0, sizeof(s));

  for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
    uint8_t non_zero_pos[PAR_wd];
    fsd_t non_zero_val[PAR_wd];

    uint64_t i = 0;
    while (i < PAR_wd) {

      non_zero_pos[i] = *(random_tape_ptr++);
      if (non_zero_pos[i] >= PAR_md) {

        continue;
      }


      uint8_t is_redundant = 0;
      for (uint64_t j = 0; j < i; ++j) {
        if (non_zero_pos[i] == non_zero_pos[j]) {
          is_redundant = 1;
        }
      }
      if (!is_redundant) {
        i++;
      }
    }

    i = 0;
    while (i < PAR_wd) {

      non_zero_val[i] = *(random_tape_ptr++);
      if (non_zero_val[i] == 0) {

        continue;
      }
      i++;
    }


    for (uint64_t i_md = 0; i_md < PAR_md; ++i_md) {
      for (uint64_t j = 0; j < PAR_wd; ++j) {
        x[i_d][i_md] ^= non_zero_val[j] * (i_md == non_zero_pos[j]);
      }
    }


    fpoly_t q[PAR_wd + 1];
    memset(q, 0, sizeof(q));
    q[0] = 1;
    for (uint64_t i_wd = 0; i_wd < PAR_wd; ++i_wd) {
      for (uint64_t j = i_wd + 1; j >= 1; --j) {
        q[j] = q[j-1] ^ mul_gf256_naive(q[j], non_zero_pos[i_wd]);
      }
      q[0] = mul_gf256_naive(q[0], non_zero_pos[i_wd]);
    }
    memcpy(reps->q_poly[i_d], q, sizeof(reps->q_poly[i_d]));



    fpoly_t p[PAR_wd];
    memset(p, 0, sizeof(p));
    for (uint64_t i_md = 0; i_md < PAR_md; ++i_md) {
      fpoly_t scalar = mul_gf256_naive(leading_coefficients_of_lj_for_S[i_md], x[i_d][i_md]);

      fpoly_t temp[PAR_md];
      memset(temp, 0, sizeof(temp));
      remove_one_degree_factor_from_monic(temp, f_poly, PAR_md, i_md);
      for (uint64_t j = 0; j < PAR_md; j++) {
        s[i_d][j] ^= mul_gf256_naive(temp[j], scalar);
      }

      remove_one_degree_factor_from_monic(temp, q, PAR_wd, i_md);
      for (uint64_t j = 0; j < PAR_wd; j++) {
        p[j] ^= mul_gf256_naive(temp[j], scalar);
      }
    }
    memcpy(reps->p_poly[i_d], p, sizeof(reps->p_poly[i_d]));
  }


  fpoly_t *s_full = (fpoly_t*) s;
  for (uint64_t i = 0; i < PARAM_k; i++) {
    reps->s_A[i] = s_full[i];
  }

  fpoly_t s_B[PAR_y_size];
  for (uint64_t i = 0; i < PAR_y_size; i++) {
    s_B[i] = s_full[PARAM_k + i];
  }


  seed_t H_a_seed;
  memcpy(H_a_seed, random_tape_ptr, PARAM_seed_size);
  memcpy(reps->H_a_seed, H_a_seed, PARAM_seed_size);
  random_tape_ptr += PARAM_seed_size;
  XOF_CTX *H_a_rng_ctx = sdith_rng_create_xof_ctx(H_a_seed, PARAM_seed_size);


  memset(reps->H_a, 0, sizeof(reps->H_a));
  fsd_t H_a_row[PAR_y_size];
  for (uint64_t j=0; j<PARAM_k; ++j) {
    sdith_xof_next_bytes(H_a_rng_ctx, H_a_row, PAR_y_size);
#if (PAR_ha_nslice>1)
    for (uint64_t slice = 0; slice < PAR_ha_nslice - 1u; ++slice) {
      memcpy(reps->H_a[slice][j], H_a_row + slice * 128, 128);
    }
#endif
    memcpy(reps->H_a[PAR_ha_nslice - 1][j], H_a_row + (PAR_ha_nslice - 1) * 128, PAR_y_size%128);
  }
  sdith_rng_free_xof_ctx(H_a_rng_ctx);


  ha_slice_t y[PAR_ha_nslice];
  {
    memset(y, 0, sizeof(y));
    memcpy(y, s_B, PAR_y_size);
    for (uint64_t slice = 0; slice < PAR_ha_nslice; ++slice) {
      gf256_vec_mat128cols_muladd_ct(y[slice], reps->s_A, reps->H_a[slice], PARAM_k);
    }
    memcpy(reps->y, y, PAR_y_size);
  }


#ifndef NDEBUG
  fpoly_t recomputed_s[PARAM_d][PAR_md];
  fpoly_t* s_raw = (fpoly_t*) recomputed_s;
  memcpy(s_raw, reps->s_A, PARAM_k);
  memcpy(&s_raw[PARAM_k], reps->y, PAR_y_size);
  for (uint64_t k=0; k<PARAM_k; ++k) {
    for (uint64_t j = 0; j < PAR_y_size; ++j) {
      s_raw[PARAM_k + j] ^= mul_gf256_naive(reps->H_a[j / 128u][k][j % 128u], reps->s_A[k]);
    }
  }

  for (uint64_t i_d=0; i_d<PARAM_d; ++i_d) {

    fsd_t reconstructed_x[PAR_md];
    for (uint64_t k=0; k<PAR_md; ++k) {
      fsd_t c = 0;
      for (uint64_t j=PAR_md; j>=1; --j) {
        c = mul_gf256_naive(c, k) ^ recomputed_s[i_d][j-1];
      }
      reconstructed_x[k] = c;
    }
    int64_t weight = 0;
    for (uint64_t i = 0; i < PAR_md; i++) {
      if (reconstructed_x[i] != 0) weight++;
    }
    REQUIRE_DRAMATICALLY(weight == PAR_wd, "Hamming weight of solution exceeds required weight: %ld != %d", weight, PAR_wd);


    for (uint64_t k=0; k<PAR_md; ++k) {
      if (reconstructed_x[k] == 0) continue;

      fsd_t c = 1;
      for (uint64_t j=PAR_wd; j>=1; --j) {
        c = mul_gf256_naive(c, k) ^ reps->q_poly[i_d][j-1];
      }
      REQUIRE_DRAMATICALLY(c == 0, "Q poly didn't cancel out on non-zero x[%ld]: %d", k, c);
    }


    fpoints_t r = 1084129906;
    fpoints_t sr = 0;
    for (uint64_t j=PAR_md; j>=1; --j) {
      sr = fpoints_mul(sr, r) ^ recomputed_s[i_d][j-1];
    }
    fpoints_t qr = 1;
    for (uint64_t j=PAR_wd; j>=1; --j) {
      qr = fpoints_mul(qr, r) ^ reps->q_poly[i_d][j-1];
    }
    fpoints_t pr = 0;
    for (uint64_t j=PAR_wd; j>=1; --j) {
      pr = fpoints_mul(pr, r) ^ reps->p_poly[i_d][j-1];
    }
    fpoints_t fr = 1;
    for (uint64_t j=PAR_md; j>=1; --j) {
      fr = fpoints_mul(fr, r) ^ f_poly[j-1];
    }
    REQUIRE_DRAMATICALLY((fpoints_mul(sr, qr) ^ fpoints_mul(pr, fr)) == 0, "SQ-PF!=0");
  }
#endif
  sdith_rng_free_xof_ctx(rng_ctx);
  memcpy(reps->H_a_seed, H_a_seed, PARAM_seed_size);
  sdith_secure_zero(random_tape, 8192);
  free(random_tape);
  return;
}

void keygen(sdith_compressed_pubkey_t* pk, sdith_compressed_key_t* sk) {

  sdith_randombytes_scheme(sk->m_seed, PARAM_seed_size);
#ifndef NDEBUG
  fprintf(stdout, "sk->m_seed: %s\n", hexmem(sk->m_seed, PARAM_seed_size));
#endif


  isd_instance_t* instance = (isd_instance_t*)malloc(sizeof(*instance));
  REQUIRE_DRAMATICALLY(instance != NULL, "keygen temporary allocation failed");
  generate_inhomogeneous_sd_instance_into(sk, instance);

  memcpy(pk->H_a_seed, instance->H_a_seed, PARAM_seed_size);
  for (uint64_t i = 0; i < PAR_y_size; i++) {
    pk->y[i] = instance->y[i];
  }
  memset(instance, 0, sizeof(*instance));
  free(instance);
}

void uncompress_key(sdith_compressed_pubkey_t const* pk, sdith_compressed_key_t const* sk, sdith_full_pubkey_t* u_pk,
                    sdith_full_key_t* u_sk) {
  isd_instance_t* instance = (isd_instance_t*)malloc(sizeof(*instance));
  REQUIRE_DRAMATICALLY(instance != NULL, "uncompress_key temporary allocation failed");
  generate_inhomogeneous_sd_instance_into(sk, instance);

  memcpy(u_sk->q_poly, instance->q_poly, sizeof(instance->q_poly));
  memcpy(u_sk->p_poly, instance->p_poly, sizeof(instance->p_poly));
  memcpy(&u_sk->compressed_pubkey, pk, sizeof(u_sk->compressed_pubkey));
  memcpy(u_sk->s_A, instance->s_A, PARAM_k);

  if (u_pk != NULL) {
    memcpy(&u_pk->compressed_pubkey, pk, sizeof(u_pk->compressed_pubkey));
    memcpy(u_pk->H_a, instance->H_a, sizeof(instance->H_a));
  }

  memset(instance, 0, sizeof(*instance));
  free(instance);
}

void uncompress_pubkey(sdith_compressed_pubkey_t const* pk, sdith_full_pubkey_t* u_pk) {

  seed_t H_a_seed;
  memcpy(H_a_seed, pk->H_a_seed, PARAM_seed_size);
  XOF_CTX *H_a_rng_ctx = sdith_rng_create_xof_ctx(H_a_seed, PARAM_seed_size);
  memset(u_pk->H_a, 0, sizeof(u_pk->H_a));
  fsd_t H_a_row[PAR_y_size];
  for (uint64_t j=0; j<PARAM_k; ++j) {
    sdith_xof_next_bytes(H_a_rng_ctx, H_a_row, PAR_y_size);
#if (PAR_ha_nslice>1)
    for (uint64_t slice = 0; slice < PAR_ha_nslice - 1; ++slice) {
      memcpy(u_pk->H_a[slice][j], H_a_row + slice * 128, 128);
    }
#endif
    memcpy(u_pk->H_a[PAR_ha_nslice - 1][j], H_a_row + (PAR_ha_nslice - 1) * 128, PAR_y_size%128);
  }
  sdith_rng_free_xof_ctx(H_a_rng_ctx);
  u_pk->compressed_pubkey = *pk;
}

void serialize_pk(FILE* F, sdith_compressed_pubkey_t const* pk) {

  if (1!=fwrite(pk->H_a_seed, PARAM_seed_size, 1, F)) abort();
  if (1!=fwrite(pk->y, PAR_y_size, 1, F)) abort();
}

void deserialize_pk(FILE* F, sdith_compressed_pubkey_t* pk) {
  if (1!=fread(pk->H_a_seed, PARAM_seed_size, 1, F)) abort();
  if (1!=fread(pk->y, PAR_y_size, 1, F)) abort();
}

void serialize_sk(FILE* F, sdith_compressed_key_t const* sk) {
  if (1!=fwrite(sk->m_seed, PARAM_seed_size, 1, F)) abort();
}

void deserialize_sk(FILE* F, sdith_compressed_key_t* sk) {
  if (1!=fread(sk->m_seed, PARAM_seed_size, 1, F)) abort();
}

void xor_equals(mpc_share_t* x, const mpc_share_t* y) {
  uint8_t* x_raw = (uint8_t*) x;
  uint8_t const* y_raw = (uint8_t const*) y;
  for (uint64_t i = 0; i < sizeof(mpc_share_t); i++) {
    x_raw[i] ^= y_raw[i];
  }
}

#if SDITH_PROFILE >= 10









static inline uint32_t sdith_load_le32(const uint8_t* p) {
  return ((uint32_t)p[0]) |
         ((uint32_t)p[1] << 8) |
         ((uint32_t)p[2] << 16) |
         ((uint32_t)p[3] << 24);
}

static inline void sdith_store_le32(uint8_t* p, uint32_t x) {
  p[0] = (uint8_t)(x);
  p[1] = (uint8_t)(x >> 8);
  p[2] = (uint8_t)(x >> 16);
  p[3] = (uint8_t)(x >> 24);
}

static inline void sdith_prg_make_iv(uint8_t iv_out[16], void const* salt, uint32_t twk) {

  memcpy(iv_out, salt, 16);

  uint32_t w3 = sdith_load_le32(iv_out + 12);
  w3 += twk;
  sdith_store_le32(iv_out + 12, w3);
}
#endif

#if 0
typedef struct {
  uint8_t share_raw[(params::s_A_size)  + params::w * 2  +
                    params::t * 3  * 3  ];
} mpc_share_raw_t;

inline void operator^=(mpc_share_raw_t& x, mpc_share_raw_t y) {
  for (uint64_t i = 0; i < sizeof(x.share_raw); i++) {
    x.share_raw[i] ^= y.share_raw[i];
  }
}
#endif


void expand_mpc_share_from_seed(mpc_share_t* share, const seed_t seed) {





#if SDITH_PROFILE >= 10
  struct aes128_ctrle_state prg;
  aes128_ctrle_init_key_ivzero_ref(&prg, seed);
  aes128_ctrle_get_bytes_ref(&prg, share, sizeof(mpc_share_t));
#else
  XOF_CTX* rng_ctx = sdith_rng_create_xof_ctx((void*)seed, PARAM_seed_size);
  sdith_xof_next_bytes(rng_ctx, share, sizeof(mpc_share_t));
#endif
  for (uint64_t i_d=0; i_d < PARAM_d; ++i_d) {
    for (uint64_t i = 0; i < PARAM_t; i++) {
      share->a[i_d][i] &= PAR_fpoint_mask;
      share->b[i_d][i] &= PAR_fpoint_mask;
      share->c[i] &= PAR_fpoint_mask;
    }
  }
#if SDITH_PROFILE < 10
  sdith_rng_free_xof_ctx(rng_ctx);
#endif
}

void expand_mpc_share_from_seed4(mpc_share_t** share, void **seed_ptr, void const* salt,
                                const uint16_t leaf_idx[4]) {
#if SDITH_PROFILE >= 10
  for (uint64_t k = 0; k < 4; ++k) {
    uint8_t iv[16];
    sdith_prg_make_iv(iv, salt, (uint32_t)leaf_idx[k]);

    struct aes128_ctrle_state prg;
    aes128_ctrle_init_key_iv_ref(&prg, seed_ptr[k], iv);
    aes128_ctrle_get_bytes_ref(&prg, share[k], sizeof(mpc_share_t));

    for (uint64_t i_d=0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i = 0; i < PARAM_t; i++) {
        share[k]->a[i_d][i] &= PAR_fpoint_mask;
        share[k]->b[i_d][i] &= PAR_fpoint_mask;
        share[k]->c[i] &= PAR_fpoint_mask;
      }
    }
  }
#else
  (void)salt;
  (void)leaf_idx;
  XOF4_CTX* rng_ctx = sdith_rng_create_xof4_ctx(seed_ptr, PARAM_seed_size);
  sdith_xof4_next_bytes(rng_ctx, (void**)share, sizeof(mpc_share_t));
  for (uint64_t k = 0; k < 4; ++k) {
    for (uint64_t i_d=0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i = 0; i < PARAM_t; i++) {
        share[k]->a[i_d][i] &= PAR_fpoint_mask;
        share[k]->b[i_d][i] &= PAR_fpoint_mask;
        share[k]->c[i] &= PAR_fpoint_mask;
      }
    }
  }
  sdith_rng_free_xof4_ctx(rng_ctx);
#endif
}




void expand_last_mpc_share_from_seed(mpc_share_t* share, const seed_t seed, void const* salt,
                                     uint16_t leaf_idx) {

#if SDITH_PROFILE >= 10
  (void)salt;
  (void)leaf_idx;
  uint8_t iv[16];
  sdith_prg_make_iv(iv, salt, (uint32_t)leaf_idx);

  struct aes128_ctrle_state prg;
  aes128_ctrle_init_key_iv_ref(&prg, seed, iv);
  aes128_ctrle_get_bytes_ref(&prg, &share->a, PARAM_d * PARAM_t * 2 * sizeof(fpoints_t));
#else
  (void)salt;
  (void)leaf_idx;
  XOF_CTX* rng_ctx = sdith_rng_create_xof_ctx((void*)seed, PARAM_seed_size);
  sdith_xof_next_bytes(rng_ctx, &share->a, PARAM_d * PARAM_t * 2 * sizeof(fpoints_t));
#endif
  for (uint64_t i_d=0; i_d < PARAM_d; ++i_d) {
    for (uint64_t i = 0; i < PARAM_t; ++i) {
      share->a[i_d][i] &= PAR_fpoint_mask;
      share->b[i_d][i] &= PAR_fpoint_mask;
    }
  }
#if SDITH_PROFILE < 10
  sdith_rng_free_xof_ctx(rng_ctx);
#endif
}






















#if SDITH_PROFILE >= 10

static inline void sdith_store_be64(uint8_t dst[8], uint64_t x)
{
  dst[0] = (uint8_t)(x >> 56);
  dst[1] = (uint8_t)(x >> 48);
  dst[2] = (uint8_t)(x >> 40);
  dst[3] = (uint8_t)(x >> 32);
  dst[4] = (uint8_t)(x >> 24);
  dst[5] = (uint8_t)(x >> 16);
  dst[6] = (uint8_t)(x >> 8);
  dst[7] = (uint8_t)(x);
}

static void sdith_aes_mmo_hash16(uint8_t out[16], const uint8_t iv[16], const uint8_t* msg,
                                size_t msg_len)
{




  uint8_t H[16];
  memcpy(H, iv, 16);


  size_t off = 0;
  while (off + 16 <= msg_len) {
    uint8_t rk[16 * 11];
    uint8_t tmp[16];
    const uint8_t* blk = msg + off;


    aes128_set_key_ref(rk, H);
    aes128_encrypt_1block_ref(tmp, blk, rk);
    for (size_t j = 0; j < 16; j++) {
      H[j] = (uint8_t)(tmp[j] ^ blk[j]);
    }


    memset(rk, 0, sizeof(rk));
    memset(tmp, 0, sizeof(tmp));

    off += 16;
  }


  uint64_t bit_len = (uint64_t)msg_len * 8u;
  uint8_t blk0[16];
  memset(blk0, 0, sizeof(blk0));

  size_t rem = msg_len - off;
  if (rem > 0) {
    memcpy(blk0, msg + off, rem);
  }
  blk0[rem] = 0x80;

  if (rem <= (16u - 1u - 8u)) {

    sdith_store_be64(&blk0[16 - 8], bit_len);

    uint8_t rk[16 * 11];
    uint8_t tmp[16];
    aes128_set_key_ref(rk, H);
    aes128_encrypt_1block_ref(tmp, blk0, rk);
    for (size_t j = 0; j < 16; j++) {
      H[j] = (uint8_t)(tmp[j] ^ blk0[j]);
    }
    memset(rk, 0, sizeof(rk));
    memset(tmp, 0, sizeof(tmp));
  } else {

    {
      uint8_t rk[16 * 11];
      uint8_t tmp[16];
      aes128_set_key_ref(rk, H);
      aes128_encrypt_1block_ref(tmp, blk0, rk);
      for (size_t j = 0; j < 16; j++) {
        H[j] = (uint8_t)(tmp[j] ^ blk0[j]);
      }
      memset(rk, 0, sizeof(rk));
      memset(tmp, 0, sizeof(tmp));
    }

    uint8_t blk1[16];
    memset(blk1, 0, sizeof(blk1));
    sdith_store_be64(&blk1[16 - 8], bit_len);

    uint8_t rk[16 * 11];
    uint8_t tmp[16];
    aes128_set_key_ref(rk, H);
    aes128_encrypt_1block_ref(tmp, blk1, rk);
    for (size_t j = 0; j < 16; j++) {
      H[j] = (uint8_t)(tmp[j] ^ blk1[j]);
    }
    memset(rk, 0, sizeof(rk));
    memset(tmp, 0, sizeof(tmp));
    memset(blk1, 0, sizeof(blk1));
  }

  memcpy(out, H, 16);
  memset(H, 0, sizeof(H));
  memset(blk0, 0, sizeof(blk0));
}

static void sdith_aes_hash256_commit(uint8_t out[32], const uint8_t* msg, size_t msg_len)
{

  static const uint8_t iv0[16] = {
      'S', 'D', 'i', 'T', 'H', '-', 'C', 'O', 'M', '0', 0, 0, 0, 0, 0, 0};
  static const uint8_t iv1[16] = {
      'S', 'D', 'i', 'T', 'H', '-', 'C', 'O', 'M', '1', 0, 0, 0, 0, 0, 0};

  sdith_aes_mmo_hash16(out + 0, iv0, msg, msg_len);
  sdith_aes_mmo_hash16(out + 16, iv1, msg, msg_len);
}








static void sdith_aes_mmo_hash16_masked(uint8_t out[16], const uint8_t iv[16],
                                       const uint8_t* msg0, const uint8_t* msg1,
                                       size_t msg_len)
{

  uint8_t H_sh[2][16];
  memcpy(H_sh[0], iv, 16);
  memset(H_sh[1], 0, 16);

  size_t off = 0;
  while (off + 16 <= msg_len) {
    uint8_t blk_sh[2][16];
    uint8_t tmp_sh[2][16];

    memcpy(blk_sh[0], msg0 + off, 16);
    memcpy(blk_sh[1], msg1 + off, 16);

    aes128_encrypt_1block_masked_oneshot_ref(tmp_sh, (const uint8_t (*)[16])blk_sh,
                                             (const uint8_t (*)[16])H_sh);


    for (size_t j = 0; j < 16; j++) {
      H_sh[0][j] = (uint8_t)(tmp_sh[0][j] ^ blk_sh[0][j]);
      H_sh[1][j] = (uint8_t)(tmp_sh[1][j] ^ blk_sh[1][j]);
    }

    memset(blk_sh, 0, sizeof(blk_sh));
    memset(tmp_sh, 0, sizeof(tmp_sh));

    off += 16;
  }


  uint64_t bit_len = (uint64_t)msg_len * 8u;
  uint8_t blk0_sh[2][16];
  memset(blk0_sh, 0, sizeof(blk0_sh));

  size_t rem = msg_len - off;
  if (rem > 0) {
    memcpy(blk0_sh[0], msg0 + off, rem);
    memcpy(blk0_sh[1], msg1 + off, rem);
  }

  blk0_sh[0][rem] ^= 0x80u;

  if (rem <= (16u - 1u - 8u)) {

    sdith_store_be64(&blk0_sh[0][16 - 8], bit_len);

    uint8_t tmp_sh[2][16];
    aes128_encrypt_1block_masked_oneshot_ref(tmp_sh, (const uint8_t (*)[16])blk0_sh,
                                             (const uint8_t (*)[16])H_sh);
    for (size_t j = 0; j < 16; j++) {
      H_sh[0][j] = (uint8_t)(tmp_sh[0][j] ^ blk0_sh[0][j]);
      H_sh[1][j] = (uint8_t)(tmp_sh[1][j] ^ blk0_sh[1][j]);
    }
    memset(tmp_sh, 0, sizeof(tmp_sh));
  } else {

    {
      uint8_t tmp_sh[2][16];
      aes128_encrypt_1block_masked_oneshot_ref(tmp_sh, (const uint8_t (*)[16])blk0_sh,
                                               (const uint8_t (*)[16])H_sh);
      for (size_t j = 0; j < 16; j++) {
        H_sh[0][j] = (uint8_t)(tmp_sh[0][j] ^ blk0_sh[0][j]);
        H_sh[1][j] = (uint8_t)(tmp_sh[1][j] ^ blk0_sh[1][j]);
      }
      memset(tmp_sh, 0, sizeof(tmp_sh));
    }

    uint8_t blk1_sh[2][16];
    memset(blk1_sh, 0, sizeof(blk1_sh));
    sdith_store_be64(&blk1_sh[0][16 - 8], bit_len);

    uint8_t tmp_sh[2][16];
    aes128_encrypt_1block_masked_oneshot_ref(tmp_sh, (const uint8_t (*)[16])blk1_sh,
                                             (const uint8_t (*)[16])H_sh);
    for (size_t j = 0; j < 16; j++) {
      H_sh[0][j] = (uint8_t)(tmp_sh[0][j] ^ blk1_sh[0][j]);
      H_sh[1][j] = (uint8_t)(tmp_sh[1][j] ^ blk1_sh[1][j]);
    }
    memset(tmp_sh, 0, sizeof(tmp_sh));
    memset(blk1_sh, 0, sizeof(blk1_sh));
  }


  for (size_t j = 0; j < 16; j++) {
    out[j] = (uint8_t)(H_sh[0][j] ^ H_sh[1][j]);
  }

  memset(H_sh, 0, sizeof(H_sh));
  memset(blk0_sh, 0, sizeof(blk0_sh));
}

static void sdith_aes_hash256_commit_masked(uint8_t out[32],
                                            const uint8_t* msg0,
                                            const uint8_t* msg1,
                                            size_t msg_len)
{
  static const uint8_t iv0[16] = {
      'S', 'D', 'i', 'T', 'H', '-', 'C', 'O', 'M', '0', 0, 0, 0, 0, 0, 0};
  static const uint8_t iv1[16] = {
      'S', 'D', 'i', 'T', 'H', '-', 'C', 'O', 'M', '1', 0, 0, 0, 0, 0, 0};

  sdith_aes_mmo_hash16_masked(out + 0, iv0, msg0, msg1, msg_len);
  sdith_aes_mmo_hash16_masked(out + 16, iv1, msg0, msg1, msg_len);
}

#endif

void commit_leaf(void* commitment, void const* leaf_seed, void const* salt, uint16_t iteration, uint16_t leaf_idx) {
  HASH_CTX* share_commit_ctx = sdith_hash_create_hash_ctx(HASH_COM);

  sdith_hash_digest_update(share_commit_ctx, salt, PARAM_salt_size);
  sdith_hash_digest_update(share_commit_ctx, &iteration, sizeof(iteration));
  sdith_hash_digest_update(share_commit_ctx, &leaf_idx, sizeof(leaf_idx));

  sdith_hash_digest_update(share_commit_ctx, leaf_seed, PARAM_seed_size);
  sdith_hash_final(share_commit_ctx, commitment);
  sdith_hash_free_hash_ctx(share_commit_ctx);
}

void commit4_leaf(void **commitment, void **leaf_seed, void * salt, uint16_t iteration, uint16_t *leaf_idx) {
  HASH4_CTX* share_commit4_ctx = sdith_hash_create_hash4_ctx(HASH_COM);

  void *salts[4] = {salt, salt, salt, salt};
  sdith_hash4_digest_update(share_commit4_ctx, salts, PARAM_salt_size);
  void *iters[4] = {&iteration, &iteration, &iteration, &iteration};
  sdith_hash4_digest_update(share_commit4_ctx, iters, sizeof(iteration));
  void *leaves[4] = {&leaf_idx[0], &leaf_idx[1], &leaf_idx[2], &leaf_idx[3]};
  sdith_hash4_digest_update(share_commit4_ctx, leaves, sizeof(uint16_t));

  sdith_hash4_digest_update(share_commit4_ctx, leaf_seed, PARAM_seed_size);
  sdith_hash4_final(share_commit4_ctx, commitment);
  sdith_hash_free_hash4_ctx(share_commit4_ctx);
}









void commit_last_leaf(void* commitment, void const* leaf_seed, mpc_share_t const* aux, void const* salt,
                      uint16_t iteration) {
#if SDITH_PROFILE >= 10




  uint16_t leaf_idx = (1 << PARAM_D) - 1;
  uint8_t msg[PARAM_salt_size + sizeof(iteration) + sizeof(leaf_idx) + PARAM_seed_size +
              (PARAM_k + PARAM_d * PAR_wd * 2) + (PARAM_t * sizeof(fpoints_t))];
  size_t off = 0;
  memcpy(msg + off, salt, PARAM_salt_size);
  off += PARAM_salt_size;
  memcpy(msg + off, &iteration, sizeof(iteration));
  off += sizeof(iteration);
  memcpy(msg + off, &leaf_idx, sizeof(leaf_idx));
  off += sizeof(leaf_idx);
  memcpy(msg + off, leaf_seed, PARAM_seed_size);
  off += PARAM_seed_size;
  memcpy(msg + off, aux, PARAM_k + PARAM_d * PAR_wd * 2);
  off += (PARAM_k + PARAM_d * PAR_wd * 2);
  memcpy(msg + off, aux->c, PARAM_t * sizeof(fpoints_t));

  sdith_aes_hash256_commit((uint8_t*)commitment, msg, sizeof(msg));
  memset(msg, 0, sizeof(msg));
#else
  HASH_CTX* share_commit_ctx = sdith_hash_create_hash_ctx(HASH_COM);

  sdith_hash_digest_update(share_commit_ctx, salt, PARAM_salt_size);
  sdith_hash_digest_update(share_commit_ctx, &iteration, sizeof(iteration));
  uint16_t leaf_idx = (1 << PARAM_D) - 1;
  sdith_hash_digest_update(share_commit_ctx, &leaf_idx, sizeof(leaf_idx));

  sdith_hash_digest_update(share_commit_ctx, leaf_seed, PARAM_seed_size);
  sdith_hash_digest_update(share_commit_ctx, aux, PARAM_k + PARAM_d * PAR_wd * 2);
  sdith_hash_digest_update(share_commit_ctx, aux->c, PARAM_t * sizeof(fpoints_t));
  sdith_hash_final(share_commit_ctx, commitment);
  sdith_hash_free_hash_ctx(share_commit_ctx);
#endif
}









void commit_last_leaf2(void* commitment, void const* leaf_seed, aux_share_t const* aux, void const* salt,
                      uint16_t iteration) {
#if SDITH_PROFILE >= 10

  uint16_t leaf_idx = (1 << PARAM_D) - 1;
  uint8_t msg[PARAM_salt_size + sizeof(iteration) + sizeof(leaf_idx) + PARAM_seed_size +
              (PARAM_k + PARAM_d * PAR_wd * 2) + (PARAM_t * sizeof(fpoints_t))];
  size_t off = 0;
  memcpy(msg + off, salt, PARAM_salt_size);
  off += PARAM_salt_size;
  memcpy(msg + off, &iteration, sizeof(iteration));
  off += sizeof(iteration);
  memcpy(msg + off, &leaf_idx, sizeof(leaf_idx));
  off += sizeof(leaf_idx);
  memcpy(msg + off, leaf_seed, PARAM_seed_size);
  off += PARAM_seed_size;
  memcpy(msg + off, aux, PARAM_k + PARAM_d * PAR_wd * 2);
  off += (PARAM_k + PARAM_d * PAR_wd * 2);
  memcpy(msg + off, aux->c, PARAM_t * sizeof(fpoints_t));

  sdith_aes_hash256_commit((uint8_t*)commitment, msg, sizeof(msg));
  memset(msg, 0, sizeof(msg));
#else
  HASH_CTX* share_commit_ctx = sdith_hash_create_hash_ctx(HASH_COM);

  sdith_hash_digest_update(share_commit_ctx, salt, PARAM_salt_size);
  sdith_hash_digest_update(share_commit_ctx, &iteration, sizeof(iteration));
  uint16_t leaf_idx = (1 << PARAM_D) - 1;
  sdith_hash_digest_update(share_commit_ctx, &leaf_idx, sizeof(leaf_idx));

  sdith_hash_digest_update(share_commit_ctx, leaf_seed, PARAM_seed_size);
  sdith_hash_digest_update(share_commit_ctx, aux, PARAM_k + PARAM_d * PAR_wd * 2);
  sdith_hash_digest_update(share_commit_ctx, aux->c, PARAM_t * sizeof(fpoints_t));
  sdith_hash_final(share_commit_ctx, commitment);
  sdith_hash_free_hash_ctx(share_commit_ctx);
#endif
}














void expand_seed_binary_tree_bfs(sdith_full_key_t const* sk, seed_t root_seed,
                                 salt_t salt, HASH_CTX* msg_commit_ctx, uint8_t iteration,
                                 mpc_share_t* aux, mpc_share_t* sum_share,
                                 mpc_share_t (*main_party_shares)[ 2],
                                 seed_t* seeds, commit_t* commits) {
  const uint64_t num_leafs = (1ul << PARAM_D);

  TREE_PRG_CTX* tree_ctx = sdith_create_tree_prg_ctx(salt);
  memcpy(seeds[0], root_seed, PARAM_seed_size);





  seed_t *previous_level = seeds;
  seed_t *current_level = seeds + 1;
  uint64_t current_level_n = 2;
  uint64_t first_tweak = 1;

#ifdef BENCHMARK
  sdith_bench_timer_start(&tl5_treeprg);
#endif
  for (uint64_t d = 1; d <= PARAM_D; ++d) {
    sdith_tree_prg_seed_expand(tree_ctx, current_level, previous_level, first_tweak, iteration, current_level_n);
    previous_level = current_level;
    current_level = previous_level + current_level_n;
    current_level_n <<= 1;
    first_tweak <<= 1;
  }
#ifdef BENCHMARK
  sdith_bench_timer_end(&tl5_treeprg);
#endif




  seed_t *const leaf_level = previous_level;

  mpc_share_t cur_share;
  for (uint64_t i = 0; i < num_leafs - 1; i += 4) {
    void *leaf_seed_ptr[4] = {leaf_level[i], leaf_level[i+1], leaf_level[i+2], leaf_level[i+3]};
    uint16_t idx[4] = {i, i+1, i+2, i+3};
    void *commits_ptr[4] = {commits[i], commits[i+1], commits[i+2], commits[i+3]};
#ifdef BENCHMARK
    sdith_bench_timer_start(&tl24_commit);
#endif
    commit4_leaf((void**)commits_ptr, (void**)leaf_seed_ptr, salt, iteration, idx);
#ifdef BENCHMARK
    sdith_bench_timer_end(&tl24_commit);
#endif

    mpc_share_t shares[4];
    memset(shares, 0, sizeof(shares));
    mpc_share_t *shares_ptr[4] = {&shares[0], &shares[1], &shares[2], &shares[3]};
#ifdef BENCHMARK
    sdith_bench_timer_start(&tl12_samplefe);
#endif
    expand_mpc_share_from_seed4((mpc_share_t**)shares_ptr, (void**)leaf_seed_ptr, salt, idx);
#ifdef BENCHMARK
    sdith_bench_timer_end(&tl12_samplefe);
#endif

    for (uint64_t k = 0; k < 4; ++k) {

      if (i + k >= num_leafs - 1) {
        break;
      }

      xor_equals(aux, &shares[k]);

      for (uint64_t j = 0; j < PARAM_D; ++j) {
        if ((((i + k) >> (PARAM_D - 1 - j)) & 1) == 0) {
          xor_equals(&main_party_shares[j][0], &shares[k]);
        }
  #ifndef NDEBUG
        if (((i + k) >> (PARAM_D - 1 - j)) & 1) {
          xor_equals(&main_party_shares[j][1], &shares[k]);
        }
  #endif
      }
    }

  }

  {

    memset(&cur_share, 0, sizeof(mpc_share_t));
#ifdef BENCHMARK
    sdith_bench_timer_start(&tl20_samplefe_last);
#endif
    expand_last_mpc_share_from_seed(&cur_share, leaf_level[num_leafs - 1], salt, (uint16_t)(num_leafs - 1));
#ifdef BENCHMARK
    sdith_bench_timer_end(&tl20_samplefe_last);
#endif
    xor_equals(aux, &cur_share);


    memcpy(sum_share->s_A, sk->s_A, PARAM_k);
    memcpy(sum_share->q_poly, sk->q_poly, PARAM_d * PAR_wd);
    memcpy(sum_share->p_poly, sk->p_poly, PARAM_d * PAR_wd);

    #ifdef BENCHMARK
      sdith_bench_timer_init(&t5);
      sdith_bench_timer_start(&t5);
    #endif

#ifdef BENCHMARK
      sdith_bench_timer_start(&tl21_innerproducts);
#endif
    for (uint64_t i = 0; i < PARAM_t; i++) {
      fpoints_t dot_a_b = 0;
      for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
        sum_share->a[i_d][i] = aux->a[i_d][i];
        sum_share->b[i_d][i] = aux->b[i_d][i];
        dot_a_b ^= fpoints_mul_ct(aux->a[i_d][i], aux->b[i_d][i]);
      }
      cur_share.c[i] = dot_a_b ^ aux->c[i];
    }
#ifdef BENCHMARK
      sdith_bench_timer_end(&tl21_innerproducts);
#endif
    #ifdef BENCHMARK
      sdith_bench_timer_end(&t5);
      sdith_bench_timer_count(&t5);
    #endif

    for (uint64_t i = 0; i < PARAM_k; i++) {
      cur_share.s_A[i] = aux->s_A[i] ^ sk->s_A[i];
    }


    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i = 0; i < PAR_wd; i++) {
        cur_share.q_poly[i_d][i] = aux->q_poly[i_d][i] ^ sk->q_poly[i_d][i];
        cur_share.p_poly[i_d][i] = aux->p_poly[i_d][i] ^ sk->p_poly[i_d][i];
      }
    }
    *aux = cur_share;

  #ifndef NDEBUG

    fprintf(stdout, "aux1->s_A[12]: %ld\n", aux->s_A[12]);
    fprintf(stdout, "aux1->p_poly[0][13]: %ld\n", aux->p_poly[0][13]);
    fprintf(stdout, "aux1->q_poly[0][3]: %ld\n", aux->q_poly[0][3]);
    fprintf(stdout, "aux1->a[0][0]: %ld\n", aux->a[0][0]);
    fprintf(stdout, "aux1->b[0][1]: %ld\n", aux->b[0][1]);
    fprintf(stdout, "aux1->c[2]: %ld\n", aux->c[2]);
  #endif

#ifndef NDEBUG

    for (uint64_t j = 0; j < PARAM_D; ++j) {
      xor_equals(&main_party_shares[j][1], &cur_share);
    }
#endif


#ifdef BENCHMARK
    sdith_bench_timer_start(&tl24_commit);
#endif
    commit_last_leaf(commits[num_leafs - 1], leaf_level[num_leafs - 1], aux, salt, iteration);
#ifdef BENCHMARK
    sdith_bench_timer_end(&tl24_commit);
#endif
#ifndef NDEBUG
  fprintf(stdout, "cm: %s\n", hexmem(commits[num_leafs - 1], sizeof(commits[num_leafs - 1])));
#endif
  }







  sdith_hash_digest_update(msg_commit_ctx, commits, num_leafs * PARAM_commit_size);

  sdith_free_tree_prg_ctx(tree_ctx);
}





















void walk_full_tree_prg_bfs(const seed_t* seeds, const commit_t* commits, const uint32_t path,
                       seed_t tree_prg_seeds[PARAM_D],  commit_t chal_commit) {
  uint32_t pp = path ^ 1;
  for (uint64_t j = 0; j < PARAM_D; ++j) {
    memcpy(tree_prg_seeds[PARAM_D - j - 1], seeds[(1 << (PARAM_D - j)) - 1 + pp], PARAM_seed_size);
    pp = (pp >> 1) ^ 1;
  }
  memcpy(chal_commit, commits[path], PARAM_commit_size);
  return;
}











void walk_tree_prg_bfs(const seed_t root_seed, const salt_t salt,
                       uint32_t iteration, uint32_t path, mpc_share_t const* aux,
                       seed_t tree_prg_seeds[PARAM_D],
                       commit_t chal_commit) {
  const uint64_t num_leafs = (1ul << PARAM_D);
  const size_t seeds_sz = (((size_t)(PARAM_seed_size * 3) + 31u) & ~(size_t)31u);
  seed_t *const seeds = (seed_t*) aligned_alloc(32, seeds_sz);
  REQUIRE_DRAMATICALLY(seeds != NULL, "walk_tree_prg_bfs alloc failed");
  uint8_t *const prev_seed = seeds[0];
  seed_t *const cur_seeds = seeds + 1;


  TREE_PRG_CTX* tree_ctx = sdith_create_tree_prg_ctx(salt);
  memcpy(prev_seed, root_seed, PARAM_seed_size);


  uint64_t current_tweak = 1;
  for (uint64_t d = 1; d <= PARAM_D; ++d) {
    sdith_tree_prg_seed_expand(tree_ctx, cur_seeds, prev_seed, current_tweak, iteration, 2);
    if ((path >> (PARAM_D - d)) & 1) {

      memcpy(tree_prg_seeds[d - 1], cur_seeds[0], PARAM_seed_size);

      current_tweak = 2 * current_tweak + 1;
      memcpy(prev_seed, cur_seeds[1], PARAM_seed_size);
    } else {

      memcpy(tree_prg_seeds[d - 1], cur_seeds[1], PARAM_seed_size);

      current_tweak = 2 * current_tweak;
      memcpy(prev_seed, cur_seeds[0], PARAM_seed_size);
    }
  }

  ASSERT_DRAMATICALLY(current_tweak == (1 << PARAM_D) + path, "Bug!!")

  if (path == num_leafs - 1) {
    commit_last_leaf(chal_commit, prev_seed, aux, salt, iteration);
  } else {
    commit_leaf(chal_commit, prev_seed, salt, iteration, path);
  }







  free(seeds);
  sdith_free_tree_prg_ctx(tree_ctx);
}












void expand_seed_binary_tree_with_hint_bfs(seed_t *seed_hint, uint32_t hint,
                                           const salt_t salt, HASH_CTX* msg_commit_ctx,
                                           uint8_t iteration, const commit_t com, aux_share_t const* aux,
                                           mpc_share_t (*main_party_shares)[ 2]) {
  const uint64_t num_leafs = (1ul << PARAM_D);
  seed_t seeds[(1u << PARAM_D) * 2] __attribute__((aligned(32)));
  commit_t commits[(1u << PARAM_D)] __attribute__((aligned(32)));
  memset(seeds, 0, sizeof(seeds));
  memset(commits, 0, sizeof(commits));


  TREE_PRG_CTX* tree_ctx = sdith_create_tree_prg_ctx(salt);

  memset(seeds, 0, PARAM_seed_size);
  seed_t *previous_level = seeds + 0;
  seed_t *current_level = seeds + 1;
  uint64_t current_level_n = 2;
  uint64_t current_tweak = 1;
  for (uint64_t d = 1; d <= PARAM_D; ++d) {

    sdith_tree_prg_seed_expand(tree_ctx, current_level, previous_level, current_tweak, iteration, current_level_n);

    uint64_t index_sibling = (hint >> (PARAM_D - d)) ^ 1;
    memcpy(current_level[index_sibling], seed_hint[d - 1], PARAM_seed_size);
    previous_level = current_level;
    current_level = previous_level + current_level_n;
    current_level_n <<= 1;
    current_tweak <<= 1;
  }








  seed_t *const leaf_level = previous_level;

  mpc_share_t cur_share;
  for (uint64_t i = 0; i < num_leafs - 1; i += 4) {
    void *leaf_seed_ptr[4] = {leaf_level[i], leaf_level[i+1], leaf_level[i+2], leaf_level[i+3]};
    uint16_t idx[4] = {i, i+1, i+2, i+3};
    void *commits_ptr[4] = {commits[i], commits[i+1], commits[i+2], commits[i+3]};
    commit4_leaf((void**)commits_ptr, (void**)leaf_seed_ptr, (void*)salt, iteration, idx);

    mpc_share_t shares[4];
    memset(shares, 0, sizeof(shares));
    mpc_share_t *shares_ptr[4] = {&shares[0], &shares[1], &shares[2], &shares[3]};
    expand_mpc_share_from_seed4((mpc_share_t**)shares_ptr, (void**)leaf_seed_ptr, salt, idx);

    for (uint64_t k = 0; k < 4; ++k) {

      if (i + k >= num_leafs - 1) {
        break;
      }
      if (i + k == hint) continue;

      for (uint64_t j = 0; j < PARAM_D; ++j) {
        if (((((i + k) ^ hint) >> (PARAM_D - 1 - j)) & 1) == 1) {

          xor_equals(&main_party_shares[j][((i + k) >> (PARAM_D - 1 - j)) & 1], &shares[k]);
        }
      }
    }
  }

  memcpy(commits[hint], com, PARAM_commit_size);

  if (hint != num_leafs - 1) {

    commit_last_leaf2(commits[num_leafs - 1], leaf_level[num_leafs - 1], aux, salt, iteration);

    const uint32_t leaf = num_leafs - 1;

    memset(&cur_share, 0, sizeof(mpc_share_t));
    expand_last_mpc_share_from_seed(&cur_share, leaf_level[num_leafs - 1], salt, (uint16_t)(num_leafs - 1));

    memcpy(cur_share.s_A, aux->s_A, PARAM_k);
    memcpy(cur_share.q_poly, aux->q_poly, PARAM_d * PAR_wd);
    memcpy(cur_share.p_poly, aux->p_poly, PARAM_d * PAR_wd);
    memcpy(cur_share.c, aux->c, PARAM_t * sizeof(fpoints_t));

    for (uint64_t j = 0; j < PARAM_D; ++j) {
      if ((((leaf ^ hint) >> (PARAM_D - 1 - j)) & 1) == 1) {

        xor_equals(&main_party_shares[j][(leaf >> (PARAM_D - 1 - j)) & 1], &cur_share);
      }
    }
  }


  if (msg_commit_ctx != NULL) {
    sdith_hash_digest_update(msg_commit_ctx, commits, num_leafs * PARAM_commit_size);
  }
  sdith_free_tree_prg_ctx(tree_ctx);
}

#define compressed_helper_t 16
typedef struct mpc_helper_struct {
  uint8_t compressed_pow_r[PAR_md + 1][compressed_helper_t]; __attribute__ ((aligned (32)))
  uint8_t compressed_eps_pow_r[PAR_md + 1][compressed_helper_t];  __attribute__ ((aligned (32)))
  uint32_t eps_f_r[PARAM_t];
} mpc_helper_t;

void init(mpc_helper_t* helper) { memset(helper, 0, sizeof(*helper)); }
void helper_set_eps_pow_r(mpc_helper_t* helper, uint64_t p, uint64_t i_t, const fpoints_t value) {
  memcpy(&helper->compressed_eps_pow_r[p][PARAM_fpoint_size * i_t], &value, PARAM_fpoint_size);
}
void helper_set_pow_r(mpc_helper_t* helper, uint64_t p, uint64_t i_t, const fpoints_t value) {
  memcpy(&helper->compressed_pow_r[p][PARAM_fpoint_size * i_t], &value, PARAM_fpoint_size);
}
void helper_unpack_row(fpoints_t dst[PARAM_t], const uint8_t src[compressed_helper_t]) {
  memset(dst, 0, PARAM_t * sizeof(fpoints_t));
  for (uint64_t i_t = 0; i_t < PARAM_t; ++i_t) {
    memcpy(&dst[i_t], &src[PARAM_fpoint_size * i_t], PARAM_fpoint_size);
  }
}

/* Tableless multiplicative power generation matching reference verification. */
void generate_mpc_helper(mpc_helper_t* mpc_helper, uint32_t* r, uint32_t* eps) {
  for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {
    uint32_t pow_r = 1;
    uint32_t eps_pow_r = eps[i_t];
    for (uint64_t p = 0; p < PAR_md + 1; p++) {
      helper_set_pow_r(mpc_helper, p, i_t, pow_r);
      helper_set_eps_pow_r(mpc_helper, p, i_t, eps_pow_r);
      pow_r = fpoints_mul(pow_r, r[i_t]);
      eps_pow_r = fpoints_mul(eps_pow_r, r[i_t]);
    }
  }
  gf256_vec_mat16cols_muladd(mpc_helper->eps_f_r, f_poly, mpc_helper->compressed_eps_pow_r, PAR_md + 1);
}

typedef int bool;

void mpc_compute_plain_broadcasts(mpc_share_t const *share, mpc_helper_t const helper[PARAM_d],
                            sdith_full_pubkey_t const* pk, fpoints_t alphas[PARAM_d][PARAM_t],
                            uint32_t betas [PARAM_d][PARAM_t]) {

  const size_t x_sz = (((size_t)(PARAM_k + PAR_ha_nslice * 128) + 31u) & ~(size_t)31u);
  uint8_t* x = (uint8_t*)aligned_alloc(32, x_sz);
  REQUIRE_DRAMATICALLY(x != NULL, "plain_broadcasts alloc failed");
  uint8_t* s_A = x;
  uint8_t* s_B = x + PARAM_k;
  memcpy(s_A, share->s_A, PARAM_k);
  memset(s_B, 0, PAR_ha_nslice * 128);
  memcpy(s_B, pk->compressed_pubkey.y, PAR_y_size);



  for (uint64_t slice=0; slice<PAR_ha_nslice; ++slice) {
    gf256_vec_mat128cols_muladd_ct(s_B + 128*slice, s_A, pk->H_a[slice], PARAM_k);
  }

  for (uint64_t i_d=0; i_d < PARAM_d; ++i_d) {
    uint32_t s_r[PARAM_t] = {0};
    uint8_t compressed_s_r[16] __attribute__ ((aligned (32))) = {0};
    gf256_vec_mat16cols_muladd_ct(compressed_s_r, x + i_d * PAR_md, helper[i_d].compressed_pow_r, PAR_md);
    helper_unpack_row(s_r, compressed_s_r);

    memset(alphas[i_d], 0, PARAM_t * sizeof(fpoints_t));
    uint8_t compressed_alphas[16]  __attribute__ ((aligned (32))) = {0};
    memcpy(compressed_alphas, helper[i_d].compressed_eps_pow_r[PAR_wd], compressed_helper_t);
    gf256_vec_mat16cols_muladd_ct(compressed_alphas, share->q_poly[i_d], helper[i_d].compressed_eps_pow_r, PAR_wd);
    helper_unpack_row(alphas[i_d], compressed_alphas);

    for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {
      alphas[i_d][i_t] ^= share->a[i_d][i_t];
      betas[i_d][i_t] = share->b[i_d][i_t] ^ s_r[i_t];
    }
  }

  free(x);
  return;
}

void mpc_compute_communications(mpc_share_t const* share, bool with_offsets, mpc_helper_t const helper[PARAM_d],
                                sdith_full_pubkey_t const* pk, const fpoints_t alphas[PARAM_d][PARAM_t],
                                const fpoints_t betas[PARAM_d][PARAM_t], fpoints_t alpha[PARAM_d][PARAM_t], fpoints_t beta[PARAM_d][PARAM_t],
                                fpoints_t v[PARAM_t], bool CONSTANT_TIME) {

  const size_t x_sz = (((size_t)(PARAM_k + PAR_ha_nslice * 128) + 31u) & ~(size_t)31u);
  uint8_t* x = (uint8_t*)aligned_alloc(32, x_sz);
  REQUIRE_DRAMATICALLY(x != NULL, "communications alloc failed");
  uint8_t* s_A = x;
  uint8_t* s_B = x + PARAM_k;
  memcpy(s_A, share->s_A, PARAM_k);
  memset(s_B, 0, PAR_ha_nslice * 128);
  if (with_offsets) {
    memcpy(s_B, pk->compressed_pubkey.y, PAR_y_size);
  }



  if (CONSTANT_TIME) {
    for (uint64_t slice=0; slice<PAR_ha_nslice; ++slice) {
      gf256_vec_mat128cols_muladd_ct(s_B + 128*slice, s_A, pk->H_a[slice], PARAM_k);
    }
  } else {
    for (uint64_t slice=0; slice<PAR_ha_nslice; ++slice) {
      gf256_vec_mat128cols_muladd(s_B + 128*slice, s_A, pk->H_a[slice], PARAM_k);
    }
  }

  memset(v, 0, PARAM_t*sizeof(fpoints_t));
  for (uint64_t i_d=0; i_d < PARAM_d; ++i_d) {
    fpoints_t s_r[PARAM_t] = {0};
    uint8_t compressed_s_r[16]  __attribute__ ((aligned (32))) = {0};
    if (CONSTANT_TIME) {
      gf256_vec_mat16cols_muladd_ct(compressed_s_r, x + i_d * PAR_md, helper[i_d].compressed_pow_r, PAR_md);
    } else {
      gf256_vec_mat16cols_muladd(compressed_s_r, x + i_d * PAR_md, helper[i_d].compressed_pow_r, PAR_md);
    }
    helper_unpack_row(s_r, compressed_s_r);
#ifndef NDEBUG
    for (uint64_t i_t = 0; i_t < PARAM_t; ++i_t) {
      REQUIRE_DRAMATICALLY((s_r[i_t] & (~PAR_fpoint_mask)) == 0, "bug");
    }
#endif

    memset(alpha[i_d], 0, PARAM_t * sizeof(fpoints_t));
    uint8_t compressed_alpha[16]  __attribute__ ((aligned (32)))= {0};
    if (with_offsets) memcpy(compressed_alpha, helper[i_d].compressed_eps_pow_r[PAR_wd], compressed_helper_t);
    if (CONSTANT_TIME) {
      gf256_vec_mat16cols_muladd_ct(compressed_alpha, share->q_poly[i_d], helper[i_d].compressed_eps_pow_r, PAR_wd);
    } else {
      gf256_vec_mat16cols_muladd(compressed_alpha, share->q_poly[i_d], helper[i_d].compressed_eps_pow_r, PAR_wd);
    }
    helper_unpack_row(alpha[i_d], compressed_alpha);

    fpoints_t sh_p_r[PARAM_t] = {0};
    uint8_t compressed_sh_p_r[16] __attribute__ ((aligned (32))) = {0};
    if (CONSTANT_TIME) {
      gf256_vec_mat16cols_muladd_ct(compressed_sh_p_r, share->p_poly[i_d], helper[i_d].compressed_pow_r, PAR_wd);
    } else {
      gf256_vec_mat16cols_muladd(compressed_sh_p_r, share->p_poly[i_d], helper[i_d].compressed_pow_r, PAR_wd);
    }
    helper_unpack_row(sh_p_r, compressed_sh_p_r);

    #ifdef BENCHMARK
      sdith_bench_timer_start(&tl21_innerproducts);
    #endif
    for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {
      alpha[i_d][i_t] ^= share->a[i_d][i_t];
      beta[i_d][i_t] = share->b[i_d][i_t] ^ s_r[i_t];

      if (CONSTANT_TIME) {
        v[i_t] ^= fpoints_mul_ct(sh_p_r[i_t], helper[i_d].eps_f_r[i_t]) ^
                 fpoints_mul_ct(alphas[i_d][i_t], share->b[i_d][i_t]) ^ fpoints_mul_ct(betas[i_d][i_t], share->a[i_d][i_t]) ^
                 (with_offsets ? fpoints_mul_ct(alphas[i_d][i_t], betas[i_d][i_t]) : 0);
      } else {
        v[i_t] ^= fpoints_mul(sh_p_r[i_t], helper[i_d].eps_f_r[i_t]) ^
                 fpoints_mul(alphas[i_d][i_t], share->b[i_d][i_t]) ^ fpoints_mul(betas[i_d][i_t], share->a[i_d][i_t]) ^
                 (with_offsets ? fpoints_mul(alphas[i_d][i_t], betas[i_d][i_t]) : 0);
      }
    }
  }

  for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {
    v[i_t] ^= share->c[i_t];
  }

  free(x);
}

typedef struct sdith_ctx_struct {
  salt_t salt;
  HASH_CTX* msg_commit_ctx;
  mpc_share_t main_party_shares[PARAM_tau][PARAM_D][ 2];
  mpc_share_t aux[PARAM_tau];
  mpc_share_t sum_shares[PARAM_tau];
  seed_t root_seeds[PARAM_tau];
#ifdef FULL_TREE
  seed_t all_seeds[PARAM_tau][(1 << PARAM_D) * 2];
  commit_t all_commits[PARAM_tau][1 << PARAM_D];
#endif
} sdith_ctx_t;

sdith_ctx_t* new_sdith_ctx() { return (sdith_ctx_t*) malloc(sizeof(sdith_ctx_t)); }

void free_sdith_ctx(sdith_ctx_t* ctx) { free(ctx); }

void sign_offline(sdith_ctx_t* ctx, sdith_full_pubkey_t __attribute__((unused)) const* pk, sdith_full_key_t const* sk) {

  sdith_randombytes_scheme(ctx->salt, PARAM_salt_size);
#ifndef NDEBUG
  fprintf(stdout, "Salt: %s\n", hexmem(ctx->salt, PARAM_salt_size));

#endif


  ctx->msg_commit_ctx = sdith_hash_create_hash_ctx(HASH_H1);


  sdith_hash_digest_update(ctx->msg_commit_ctx, pk->compressed_pubkey.H_a_seed, PARAM_seed_size);
  sdith_hash_digest_update(ctx->msg_commit_ctx, ctx->salt, PARAM_salt_size);


  memset(ctx->main_party_shares, 0, sizeof(ctx->main_party_shares));


  memset(ctx->aux, 0, sizeof(ctx->aux));
  memset(ctx->sum_shares, 0, sizeof(ctx->sum_shares));
  memset(ctx->main_party_shares, 0, sizeof(ctx->main_party_shares));
  memset(ctx->sum_shares, 0, sizeof(ctx->sum_shares));

#ifdef BENCHMARK
		  sdith_bench_timer_init(&t0);
		  sdith_bench_timer_start(&t0);
		  sdith_bench_timer_init(&t6);


  sdith_bench_timer_init(&tl4_expandseed);
  sdith_bench_timer_init(&tl5_treeprg);
  sdith_bench_timer_init(&tl12_samplefe);
  sdith_bench_timer_init(&tl20_samplefe_last);
  sdith_bench_timer_init(&tl21_innerproducts);
  sdith_bench_timer_init(&tl24_commit);

  sdith_bench_timer_init(&tl25_hash1);
  sdith_bench_timer_init(&tl26_expand_chal);
  sdith_bench_timer_init(&tl29_plain_bcast);
  sdith_bench_timer_init(&tl31_party_comp);
  sdith_bench_timer_init(&tl34_hash2);
#endif


  for (uint64_t e = 0; e < PARAM_tau; e++) {

    #ifdef BENCHMARK
      sdith_bench_timer_start(&tl4_expandseed);
    #endif

    sdith_randombytes_scheme(ctx->root_seeds[e], PARAM_seed_size);
    #ifdef BENCHMARK
      sdith_bench_timer_end(&tl4_expandseed);
    #endif
#ifdef FULL_TREE
    seed_t* seeds = ctx->all_seeds[e];
    commit_t *commits = ctx->all_commits[e];
#else
    seed_t seeds[1<<(PARAM_D+1)];
    commit_t commits[1<<PARAM_D];
#endif
    expand_seed_binary_tree_bfs(sk, ctx->root_seeds[e], ctx->salt, ctx->msg_commit_ctx, e, &ctx->aux[e],
                                &ctx->sum_shares[e], ctx->main_party_shares[e],
                                seeds, commits);
  }
#ifdef BENCHMARK
  sdith_bench_timer_end(&t0);
  sdith_bench_timer_count(&t0);
  sdith_bench_timer_count(&t6);


  sdith_bench_timer_count(&tl4_expandseed);
  sdith_bench_timer_count(&tl5_treeprg);
  sdith_bench_timer_count(&tl12_samplefe);
  sdith_bench_timer_count(&tl20_samplefe_last);
  sdith_bench_timer_count(&tl21_innerproducts);
  sdith_bench_timer_count(&tl24_commit);
#endif
}

void sign_online(sdith_ctx_t* ctx, sdith_full_pubkey_t const* pk, sdith_full_key_t __attribute__((unused)) const* sk,
                 uint8_t const* msg, int msgBytes, uint8_t* sig, int* sigBytes) {

#ifdef BENCHMARK

  sdith_bench_timer_init(&tl25_hash1);
  sdith_bench_timer_init(&tl26_expand_chal);
  sdith_bench_timer_init(&tl29_plain_bcast);
  sdith_bench_timer_init(&tl31_party_comp);
  sdith_bench_timer_init(&tl34_hash2);
#endif

#ifdef BENCHMARK
  sdith_bench_timer_start(&tl25_hash1);
#endif
#ifndef IDS_3_ROUND

  sdith_hash_digest_update(ctx->msg_commit_ctx, msg, msgBytes);
#endif

  hash_t h1;
  sdith_hash_final(ctx->msg_commit_ctx, h1);
  sdith_hash_free_hash_ctx(ctx->msg_commit_ctx);
#ifdef BENCHMARK
  sdith_bench_timer_end(&tl25_hash1);
#endif
#ifndef NDEBUG
  fprintf(stdout, "H1: %s\n", hexmem(h1, sizeof(h1)));
  fprintf(stdout, "msg: %s\n", hexmem(msg, msgBytes));
#endif


  ctx->msg_commit_ctx = sdith_hash_create_hash_ctx(HASH_H2);

  #ifdef BENCHMARK
    sdith_bench_timer_start(&tl34_hash2);
  #endif
  sdith_hash_digest_update(ctx->msg_commit_ctx, msg, msgBytes);

  sdith_hash_digest_update(ctx->msg_commit_ctx, ctx->salt, PARAM_salt_size);

  sdith_hash_digest_update(ctx->msg_commit_ctx, h1, PARAM_hash_size);
  #ifdef BENCHMARK
    sdith_bench_timer_end(&tl34_hash2);
  #endif


#ifdef BENCHMARK
  sdith_bench_timer_start(&tl26_expand_chal);
#endif
  XOF_CTX* chal_prg = sdith_rng_create_xof_ctx(h1, PARAM_hash_size);

  fpoints_t r[PARAM_tau][PARAM_d][PARAM_t];
  fpoints_t eps[PARAM_tau][PARAM_d][PARAM_t];
  sdith_xof_next_bytes(chal_prg, r, sizeof(r));
  sdith_xof_next_bytes(chal_prg, eps, sizeof(eps));
  sdith_rng_free_xof_ctx(chal_prg);
  for (uint64_t i = 0; i < PARAM_tau; i++) {
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t j = 0; j < PARAM_t; j++) {
        r[i][i_d][j] &= PAR_fpoint_mask;
        eps[i][i_d][j] &= PAR_fpoint_mask;
      }
    }
  }


#ifdef BENCHMARK

#endif

  signature_t signature;
  memset(&signature, 0, sizeof(signature));

#ifdef BENCHMARK
  sdith_bench_timer_init(&t1);
  sdith_bench_timer_start(&t1);
#endif

  mpc_helper_t mpc_helpers[PARAM_tau][PARAM_d];
  memset(mpc_helpers, 0, sizeof(mpc_helpers));
  for (uint64_t e = 0; e < PARAM_tau; e++) {
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      generate_mpc_helper(&mpc_helpers[e][i_d], r[e][i_d], eps[e][i_d]);
    }
  }
#ifdef BENCHMARK
  sdith_bench_timer_end(&tl26_expand_chal);
#endif




  fpoints_t alpha[PARAM_tau][PARAM_d][PARAM_t];
  fpoints_t beta[PARAM_tau][PARAM_d][PARAM_t];
  memset(alpha, 0, sizeof(alpha));
  memset(beta, 0, sizeof(beta));

  for (uint64_t e = 0; e < PARAM_tau; e++) {


    #ifdef BENCHMARK
      sdith_bench_timer_start(&tl29_plain_bcast);
    #endif
    mpc_compute_plain_broadcasts(&ctx->sum_shares[e], mpc_helpers[e], pk, alpha[e],
                           beta[e]);
    #ifdef BENCHMARK
      sdith_bench_timer_end(&tl29_plain_bcast);
    #endif


    #ifdef BENCHMARK
      sdith_bench_timer_start(&tl34_hash2);
    #endif
    sdith_hash_digest_update(ctx->msg_commit_ctx, alpha[e], sizeof(alpha[e]));

    sdith_hash_digest_update(ctx->msg_commit_ctx, beta[e], sizeof(beta[e]));
    #ifdef BENCHMARK
      sdith_bench_timer_end(&tl34_hash2);
    #endif

    for (uint64_t i = 0; i < PARAM_D; i++) {
      uint32_t sh_alpha[2][PARAM_d][PARAM_t];
      uint32_t sh_beta[2][PARAM_d][PARAM_t];
      uint32_t sh_v[2][PARAM_t];
      #ifdef BENCHMARK
        sdith_bench_timer_start(&tl31_party_comp);
      #endif
      mpc_compute_communications(&ctx->main_party_shares[e][i][0],  0, mpc_helpers[e], pk,
                                       alpha[e], beta[e], sh_alpha[0], sh_beta[0], sh_v[0], 1);
      #ifdef BENCHMARK
        sdith_bench_timer_end(&tl31_party_comp);
      #endif

#ifndef NDEBUG
      mpc_compute_communications(&ctx->main_party_shares[e][i][1],  1, mpc_helpers[e], pk,
                                       alpha[e], beta[e], sh_alpha[1], sh_beta[1], sh_v[1], 1);
      for (uint64_t i_d = 0; i_d < PARAM_d; i_d++) {
        for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {
          REQUIRE_DRAMATICALLY((sh_alpha[0][i_d][i_t] ^ sh_alpha[1][i_d][i_t]) == alpha[e][i_d][i_t], "MPC alphas doesn't sum to alpha.");
          REQUIRE_DRAMATICALLY((sh_beta[0][i_d][i_t] ^ sh_beta[1][i_d][i_t]) == beta[e][i_d][i_t], "MPC betas doesn't sum to beta.");
        }
      }
      for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {
        REQUIRE_DRAMATICALLY((sh_v[0][i_t] ^ sh_v[1][i_t]) == 0, "MPC v doesn't sum to 0.");
      }
#endif


      for (uint64_t party = 0; party < 1; party++) {
        #ifdef BENCHMARK
          sdith_bench_timer_start(&tl34_hash2);
        #endif

        sdith_hash_digest_update(ctx->msg_commit_ctx, sh_alpha[party], sizeof(sh_alpha[party]));

        sdith_hash_digest_update(ctx->msg_commit_ctx, sh_beta[party], sizeof(sh_beta[party]));

        sdith_hash_digest_update(ctx->msg_commit_ctx, sh_v[party], sizeof(sh_v[party]));
        #ifdef BENCHMARK
          sdith_bench_timer_end(&tl34_hash2);
        #endif
      }
    }
  }

  uint8_t* alpha_raw = (uint8_t*)alpha;
  uint8_t* beta_raw = (uint8_t*)beta;
  uint32_t ctr = 0;
  for (uint64_t i = 0; i < sizeof(alpha) / sizeof(fpoints_t); ++i) {
    memcpy(&((uint8_t*)signature.compressed_alpha)[ctr], &alpha_raw[i * sizeof(fpoints_t)], PARAM_fpoint_size);
    memcpy(&((uint8_t*)signature.compressed_beta)[ctr], &beta_raw[i * sizeof(fpoints_t)], PARAM_fpoint_size);
    ctr += PARAM_fpoint_size;
  }

#ifdef BENCHMARK
  sdith_bench_timer_end(&t1);
  sdith_bench_timer_count(&t1);
#ifdef IDS_3_ROUND
  sdith_bench_timer_end(&t3);
  sdith_bench_timer_count(&t3);
  sdith_bench_timer_init(&t4);
  sdith_bench_timer_start(&t4);
#endif
#endif


  hash_t h2;
  #ifdef BENCHMARK
    sdith_bench_timer_start(&tl34_hash2);
  #endif
  sdith_hash_final(ctx->msg_commit_ctx, h2);
  #ifdef BENCHMARK
    sdith_bench_timer_end(&tl34_hash2);
  #endif
  sdith_hash_free_hash_ctx(ctx->msg_commit_ctx);
#ifndef NDEBUG
  fprintf(stdout, "H2: %s\n", hexmem(h2, sizeof(h2)));
#endif

#ifdef PROOF_OF_WORK
  uint8_t h2_pow_in[PARAM_hash_size * 2];
  memcpy(h2_pow_in, h2, PARAM_hash_size);
  uint8_t h2_pow[PARAM_hash_size];
  memcpy(h2_pow, h2, PARAM_hash_size);
  for (uint64_t j = 0; j < (1 << PAR_POW_iter); j++) {
    memcpy(&h2_pow_in[PARAM_hash_size], h2_pow, PARAM_hash_size);
    HASH_CTX* h2_pow_ctx = sdith_hash_create_hash_ctx(HASH_H2);
    sdith_hash_digest_update(h2_pow_ctx, h2_pow_in, sizeof(h2_pow_in));
    sdith_hash_final(h2_pow_ctx, h2_pow);
    sdith_hash_free_hash_ctx(h2_pow_ctx);
  }
#endif


#ifdef PROOF_OF_WORK
  chal_prg = sdith_rng_create_xof_ctx(h2_pow, PARAM_hash_size);
#else
  chal_prg = sdith_rng_create_xof_ctx(h2, PARAM_hash_size);
#endif
  uint64_t chal[PARAM_tau];
  sdith_xof_next_bytes(chal_prg, chal, sizeof(chal));
  sdith_rng_free_xof_ctx(chal_prg);

  memcpy(signature.salt, ctx->salt, sizeof(ctx->salt));
  memcpy(signature.h2, h2, sizeof(h2));

#ifdef BENCHMARK
  sdith_bench_timer_init(&t2);
  sdith_bench_timer_start(&t2);
#endif

  uint64_t chal_mask = (1 << PARAM_D) - 1;
  for (uint64_t e = 0; e < PARAM_tau; e++) {
    uint64_t challenge = chal[e] & chal_mask;

    if (challenge != chal_mask) {

      memcpy(signature.aux[e].s_A, ctx->aux[e].s_A, sizeof(ctx->aux[e].s_A));
      memcpy(signature.aux[e].q_poly, ctx->aux[e].q_poly, sizeof(ctx->aux[e].q_poly));
      memcpy(signature.aux[e].p_poly, ctx->aux[e].p_poly, sizeof(ctx->aux[e].p_poly));
      memcpy(signature.aux[e].c, ctx->aux[e].c, sizeof(ctx->aux[e].c));
    }
#ifdef FULL_TREE
    walk_full_tree_prg_bfs(ctx->all_seeds[e], ctx->all_commits[e],challenge, signature.tree_prg_seeds[e], signature.com[e]);
#else
    walk_tree_prg_bfs(ctx->root_seeds[e], ctx->salt, e, challenge, &ctx->aux[e], signature.tree_prg_seeds[e],
                      signature.com[e]);
#endif
  }

#ifdef BENCHMARK
  sdith_bench_timer_end(&t2);
  sdith_bench_timer_count(&t2);
#endif

  memcpy(sig, &signature, sizeof(signature));
  *sigBytes = sizeof(signature);

#ifdef BENCHMARK

  sdith_bench_timer_count(&tl25_hash1);
  sdith_bench_timer_count(&tl26_expand_chal);
  sdith_bench_timer_count(&tl29_plain_bcast);
  sdith_bench_timer_count(&tl31_party_comp);
  sdith_bench_timer_count(&tl34_hash2);
#endif
}

void sign(sdith_full_pubkey_t const* pk, sdith_full_key_t const* sk, void const* msg, int msgBytes,
          void* sig, int* sigBytes) {
  sdith_ctx_t *ctx = new_sdith_ctx();

#ifdef BENCHMARK
  sdith_bench_timer_init(&t3);
  sdith_bench_timer_start(&t3);
#endif
  sign_offline(ctx, pk, sk);
#ifdef BENCHMARK
#ifndef IDS_3_ROUND
  sdith_bench_timer_end(&t3);
  sdith_bench_timer_count(&t3);
  sdith_bench_timer_init(&t4);
  sdith_bench_timer_start(&t4);
#endif
#endif
  sign_online(ctx, pk, sk, msg, msgBytes, sig, sigBytes);
  free(ctx);
#ifdef BENCHMARK
  sdith_bench_timer_end(&t4);
  sdith_bench_timer_count(&t4);
  fprintf(stdout, "\tcube gen and commit (ms): %lf\n", sdith_bench_timer_get(&t0));
  fprintf(stdout, "\tcompute plain broadcasts (ms): %lf\n", sdith_bench_timer_get(&t1));
  fprintf(stdout, "\tcompute sibling path (ms): %lf\n", sdith_bench_timer_get(&t2));
  fprintf(stdout, "sign_offline (ms): %lf\n", sdith_bench_timer_get(&t3));
  fprintf(stdout, "sign_online (ms): %lf\n", sdith_bench_timer_get(&t4));
  fprintf(stdout, "\tLast Share Gen per tau (ms): %lf\n", sdith_bench_timer_get(&t5));
#endif
}

int verify(sdith_full_pubkey_t const* pk, void const* msg, int msgBytes, void const* sig) {
  const signature_t *signature = (const signature_t *)sig;

  XOF_CTX* chal_prg;
#ifdef PROOF_OF_WORK
  uint8_t h2_pow_in[PARAM_hash_size * 2];
  memcpy(h2_pow_in, signature->h2, PARAM_hash_size);
  uint8_t h2_pow[PARAM_hash_size];
  memcpy(h2_pow, signature->h2, PARAM_hash_size);
  for (uint64_t j = 0; j < (1 << PAR_POW_iter); j++) {
    memcpy(&h2_pow_in[PARAM_hash_size], h2_pow, PARAM_hash_size);
    HASH_CTX *h2_pow_ctx = sdith_hash_create_hash_ctx(HASH_H2);
    sdith_hash_digest_update(h2_pow_ctx, h2_pow_in, sizeof(h2_pow_in));
    sdith_hash_final(h2_pow_ctx, h2_pow);
    sdith_hash_free_hash_ctx(h2_pow_ctx);
  }
  chal_prg = sdith_rng_create_xof_ctx(h2_pow, PARAM_hash_size);
#else
  chal_prg = sdith_rng_create_xof_ctx((void *)signature->h2, PARAM_hash_size);
#endif
  uint64_t chal[PARAM_tau];
  sdith_xof_next_bytes(chal_prg, chal, sizeof(chal));
  sdith_rng_free_xof_ctx(chal_prg);

  HASH_CTX *msg_commit_ctx = sdith_hash_create_hash_ctx(HASH_H1);
  sdith_hash_digest_update(msg_commit_ctx, pk->compressed_pubkey.H_a_seed, PARAM_seed_size);
  sdith_hash_digest_update(msg_commit_ctx, signature->salt, PARAM_salt_size);

  uint64_t chal_mask = (1 << PARAM_D) - 1;
  for (uint64_t e = 0; e < PARAM_tau; e++) {
    uint64_t challenge = chal[e] & chal_mask;
    if (challenge == chal_mask) {
      aux_share_t empty_share;
      memset(&empty_share, 0, sizeof(empty_share));
      if (memcmp(&signature->aux[e], &empty_share, sizeof(empty_share))) {
#ifdef SDITH_DEBUG
        fprintf(stderr, "Verification failed: Non-empty aux share.\n");
#endif
        sdith_hash_free_hash_ctx(msg_commit_ctx);
        return -1;
      }
    }

    mpc_share_t tmp_main_party_shares[PARAM_D][ 2];
    memset(tmp_main_party_shares, 0, sizeof(tmp_main_party_shares));
    expand_seed_binary_tree_with_hint_bfs((seed_t *)signature->tree_prg_seeds[e], challenge,
                                          signature->salt, msg_commit_ctx, e,
                                          signature->com[e], &signature->aux[e],
                                          tmp_main_party_shares);
  }

#ifndef IDS_3_ROUND
  sdith_hash_digest_update(msg_commit_ctx, msg, msgBytes);
#endif

  hash_t h1;
  sdith_hash_final(msg_commit_ctx, h1);
  sdith_hash_free_hash_ctx(msg_commit_ctx);
#ifdef SDITH_DEBUG
  fprintf(stdout, "H1: %s\n", hexmem(h1, sizeof(h1)));
#endif

  chal_prg = sdith_rng_create_xof_ctx(h1, PARAM_hash_size);
  fpoints_t r[PARAM_tau][PARAM_d][PARAM_t];
  fpoints_t eps[PARAM_tau][PARAM_d][PARAM_t];
  sdith_xof_next_bytes(chal_prg, r, sizeof(r));
  sdith_xof_next_bytes(chal_prg, eps, sizeof(eps));
  sdith_rng_free_xof_ctx(chal_prg);
  for (uint64_t i = 0; i < PARAM_tau; i++) {
    for (uint64_t i_d=0; i_d<PARAM_d; ++i_d) {
      for (uint64_t j = 0; j < PARAM_t; j++) {
        r[i][i_d][j] &= PAR_fpoint_mask;
        eps[i][i_d][j] &= PAR_fpoint_mask;
      }
    }
  }

  msg_commit_ctx = sdith_hash_create_hash_ctx(HASH_H2);
  sdith_hash_digest_update(msg_commit_ctx, msg, msgBytes);
  sdith_hash_digest_update(msg_commit_ctx, signature->salt, PARAM_salt_size);
  sdith_hash_digest_update(msg_commit_ctx, h1, PARAM_hash_size);

  for (uint64_t e = 0; e < PARAM_tau; e++) {
    uint64_t challenge = chal[e] & chal_mask;

    mpc_helper_t helper[PARAM_d];
    memset(helper, 0, sizeof(helper));
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      generate_mpc_helper(&helper[i_d], r[e][i_d], eps[e][i_d]);
    }

    mpc_share_t main_party_shares[PARAM_D][ 2];
    memset(main_party_shares, 0, sizeof(main_party_shares));
    expand_seed_binary_tree_with_hint_bfs((seed_t *)signature->tree_prg_seeds[e], challenge,
                                          signature->salt, NULL, e,
                                          signature->com[e], &signature->aux[e],
                                          main_party_shares);

    fpoints_t alpha_e[PARAM_d][PARAM_t];
    fpoints_t beta_e[PARAM_d][PARAM_t];
    memset(alpha_e, 0, sizeof(alpha_e));
    memset(beta_e, 0, sizeof(beta_e));
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i_t = 0; i_t < PARAM_t; ++i_t) {
        memcpy(&alpha_e[i_d][i_t], signature->compressed_alpha[e][i_d][i_t], PARAM_fpoint_size);
        memcpy(&beta_e[i_d][i_t], signature->compressed_beta[e][i_d][i_t], PARAM_fpoint_size);
      }
    }

    sdith_hash_digest_update(msg_commit_ctx, alpha_e, sizeof(alpha_e));
    sdith_hash_digest_update(msg_commit_ctx, beta_e, sizeof(beta_e));

    for (uint64_t i = 0; i < PARAM_D; i++) {
      uint32_t sh_alpha[2][PARAM_d][PARAM_t];
      uint32_t sh_beta[2][PARAM_d][PARAM_t];
      uint32_t sh_v[2][PARAM_t];
      memset(sh_alpha, 0, sizeof(sh_alpha));
      memset(sh_beta, 0, sizeof(sh_beta));
      memset(sh_v, 0, sizeof(sh_v));

      uint32_t chal_party = (challenge >> (PARAM_D - 1 - i)) & 1;
      mpc_compute_communications(&main_party_shares[i][1 - chal_party], chal_party != 1, helper, pk,
                                  alpha_e, beta_e, sh_alpha[1 - chal_party],
                                  sh_beta[1 - chal_party], sh_v[1 - chal_party], 0);
      if (chal_party == 0) {
        for (uint64_t i_d = 0; i_d < PARAM_d; i_d++) {
          for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {
            sh_alpha[chal_party][i_d][i_t] = alpha_e[i_d][i_t] ^ sh_alpha[1 - chal_party][i_d][i_t];
            sh_beta[chal_party][i_d][i_t] = beta_e[i_d][i_t] ^ sh_beta[1 - chal_party][i_d][i_t];
          }
        }
        for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {
          sh_v[chal_party][i_t] = sh_v[1 - chal_party][i_t];
        }
      }

      sdith_hash_digest_update(msg_commit_ctx, sh_alpha[0], sizeof(sh_alpha[0]));
      sdith_hash_digest_update(msg_commit_ctx, sh_beta[0], sizeof(sh_beta[0]));
      sdith_hash_digest_update(msg_commit_ctx, sh_v[0], sizeof(sh_v[0]));
    }
  }

  hash_t h2;
  sdith_hash_final(msg_commit_ctx, h2);
  sdith_hash_free_hash_ctx(msg_commit_ctx);
  if (memcmp(h2, signature->h2, PARAM_hash_size)) {
#ifdef SDITH_DEBUG
    fprintf(stderr, "Verification failed: H2 should be equal.\n");
#endif
    return -1;
  }

  return 0;
}

int sig_size() { return sizeof(signature_t); }

static int g_sdith_field_initialized = 0;

void field_init() {
  if (g_sdith_field_initialized) return;
  gf256_init(0);
  gf2p32_mul_init();
  g_sdith_field_initialized = 1;
}

const char *hexmem(void const *x, uint64_t nbytes) {
  static char last_reps[512];
  uint8_t const *const dx = (const uint8_t *)x;
  size_t out_len = (size_t)(2 * nbytes + 1);

  if (out_len > sizeof(last_reps)) {
    return "<hexmem-buffer-too-small>";
  }

  memset(last_reps, 0, out_len);
  for (uint64_t i = 0; i < nbytes; ++i) {
    snprintf(last_reps + (2 * i), 3, "%02x", dx[i]);
  }
  return last_reps;
}

const char* hashmem(void const* x, uint64_t nbytes) {

  HASH_CTX* ctx = sdith_hash_create_hash_ctx(0);
  sdith_hash_digest_update(ctx, x, nbytes);
  uint8_t minihash[PARAM_hash_size];
  sdith_hash_final(ctx, minihash);
  return hexmem(minihash, 8);
}

#ifdef SDITH_USE_MASKED_SK

#ifdef SDITH_USE_COMMONSHARES
#include "commonshares_masking_gf2p32.h"
#include "commonshares_backend_x86.h"


static void cs_rng(uint8_t *out, size_t outlen, void *user) {
  (void)user;
  sdith_randombytes_mask(out, (unsigned long long)outlen);
}

static cs_gf2p32_ctx_t g_cs_ctx;
static int g_cs_init = 0;

static inline void cs_lazy_init(void) {
  if (!g_cs_init) {

    cs_gf2p32_ctx_init(&g_cs_ctx, cs_rng, NULL, 7);
#ifdef SDITH_CS_GF2P32_SELFTEST
    REQUIRE_DRAMATICALLY(cs_gf2p32_selftest() == 0,
                         "CommonShares GF(2^32) self-test failed");
#endif
    g_cs_init = 1;
  }
}


















#if CS_ORDER != 1
#error "CS sign_offline precompute currently supports only CS_ORDER==1 (2-share)."
#endif

#define CS_MULS_OFFLINE_GF2P32 (PARAM_tau * PARAM_t * PARAM_d)
#define CS_MULS_ONLINE_GF2P32  (PARAM_tau * PARAM_D * PARAM_t * PARAM_d * 3)







#ifdef SDITH_TREAT_SXP_AS_SXS
#define CS_SIGNOFF_NMUL_GF2P32 (CS_MULS_OFFLINE_GF2P32 + CS_MULS_ONLINE_GF2P32)
#else
#define CS_SIGNOFF_NMUL_GF2P32 (CS_MULS_OFFLINE_GF2P32)
#endif





static int g_cs_signoff_templates_ready = 0;






#ifndef SDITH_CS_TEMPLATE_CACHE
#define SDITH_CS_TEMPLATE_CACHE 0
#endif

#ifndef SDITH_CS_NOOPT_WINDOW_CACHE
#define SDITH_CS_NOOPT_WINDOW_CACHE 0
#endif

#ifndef SDITH_CS_NOOPT_WINDOW_ENTRIES
#define SDITH_CS_NOOPT_WINDOW_ENTRIES 64
#endif


static int      g_cs_signoff_use_templates = 0;
static uint32_t g_cs_signoff_template_idx  = 0;
static size_t   g_cs_gadget_alpha_idx = 0;











static uint32_t g_cs_rand_r1 = 0;
static uint32_t g_cs_rand_r2 = 0;
static uint32_t g_cs_rand_r3 = 0;
static uint32_t g_cs_rand_r4 = 0;
static uint32_t g_cs_rand_sr = 0;
static int      g_cs_randset_ready = 0;


/* Uniform 32-bit mask sampling over GF(2^32). */
static inline uint32_t cs_random_u32(void) {
  uint32_t x = 0;
  sdith_randombytes_mask((uint8_t *)&x, (unsigned long long)sizeof(x));
  return x;
}


static inline uint32_t cs_alpha_seq_u32(size_t idx) {
  uint32_t base = (uint32_t)g_cs_ctx.alpha_base;
  if (base == 0) base = 2;
  uint32_t a = base + (uint32_t)idx;

  if (a == 0) a = base + (uint32_t)idx + 1u;
  if (a == 1) a = 2;
  return a;
}

static inline uint32_t cs_next_alpha_u32(void) {
  return cs_alpha_seq_u32(g_cs_gadget_alpha_idx++);
}

static inline void cs_make_gf2p32_template(cs_gf2p32_offline_t *st, size_t idx) {
  const uint32_t r1 = g_cs_rand_r1;
  const uint32_t r2 = g_cs_rand_r2;
  const uint32_t r3 = g_cs_rand_r3;
  const uint32_t r4 = g_cs_rand_r4;
  const uint32_t sr = g_cs_rand_sr;
  const uint32_t alpha = cs_alpha_seq_u32(idx);

  const uint32_t r1a  = gf2p32_mul_ct(r1, alpha);
  const uint32_t r2a  = gf2p32_mul_ct(r2, alpha);
  const uint32_t r3a  = gf2p32_mul_ct(r3, alpha);
  const uint32_t hzd3 = gf2p32_mul_ct(alpha, r3a);
  const uint32_t sra  = gf2p32_mul_ct(sr, alpha);
  const uint32_t r4a  = gf2p32_mul_ct(r4, alpha);

  st->t_mul[0] = r1a;
  st->t_mul[1] = r2a;
  st->t_mul[2] = sra;
  st->t_mul[3] = r4a ^ hzd3;
  st->zs[0] = r1;
  st->zs[1] = r2;
  st->alpha = alpha;
  st->out_v = r4a;
}

#if SDITH_CS_NOOPT_WINDOW_CACHE && (SDITH_CS_NOOPT_WINDOW_ENTRIES > 0)
static cs_gf2p32_offline_t g_cs_noopt_window[SDITH_CS_NOOPT_WINDOW_ENTRIES]
    __attribute__((section(".ccmram"), aligned(32)));
static size_t g_cs_noopt_window_base = 0;
static uint32_t g_cs_noopt_window_count = 0;
static int g_cs_noopt_window_valid = 0;
static uint32_t g_cs_noopt_cache_queries = 0;
static uint32_t g_cs_noopt_cache_hits = 0;
static uint32_t g_cs_noopt_cache_fills = 0;
static uint32_t g_cs_noopt_cache_misses = 0;

static void cs_noopt_window_reset(void) {
  memset(g_cs_noopt_window, 0, sizeof(g_cs_noopt_window));
  g_cs_noopt_window_base = 0;
  g_cs_noopt_window_count = 0;
  g_cs_noopt_window_valid = 0;
  g_cs_noopt_cache_queries = 0;
  g_cs_noopt_cache_hits = 0;
  g_cs_noopt_cache_fills = 0;
  g_cs_noopt_cache_misses = 0;
}

static void cs_noopt_window_fill(size_t base) {
  g_cs_noopt_window_base = base;
  g_cs_noopt_window_count = 0;
  for (size_t i = 0;
       i < (size_t)SDITH_CS_NOOPT_WINDOW_ENTRIES &&
       (base + i) < (size_t)CS_SIGNOFF_NMUL_GF2P32;
       i++) {
    cs_make_gf2p32_template(&g_cs_noopt_window[i], base + i);
    g_cs_noopt_window_count++;
  }
  g_cs_noopt_window_valid = 1;
  g_cs_noopt_cache_fills++;
}

static inline void cs_make_gf2p32_template_windowed(cs_gf2p32_offline_t *st,
                                                    size_t idx) {
  g_cs_noopt_cache_queries++;
  if (g_cs_noopt_window_valid &&
      idx >= g_cs_noopt_window_base &&
      idx < (g_cs_noopt_window_base + g_cs_noopt_window_count)) {
    memcpy(st, &g_cs_noopt_window[idx - g_cs_noopt_window_base], sizeof(*st));
    g_cs_noopt_cache_hits++;
    return;
  }

  g_cs_noopt_cache_misses++;
  const size_t base = idx - (idx % (size_t)SDITH_CS_NOOPT_WINDOW_ENTRIES);
  cs_noopt_window_fill(base);
  memcpy(st, &g_cs_noopt_window[idx - g_cs_noopt_window_base], sizeof(*st));
}
#else
static inline void cs_noopt_window_reset(void) {}
#endif

static void sign_PrecomputingForCS(void) {
  if (SDITH_CS_TEMPLATE_CACHE && g_cs_signoff_templates_ready) {
    g_cs_gadget_alpha_idx = (size_t)CS_SIGNOFF_NMUL_GF2P32;
    return;
  }

  cs_lazy_init();


  /* Uniform r1..r4 sampling with non-degenerate mask relation guards. */
  uint32_t r1, r2, r3, r4;
  do {
    r1 = cs_random_u32();
    r2 = cs_random_u32();
    r3 = cs_random_u32();
    r4 = cs_random_u32();
  } while (r1 == r2 || (r1 ^ r2 ^ r4) == 0u);


  g_cs_rand_r1 = r1;
  g_cs_rand_r2 = r2;
  g_cs_rand_r3 = r3;
  g_cs_rand_r4 = r4;
  g_cs_rand_sr = gf2p32_mul_ct(r1, r2) ^ r3;
  g_cs_randset_ready = 1;

  cs_noopt_window_reset();


  g_cs_gadget_alpha_idx = (size_t)CS_SIGNOFF_NMUL_GF2P32;
  g_cs_signoff_templates_ready = 1;
}









void sdith_cs_precompute_signature(void) {

  #ifdef BENCHMARK

    sdith_bench_timer_init(&t6);
    sdith_bench_timer_start(&t6);
  #endif

  sign_PrecomputingForCS();

  #ifdef BENCHMARK
    sdith_bench_timer_end(&t6);
    sdith_bench_timer_count(&t6);
  #endif



  g_cs_signoff_use_templates = 1;
  g_cs_signoff_template_idx = 0;
}
static inline void cs_patch_gf2p32_template(cs_gf2p32_offline_t *st,
                                           uint32_t a_v,
                                           uint32_t b_v) {

  st->t_mul[0] ^= a_v;
  st->t_mul[1] ^= b_v;
}
static inline void fpoints_mul_masked_2share_cs(const fpoints_t a0_hat, const fpoints_t a1_v,
                                               const fpoints_t b0_hat, const fpoints_t b1_v,
                                               fpoints_t* c0_hat, fpoints_t* c1_v) {
  cs_lazy_init();

  cs_gf2p32_offline_t st;



  if (g_cs_signoff_use_templates &&
      g_cs_signoff_templates_ready &&
      (g_cs_signoff_template_idx < CS_SIGNOFF_NMUL_GF2P32)) {

#if SDITH_CS_NOOPT_WINDOW_CACHE && (SDITH_CS_NOOPT_WINDOW_ENTRIES > 0)
    cs_make_gf2p32_template_windowed(&st, (size_t)g_cs_signoff_template_idx++);
#else
    cs_make_gf2p32_template(&st, (size_t)g_cs_signoff_template_idx++);
#endif
    cs_patch_gf2p32_template(&st, (uint32_t)a1_v, (uint32_t)b1_v);

  } else {

    cs_gf2p32_offline(&g_cs_ctx, (uint32_t)a1_v, (uint32_t)b1_v, &st);
  }

  *c0_hat = (fpoints_t)cs_gf2p32_online(&st, (uint32_t)a0_hat, (uint32_t)b0_hat);
  *c1_v   = (fpoints_t)st.out_v;
  sdith_secure_zero(&st, sizeof(st));
}
#endif



static inline void xor_share_bytes(uint8_t* share0, uint8_t* share1, const uint8_t* plain, size_t n) {
  sdith_randombytes_mask(share1, (unsigned long long)n);
  for (size_t i = 0; i < n; i++) {
    share0[i] = (uint8_t)(plain[i] ^ share1[i]);
  }
}

static inline void sdith_u16_to_le(uint16_t x, uint8_t le[2]) {
  le[0] = (uint8_t)(x & 0xFF);
  le[1] = (uint8_t)((x >> 8) & 0xFF);
}

static inline void sdith_reconstruct_u8(uint8_t *out,
                                        const uint8_t *s0,
                                        const uint8_t *s1,
                                        size_t n) {
  for (size_t i = 0; i < n; i++) out[i] = (uint8_t)(s0[i] ^ s1[i]);
}


static inline void refresh_share_bytes(uint8_t* share0, uint8_t* share1, size_t n) {
  uint8_t rbuf[64];
  size_t offset = 0;
  while (offset < n) {
    size_t chunk = n - offset;
    if (chunk > sizeof(rbuf)) {
      chunk = sizeof(rbuf);
    }
    sdith_randombytes_mask(rbuf, (unsigned long long)chunk);
    for (size_t i = 0; i < chunk; i++) {
      share0[offset + i] ^= rbuf[i];
    }
    __asm__ volatile("" ::: "memory");
    for (size_t i = 0; i < chunk; i++) {
      share1[offset + i] ^= rbuf[i];
    }
    __asm__ volatile("" ::: "memory");
    offset += chunk;
  }
  sdith_secure_zero(rbuf, sizeof(rbuf));
}
/* Fresh Boolean refresh of masked secret key shares (300 B per call). */
static inline void refresh_sk_masked(sdith_full_key_masked_t* skm) {
  refresh_share_bytes((uint8_t*)skm->s_A[0],    (uint8_t*)skm->s_A[1],    sizeof(skm->s_A[0]));
  refresh_share_bytes((uint8_t*)skm->q_poly[0], (uint8_t*)skm->q_poly[1], sizeof(skm->q_poly[0]));
  refresh_share_bytes((uint8_t*)skm->p_poly[0], (uint8_t*)skm->p_poly[1], sizeof(skm->p_poly[0]));
}

static inline void unmask_xor_bytes(uint8_t* out,
                                   const uint8_t* s0,
                                   const uint8_t* s1,
                                   size_t n) {
  for (size_t i = 0; i < n; i++) out[i] = (uint8_t)(s0[i] ^ s1[i]);
}


static inline void xor_equals_masked(mpc_share_masked_t* x, const mpc_share_masked_t* y) {
  xor_equals(&x->shares[0], &y->shares[0]);
  xor_equals(&x->shares[1], &y->shares[1]);
}

typedef struct {
  uint32_t alpha;
  uint32_t rx_a;
  uint32_t ry_a;
  uint32_t rz_a;
} cs_radd32_state_t;

static inline void cs_radd32_prepare(cs_radd32_state_t *st) {
  cs_lazy_init();

  uint32_t rx = g_cs_rand_r1;
  uint32_t ry = g_cs_rand_r2;
  uint32_t rz = g_cs_rand_r4;
  if (!g_cs_randset_ready) {
    do {
      rx = cs_random_u32();
      ry = cs_random_u32();
      rz = cs_random_u32();
    } while (rx == ry || (rx ^ ry ^ rz) == 0u);
  }

  const uint32_t alpha = cs_next_alpha_u32();
  st->alpha = alpha;
  st->rx_a = gf2p32_mul_ct(alpha, rx) & PAR_fpoint_mask;
  st->ry_a = gf2p32_mul_ct(alpha, ry) & PAR_fpoint_mask;
  st->rz_a = gf2p32_mul_ct(alpha, rz) & PAR_fpoint_mask;
}

/* Online RAdd evaluation with barriers to preserve share evaluation order. */
static inline void cs_radd32_online(const cs_radd32_state_t *st,
                                    fpoints_t x0, fpoints_t x1,
                                    fpoints_t y0, fpoints_t y1,
                                    fpoints_t *z0, fpoints_t *z1) {
  const uint32_t x_masked0      = sdith_sec_barrier_u32((uint32_t)x0 ^ st->rx_a) & PAR_fpoint_mask;
  const uint32_t y_masked0      = sdith_sec_barrier_u32((uint32_t)y0 ^ st->ry_a) & PAR_fpoint_mask;
  const uint32_t x_refreshed0   = sdith_sec_barrier_u32(x_masked0 ^ (uint32_t)x1) & PAR_fpoint_mask;
  const uint32_t y_refreshed0   = sdith_sec_barrier_u32(y_masked0 ^ (uint32_t)y1) & PAR_fpoint_mask;
  const uint32_t add_refreshed0 = sdith_sec_barrier_u32(x_refreshed0 ^ y_refreshed0) & PAR_fpoint_mask;
  const uint32_t add_refreshed1 = sdith_sec_barrier_u32(st->rx_a ^ st->ry_a) & PAR_fpoint_mask;
  const uint32_t z_masked0      = sdith_sec_barrier_u32(add_refreshed0 ^ st->rz_a) & PAR_fpoint_mask;
  *z0 = (fpoints_t)(sdith_sec_barrier_u32(z_masked0 ^ add_refreshed1) & PAR_fpoint_mask);
  *z1 = (fpoints_t)st->rz_a;
}

static inline void cs_radd_fpoint(fpoints_t *z0, fpoints_t *z1,
                                  fpoints_t x0, fpoints_t x1,
                                  fpoints_t y0, fpoints_t y1,
                                  uint32_t domain, uint32_t idx) {
  (void)domain;
  (void)idx;
  cs_radd32_state_t st;
  cs_radd32_prepare(&st);
  cs_radd32_online(&st, x0, x1, y0, y1, z0, z1);
  sdith_secure_zero(&st, sizeof(st));
}

enum {
  CS_WITNESS_SA_BYTES = PARAM_k,
  CS_WITNESS_Q_BYTES = PARAM_d * PAR_wd,
  CS_WITNESS_P_BYTES = PARAM_d * PAR_wd,
  CS_WITNESS_BYTES =
      CS_WITNESS_SA_BYTES + CS_WITNESS_Q_BYTES + CS_WITNESS_P_BYTES
};

static inline uint8_t cs_witness_load_byte(const uint8_t *s_a,
                                           const uint8_t *q_poly,
                                           const uint8_t *p_poly,
                                           size_t pos) {
  if (pos < (size_t)CS_WITNESS_SA_BYTES) {
    return s_a[pos];
  }
  pos -= (size_t)CS_WITNESS_SA_BYTES;
  if (pos < (size_t)CS_WITNESS_Q_BYTES) {
    return q_poly[pos];
  }
  pos -= (size_t)CS_WITNESS_Q_BYTES;
  if (pos < (size_t)CS_WITNESS_P_BYTES) {
    return p_poly[pos];
  }
  return 0;
}

static inline void cs_witness_store_byte(uint8_t *s_a,
                                         uint8_t *q_poly,
                                         uint8_t *p_poly,
                                         size_t pos,
                                         uint8_t value) {
  if (pos < (size_t)CS_WITNESS_SA_BYTES) {
    s_a[pos] = value;
    return;
  }
  pos -= (size_t)CS_WITNESS_SA_BYTES;
  if (pos < (size_t)CS_WITNESS_Q_BYTES) {
    q_poly[pos] = value;
    return;
  }
  pos -= (size_t)CS_WITNESS_Q_BYTES;
  if (pos < (size_t)CS_WITNESS_P_BYTES) {
    p_poly[pos] = value;
  }
}

static inline uint32_t cs_witness_load_word_le(const uint8_t *s_a,
                                               const uint8_t *q_poly,
                                               const uint8_t *p_poly,
                                               size_t off) {
  uint32_t x = 0;
  for (size_t j = 0; j < 4; j++) {
    x |= (uint32_t)cs_witness_load_byte(s_a, q_poly, p_poly, off + j)
         << (8u * (unsigned)j);
  }
  return x;
}

static inline void cs_witness_store_word_le(uint8_t *s_a,
                                            uint8_t *q_poly,
                                            uint8_t *p_poly,
                                            size_t off,
                                            uint32_t x) {
  for (size_t j = 0; j < 4; j++) {
    const size_t pos = off + j;
    if (pos < (size_t)CS_WITNESS_BYTES) {
      cs_witness_store_byte(s_a, q_poly, p_poly, pos,
                            (uint8_t)(x >> (8u * (unsigned)j)));
    }
  }
}

static inline void cs_radd_witness_packed32(
    mpc_share_t *z0, mpc_share_t *z1,
    const mpc_share_t *x0, const mpc_share_t *x1,
    const sdith_full_key_masked_t *sk_m) {
  for (size_t off = 0; off < (size_t)CS_WITNESS_BYTES; off += 4) {
    const uint32_t x0w = cs_witness_load_word_le(
        (const uint8_t *)x0->s_A,
        (const uint8_t *)x0->q_poly,
        (const uint8_t *)x0->p_poly, off);
    const uint32_t x1w = cs_witness_load_word_le(
        (const uint8_t *)x1->s_A,
        (const uint8_t *)x1->q_poly,
        (const uint8_t *)x1->p_poly, off);
    const uint32_t y0w = cs_witness_load_word_le(
        (const uint8_t *)sk_m->s_A[0],
        (const uint8_t *)sk_m->q_poly[0],
        (const uint8_t *)sk_m->p_poly[0], off);
    const uint32_t y1w = cs_witness_load_word_le(
        (const uint8_t *)sk_m->s_A[1],
        (const uint8_t *)sk_m->q_poly[1],
        (const uint8_t *)sk_m->p_poly[1], off);

    fpoints_t z0w = 0;
    fpoints_t z1w = 0;
    cs_radd_fpoint(&z0w, &z1w,
                   (fpoints_t)x0w, (fpoints_t)x1w,
                   (fpoints_t)y0w, (fpoints_t)y1w,
                   0x20u, (uint32_t)(off >> 2));

    cs_witness_store_word_le((uint8_t *)z0->s_A,
                             (uint8_t *)z0->q_poly,
                             (uint8_t *)z0->p_poly,
                             off, (uint32_t)z0w);
    cs_witness_store_word_le((uint8_t *)z1->s_A,
                             (uint8_t *)z1->q_poly,
                             (uint8_t *)z1->p_poly,
                             off, (uint32_t)z1w);
  }
}

static inline void fpoints_mul_masked_2share(fpoints_t a0, fpoints_t a1,
                                            fpoints_t b0, fpoints_t b1,
                                            fpoints_t* c0, fpoints_t* c1) {
  fpoints_t r = 0;
  sdith_randombytes_mask((unsigned char*)&r, (unsigned long long)sizeof(r));
  r &= PAR_fpoint_mask;

#if SDITH_HAVE_ARMV7M_GF2P32_COMPONENTS
  uint32_t c0_u = 0;
  uint32_t c1_u = 0;
  sdith_gf2p32_sni_mul_2share_armv7m((uint32_t)a0, (uint32_t)a1,
                                     (uint32_t)b0, (uint32_t)b1,
                                     (uint32_t)r, &c0_u, &c1_u);
  *c0 = (fpoints_t)(c0_u & (uint32_t)PAR_fpoint_mask);
  *c1 = (fpoints_t)(c1_u & (uint32_t)PAR_fpoint_mask);
  return;
#endif

  fpoints_t t00 = fpoints_mul_ct(a0, b0);
  fpoints_t t01 = fpoints_mul_ct(a0, b1);
  fpoints_t t10 = fpoints_mul_ct(a1, b0);
  fpoints_t t11 = fpoints_mul_ct(a1, b1);

  /* Barriered 1-SNI ISW parenthesization: c1 = (((r ^ t01) ^ t10) ^ t11). */
  uint32_t c0_acc = sdith_sec_barrier_u32((uint32_t)t00 ^ (uint32_t)r);
  uint32_t c1_acc = sdith_sec_barrier_u32((uint32_t)r ^ (uint32_t)t01);
  c1_acc = sdith_sec_barrier_u32(c1_acc ^ (uint32_t)t10);
  c1_acc = sdith_sec_barrier_u32(c1_acc ^ (uint32_t)t11);
  *c0 = (fpoints_t)(c0_acc & PAR_fpoint_mask);
  *c1 = (fpoints_t)(c1_acc & PAR_fpoint_mask);
}


static inline void reconstruct_mpc_share(mpc_share_t* out, const mpc_share_masked_t* in) {
  const uint8_t* s0 = (const uint8_t*)&in->shares[0];
  const uint8_t* s1 = (const uint8_t*)&in->shares[1];
  uint8_t* dst = (uint8_t*)out;
  for (size_t i = 0; i < sizeof(mpc_share_t); i++) {
    dst[i] = (uint8_t)(s0[i] ^ s1[i]);
  }
}


static int g_sdith_ctx_masked_workspace_in_use = 0;

#if defined(STM32F4)







static sdith_ctx_masked_t g_sdith_ctx_masked_workspace
    __attribute__((section(".ccmram"), aligned(32)));

#define SDITH_MASKED_MAIN_CACHE_TOTAL ((size_t)PARAM_tau * (size_t)PARAM_D)
#define SDITH_MASKED_MAIN_CACHE_CCM_ENTRIES 48u

static mpc_share_masked_t g_sdith_aux_cache[PARAM_tau]
    __attribute__((section(".ccmram"), aligned(32)));
static mpc_share_masked_t g_sdith_sum_cache[PARAM_tau]
    __attribute__((section(".ccmram"), aligned(32)));
static mpc_share_masked_t g_sdith_main_cache_ccm[SDITH_MASKED_MAIN_CACHE_CCM_ENTRIES]
    __attribute__((section(".ccmram"), aligned(32)));
static mpc_share_masked_t
    g_sdith_main_cache_ram[SDITH_MASKED_MAIN_CACHE_TOTAL -
                           SDITH_MASKED_MAIN_CACHE_CCM_ENTRIES]
    __attribute__((aligned(32)));
#endif

static mpc_share_masked_t* sdith_ctx_aux_slot(sdith_ctx_masked_t* ctx, uint64_t e) {
#if defined(STM32F4)
  (void)ctx;
  return &g_sdith_aux_cache[e];
#else
  return &ctx->aux[e];
#endif
}

static mpc_share_masked_t* sdith_ctx_sum_slot(sdith_ctx_masked_t* ctx, uint64_t e) {
#if defined(STM32F4)
  (void)ctx;
  return &g_sdith_sum_cache[e];
#else
  return &ctx->sum_shares[e];
#endif
}

static mpc_share_masked_t* sdith_ctx_main_slot(sdith_ctx_masked_t* ctx,
                                              uint64_t e,
                                              uint64_t j) {
#if defined(STM32F4)
  (void)ctx;
  const size_t idx = (size_t)e * (size_t)PARAM_D + (size_t)j;
  if (idx < (size_t)SDITH_MASKED_MAIN_CACHE_CCM_ENTRIES) {
    return &g_sdith_main_cache_ccm[idx];
  }
  return &g_sdith_main_cache_ram[idx - (size_t)SDITH_MASKED_MAIN_CACHE_CCM_ENTRIES];
#else
  return &ctx->main_party_shares[e][j];
#endif
}

static void sdith_ctx_masked_clear_share_cache(void) {
#if defined(STM32F4)
  sdith_secure_zero(g_sdith_aux_cache, sizeof(g_sdith_aux_cache));
  sdith_secure_zero(g_sdith_sum_cache, sizeof(g_sdith_sum_cache));
  sdith_secure_zero(g_sdith_main_cache_ccm, sizeof(g_sdith_main_cache_ccm));
  sdith_secure_zero(g_sdith_main_cache_ram, sizeof(g_sdith_main_cache_ram));
#endif
}

sdith_ctx_masked_t* new_sdith_ctx_masked(void) {
  REQUIRE_DRAMATICALLY(!g_sdith_ctx_masked_workspace_in_use,
                       "sdith masked ctx workspace already in use");
  g_sdith_ctx_masked_workspace_in_use = 1;
#if defined(STM32F4)
  sdith_ctx_masked_t* ctx = &g_sdith_ctx_masked_workspace;
#else
  sdith_ctx_masked_t* ctx = (sdith_ctx_masked_t*)malloc(sizeof(*ctx));
  REQUIRE_DRAMATICALLY(ctx != NULL, "sdith masked ctx allocation failed");
#endif
  memset(ctx, 0, sizeof(*ctx));
  sdith_ctx_masked_clear_share_cache();
  return ctx;
}

void free_sdith_ctx_masked(sdith_ctx_masked_t* ctx) {
  if (!ctx) return;
  if (ctx->msg_commit_ctx) {
    sdith_hash_free_hash_ctx(ctx->msg_commit_ctx);
    ctx->msg_commit_ctx = NULL;
  }
  sdith_secure_zero(ctx, sizeof(*ctx));
  sdith_ctx_masked_clear_share_cache();
#if !defined(STM32F4)
  free(ctx);
#endif
  g_sdith_ctx_masked_workspace_in_use = 0;
}

void mask_key_from_full(sdith_full_key_t const* src, sdith_full_key_masked_t* dst) {
  memset(dst, 0, sizeof(*dst));
  memcpy(&dst->compressed_pubkey, &src->compressed_pubkey, sizeof(dst->compressed_pubkey));
  xor_share_bytes((uint8_t*)dst->s_A[0], (uint8_t*)dst->s_A[1], (const uint8_t*)src->s_A, sizeof(src->s_A));
  xor_share_bytes((uint8_t*)dst->q_poly[0], (uint8_t*)dst->q_poly[1], (const uint8_t*)src->q_poly, sizeof(src->q_poly));
  xor_share_bytes((uint8_t*)dst->p_poly[0], (uint8_t*)dst->p_poly[1], (const uint8_t*)src->p_poly, sizeof(src->p_poly));
}

void uncompress_key_masked(sdith_compressed_pubkey_t const* pk, sdith_compressed_key_t const* sk, sdith_full_pubkey_t* u_pk,
                           sdith_full_key_masked_t* u_sk_m) {
  isd_instance_t* instance = (isd_instance_t*)malloc(sizeof(*instance));
  REQUIRE_DRAMATICALLY(instance != NULL, "uncompress_key_masked temporary allocation failed");
  generate_inhomogeneous_sd_instance_into(sk, instance);

  memcpy(&u_sk_m->compressed_pubkey, pk, sizeof(u_sk_m->compressed_pubkey));
  if (u_pk != NULL) {
    memcpy(&u_pk->compressed_pubkey, pk, sizeof(u_pk->compressed_pubkey));
    memcpy(u_pk->H_a, instance->H_a, sizeof(instance->H_a));
  }

  xor_share_bytes((uint8_t*)u_sk_m->s_A[0], (uint8_t*)u_sk_m->s_A[1], (const uint8_t*)instance->s_A, sizeof(instance->s_A));
  xor_share_bytes((uint8_t*)u_sk_m->q_poly[0], (uint8_t*)u_sk_m->q_poly[1], (const uint8_t*)instance->q_poly,
                  sizeof(instance->q_poly));
  xor_share_bytes((uint8_t*)u_sk_m->p_poly[0], (uint8_t*)u_sk_m->p_poly[1], (const uint8_t*)instance->p_poly,
                  sizeof(instance->p_poly));

  memset(instance, 0, sizeof(*instance));
  free(instance);
}

void expand_mpc_share_from_seed_masked(mpc_share_masked_t* out, const seed_t seed) {
#if SDITH_PROFILE >= 10








  static const uint8_t ivzero[16] = {0};
  aes128_ctrle_get_bytes_masked_ref(
      (uint8_t*)&out->shares[0],
      (uint8_t*)&out->shares[1],
      sizeof(mpc_share_t),
      (const uint8_t*)seed,
      ivzero);


  for (uint64_t k = 0; k < 2; ++k) {
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i = 0; i < PARAM_t; i++) {
        out->shares[k].a[i_d][i] &= PAR_fpoint_mask;
        out->shares[k].b[i_d][i] &= PAR_fpoint_mask;
      }
    }
    for (uint64_t i = 0; i < PARAM_t; i++) {
      out->shares[k].c[i] &= PAR_fpoint_mask;
    }
  }
  return;
#else
  XOF_CTX* rng_ctx = sdith_rng_create_xof_ctx_masked((void*)seed, PARAM_seed_size);
  if (!rng_ctx) {
    memset(out, 0, sizeof(*out));
    return;
  }

  void* out_shares[2] = {
      (void*)&out->shares[0],
      (void*)&out->shares[1],
  };


  sdith_xof_next_bytes_shares_masked(rng_ctx, out_shares, (int)sizeof(mpc_share_t));


  for (uint64_t k = 0; k < 2; ++k) {
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i = 0; i < PARAM_t; i++) {
        out->shares[k].a[i_d][i] &= PAR_fpoint_mask;
        out->shares[k].b[i_d][i] &= PAR_fpoint_mask;
      }
    }
    for (uint64_t i = 0; i < PARAM_t; i++) {
      out->shares[k].c[i] &= PAR_fpoint_mask;
    }
  }

  sdith_rng_free_xof_ctx_masked(rng_ctx);
#endif
}

void expand_mpc_share_from_seed4_masked(mpc_share_masked_t out[4], seed_t seed[4],
                                        void const* salt, const uint16_t leaf_idx[4]) {
#if SDITH_PROFILE >= 10
  (void)salt;
  (void)leaf_idx;
  for (uint64_t lane = 0; lane < 4; ++lane) {
    uint8_t iv[16];
    sdith_prg_make_iv(iv, salt, (uint32_t)leaf_idx[lane]);

    aes128_ctrle_get_bytes_masked_ref(
        (uint8_t*)&out[lane].shares[0],
        (uint8_t*)&out[lane].shares[1],
        sizeof(mpc_share_t),
        (const uint8_t*)seed[lane],
        iv);


    for (uint64_t k = 0; k < 2; ++k) {
      for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
        for (uint64_t i = 0; i < PARAM_t; ++i) {
          out[lane].shares[k].a[i_d][i] &= PAR_fpoint_mask;
          out[lane].shares[k].b[i_d][i] &= PAR_fpoint_mask;
        }
      }
      for (uint64_t i = 0; i < PARAM_t; ++i) {
        out[lane].shares[k].c[i] &= PAR_fpoint_mask;
      }



    }
  }
  return;
#else
  (void)salt;
  (void)leaf_idx;
  void* in_ptrs[4] = {seed[0], seed[1], seed[2], seed[3]};
  XOF4_CTX* rng_ctx = sdith_rng_create_xof4_ctx_masked(in_ptrs, PARAM_seed_size);
  if (!rng_ctx) {
    memset(out, 0, sizeof(mpc_share_masked_t) * 4);
    return;
  }

  void* out0[4] = {
      (void*)&out[0].shares[0],
      (void*)&out[1].shares[0],
      (void*)&out[2].shares[0],
      (void*)&out[3].shares[0],
  };
  void* out1[4] = {
      (void*)&out[0].shares[1],
      (void*)&out[1].shares[1],
      (void*)&out[2].shares[1],
      (void*)&out[3].shares[1],
  };

  sdith_xof4_next_bytes_shares_masked(rng_ctx, out0, out1, (int)sizeof(mpc_share_t));

  for (uint64_t lane = 0; lane < 4; ++lane) {
    for (uint64_t k = 0; k < 2; ++k) {
      for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
        for (uint64_t i = 0; i < PARAM_t; ++i) {
          out[lane].shares[k].a[i_d][i] &= PAR_fpoint_mask;
          out[lane].shares[k].b[i_d][i] &= PAR_fpoint_mask;
        }
      }
      for (uint64_t i = 0; i < PARAM_t; ++i) {
        out[lane].shares[k].c[i] &= PAR_fpoint_mask;
      }
    }
  }

  sdith_rng_free_xof4_ctx_masked(rng_ctx);
#endif
}

void expand_last_mpc_share_from_seed_masked(mpc_share_masked_t* out,
                                            const seed_t seed,
                                            void const* salt,
                                            uint16_t leaf_idx) {

  memset(out, 0, sizeof(*out));

#if SDITH_PROFILE >= 10
  uint8_t iv[16];
  sdith_prg_make_iv(iv, salt, (uint32_t)leaf_idx);

  const size_t ab_len = (size_t)(PARAM_d * PARAM_t * 2 * sizeof(fpoints_t));


  aes128_ctrle_get_bytes_masked_ref(
      (uint8_t*)&out->shares[0].a[0][0],
      (uint8_t*)&out->shares[1].a[0][0],
      ab_len,
      (const uint8_t*)seed,
      iv);


  for (uint64_t k = 0; k < 2; ++k) {
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i = 0; i < PARAM_t; ++i) {
        out->shares[k].a[i_d][i] &= PAR_fpoint_mask;
        out->shares[k].b[i_d][i] &= PAR_fpoint_mask;
      }
    }
  }
  return;
#else
  (void)salt;
  (void)leaf_idx;

  XOF_CTX* rng_ctx = sdith_rng_create_xof_ctx_masked((void*)seed, PARAM_seed_size);
  if (!rng_ctx) {
    return;
  }

  const size_t ab_len = (size_t)(PARAM_d * PARAM_t * 2 * sizeof(fpoints_t));
  void* outShares[2] = {
      (void*)&out->shares[0].a[0][0],
      (void*)&out->shares[1].a[0][0],
  };
  sdith_xof_next_bytes_shares_masked(rng_ctx, outShares, (int)ab_len);
  for (uint64_t k = 0; k < 2; ++k) {
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i = 0; i < PARAM_t; ++i) {
        out->shares[k].a[i_d][i] &= PAR_fpoint_mask;
        out->shares[k].b[i_d][i] &= PAR_fpoint_mask;
      }
    }
  }
  sdith_rng_free_xof_ctx_masked(rng_ctx);
#endif
}

/* Expand last MPC share from pre-masked 2-share leaf_seed. */
static void expand_last_mpc_share_from_seed_masked_shares(mpc_share_masked_t* out,
                                                          const uint8_t seed_s0[PARAM_seed_size],
                                                          const uint8_t seed_s1[PARAM_seed_size]) {
  memset(out, 0, sizeof(*out));
  XOF_CTX* rng_ctx = sdith_rng_create_xof_ctx_masked_shares(seed_s0, seed_s1, PARAM_seed_size);
  if (!rng_ctx) return;
  const size_t ab_len = (size_t)(PARAM_d * PARAM_t * 2 * sizeof(fpoints_t));
  void* outShares[2] = {
      (void*)&out->shares[0].a[0][0],
      (void*)&out->shares[1].a[0][0],
  };
  sdith_xof_next_bytes_shares_masked(rng_ctx, outShares, (int)ab_len);
  for (uint64_t k = 0; k < 2; ++k) {
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i = 0; i < PARAM_t; ++i) {
        out->shares[k].a[i_d][i] &= PAR_fpoint_mask;
        out->shares[k].b[i_d][i] &= PAR_fpoint_mask;
      }
    }
  }
  sdith_rng_free_xof_ctx_masked(rng_ctx);
}

void commit_last_leaf_masked(void* commitment,
                             void const* leaf_seed,
                             mpc_share_masked_t const* aux_m,
                             void const* salt,
                             uint16_t iteration)
{
  if (!commitment || !leaf_seed || !aux_m || !salt) return;

#if SDITH_PROFILE >= 10








  const uint16_t leaf_idx = (uint16_t)((1u << PARAM_D) - 1u);
  const size_t aux_prefix_len = (size_t)(PARAM_k + PARAM_d * PAR_wd * 2);
  const size_t c_len = (size_t)(PARAM_t * sizeof(fpoints_t));

  const size_t msg_len = (size_t)PARAM_salt_size + sizeof(iteration) + sizeof(leaf_idx) +
                         (size_t)PARAM_seed_size + aux_prefix_len + c_len;

  uint8_t* msg0 = (uint8_t*)malloc(msg_len);
  uint8_t* msg1 = (uint8_t*)malloc(msg_len);
  if (!msg0 || !msg1) {
    free(msg0);
    free(msg1);
    return;
  }

  size_t off = 0;

  memcpy(msg0 + off, salt, PARAM_salt_size);
  memset(msg1 + off, 0, PARAM_salt_size);
  off += PARAM_salt_size;


  memcpy(msg0 + off, &iteration, sizeof(iteration));
  memset(msg1 + off, 0, sizeof(iteration));
  off += sizeof(iteration);


  memcpy(msg0 + off, &leaf_idx, sizeof(leaf_idx));
  memset(msg1 + off, 0, sizeof(leaf_idx));
  off += sizeof(leaf_idx);


  memcpy(msg0 + off, leaf_seed, PARAM_seed_size);
  memset(msg1 + off, 0, PARAM_seed_size);
  off += PARAM_seed_size;


  memcpy(msg0 + off, (const uint8_t*)&aux_m->shares[0], aux_prefix_len);
  memcpy(msg1 + off, (const uint8_t*)&aux_m->shares[1], aux_prefix_len);
  off += aux_prefix_len;


  memcpy(msg0 + off, (const uint8_t*)aux_m->shares[0].c, c_len);
  memcpy(msg1 + off, (const uint8_t*)aux_m->shares[1].c, c_len);
  off += c_len;


  assert(off == msg_len);

  sdith_aes_hash256_commit_masked((uint8_t*)commitment, msg0, msg1, msg_len);


  memset(msg0, 0, msg_len);
  memset(msg1, 0, msg_len);
  free(msg0);
  free(msg1);
  return;
#else

  HASH_CTX_MASKED* h = sdith_hash_create_hash_ctx_masked(HASH_COM);
  if (!h) return;


  sdith_hash_digest_update_masked(h, salt, NULL, PARAM_salt_size);


  sdith_hash_digest_update_masked(h, &iteration, NULL, (int)sizeof(iteration));


  uint16_t leaf_idx = (uint16_t)((1u << PARAM_D) - 1u);
  sdith_hash_digest_update_masked(h, &leaf_idx, NULL, (int)sizeof(leaf_idx));


  /* Mask leaf_seed into two Boolean shares before hashing. */
  uint8_t ls0[PARAM_seed_size], ls1[PARAM_seed_size];
  sdith_make_random_2shares_u8((const uint8_t *)leaf_seed, PARAM_seed_size, ls0, ls1);
  sdith_hash_digest_update_masked(h, ls0, ls1, PARAM_seed_size);
  sdith_secure_zero(ls0, sizeof(ls0));
  sdith_secure_zero(ls1, sizeof(ls1));

  const int aux_prefix_len = (int)(PARAM_k + PARAM_d * PAR_wd * 2);
  sdith_hash_digest_update_masked(
      h,
      (uint8_t const*)&aux_m->shares[0],
      (uint8_t const*)&aux_m->shares[1],
      aux_prefix_len);

  const int c_len = (int)(PARAM_t * sizeof(fpoints_t));
  sdith_hash_digest_update_masked(
      h,
      (uint8_t const*)aux_m->shares[0].c,
      (uint8_t const*)aux_m->shares[1].c,
      c_len);

  sdith_hash_final_masked(h, commitment);
  sdith_hash_free_hash_ctx_masked(h);
#endif
}

/* Commit last leaf reusing pre-masked 2-share leaf_seed. */
static void commit_last_leaf_masked_shares(void* commitment,
                                           const uint8_t leaf_seed_s0[PARAM_seed_size],
                                           const uint8_t leaf_seed_s1[PARAM_seed_size],
                                           mpc_share_masked_t const* aux_m,
                                           void const* salt,
                                           uint16_t iteration) {
  if (!commitment || !leaf_seed_s0 || !leaf_seed_s1 || !aux_m || !salt) return;
  HASH_CTX_MASKED* h = sdith_hash_create_hash_ctx_masked(HASH_COM);
  if (!h) return;
  sdith_hash_digest_update_masked(h, salt, NULL, PARAM_salt_size);
  sdith_hash_digest_update_masked(h, &iteration, NULL, (int)sizeof(iteration));
  uint16_t leaf_idx = (uint16_t)((1u << PARAM_D) - 1u);
  sdith_hash_digest_update_masked(h, &leaf_idx, NULL, (int)sizeof(leaf_idx));
  sdith_hash_digest_update_masked(h, leaf_seed_s0, leaf_seed_s1, PARAM_seed_size);
  const int aux_prefix_len = (int)(PARAM_k + PARAM_d * PAR_wd * 2);
  sdith_hash_digest_update_masked(h, (uint8_t const*)&aux_m->shares[0],
                                  (uint8_t const*)&aux_m->shares[1], aux_prefix_len);
  const int c_len = (int)(PARAM_t * sizeof(fpoints_t));
  sdith_hash_digest_update_masked(h, (uint8_t const*)aux_m->shares[0].c,
                                  (uint8_t const*)aux_m->shares[1].c, c_len);
  sdith_hash_final_masked(h, commitment);
  sdith_hash_free_hash_ctx_masked(h);
}


void expand_seed_binary_tree_bfs_masked(sdith_full_key_masked_t const* sk_m,
                                        seed_t root_seed,
                                        salt_t salt,
                                        HASH_CTX* msg_commit_ctx,
                                        uint8_t iteration,
                                        mpc_share_masked_t* aux_m,
                                        mpc_share_masked_t* sum_share_m,
                                        mpc_share_masked_t (*main_party_shares_m)[ 2],
                                        seed_t* seeds,
                                        commit_t* commits)
{
  const uint64_t num_leafs = (1ul << PARAM_D);


  TREE_PRG_CTX* tree_ctx = sdith_create_tree_prg_ctx(salt);


  memcpy(seeds[0], root_seed, PARAM_seed_size);


  seed_t *previous_level = seeds;
  seed_t *current_level  = seeds + 1;
  uint64_t current_level_n = 2;
  uint64_t first_tweak = 1;

#ifdef BENCHMARK
  sdith_bench_timer_start(&tl5_treeprg);
#endif
  for (uint64_t d = 1; d <= PARAM_D; ++d) {
    sdith_tree_prg_seed_expand(tree_ctx, current_level, previous_level,
                              first_tweak, iteration, current_level_n);
    previous_level = current_level;
    current_level  = previous_level + current_level_n;
    current_level_n <<= 1;
    first_tweak     <<= 1;
  }
#ifdef BENCHMARK
  sdith_bench_timer_end(&tl5_treeprg);
#endif

   #ifndef NDEBUG



   fprintf(stdout, "Snode: %ld = %s\n", 111, hexmem(seeds[111], PARAM_seed_size));
 #endif

  seed_t *const leaf_level = previous_level;


  for (uint64_t i = 0; i < num_leafs - 1; i += 4) {
    void* leaf_seed_ptr[4] = {
      leaf_level[i],
      leaf_level[i + 1],
      leaf_level[i + 2],
      leaf_level[i + 3]
    };
    uint16_t idx[4] = {(uint16_t)i, (uint16_t)(i+1), (uint16_t)(i+2), (uint16_t)(i+3)};
    void* commits_ptr[4] = {commits[i], commits[i+1], commits[i+2], commits[i+3]};




    #ifdef BENCHMARK
      sdith_bench_timer_start(&tl24_commit);
    #endif
    commit4_leaf((void**)commits_ptr, (void**)leaf_seed_ptr, salt, iteration, idx);
    #ifdef BENCHMARK
      sdith_bench_timer_end(&tl24_commit);
    #endif



    mpc_share_masked_t shares_m[4];
    memset(shares_m, 0, sizeof(shares_m));

    #ifdef BENCHMARK
      sdith_bench_timer_start(&tl12_samplefe);
    #endif

    expand_mpc_share_from_seed4_masked(shares_m, &leaf_level[i], salt, idx);
    #ifdef BENCHMARK
      sdith_bench_timer_end(&tl12_samplefe);
    #endif

    for (uint64_t k = 0; k < 4; ++k) {
      if (i + k >= num_leafs - 1) break;


      xor_equals_masked(aux_m, &shares_m[k]);


      for (uint64_t j = 0; j < PARAM_D; ++j) {
        if ((((i + k) >> (PARAM_D - 1 - j)) & 1) == 0) {
          xor_equals_masked(&main_party_shares_m[j][0], &shares_m[k]);
        }
#ifndef NDEBUG
        if ((((i + k) >> (PARAM_D - 1 - j)) & 1) != 0) {
          xor_equals_masked(&main_party_shares_m[j][1], &shares_m[k]);
        }
#endif
      }
    }
    sdith_secure_zero(shares_m, sizeof(shares_m));
  }


  {
    mpc_share_masked_t cur_m;
    memset(&cur_m, 0, sizeof(cur_m));
    uint8_t last_seed_s0[PARAM_seed_size], last_seed_s1[PARAM_seed_size];
    sdith_make_random_2shares_u8((const uint8_t *)leaf_level[num_leafs - 1],
                                 PARAM_seed_size, last_seed_s0, last_seed_s1);

    #ifdef BENCHMARK
      sdith_bench_timer_start(&tl20_samplefe_last);
    #endif
    expand_last_mpc_share_from_seed_masked_shares(&cur_m, last_seed_s0, last_seed_s1);
    #ifdef BENCHMARK
      sdith_bench_timer_end(&tl20_samplefe_last);
    #endif


    xor_equals_masked(aux_m, &cur_m);





    for (uint64_t s = 0; s < 2; ++s) {
      memcpy(sum_share_m->shares[s].s_A,
             sk_m->s_A[s],
             PARAM_k);

      memcpy(sum_share_m->shares[s].q_poly,
             sk_m->q_poly[s],
             sizeof(sum_share_m->shares[s].q_poly));

      memcpy(sum_share_m->shares[s].p_poly,
             sk_m->p_poly[s],
             sizeof(sum_share_m->shares[s].p_poly));

      memcpy(sum_share_m->shares[s].a,
             aux_m->shares[s].a,
             sizeof(sum_share_m->shares[s].a));

      memcpy(sum_share_m->shares[s].b,
             aux_m->shares[s].b,
             sizeof(sum_share_m->shares[s].b));
    }

    #ifdef BENCHMARK
      sdith_bench_timer_init(&t5);
      sdith_bench_timer_start(&t5);
    #endif








    #ifdef BENCHMARK
      sdith_bench_timer_start(&tl21_innerproducts);
    #endif
    for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {

      fpoints_t dot0 = 0, dot1 = 0;

      for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
        fpoints_t p0, p1;
        #ifdef SDITH_USE_COMMONSHARES
        fpoints_mul_masked_2share_cs(
          aux_m->shares[0].a[i_d][i_t], aux_m->shares[1].a[i_d][i_t],
          aux_m->shares[0].b[i_d][i_t], aux_m->shares[1].b[i_d][i_t],
          &p0, &p1
        );
        #else
        fpoints_mul_masked_2share(
          aux_m->shares[0].a[i_d][i_t], aux_m->shares[1].a[i_d][i_t],
          aux_m->shares[0].b[i_d][i_t], aux_m->shares[1].b[i_d][i_t],
          &p0, &p1
        );
        #endif
        dot0 ^= p0;
        dot1 ^= p1;
      }


      /* aux_m.c carries independent masked-XOF shares; combine directly share-wise. */
      cur_m.shares[0].c[i_t] = (fpoints_t)(sdith_sec_barrier_u32(dot0) ^ sdith_sec_barrier_u32(aux_m->shares[0].c[i_t]));
      cur_m.shares[1].c[i_t] = (fpoints_t)(sdith_sec_barrier_u32(dot1) ^ sdith_sec_barrier_u32(aux_m->shares[1].c[i_t]));
    }
    #ifdef BENCHMARK
      sdith_bench_timer_end(&tl21_innerproducts);
    #endif
    #ifdef BENCHMARK
      sdith_bench_timer_end(&t5);
      sdith_bench_timer_count(&t5);
    #endif

    /* aux_m witness carries independent masked-XOF shares; combine directly share-wise. */
    for (uint64_t s = 0; s < 2; ++s) {
      for (uint64_t j = 0; j < PARAM_k; ++j)
        cur_m.shares[s].s_A[j] = (uint8_t)(aux_m->shares[s].s_A[j] ^ sk_m->s_A[s][j]);
      for (uint64_t d_i = 0; d_i < PARAM_d; ++d_i) {
        for (uint64_t j = 0; j < PAR_wd; ++j) {
          cur_m.shares[s].q_poly[d_i][j] = (uint8_t)(aux_m->shares[s].q_poly[d_i][j] ^ sk_m->q_poly[s][d_i][j]);
          cur_m.shares[s].p_poly[d_i][j] = (uint8_t)(aux_m->shares[s].p_poly[d_i][j] ^ sk_m->p_poly[s][d_i][j]);
        }
      }
    }


    *aux_m = cur_m;


      #ifndef NDEBUG

    fprintf(stdout, "aux1->s_A[12]: %ld\n", aux_m->shares[0].s_A[12]^aux_m->shares[1].s_A[12]);
    fprintf(stdout, "aux1->p_poly[0][13]: %ld\n", aux_m->shares[0].p_poly[0][13]^aux_m->shares[1].p_poly[0][13]);
    fprintf(stdout, "aux1->q_poly[0][3]: %ld\n", aux_m->shares[0].q_poly[0][3]^aux_m->shares[1].q_poly[0][3]);
    fprintf(stdout, "aux1->a[0][0]: %ld\n", aux_m->shares[0].a[0][0]^aux_m->shares[1].a[0][0]);
    fprintf(stdout, "aux1->b[0][1]: %ld\n", aux_m->shares[0].b[0][1]^aux_m->shares[1].b[0][1]);
    fprintf(stdout, "aux1->c[2]: %ld\n", aux_m->shares[0].c[2]^aux_m->shares[1].c[2]);

    fprintf(stdout, "aux1->s_A[12]: %ld\n", cur_m.shares[0].s_A[12]^cur_m.shares[1].s_A[12]);
    fprintf(stdout, "aux1->p_poly[0][13]: %ld\n", cur_m.shares[0].p_poly[0][13]^cur_m.shares[1].p_poly[0][13]);
    fprintf(stdout, "aux1->q_poly[0][3]: %ld\n", cur_m.shares[0].q_poly[0][3]^cur_m.shares[1].q_poly[0][3]);
    fprintf(stdout, "aux1->a[0][0]: %ld\n", cur_m.shares[0].a[0][0]^cur_m.shares[1].a[0][0]);
    fprintf(stdout, "aux1->b[0][1]: %ld\n", cur_m.shares[0].b[0][1]^cur_m.shares[1].b[0][1]);
    fprintf(stdout, "aux1->c[2]: %ld\n", cur_m.shares[0].c[2]^cur_m.shares[1].c[2]);
  #endif

#ifndef NDEBUG

    for (uint64_t j = 0; j < PARAM_D; ++j) {
      xor_equals_masked(&main_party_shares_m[j][1], &cur_m);
    }
#endif


    /* Commit aux_m using independent masked-XOF shares directly. */
    #ifdef BENCHMARK
      sdith_bench_timer_start(&tl24_commit);
    #endif
    commit_last_leaf_masked_shares(commits[num_leafs - 1],
                                   last_seed_s0,
                                   last_seed_s1,
                                   aux_m,
                                   salt,
                                   (uint16_t)iteration);
    #ifdef BENCHMARK
      sdith_bench_timer_end(&tl24_commit);
    #endif
    #ifndef NDEBUG
      fprintf(stdout, "cm: %s\n", hexmem(commits[num_leafs - 1], sizeof(commits[num_leafs - 1])));
    #endif
    sdith_secure_zero(last_seed_s0, sizeof(last_seed_s0));
    sdith_secure_zero(last_seed_s1, sizeof(last_seed_s1));
    sdith_secure_zero(&cur_m, sizeof(cur_m));
  }


  sdith_hash_digest_update(msg_commit_ctx, commits, num_leafs * PARAM_commit_size);

  sdith_free_tree_prg_ctx(tree_ctx);
}

void sign_offline_masked(sdith_ctx_masked_t* ctx,
                         const sdith_full_pubkey_t* pk,
                         const sdith_full_key_masked_t* sk_m) {
  sdith_randombytes_scheme(ctx->salt, PARAM_salt_size);

  #ifndef NDEBUG
  fprintf(stdout, "Salt: %s\n", hexmem(ctx->salt, PARAM_salt_size));

  #endif

  ctx->msg_commit_ctx = sdith_hash_create_hash_ctx(HASH_H1);
  sdith_hash_digest_update(ctx->msg_commit_ctx, pk->compressed_pubkey.H_a_seed, PARAM_seed_size);
  sdith_hash_digest_update(ctx->msg_commit_ctx, ctx->salt, PARAM_salt_size);

  sdith_ctx_masked_clear_share_cache();

  #ifdef BENCHMARK
    sdith_bench_timer_init(&t0);


    sdith_bench_timer_init(&tl4_expandseed);
    sdith_bench_timer_init(&tl5_treeprg);
    sdith_bench_timer_init(&tl12_samplefe);
    sdith_bench_timer_init(&tl20_samplefe_last);
    sdith_bench_timer_init(&tl21_innerproducts);
    sdith_bench_timer_init(&tl24_commit);

    sdith_bench_timer_init(&tl25_hash1);
    sdith_bench_timer_init(&tl26_expand_chal);
    sdith_bench_timer_init(&tl29_plain_bcast);
    sdith_bench_timer_init(&tl31_party_comp);
    sdith_bench_timer_init(&tl34_hash2);
  #endif

  #ifdef SDITH_USE_COMMONSHARES













    if (!g_cs_signoff_use_templates) {
      sdith_cs_precompute_signature();
    }
  #endif

  #ifdef BENCHMARK
    sdith_bench_timer_start(&t0);
  #endif







  for (uint64_t e = 0; e < PARAM_tau; e++) {
    #ifdef BENCHMARK
      sdith_bench_timer_start(&tl4_expandseed);
    #endif
    sdith_randombytes_scheme(ctx->root_seeds[e], PARAM_seed_size);
    #ifdef BENCHMARK
      sdith_bench_timer_end(&tl4_expandseed);
    #endif
  }

  /* First-order (t=1) symmetric per-signature key refresh (300 B across all 4 masked variants):
   * sk_local never enters nonlinear gates directly (aux_m carries 255-way independent XOF masks
   * per repetition; plain_broadcasts is purely share-wise linear TrivAff), while refreshing once
   * per signature enforces strict cross-signature independence (-4,800 B / -94.1% refresh RNG). */
  sdith_full_key_masked_t sk_local;
  memcpy(&sk_local, sk_m, sizeof(sk_local));
  refresh_sk_masked(&sk_local);

  for (uint64_t e = 0; e < PARAM_tau; e++) {

#ifdef FULL_TREE
    seed_t* seeds = ctx->all_seeds[e];
    commit_t* commits = ctx->all_commits[e];
#else
    seed_t seeds[1<<(PARAM_D+1)];
    commit_t commits[1<<PARAM_D];
#endif

    mpc_share_masked_t tmp_aux;
    mpc_share_masked_t tmp_sum_share;
    mpc_share_masked_t tmp_main_party_shares[PARAM_D][ 2];
    memset(&tmp_aux, 0, sizeof(tmp_aux));
    memset(&tmp_sum_share, 0, sizeof(tmp_sum_share));
    memset(tmp_main_party_shares, 0, sizeof(tmp_main_party_shares));

    expand_seed_binary_tree_bfs_masked(&sk_local,
                                       ctx->root_seeds[e],
                                       ctx->salt,
                                       ctx->msg_commit_ctx,
                                       (uint8_t)e,
                                       &tmp_aux,
                                       &tmp_sum_share,
                                       tmp_main_party_shares,
                                       seeds,
                                       commits);
    memcpy(ctx->last_leaf_commits[e],
           commits[(1u << PARAM_D) - 1],
           PARAM_commit_size);






    memcpy(sdith_ctx_aux_slot(ctx, e), &tmp_aux, sizeof(tmp_aux));
    memcpy(sdith_ctx_sum_slot(ctx, e), &tmp_sum_share, sizeof(tmp_sum_share));
    for (uint64_t j = 0; j < PARAM_D; ++j) {
      memcpy(sdith_ctx_main_slot(ctx, e, j), &tmp_main_party_shares[j][0],
             sizeof(tmp_main_party_shares[j][0]));
    }

#ifndef FULL_TREE
    sdith_secure_zero(seeds, sizeof(seeds));
#endif
    sdith_secure_zero(&tmp_aux, sizeof(tmp_aux));
    sdith_secure_zero(&tmp_sum_share, sizeof(tmp_sum_share));
    sdith_secure_zero(tmp_main_party_shares, sizeof(tmp_main_party_shares));
  }
  sdith_secure_zero(&sk_local, sizeof(sk_local));

  #ifdef BENCHMARK
  sdith_bench_timer_end(&t0);
  sdith_bench_timer_count(&t0);


  sdith_bench_timer_count(&tl4_expandseed);
  sdith_bench_timer_count(&tl5_treeprg);
  sdith_bench_timer_count(&tl12_samplefe);
  sdith_bench_timer_count(&tl20_samplefe_last);
  sdith_bench_timer_count(&tl21_innerproducts);
  sdith_bench_timer_count(&tl24_commit);
#endif

}







void mpc_compute_plain_broadcasts_masked(
    mpc_share_masked_t const *share_m,
    mpc_helper_t const helper[PARAM_d],
    sdith_full_pubkey_t const* pk,
    fpoints_t alphas_m[MASKING_T][PARAM_d][PARAM_t],
    fpoints_t betas_m [MASKING_T][PARAM_d][PARAM_t])
{

  const mpc_share_t* sh0 = &share_m->shares[0];
  const mpc_share_t* sh1 = &share_m->shares[1];


  enum { X_BYTES_PLAIN_BCAST = PARAM_k + PAR_ha_nslice * 128 };
  uint8_t x0[X_BYTES_PLAIN_BCAST] __attribute__((aligned(32)));
  uint8_t x1[X_BYTES_PLAIN_BCAST] __attribute__((aligned(32)));
  sdith_secure_zero(x0, sizeof(x0));
  sdith_secure_zero(x1, sizeof(x1));

  uint8_t* sA0 = x0;
  uint8_t* sA1 = x1;
  uint8_t* sB0 = x0 + PARAM_k;
  uint8_t* sB1 = x1 + PARAM_k;


  memcpy(sA0, sh0->s_A, PARAM_k);
  memcpy(sA1, sh1->s_A, PARAM_k);



  memset(sB0, 0, (size_t)PAR_ha_nslice * 128);
  memset(sB1, 0, (size_t)PAR_ha_nslice * 128);
  memcpy(sB0, pk->compressed_pubkey.y, PAR_y_size);




  for (uint64_t slice = 0; slice < PAR_ha_nslice; ++slice) {
    gf256_vec_mat128cols_muladd_ct_masked(
        sB0 + 128 * slice, sB1 + 128 * slice,
        sA0, sA1,
        pk->H_a[slice],
        PARAM_k);
  }


  for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {


    uint8_t compressed_s_r0[16] __attribute__ ((aligned (32))) = {0};
    uint8_t compressed_s_r1[16] __attribute__ ((aligned (32))) = {0};

    gf256_vec_mat16cols_muladd_ct_masked(
        compressed_s_r0, compressed_s_r1,

        x0 + i_d * PAR_md, x1 + i_d * PAR_md,
        helper[i_d].compressed_pow_r,
        PAR_md);


    uint32_t s_r0[PARAM_t];
    uint32_t s_r1[PARAM_t];
    sdith_secure_zero(s_r0, sizeof(s_r0));
    sdith_secure_zero(s_r1, sizeof(s_r1));
    helper_unpack_row(s_r0, compressed_s_r0);
    helper_unpack_row(s_r1, compressed_s_r1);




    uint8_t compressed_alphas0[16] __attribute__ ((aligned (32))) = {0};
    uint8_t compressed_alphas1[16] __attribute__ ((aligned (32))) = {0};

    memcpy(compressed_alphas0,
           helper[i_d].compressed_eps_pow_r[PAR_wd],
           compressed_helper_t);



    gf256_vec_mat16cols_muladd_ct_masked(
        compressed_alphas0, compressed_alphas1,
        sh0->q_poly[i_d], sh1->q_poly[i_d],
        helper[i_d].compressed_eps_pow_r,
        PAR_wd);


    fpoints_t alpha0[PARAM_t];
    fpoints_t alpha1[PARAM_t];
    memset(alpha0, 0, sizeof(alpha0));
    memset(alpha1, 0, sizeof(alpha1));
    helper_unpack_row(alpha0, compressed_alphas0);
    helper_unpack_row(alpha1, compressed_alphas1);



    for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {

      fpoints_t a_s0 = (fpoints_t)(alpha0[i_t] ^ sh0->a[i_d][i_t]);
      fpoints_t a_s1 = (fpoints_t)(alpha1[i_t] ^ sh1->a[i_d][i_t]);
      alphas_m[0][i_d][i_t] = (fpoints_t)(a_s0 & PAR_fpoint_mask);
      alphas_m[1][i_d][i_t] = (fpoints_t)(a_s1 & PAR_fpoint_mask);


      uint32_t b_s0 = (uint32_t)(sh0->b[i_d][i_t] ^ s_r0[i_t]);
      uint32_t b_s1 = (uint32_t)(sh1->b[i_d][i_t] ^ s_r1[i_t]);
      betas_m[0][i_d][i_t]  = (fpoints_t)(b_s0 & PAR_fpoint_mask);
      betas_m[1][i_d][i_t]  = (fpoints_t)(b_s1 & PAR_fpoint_mask);
    }


    sdith_secure_zero(s_r0, sizeof(s_r0));
    sdith_secure_zero(s_r1, sizeof(s_r1));
    sdith_secure_zero(alpha0, sizeof(alpha0));
    sdith_secure_zero(alpha1, sizeof(alpha1));
    sdith_secure_zero(compressed_s_r0, sizeof(compressed_s_r0));
    sdith_secure_zero(compressed_s_r1, sizeof(compressed_s_r1));
    sdith_secure_zero(compressed_alphas0, sizeof(compressed_alphas0));
    sdith_secure_zero(compressed_alphas1, sizeof(compressed_alphas1));
  }


  sdith_secure_zero(x0, sizeof(x0));
  sdith_secure_zero(x1, sizeof(x1));
}


void mpc_compute_communications_masked(
    mpc_share_masked_t const* share_m,
    bool with_offsets,
    mpc_helper_t const helper[PARAM_d],
    sdith_full_pubkey_t const* pk,
#ifdef SDITH_TREAT_SXP_AS_SXS
    const fpoints_t alphas_m[MASKING_T][PARAM_d][PARAM_t],
    const fpoints_t betas_m [MASKING_T][PARAM_d][PARAM_t],
#else
    const fpoints_t alphas[PARAM_d][PARAM_t],
    const fpoints_t betas [PARAM_d][PARAM_t],
#endif
    fpoints_t alpha_m[MASKING_T][PARAM_d][PARAM_t],
    fpoints_t beta_m [MASKING_T][PARAM_d][PARAM_t],
    fpoints_t v_m    [MASKING_T][PARAM_t],
    bool CONSTANT_TIME)
{







  enum { X_BYTES_COMM_MASKED = PARAM_k + PAR_ha_nslice * 128 };
  uint8_t x0[X_BYTES_COMM_MASKED] __attribute__((aligned(32)));
  uint8_t x1[X_BYTES_COMM_MASKED] __attribute__((aligned(32)));
  sdith_secure_zero(x0, sizeof(x0));
  sdith_secure_zero(x1, sizeof(x1));

  uint8_t* s_A0 = x0;
  uint8_t* s_B0 = x0 + PARAM_k;
  uint8_t* s_A1 = x1;
  uint8_t* s_B1 = x1 + PARAM_k;


  memcpy(s_A0, share_m->shares[0].s_A, PARAM_k);
  memcpy(s_A1, share_m->shares[1].s_A, PARAM_k);


  memset(s_B0, 0, PAR_ha_nslice * 128);
  memset(s_B1, 0, PAR_ha_nslice * 128);


  if (with_offsets) {
    memcpy(s_B0, pk->compressed_pubkey.y, PAR_y_size);

  }


  for (uint64_t slice = 0; slice < PAR_ha_nslice; ++slice) {
    gf256_vec_mat128cols_muladd_ct_masked(
        s_B0 + 128*slice, s_B1 + 128*slice,
        s_A0, s_A1,
        pk->H_a[slice], PARAM_k);
  }


  memset(v_m[0], 0, PARAM_t * sizeof(fpoints_t));
  memset(v_m[1], 0, PARAM_t * sizeof(fpoints_t));

  for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {

    fpoints_t s_r0[PARAM_t]; sdith_secure_zero(s_r0, sizeof(s_r0));
    fpoints_t s_r1[PARAM_t]; sdith_secure_zero(s_r1, sizeof(s_r1));

    uint8_t compressed_s_r0[16] __attribute__((aligned(32))) = {0};
    uint8_t compressed_s_r1[16] __attribute__((aligned(32))) = {0};

    gf256_vec_mat16cols_muladd_ct_masked(
        compressed_s_r0, compressed_s_r1,
        x0 + i_d*PAR_md, x1 + i_d*PAR_md,
        helper[i_d].compressed_pow_r, PAR_md);

    helper_unpack_row(s_r0, compressed_s_r0);
    helper_unpack_row(s_r1, compressed_s_r1);


    memset(alpha_m[0][i_d], 0, PARAM_t * sizeof(fpoints_t));
    memset(alpha_m[1][i_d], 0, PARAM_t * sizeof(fpoints_t));

    uint8_t compressed_alpha0[16] __attribute__((aligned(32))) = {0};
    uint8_t compressed_alpha1[16] __attribute__((aligned(32))) = {0};

    if (with_offsets) {

      memcpy(compressed_alpha0, helper[i_d].compressed_eps_pow_r[PAR_wd], compressed_helper_t);
    }

    gf256_vec_mat16cols_muladd_ct_masked(
        compressed_alpha0, compressed_alpha1,
        share_m->shares[0].q_poly[i_d], share_m->shares[1].q_poly[i_d],
        helper[i_d].compressed_eps_pow_r, PAR_wd);

    helper_unpack_row(alpha_m[0][i_d], compressed_alpha0);
    helper_unpack_row(alpha_m[1][i_d], compressed_alpha1);


    fpoints_t sh_p_r0[PARAM_t]; memset(sh_p_r0, 0, sizeof(sh_p_r0));
    fpoints_t sh_p_r1[PARAM_t]; memset(sh_p_r1, 0, sizeof(sh_p_r1));

    uint8_t compressed_sh_p_r0[16] __attribute__((aligned(32))) = {0};
    uint8_t compressed_sh_p_r1[16] __attribute__((aligned(32))) = {0};

    gf256_vec_mat16cols_muladd_ct_masked(
        compressed_sh_p_r0, compressed_sh_p_r1,
        share_m->shares[0].p_poly[i_d], share_m->shares[1].p_poly[i_d],
        helper[i_d].compressed_pow_r, PAR_wd);

    helper_unpack_row(sh_p_r0, compressed_sh_p_r0);
    helper_unpack_row(sh_p_r1, compressed_sh_p_r1);


    for (uint64_t i_t = 0; i_t < PARAM_t; ++i_t) {

#ifdef SDITH_TREAT_SXP_AS_SXS
      cs_radd_fpoint(&alpha_m[0][i_d][i_t], &alpha_m[1][i_d][i_t],
                     alpha_m[0][i_d][i_t], alpha_m[1][i_d][i_t],
                     share_m->shares[0].a[i_d][i_t],
                     share_m->shares[1].a[i_d][i_t],
                     0x50u, (uint32_t)(i_d * PARAM_t + i_t));
      cs_radd_fpoint(&beta_m[0][i_d][i_t], &beta_m[1][i_d][i_t],
                     share_m->shares[0].b[i_d][i_t],
                     share_m->shares[1].b[i_d][i_t],
                     s_r0[i_t], s_r1[i_t],
                     0x51u, (uint32_t)(i_d * PARAM_t + i_t));
#else

      alpha_m[0][i_d][i_t] ^= share_m->shares[0].a[i_d][i_t];
      alpha_m[1][i_d][i_t] ^= share_m->shares[1].a[i_d][i_t];


      beta_m[0][i_d][i_t] = (fpoints_t)(share_m->shares[0].b[i_d][i_t] ^ s_r0[i_t]);
      beta_m[1][i_d][i_t] = (fpoints_t)(share_m->shares[1].b[i_d][i_t] ^ s_r1[i_t]);
#endif


      fpoints_t eps_t0, eps_t1;
      if (CONSTANT_TIME) {
        eps_t0 = fpoints_mul_ct(sh_p_r0[i_t], helper[i_d].eps_f_r[i_t]);
        eps_t1 = fpoints_mul_ct(sh_p_r1[i_t], helper[i_d].eps_f_r[i_t]);
      } else {
        eps_t0 = fpoints_mul(sh_p_r0[i_t], helper[i_d].eps_f_r[i_t]);
        eps_t1 = fpoints_mul(sh_p_r1[i_t], helper[i_d].eps_f_r[i_t]);
      }
#ifdef SDITH_TREAT_SXP_AS_SXS
      cs_radd_fpoint(&v_m[0][i_t], &v_m[1][i_t],
                     v_m[0][i_t], v_m[1][i_t],
                     eps_t0, eps_t1,
                     0x52u, (uint32_t)(i_d * PARAM_t + i_t));
#else
      v_m[0][i_t] ^= eps_t0;
      v_m[1][i_t] ^= eps_t1;
#endif

#ifdef SDITH_TREAT_SXP_AS_SXS









      {
        fpoints_t t0, t1;


#ifdef SDITH_USE_COMMONSHARES
        fpoints_mul_masked_2share_cs(alphas_m[0][i_d][i_t], alphas_m[1][i_d][i_t],
                                     share_m->shares[0].b[i_d][i_t],
                                     share_m->shares[1].b[i_d][i_t],
                                     &t0, &t1);
#else
        fpoints_mul_masked_2share(alphas_m[0][i_d][i_t], alphas_m[1][i_d][i_t],
                                  share_m->shares[0].b[i_d][i_t],
                                  share_m->shares[1].b[i_d][i_t],
                                  &t0, &t1);
#endif
        cs_radd_fpoint(&v_m[0][i_t], &v_m[1][i_t],
                       v_m[0][i_t], v_m[1][i_t],
                       t0, t1,
                       0x53u, (uint32_t)(i_d * PARAM_t + i_t));


#ifdef SDITH_USE_COMMONSHARES
        fpoints_mul_masked_2share_cs(betas_m[0][i_d][i_t], betas_m[1][i_d][i_t],
                                     share_m->shares[0].a[i_d][i_t],
                                     share_m->shares[1].a[i_d][i_t],
                                     &t0, &t1);
#else
        fpoints_mul_masked_2share(betas_m[0][i_d][i_t], betas_m[1][i_d][i_t],
                                  share_m->shares[0].a[i_d][i_t],
                                  share_m->shares[1].a[i_d][i_t],
                                  &t0, &t1);
#endif
        cs_radd_fpoint(&v_m[0][i_t], &v_m[1][i_t],
                       v_m[0][i_t], v_m[1][i_t],
                       t0, t1,
                       0x54u, (uint32_t)(i_d * PARAM_t + i_t));

        if (with_offsets) {

#ifdef SDITH_USE_COMMONSHARES
          fpoints_mul_masked_2share_cs(alphas_m[0][i_d][i_t], alphas_m[1][i_d][i_t],
                                       betas_m[0][i_d][i_t],  betas_m[1][i_d][i_t],
                                       &t0, &t1);
#else
          fpoints_mul_masked_2share(alphas_m[0][i_d][i_t], alphas_m[1][i_d][i_t],
                                    betas_m[0][i_d][i_t],  betas_m[1][i_d][i_t],
                                    &t0, &t1);
#endif
          cs_radd_fpoint(&v_m[0][i_t], &v_m[1][i_t],
                         v_m[0][i_t], v_m[1][i_t],
                         t0, t1,
                         0x55u, (uint32_t)(i_d * PARAM_t + i_t));
        }
      }
#else

      if (CONSTANT_TIME) {
        v_m[0][i_t] ^= fpoints_mul_ct(alphas[i_d][i_t], share_m->shares[0].b[i_d][i_t])
                    ^  fpoints_mul_ct(betas [i_d][i_t], share_m->shares[0].a[i_d][i_t]);

        v_m[1][i_t] ^= fpoints_mul_ct(alphas[i_d][i_t], share_m->shares[1].b[i_d][i_t])
                    ^  fpoints_mul_ct(betas [i_d][i_t], share_m->shares[1].a[i_d][i_t]);

        if (with_offsets) {

          fpoints_t pub = fpoints_mul_ct(alphas[i_d][i_t], betas[i_d][i_t]);
          v_m[0][i_t] ^= pub;
        }
      } else {
        v_m[0][i_t] ^= fpoints_mul(alphas[i_d][i_t], share_m->shares[0].b[i_d][i_t])
                    ^  fpoints_mul(betas [i_d][i_t], share_m->shares[0].a[i_d][i_t]);

        v_m[1][i_t] ^= fpoints_mul(alphas[i_d][i_t], share_m->shares[1].b[i_d][i_t])
                    ^  fpoints_mul(betas [i_d][i_t], share_m->shares[1].a[i_d][i_t]);

        if (with_offsets) {
          fpoints_t pub = fpoints_mul(alphas[i_d][i_t], betas[i_d][i_t]);
          v_m[0][i_t] ^= pub;
        }
      }
#endif
    }
  }


  for (uint64_t i_t = 0; i_t < PARAM_t; ++i_t) {
    v_m[0][i_t] ^= share_m->shares[0].c[i_t];
    v_m[1][i_t] ^= share_m->shares[1].c[i_t];
  }


  sdith_secure_zero(x0, sizeof(x0));
  sdith_secure_zero(x1, sizeof(x1));
}



void walk_tree_prg_bfs_masked(const seed_t root_seed,
                              const salt_t salt,
                              uint32_t iteration,
                              uint32_t path,
                              mpc_share_masked_t const* aux_m,
                              seed_t tree_prg_seeds[PARAM_D],
                              commit_t chal_commit,
                              const uint8_t *cached_last_commit)
{
  const uint64_t num_leafs = (1ul << PARAM_D);


  seed_t seeds[3] __attribute__((aligned(32)));
  memset(seeds, 0, sizeof(seeds));

  uint8_t *const prev_seed = seeds[0];
  seed_t  *const cur_seeds = seeds + 1;

  TREE_PRG_CTX* tree_ctx = sdith_create_tree_prg_ctx(salt);

  memcpy(prev_seed, root_seed, PARAM_seed_size);

  uint64_t current_tweak = 1;
  for (uint64_t d = 1; d <= PARAM_D; ++d) {
    sdith_tree_prg_seed_expand(tree_ctx, cur_seeds, prev_seed,
                              current_tweak, iteration, 2);

    if ((path >> (PARAM_D - d)) & 1u) {

      memcpy(tree_prg_seeds[d - 1], cur_seeds[0], PARAM_seed_size);

      current_tweak = 2 * current_tweak + 1;
      memcpy(prev_seed, cur_seeds[1], PARAM_seed_size);
    } else {

      memcpy(tree_prg_seeds[d - 1], cur_seeds[1], PARAM_seed_size);

      current_tweak = 2 * current_tweak;
      memcpy(prev_seed, cur_seeds[0], PARAM_seed_size);
    }
  }

  ASSERT_DRAMATICALLY(current_tweak == (1u << PARAM_D) + path, "Bug!!");

  if (path == (uint32_t)(num_leafs - 1)) {

    if (cached_last_commit) {
      memcpy(chal_commit, cached_last_commit, PARAM_commit_size);
    } else {
      commit_last_leaf_masked(chal_commit, prev_seed, aux_m, salt, (uint16_t)iteration);
    }
  } else {





   commit_leaf(chal_commit, prev_seed, salt, (uint16_t)iteration, (uint16_t)path);
  }


  sdith_secure_zero(seeds, sizeof(seeds));
  sdith_free_tree_prg_ctx(tree_ctx);
}







#if 0

static void recompute_online_shares_masked(
    const sdith_full_key_masked_t *sk_m,
    const seed_t root_seed,
    const salt_t salt,
    uint8_t iteration,
    mpc_share_masked_t *sum_share_m,
    mpc_share_masked_t main_party_shares_m[PARAM_D][ 2]) {
  const uint64_t num_leafs = (1ul << PARAM_D);
  seed_t seeds[(1u << PARAM_D) * 2] __attribute__((aligned(32)));
  memset(seeds, 0, sizeof(seeds));
  memset(sum_share_m, 0, sizeof(*sum_share_m));
  memset(main_party_shares_m, 0, sizeof(mpc_share_masked_t) * PARAM_D * 2);

  TREE_PRG_CTX* tree_ctx = sdith_create_tree_prg_ctx(salt);
  memcpy(seeds[0], root_seed, PARAM_seed_size);

  seed_t *previous_level = seeds;
  seed_t *current_level  = seeds + 1;
  uint64_t current_level_n = 2;
  uint64_t first_tweak = 1;
  for (uint64_t d = 1; d <= PARAM_D; ++d) {
    sdith_tree_prg_seed_expand(tree_ctx, current_level, previous_level,
                               first_tweak, iteration, current_level_n);
    previous_level = current_level;
    current_level  = previous_level + current_level_n;
    current_level_n <<= 1;
    first_tweak     <<= 1;
  }

  seed_t *const leaf_level = previous_level;
  mpc_share_masked_t aux_acc;
  memset(&aux_acc, 0, sizeof(aux_acc));

  for (uint64_t i = 0; i < num_leafs - 1; i += 4) {
    uint16_t idx[4] = {(uint16_t)i, (uint16_t)(i+1),
                       (uint16_t)(i+2), (uint16_t)(i+3)};
    mpc_share_masked_t shares_m[4];
    memset(shares_m, 0, sizeof(shares_m));
    expand_mpc_share_from_seed4_masked(shares_m, &leaf_level[i], salt, idx);

    for (uint64_t k = 0; k < 4; ++k) {
      if (i + k >= num_leafs - 1) break;
      xor_equals_masked(&aux_acc, &shares_m[k]);
      for (uint64_t j = 0; j < PARAM_D; ++j) {
        if ((((i + k) >> (PARAM_D - 1 - j)) & 1u) == 0u) {
          xor_equals_masked(&main_party_shares_m[j][0], &shares_m[k]);
        }
      }
    }
    sdith_secure_zero(shares_m, sizeof(shares_m));
  }

  {
    mpc_share_masked_t cur_m;
    memset(&cur_m, 0, sizeof(cur_m));
    expand_last_mpc_share_from_seed_masked(&cur_m,
                                           leaf_level[num_leafs - 1],
                                           salt,
                                           (uint16_t)(num_leafs - 1));
    xor_equals_masked(&aux_acc, &cur_m);
    sdith_secure_zero(&cur_m, sizeof(cur_m));
  }

  for (uint64_t sh = 0; sh < 2; ++sh) {
    memcpy(sum_share_m->shares[sh].s_A, sk_m->s_A[sh], PARAM_k);
    memcpy(sum_share_m->shares[sh].q_poly, sk_m->q_poly[sh],
           sizeof(sum_share_m->shares[sh].q_poly));
    memcpy(sum_share_m->shares[sh].p_poly, sk_m->p_poly[sh],
           sizeof(sum_share_m->shares[sh].p_poly));
    memcpy(sum_share_m->shares[sh].a, aux_acc.shares[sh].a,
           sizeof(sum_share_m->shares[sh].a));
    memcpy(sum_share_m->shares[sh].b, aux_acc.shares[sh].b,
           sizeof(sum_share_m->shares[sh].b));
  }

  sdith_secure_zero(&aux_acc, sizeof(aux_acc));
  sdith_secure_zero(seeds, sizeof(seeds));
  sdith_free_tree_prg_ctx(tree_ctx);
}

#endif

void sign_online_masked(sdith_ctx_masked_t* ctx,
                        sdith_full_pubkey_t const* pk,
                        sdith_full_key_masked_t const* sk_m __attribute__((unused)),
                        uint8_t const* msg, int msgBytes,
                        uint8_t* sig, int* sigBytes)
{
#ifdef BENCHMARK
  sdith_bench_timer_init(&tl25_hash1);
  sdith_bench_timer_init(&tl26_expand_chal);
  sdith_bench_timer_init(&tl29_plain_bcast);
  sdith_bench_timer_init(&tl31_party_comp);
  sdith_bench_timer_init(&tl34_hash2);
#endif

#ifdef BENCHMARK
  sdith_bench_timer_start(&tl25_hash1);
#endif
#ifndef IDS_3_ROUND
  sdith_hash_digest_update(ctx->msg_commit_ctx, msg, msgBytes);
#endif
  hash_t h1;
  sdith_hash_final(ctx->msg_commit_ctx, h1);
  sdith_hash_free_hash_ctx(ctx->msg_commit_ctx);
  ctx->msg_commit_ctx = NULL;
#ifdef BENCHMARK
  sdith_bench_timer_end(&tl25_hash1);
#endif

  signature_t *signature = (signature_t *)sig;
  memset(signature, 0, sizeof(*signature));

  HASH_CTX* h2ctx = sdith_hash_create_hash_ctx(HASH_H2);
  if (!h2ctx) {
    if (sigBytes) *sigBytes = 0;
    return;
  }

#ifdef BENCHMARK
  sdith_bench_timer_start(&tl34_hash2);
#endif
  sdith_hash_digest_update(h2ctx, msg, msgBytes);
  sdith_hash_digest_update(h2ctx, ctx->salt, PARAM_salt_size);
  sdith_hash_digest_update(h2ctx, h1, PARAM_hash_size);
#ifdef BENCHMARK
  sdith_bench_timer_end(&tl34_hash2);
#endif

#ifdef BENCHMARK
  sdith_bench_timer_start(&tl26_expand_chal);
#endif
  XOF_CTX* chal_prg = sdith_rng_create_xof_ctx(h1, PARAM_hash_size);
  fpoints_t r[PARAM_tau][PARAM_d][PARAM_t];
  fpoints_t eps[PARAM_tau][PARAM_d][PARAM_t];
  sdith_xof_next_bytes(chal_prg, r, sizeof(r));
  sdith_xof_next_bytes(chal_prg, eps, sizeof(eps));
  sdith_rng_free_xof_ctx(chal_prg);
  for (uint64_t e = 0; e < PARAM_tau; e++) {
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t j = 0; j < PARAM_t; j++) {
        r[e][i_d][j] &= PAR_fpoint_mask;
        eps[e][i_d][j] &= PAR_fpoint_mask;
      }
    }
  }
#ifdef BENCHMARK
  sdith_bench_timer_end(&tl26_expand_chal);
#endif

#ifdef BENCHMARK
  sdith_bench_timer_init(&t1);
  sdith_bench_timer_start(&t1);
#endif

  for (uint64_t e = 0; e < PARAM_tau; e++) {
#ifdef BENCHMARK
    sdith_bench_timer_start(&tl26_expand_chal);
#endif
    mpc_helper_t helper[PARAM_d];
    memset(helper, 0, sizeof(helper));
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      generate_mpc_helper(&helper[i_d], r[e][i_d], eps[e][i_d]);
    }
#ifdef BENCHMARK
    sdith_bench_timer_end(&tl26_expand_chal);
#endif

    const mpc_share_masked_t *sum_share_m = sdith_ctx_sum_slot(ctx, e);

#ifdef BENCHMARK
    sdith_bench_timer_start(&tl29_plain_bcast);
#endif
    fpoints_t bcast_alpha_m[MASKING_T][PARAM_d][PARAM_t];
    fpoints_t bcast_beta_m[MASKING_T][PARAM_d][PARAM_t];
    sdith_secure_zero(bcast_alpha_m, sizeof(bcast_alpha_m));
    sdith_secure_zero(bcast_beta_m, sizeof(bcast_beta_m));
    mpc_compute_plain_broadcasts_masked(sum_share_m, helper, pk,
                                        bcast_alpha_m, bcast_beta_m);

    fpoints_t alpha_e[PARAM_d][PARAM_t];
    fpoints_t beta_e[PARAM_d][PARAM_t];
    memset(alpha_e, 0, sizeof(alpha_e));
    memset(beta_e, 0, sizeof(beta_e));
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i_t = 0; i_t < PARAM_t; ++i_t) {
        alpha_e[i_d][i_t] = (fpoints_t)(bcast_alpha_m[0][i_d][i_t] ^ bcast_alpha_m[1][i_d][i_t]);
        beta_e[i_d][i_t]  = (fpoints_t)(bcast_beta_m[0][i_d][i_t] ^ bcast_beta_m[1][i_d][i_t]);
        memcpy(signature->compressed_alpha[e][i_d][i_t], &alpha_e[i_d][i_t], PARAM_fpoint_size);
        memcpy(signature->compressed_beta[e][i_d][i_t], &beta_e[i_d][i_t], PARAM_fpoint_size);
      }
    }
#ifdef BENCHMARK
    sdith_bench_timer_end(&tl29_plain_bcast);
#endif

#ifdef BENCHMARK
    sdith_bench_timer_start(&tl34_hash2);
#endif
    sdith_hash_digest_update(h2ctx, alpha_e, sizeof(alpha_e));
    sdith_hash_digest_update(h2ctx, beta_e, sizeof(beta_e));
#ifdef BENCHMARK
    sdith_bench_timer_end(&tl34_hash2);
#endif

    for (uint64_t i = 0; i < PARAM_D; i++) {
      fpoints_t sh_alpha_m[MASKING_T][PARAM_d][PARAM_t];
      fpoints_t sh_beta_m[MASKING_T][PARAM_d][PARAM_t];
      fpoints_t sh_v_m[MASKING_T][PARAM_t];
      memset(sh_alpha_m, 0, sizeof(sh_alpha_m));
      memset(sh_beta_m, 0, sizeof(sh_beta_m));
      memset(sh_v_m, 0, sizeof(sh_v_m));

      const mpc_share_masked_t *main_share_m = sdith_ctx_main_slot(ctx, e, i);

#ifdef BENCHMARK
      sdith_bench_timer_start(&tl31_party_comp);
#endif
#ifdef SDITH_TREAT_SXP_AS_SXS
      mpc_compute_communications_masked(main_share_m, 0,
                                        helper, pk,
                                        bcast_alpha_m, bcast_beta_m,
                                        sh_alpha_m, sh_beta_m, sh_v_m, 1);
#else
      mpc_compute_communications_masked(main_share_m, 0,
                                        helper, pk,
                                        alpha_e, beta_e,
                                        sh_alpha_m, sh_beta_m, sh_v_m, 1);
#endif
#ifdef BENCHMARK
      sdith_bench_timer_end(&tl31_party_comp);
#endif
      fpoints_t sh_alpha[PARAM_d][PARAM_t];
      fpoints_t sh_beta[PARAM_d][PARAM_t];
      fpoints_t sh_v[PARAM_t];
      memset(sh_alpha, 0, sizeof(sh_alpha));
      memset(sh_beta, 0, sizeof(sh_beta));
      memset(sh_v, 0, sizeof(sh_v));
      for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
        for (uint64_t i_t = 0; i_t < PARAM_t; ++i_t) {
          sh_alpha[i_d][i_t] = (fpoints_t)(sh_alpha_m[0][i_d][i_t] ^ sh_alpha_m[1][i_d][i_t]);
          sh_beta[i_d][i_t]  = (fpoints_t)(sh_beta_m[0][i_d][i_t] ^ sh_beta_m[1][i_d][i_t]);
        }
      }
      for (uint64_t i_t = 0; i_t < PARAM_t; ++i_t) {
        sh_v[i_t] = (fpoints_t)(sh_v_m[0][i_t] ^ sh_v_m[1][i_t]);
      }

#ifdef BENCHMARK
      sdith_bench_timer_start(&tl34_hash2);
#endif
      sdith_hash_digest_update(h2ctx, sh_alpha, sizeof(sh_alpha));
      sdith_hash_digest_update(h2ctx, sh_beta, sizeof(sh_beta));
      sdith_hash_digest_update(h2ctx, sh_v, sizeof(sh_v));
#ifdef BENCHMARK
      sdith_bench_timer_end(&tl34_hash2);
#endif
    }

    sdith_secure_zero(bcast_alpha_m, sizeof(bcast_alpha_m));
    sdith_secure_zero(bcast_beta_m, sizeof(bcast_beta_m));
    sdith_secure_zero(alpha_e, sizeof(alpha_e));
    sdith_secure_zero(beta_e, sizeof(beta_e));
    sdith_secure_zero(helper, sizeof(helper));
  }

#ifdef BENCHMARK
  sdith_bench_timer_end(&t1);
  sdith_bench_timer_count(&t1);
#ifdef IDS_3_ROUND
  sdith_bench_timer_end(&t3);
  sdith_bench_timer_count(&t3);
  sdith_bench_timer_init(&t4);
  sdith_bench_timer_start(&t4);
#endif
#endif

  hash_t h2;
#ifdef BENCHMARK
  sdith_bench_timer_start(&tl34_hash2);
#endif
  sdith_hash_final(h2ctx, h2);
#ifdef BENCHMARK
  sdith_bench_timer_end(&tl34_hash2);
#endif
  sdith_hash_free_hash_ctx(h2ctx);

#ifdef PROOF_OF_WORK
  uint8_t h2_pow_in[PARAM_hash_size * 2];
  memcpy(h2_pow_in, h2, PARAM_hash_size);
  uint8_t h2_pow[PARAM_hash_size];
  memcpy(h2_pow, h2, PARAM_hash_size);
  for (uint64_t j = 0; j < (1 << PAR_POW_iter); j++) {
    memcpy(&h2_pow_in[PARAM_hash_size], h2_pow, PARAM_hash_size);
    HASH_CTX* h2_pow_ctx = sdith_hash_create_hash_ctx(HASH_H2);
    sdith_hash_digest_update(h2_pow_ctx, h2_pow_in, sizeof(h2_pow_in));
    sdith_hash_final(h2_pow_ctx, h2_pow);
    sdith_hash_free_hash_ctx(h2_pow_ctx);
  }
#endif

#ifdef PROOF_OF_WORK
  chal_prg = sdith_rng_create_xof_ctx(h2_pow, PARAM_hash_size);
#else
  chal_prg = sdith_rng_create_xof_ctx(h2, PARAM_hash_size);
#endif
  uint64_t chal[PARAM_tau];
  sdith_xof_next_bytes(chal_prg, chal, sizeof(chal));
  sdith_rng_free_xof_ctx(chal_prg);

  memcpy(signature->salt, ctx->salt, sizeof(ctx->salt));
  memcpy(signature->h2, h2, sizeof(h2));

#ifdef BENCHMARK
  sdith_bench_timer_init(&t2);
  sdith_bench_timer_start(&t2);
#endif
  const uint64_t chal_mask = ((uint64_t)1u << PARAM_D) - 1u;
  for (uint64_t e = 0; e < PARAM_tau; e++) {
    const uint64_t challenge = chal[e] & chal_mask;
    const mpc_share_masked_t *aux_m = sdith_ctx_aux_slot(ctx, e);
    if (challenge != chal_mask) {
      mpc_share_t aux_plain;
      sdith_secure_zero(&aux_plain, sizeof(aux_plain));
      reconstruct_mpc_share(&aux_plain, aux_m);
      memcpy(signature->aux[e].s_A, aux_plain.s_A, sizeof(aux_plain.s_A));
      memcpy(signature->aux[e].q_poly, aux_plain.q_poly, sizeof(aux_plain.q_poly));
      memcpy(signature->aux[e].p_poly, aux_plain.p_poly, sizeof(aux_plain.p_poly));
      memcpy(signature->aux[e].c, aux_plain.c, sizeof(aux_plain.c));
      sdith_secure_zero(&aux_plain, sizeof(aux_plain));
    }
    walk_tree_prg_bfs_masked(ctx->root_seeds[e], ctx->salt,
                             (uint32_t)e, (uint32_t)challenge,
                             aux_m,
                             signature->tree_prg_seeds[e],
                             signature->com[e],
                             ctx->last_leaf_commits[e]);
  }
#ifdef BENCHMARK
  sdith_bench_timer_end(&t2);
  sdith_bench_timer_count(&t2);
#endif

  *sigBytes = (int)sizeof(*signature);

#ifdef BENCHMARK
  sdith_bench_timer_count(&tl25_hash1);
  sdith_bench_timer_count(&tl26_expand_chal);
  sdith_bench_timer_count(&tl29_plain_bcast);
  sdith_bench_timer_count(&tl31_party_comp);
  sdith_bench_timer_count(&tl34_hash2);
#endif

#ifdef SDITH_USE_COMMONSHARES
  g_cs_signoff_use_templates = 0;
  g_cs_signoff_template_idx = 0;
  g_cs_signoff_templates_ready = 0;
  g_cs_randset_ready = 0;
  sdith_secure_zero(&g_cs_rand_r1, sizeof(g_cs_rand_r1));
  sdith_secure_zero(&g_cs_rand_r2, sizeof(g_cs_rand_r2));
  sdith_secure_zero(&g_cs_rand_r3, sizeof(g_cs_rand_r3));
  sdith_secure_zero(&g_cs_rand_r4, sizeof(g_cs_rand_r4));
  sdith_secure_zero(&g_cs_rand_sr, sizeof(g_cs_rand_sr));
  cs_noopt_window_reset();
#endif
  sdith_secure_zero(r, sizeof(r));
  sdith_secure_zero(eps, sizeof(eps));
}


void sign_masked(sdith_full_pubkey_t const* pk,
                 sdith_full_key_masked_t const* sk_m,
                 void const* msg, int msgBytes,
                 void* sig, int* sigBytes)
{
  sdith_ctx_masked_t* ctx = new_sdith_ctx_masked();
  if (!ctx) {

    if (sigBytes) *sigBytes = 0;
    return;
  }

#ifdef BENCHMARK
  sdith_bench_timer_init(&t3);
  sdith_bench_timer_start(&t3);
#endif

#ifdef SDITH_USE_COMMONSHARES





  sdith_cs_precompute_signature();
#endif

  sign_offline_masked(ctx, pk, sk_m);

#ifdef BENCHMARK
#ifndef IDS_3_ROUND
  sdith_bench_timer_end(&t3);
  sdith_bench_timer_count(&t3);
  sdith_bench_timer_init(&t4);
  sdith_bench_timer_start(&t4);
#endif
#endif

  sign_online_masked(ctx, pk, sk_m, msg, msgBytes, sig, sigBytes);


  if (ctx->msg_commit_ctx) {
    sdith_hash_free_hash_ctx(ctx->msg_commit_ctx);
    ctx->msg_commit_ctx = NULL;
  }
  free_sdith_ctx_masked(ctx);

#ifdef BENCHMARK
#ifdef SDITH_USE_COMMONSHARES
  sdith_bench_timer_end(&t4);
  sdith_bench_timer_count(&t4);
  fprintf(stdout, "\tcube gen and commit (ms): %lf\n", sdith_bench_timer_get(&t0));
  fprintf(stdout, "\tcompute plain broadcasts (ms): %lf\n", sdith_bench_timer_get(&t1));
  fprintf(stdout, "\tcompute sibling path (ms): %lf\n", sdith_bench_timer_get(&t2));
  fprintf(stdout, "sign_offline_masked_cs (ms): %lf\n", sdith_bench_timer_get(&t3));
  fprintf(stdout, "sign_online_masked_cs (ms): %lf\n", sdith_bench_timer_get(&t4));
  fprintf(stdout, "\tLast Share Gen_cs per tau (ms): %lf\n", sdith_bench_timer_get(&t5));
#else
  sdith_bench_timer_end(&t4);
  sdith_bench_timer_count(&t4);
  fprintf(stdout, "\tcube gen and commit (ms): %lf\n", sdith_bench_timer_get(&t0));
  fprintf(stdout, "\tcompute plain broadcasts (ms): %lf\n", sdith_bench_timer_get(&t1));
  fprintf(stdout, "\tcompute sibling path (ms): %lf\n", sdith_bench_timer_get(&t2));
  fprintf(stdout, "sign_offline_masked_isw (ms): %lf\n", sdith_bench_timer_get(&t3));
  fprintf(stdout, "sign_online_masked_isw (ms): %lf\n", sdith_bench_timer_get(&t4));
  fprintf(stdout, "\tLast Share Gen_isw per tau (ms): %lf\n", sdith_bench_timer_get(&t5));
#endif
#endif
}
#endif

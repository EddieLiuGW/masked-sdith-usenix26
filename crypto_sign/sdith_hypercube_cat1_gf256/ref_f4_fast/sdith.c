#include "sdith.h"

#include <sys/time.h>
#include <stdlib.h>
#include <stddef.h>
#include <string.h>
#include "randombytes.h"
#include "assertions.h"
#include "gf256.h"
#include "gf2p32.h"
#include "param.h"
#include "rng.h"

#ifdef BENCHMARK
#include "timer.h"
sdith_bench_timer t0, t1, t2, t3, t4, t5;
#endif


#ifdef NO_RANDOM
int randombytes(uint8_t *x, size_t xlen) {
  for (uint64_t i = 0; i < xlen; ++i) {
    x[i] = rand() & 0xff;
  }
  return 0;
}
#endif

extern uint8_t f_poly[];
extern uint8_t leading_coefficients_of_lj_for_S[];

#if defined(STM32F4)
#define SDITH_F4_CCM __attribute__((section(".ccmram"), aligned(32)))
#else
#define SDITH_F4_CCM __attribute__((aligned(32)))
#endif
#define SDITH_F4_WORKSPACE __attribute__((aligned(32)))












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
  uint8_t* random_tape = (uint8_t*)malloc(8192);
  ASSERT_DRAMATICALLY(random_tape != NULL, "keygen random tape allocation failed");
  memset(random_tape, 0, 8192);
  sdith_xof_next_bytes(rng_ctx, random_tape, 8192);

#ifdef SDITH_DEBUG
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
  random_tape_ptr += PARAM_seed_size;
  memcpy(reps->H_a_seed, H_a_seed, PARAM_seed_size);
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


#ifdef SDITH_DEBUG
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
  sdith_secure_zero(random_tape, 8192);
  free(random_tape);
  return;
}

void keygen(sdith_compressed_pubkey_t* pk, sdith_compressed_key_t* sk) {

  randombytes(sk->m_seed, PARAM_seed_size);


  isd_instance_t* instance = (isd_instance_t*)malloc(sizeof(*instance));
  ASSERT_DRAMATICALLY(instance != NULL, "keygen temporary allocation failed");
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
  ASSERT_DRAMATICALLY(instance != NULL, "uncompress_key temporary allocation failed");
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

typedef struct mpc_share_struct {
  fpoly_t s_A[PARAM_k];
  fpoly_t q_poly[PARAM_d][PAR_wd];
  fpoly_t p_poly[PARAM_d][PAR_wd];
  fpoints_t a[PARAM_d][PARAM_t];
  fpoints_t b[PARAM_d][PARAM_t];
  fpoints_t c[PARAM_t];
} mpc_share_t;





static mpc_share_t g_sdith_ref_f4_main_party_workspace[PARAM_D][2] SDITH_F4_WORKSPACE;
static mpc_share_t g_sdith_ref_f4_leaf_share_workspace[4] SDITH_F4_WORKSPACE;
static mpc_share_t g_sdith_ref_f4_cur_share_workspace SDITH_F4_WORKSPACE;
static seed_t g_sdith_ref_f4_tree_seed_workspace[1u << (PARAM_D + 1)] SDITH_F4_WORKSPACE;
static commit_t g_sdith_ref_f4_tree_commit_workspace[1u << PARAM_D] SDITH_F4_WORKSPACE;

void xor_equals(mpc_share_t* x, const mpc_share_t* y) {
  uint8_t* x_raw = (uint8_t*) x;
  uint8_t const* y_raw = (uint8_t const*) y;
  for (uint64_t i = 0; i < sizeof(mpc_share_t); i++) {
    x_raw[i] ^= y_raw[i];
  }
}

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
  XOF_CTX* rng_ctx = sdith_rng_create_xof_ctx((void*)seed, PARAM_seed_size);
  sdith_xof_next_bytes(rng_ctx, share, sizeof(mpc_share_t));
  for (uint64_t i_d=0; i_d < PARAM_d; ++i_d) {
    for (uint64_t i = 0; i < PARAM_t; i++) {
      share->a[i_d][i] &= PAR_fpoint_mask;
      share->b[i_d][i] &= PAR_fpoint_mask;
      share->c[i] &= PAR_fpoint_mask;
    }
  }
  sdith_rng_free_xof_ctx(rng_ctx);
}

void expand_mpc_share_from_seed4(mpc_share_t** share, seed_t *seed) {
  XOF4_CTX* rng_ctx = sdith_rng_create_xof4_ctx((void**)seed, PARAM_seed_size);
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
}


void expand_last_mpc_share_from_seed(mpc_share_t* share, const seed_t seed) {

  XOF_CTX* rng_ctx = sdith_rng_create_xof_ctx((void*)seed, PARAM_seed_size);
  sdith_xof_next_bytes(rng_ctx, &share->a, PARAM_d * PARAM_t * 2 * sizeof(fpoints_t));
  for (uint64_t i_d=0; i_d < PARAM_d; ++i_d) {
    for (uint64_t i = 0; i < PARAM_t; ++i) {
      share->a[i_d][i] &= PAR_fpoint_mask;
      share->b[i_d][i] &= PAR_fpoint_mask;
    }
  }
  sdith_rng_free_xof_ctx(rng_ctx);
}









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
}









void commit_last_leaf2(void* commitment, void const* leaf_seed, aux_share_t const* aux, void const* salt,
                      uint16_t iteration) {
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
  for (uint64_t d = 1; d <= PARAM_D; ++d) {
    sdith_tree_prg_seed_expand(tree_ctx, current_level, previous_level, first_tweak, iteration, current_level_n);
    previous_level = current_level;
    current_level = previous_level + current_level_n;
    current_level_n <<= 1;
    first_tweak <<= 1;
  }







  seed_t *const leaf_level = previous_level;

  mpc_share_t *cur_share = &g_sdith_ref_f4_cur_share_workspace;
  for (uint64_t i = 0; i < num_leafs - 1; i += 4) {
    void *leaf_seed_ptr[4] = {leaf_level[i], leaf_level[i+1], leaf_level[i+2], leaf_level[i+3]};
    uint16_t idx[4] = {i, i+1, i+2, i+3};
    void *commits_ptr[4] = {commits[i], commits[i+1], commits[i+2], commits[i+3]};
    commit4_leaf((void**)commits_ptr, (void**)leaf_seed_ptr, salt, iteration, idx);

    mpc_share_t *shares = g_sdith_ref_f4_leaf_share_workspace;
    memset(shares, 0, sizeof(g_sdith_ref_f4_leaf_share_workspace));
    mpc_share_t *shares_ptr[4] = {&shares[0], &shares[1], &shares[2], &shares[3]};
    expand_mpc_share_from_seed4((mpc_share_t**)shares_ptr, (seed_t*)leaf_seed_ptr);

    for (uint64_t k = 0; k < 4; ++k) {

      if (i + k >= num_leafs - 1) {
        break;
      }

      xor_equals(aux, &shares[k]);

      for (uint64_t j = 0; j < PARAM_D; ++j) {
        if ((((i + k) >> (PARAM_D - 1 - j)) & 1) == 0) {
          xor_equals(&main_party_shares[j][0], &shares[k]);
        }
  #ifdef SDITH_DEBUG
        if (((i + k) >> (PARAM_D - 1 - j)) & 1) {
          xor_equals(&main_party_shares[j][1], &shares[k]);
        }
  #endif
      }
    }
  }

  {

    memset(cur_share, 0, sizeof(*cur_share));
    expand_last_mpc_share_from_seed(cur_share, leaf_level[num_leafs - 1]);
    xor_equals(aux, cur_share);


    memcpy(sum_share->s_A, sk->s_A, PARAM_k);
    memcpy(sum_share->q_poly, sk->q_poly, PARAM_d * PAR_wd);
    memcpy(sum_share->p_poly, sk->p_poly, PARAM_d * PAR_wd);

    for (uint64_t i = 0; i < PARAM_t; i++) {
      fpoints_t dot_a_b = 0;
      for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
        sum_share->a[i_d][i] = aux->a[i_d][i];
        sum_share->b[i_d][i] = aux->b[i_d][i];
        dot_a_b ^= fpoints_mul_ct(aux->a[i_d][i], aux->b[i_d][i]);
      }
      cur_share->c[i] = dot_a_b ^ aux->c[i];
    }

    for (uint64_t i = 0; i < PARAM_k; i++) {
      cur_share->s_A[i] = aux->s_A[i] ^ sk->s_A[i];
    }


    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i = 0; i < PAR_wd; i++) {
        cur_share->q_poly[i_d][i] = aux->q_poly[i_d][i] ^ sk->q_poly[i_d][i];
        cur_share->p_poly[i_d][i] = aux->p_poly[i_d][i] ^ sk->p_poly[i_d][i];
      }
    }
    *aux = *cur_share;

#ifdef SDITH_DEBUG

    for (uint64_t j = 0; j < PARAM_D; ++j) {
      xor_equals(&main_party_shares[j][1], cur_share);
    }
#endif


    commit_last_leaf(commits[num_leafs - 1], leaf_level[num_leafs - 1], aux, salt, iteration);
  }







  if (msg_commit_ctx != NULL) {
    sdith_hash_digest_update(msg_commit_ctx, commits, num_leafs * PARAM_commit_size);
  }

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
                       commit_t chal_commit,
                       const uint8_t *cached_last_commit) {
  const uint64_t num_leafs = (1ul << PARAM_D);
  seed_t seeds[3];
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
    if (cached_last_commit) {
      memcpy(chal_commit, cached_last_commit, PARAM_commit_size);
    } else {
      commit_last_leaf(chal_commit, prev_seed, aux, salt, iteration);
    }
  } else {
    commit_leaf(chal_commit, prev_seed, salt, iteration, path);
  }







  sdith_free_tree_prg_ctx(tree_ctx);
}












void expand_seed_binary_tree_with_hint_bfs(seed_t *seed_hint, uint32_t hint,
                                           const salt_t salt, HASH_CTX* msg_commit_ctx,
                                           uint8_t iteration, const commit_t com, aux_share_t const* aux,
                                           mpc_share_t (*main_party_shares)[ 2]) {
  const uint64_t num_leafs = (1ul << PARAM_D);
  seed_t *seeds = g_sdith_ref_f4_tree_seed_workspace;
  commit_t *commits = g_sdith_ref_f4_tree_commit_workspace;
  memset(seeds, 0, sizeof(g_sdith_ref_f4_tree_seed_workspace));
  memset(commits, 0, sizeof(g_sdith_ref_f4_tree_commit_workspace));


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

  mpc_share_t *cur_share = &g_sdith_ref_f4_cur_share_workspace;
  for (uint64_t i = 0; i < num_leafs - 1; i += 4) {
    void *leaf_seed_ptr[4] = {leaf_level[i], leaf_level[i+1], leaf_level[i+2], leaf_level[i+3]};
    uint16_t idx[4] = {i, i+1, i+2, i+3};
    void *commits_ptr[4] = {commits[i], commits[i+1], commits[i+2], commits[i+3]};
    commit4_leaf((void**)commits_ptr, (void**)leaf_seed_ptr, (void*)salt, iteration, idx);

    mpc_share_t *shares = g_sdith_ref_f4_leaf_share_workspace;
    memset(shares, 0, sizeof(g_sdith_ref_f4_leaf_share_workspace));
    mpc_share_t *shares_ptr[4] = {&shares[0], &shares[1], &shares[2], &shares[3]};
    expand_mpc_share_from_seed4((mpc_share_t**)shares_ptr, (seed_t*)leaf_seed_ptr);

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

    memset(cur_share, 0, sizeof(*cur_share));
    expand_last_mpc_share_from_seed(cur_share, leaf_level[num_leafs - 1]);

    memcpy(cur_share->s_A, aux->s_A, PARAM_k);
    memcpy(cur_share->q_poly, aux->q_poly, PARAM_d * PAR_wd);
    memcpy(cur_share->p_poly, aux->p_poly, PARAM_d * PAR_wd);
    memcpy(cur_share->c, aux->c, PARAM_t * sizeof(fpoints_t));

    for (uint64_t j = 0; j < PARAM_D; ++j) {
      if ((((leaf ^ hint) >> (PARAM_D - 1 - j)) & 1) == 1) {

        xor_equals(&main_party_shares[j][(leaf >> (PARAM_D - 1 - j)) & 1], cur_share);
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

static mpc_helper_t g_sdith_ref_f4_helper_workspace[PARAM_d] SDITH_F4_WORKSPACE;
static fpoints_t g_sdith_ref_f4_r_workspace[PARAM_tau][PARAM_d][PARAM_t] SDITH_F4_WORKSPACE;
static fpoints_t g_sdith_ref_f4_eps_workspace[PARAM_tau][PARAM_d][PARAM_t] SDITH_F4_WORKSPACE;
static fpoints_t g_sdith_ref_f4_alpha_workspace[PARAM_d][PARAM_t] SDITH_F4_WORKSPACE;
static fpoints_t g_sdith_ref_f4_beta_workspace[PARAM_d][PARAM_t] SDITH_F4_WORKSPACE;
static fpoints_t g_sdith_ref_f4_sh_alpha_workspace[2][PARAM_d][PARAM_t] SDITH_F4_WORKSPACE;
static fpoints_t g_sdith_ref_f4_sh_beta_workspace[2][PARAM_d][PARAM_t] SDITH_F4_WORKSPACE;
static fpoints_t g_sdith_ref_f4_sh_v_workspace[2][PARAM_t] SDITH_F4_WORKSPACE;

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

  uint8_t x[PARAM_k + PAR_ha_nslice * 128] __attribute__((aligned(32)));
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

  return;
}

void mpc_compute_communications(mpc_share_t const* share, bool with_offsets, mpc_helper_t const helper[PARAM_d],
                                sdith_full_pubkey_t const* pk, const fpoints_t alphas[PARAM_d][PARAM_t],
                                const fpoints_t betas[PARAM_d][PARAM_t], fpoints_t alpha[PARAM_d][PARAM_t], fpoints_t beta[PARAM_d][PARAM_t],
                                fpoints_t v[PARAM_t], bool CONSTANT_TIME) {

  uint8_t x[PARAM_k + PAR_ha_nslice * 128] __attribute__((aligned(32)));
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
#ifdef SDITH_DEBUG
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

}

typedef struct sdith_ctx_struct {
  salt_t salt;
  HASH_CTX* msg_commit_ctx;



  mpc_share_t aux[PARAM_tau];
  mpc_share_t sum_shares[PARAM_tau];



  mpc_share_t main_party_shares[PARAM_tau][PARAM_D];
  seed_t root_seeds[PARAM_tau];
  commit_t last_leaf_commits[PARAM_tau];
} sdith_ctx_t;

static sdith_ctx_t g_sdith_ctx_workspace SDITH_F4_CCM;
static int g_sdith_ctx_workspace_in_use = 0;

sdith_ctx_t* new_sdith_ctx() {
  ASSERT_DRAMATICALLY(!g_sdith_ctx_workspace_in_use, "sdith ctx workspace already in use");
  g_sdith_ctx_workspace_in_use = 1;
  memset(&g_sdith_ctx_workspace, 0, sizeof(g_sdith_ctx_workspace));
  return &g_sdith_ctx_workspace;
}

void free_sdith_ctx(sdith_ctx_t* ctx) {
  (void)ctx;
  g_sdith_ctx_workspace_in_use = 0;
}

void sign_offline(sdith_ctx_t* ctx, sdith_full_pubkey_t __attribute__((unused)) const* pk, sdith_full_key_t const* sk) {

  randombytes(ctx->salt, PARAM_salt_size);
#ifdef SDITH_DEBUG
  fprintf(stdout, "Salt: %s\n", hexmem(ctx->salt, PARAM_salt_size));
#endif


  ctx->msg_commit_ctx = sdith_hash_create_hash_ctx(HASH_H1);


  sdith_hash_digest_update(ctx->msg_commit_ctx, pk->compressed_pubkey.H_a_seed, PARAM_seed_size);
  sdith_hash_digest_update(ctx->msg_commit_ctx, ctx->salt, PARAM_salt_size);



  memset(ctx->aux, 0, sizeof(ctx->aux));

#ifdef BENCHMARK
  sdith_bench_timer_init(&t0);
  sdith_bench_timer_start(&t0);
#endif

  for (uint64_t e = 0; e < PARAM_tau; e++) {

    randombytes(ctx->root_seeds[e], PARAM_seed_size);
#ifdef FULL_TREE
    seed_t* seeds = ctx->all_seeds[e];
    commit_t *commits = ctx->all_commits[e];
#else
    seed_t *seeds = g_sdith_ref_f4_tree_seed_workspace;
    commit_t *commits = g_sdith_ref_f4_tree_commit_workspace;
#endif
    mpc_share_t (*main_party_shares)[2] = g_sdith_ref_f4_main_party_workspace;
    memset(&ctx->sum_shares[e], 0, sizeof(ctx->sum_shares[e]));
    memset(main_party_shares, 0, sizeof(g_sdith_ref_f4_main_party_workspace));
    expand_seed_binary_tree_bfs(sk, ctx->root_seeds[e], ctx->salt, ctx->msg_commit_ctx, e, &ctx->aux[e],
                                &ctx->sum_shares[e], main_party_shares,
                                seeds, commits);
    memcpy(ctx->last_leaf_commits[e],
           commits[(1u << PARAM_D) - 1],
           PARAM_commit_size);
    for (uint64_t dim = 0; dim < PARAM_D; ++dim) {
      memcpy(&ctx->main_party_shares[e][dim], &main_party_shares[dim][0], sizeof(mpc_share_t));
    }
    memset(main_party_shares, 0, sizeof(g_sdith_ref_f4_main_party_workspace));
#ifndef FULL_TREE
    memset(seeds, 0, sizeof(g_sdith_ref_f4_tree_seed_workspace));
    memset(commits, 0, sizeof(g_sdith_ref_f4_tree_commit_workspace));
#endif
  }
#ifdef BENCHMARK
  sdith_bench_timer_end(&t0);
  sdith_bench_timer_count(&t0);
#endif
}

void sign_online(sdith_ctx_t* ctx, sdith_full_pubkey_t const* pk, sdith_full_key_t __attribute__((unused)) const* sk,
                 uint8_t const* msg, int msgBytes, uint8_t* sig, int* sigBytes) {
#ifndef IDS_3_ROUND
  sdith_hash_digest_update(ctx->msg_commit_ctx, msg, msgBytes);
#endif
  hash_t h1;
  sdith_hash_final(ctx->msg_commit_ctx, h1);
  sdith_hash_free_hash_ctx(ctx->msg_commit_ctx);
#ifdef SDITH_DEBUG
  fprintf(stdout, "H1: %s\n", hexmem(h1, sizeof(h1)));
#endif

  signature_t *signature = (signature_t *)sig;
  memset(signature, 0, sizeof(*signature));

  ctx->msg_commit_ctx = sdith_hash_create_hash_ctx(HASH_H2);
  sdith_hash_digest_update(ctx->msg_commit_ctx, msg, msgBytes);
  sdith_hash_digest_update(ctx->msg_commit_ctx, ctx->salt, PARAM_salt_size);
  sdith_hash_digest_update(ctx->msg_commit_ctx, h1, PARAM_hash_size);

  XOF_CTX* chal_prg = sdith_rng_create_xof_ctx(h1, PARAM_hash_size);
  fpoints_t (*r)[PARAM_d][PARAM_t] = g_sdith_ref_f4_r_workspace;
  fpoints_t (*eps)[PARAM_d][PARAM_t] = g_sdith_ref_f4_eps_workspace;
  sdith_xof_next_bytes(chal_prg, r, sizeof(g_sdith_ref_f4_r_workspace));
  sdith_xof_next_bytes(chal_prg, eps, sizeof(g_sdith_ref_f4_eps_workspace));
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
  sdith_bench_timer_init(&t1);
  sdith_bench_timer_start(&t1);
#endif

  for (uint64_t e = 0; e < PARAM_tau; e++) {
    mpc_helper_t *helper = g_sdith_ref_f4_helper_workspace;
    memset(helper, 0, sizeof(g_sdith_ref_f4_helper_workspace));
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      generate_mpc_helper(&helper[i_d], r[e][i_d], eps[e][i_d]);
    }

    fpoints_t (*alpha_e)[PARAM_t] = g_sdith_ref_f4_alpha_workspace;
    fpoints_t (*beta_e)[PARAM_t] = g_sdith_ref_f4_beta_workspace;
    memset(alpha_e, 0, sizeof(g_sdith_ref_f4_alpha_workspace));
    memset(beta_e, 0, sizeof(g_sdith_ref_f4_beta_workspace));
    mpc_compute_plain_broadcasts(&ctx->sum_shares[e], helper, pk, alpha_e, beta_e);

    sdith_hash_digest_update(ctx->msg_commit_ctx, alpha_e, sizeof(g_sdith_ref_f4_alpha_workspace));
    sdith_hash_digest_update(ctx->msg_commit_ctx, beta_e, sizeof(g_sdith_ref_f4_beta_workspace));

    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i_t = 0; i_t < PARAM_t; ++i_t) {
        memcpy(signature->compressed_alpha[e][i_d][i_t], &alpha_e[i_d][i_t], PARAM_fpoint_size);
        memcpy(signature->compressed_beta[e][i_d][i_t], &beta_e[i_d][i_t], PARAM_fpoint_size);
      }
    }

    for (uint64_t i = 0; i < PARAM_D; i++) {
      fpoints_t (*sh_alpha)[PARAM_d][PARAM_t] = g_sdith_ref_f4_sh_alpha_workspace;
      fpoints_t (*sh_beta)[PARAM_d][PARAM_t] = g_sdith_ref_f4_sh_beta_workspace;
      fpoints_t (*sh_v)[PARAM_t] = g_sdith_ref_f4_sh_v_workspace;
      memset(sh_alpha, 0, sizeof(g_sdith_ref_f4_sh_alpha_workspace));
      memset(sh_beta, 0, sizeof(g_sdith_ref_f4_sh_beta_workspace));
      memset(sh_v, 0, sizeof(g_sdith_ref_f4_sh_v_workspace));
      mpc_compute_communications(&ctx->main_party_shares[e][i], 0, helper, pk,
                                  alpha_e, beta_e, sh_alpha[0], sh_beta[0], sh_v[0], 1);
#ifdef SDITH_DEBUG
      mpc_compute_communications(&ctx->main_party_shares[e][i], 1, helper, pk,
                                  alpha_e, beta_e, sh_alpha[1], sh_beta[1], sh_v[1], 1);
      for (uint64_t i_d = 0; i_d < PARAM_d; i_d++) {
        for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {
          REQUIRE_DRAMATICALLY((sh_alpha[0][i_d][i_t] ^ sh_alpha[1][i_d][i_t]) == alpha_e[i_d][i_t], "MPC alphas doesn't sum to alpha.");
          REQUIRE_DRAMATICALLY((sh_beta[0][i_d][i_t] ^ sh_beta[1][i_d][i_t]) == beta_e[i_d][i_t], "MPC betas doesn't sum to beta.");
        }
      }
      for (uint64_t i_t = 0; i_t < PARAM_t; i_t++) {
        REQUIRE_DRAMATICALLY((sh_v[0][i_t] ^ sh_v[1][i_t]) == 0, "MPC v doesn't sum to 0.");
      }
#endif
      sdith_hash_digest_update(ctx->msg_commit_ctx, sh_alpha[0], sizeof(sh_alpha[0]));
      sdith_hash_digest_update(ctx->msg_commit_ctx, sh_beta[0], sizeof(sh_beta[0]));
      sdith_hash_digest_update(ctx->msg_commit_ctx, sh_v[0], sizeof(sh_v[0]));
    }
    memset(helper, 0, sizeof(g_sdith_ref_f4_helper_workspace));
    memset(alpha_e, 0, sizeof(g_sdith_ref_f4_alpha_workspace));
    memset(beta_e, 0, sizeof(g_sdith_ref_f4_beta_workspace));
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
  sdith_hash_final(ctx->msg_commit_ctx, h2);
  sdith_hash_free_hash_ctx(ctx->msg_commit_ctx);
#ifdef SDITH_DEBUG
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

  memcpy(signature->salt, ctx->salt, sizeof(ctx->salt));
  memcpy(signature->h2, h2, sizeof(h2));

#ifdef BENCHMARK
  sdith_bench_timer_init(&t2);
  sdith_bench_timer_start(&t2);
#endif

  uint64_t chal_mask = (1 << PARAM_D) - 1;
  for (uint64_t e = 0; e < PARAM_tau; e++) {
    uint64_t challenge = chal[e] & chal_mask;
    if (challenge != chal_mask) {
      memcpy(signature->aux[e].s_A, ctx->aux[e].s_A, sizeof(ctx->aux[e].s_A));
      memcpy(signature->aux[e].q_poly, ctx->aux[e].q_poly, sizeof(ctx->aux[e].q_poly));
      memcpy(signature->aux[e].p_poly, ctx->aux[e].p_poly, sizeof(ctx->aux[e].p_poly));
      memcpy(signature->aux[e].c, ctx->aux[e].c, sizeof(ctx->aux[e].c));
    }
    walk_tree_prg_bfs(ctx->root_seeds[e], ctx->salt, e, challenge, &ctx->aux[e],
                      signature->tree_prg_seeds[e], signature->com[e],
                      ctx->last_leaf_commits[e]);
  }

#ifdef BENCHMARK
  sdith_bench_timer_end(&t2);
  sdith_bench_timer_count(&t2);
#endif

  *sigBytes = sizeof(*signature);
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
  free_sdith_ctx(ctx);
#ifdef BENCHMARK
  sdith_bench_timer_end(&t4);
  sdith_bench_timer_count(&t4);
  fprintf(stdout, "\tcube gen and commit (ms): %lf\n", sdith_bench_timer_get(&t0));
  fprintf(stdout, "\tcompute plain broadcasts (ms): %lf\n", sdith_bench_timer_get(&t1));
  fprintf(stdout, "\tcompute sibling path (ms): %lf\n", sdith_bench_timer_get(&t2));
  fprintf(stdout, "sign_offline (ms): %lf\n", sdith_bench_timer_get(&t3));
  fprintf(stdout, "sign_online (ms): %lf\n", sdith_bench_timer_get(&t4));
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

    mpc_share_t (*tmp_main_party_shares)[2] = g_sdith_ref_f4_main_party_workspace;
    memset(tmp_main_party_shares, 0, sizeof(g_sdith_ref_f4_main_party_workspace));
    expand_seed_binary_tree_with_hint_bfs((seed_t *)signature->tree_prg_seeds[e], challenge,
                                          signature->salt, msg_commit_ctx, e,
                                          signature->com[e], &signature->aux[e],
                                          tmp_main_party_shares);
    memset(tmp_main_party_shares, 0, sizeof(g_sdith_ref_f4_main_party_workspace));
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
  fpoints_t (*r)[PARAM_d][PARAM_t] = g_sdith_ref_f4_r_workspace;
  fpoints_t (*eps)[PARAM_d][PARAM_t] = g_sdith_ref_f4_eps_workspace;
  sdith_xof_next_bytes(chal_prg, r, sizeof(g_sdith_ref_f4_r_workspace));
  sdith_xof_next_bytes(chal_prg, eps, sizeof(g_sdith_ref_f4_eps_workspace));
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

    mpc_helper_t *helper = g_sdith_ref_f4_helper_workspace;
    memset(helper, 0, sizeof(g_sdith_ref_f4_helper_workspace));
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      generate_mpc_helper(&helper[i_d], r[e][i_d], eps[e][i_d]);
    }

    mpc_share_t (*main_party_shares)[2] = g_sdith_ref_f4_main_party_workspace;
    memset(main_party_shares, 0, sizeof(g_sdith_ref_f4_main_party_workspace));
    expand_seed_binary_tree_with_hint_bfs((seed_t *)signature->tree_prg_seeds[e], challenge,
                                          signature->salt, NULL, e,
                                          signature->com[e], &signature->aux[e],
                                          main_party_shares);

    fpoints_t (*alpha_e)[PARAM_t] = g_sdith_ref_f4_alpha_workspace;
    fpoints_t (*beta_e)[PARAM_t] = g_sdith_ref_f4_beta_workspace;
    memset(alpha_e, 0, sizeof(g_sdith_ref_f4_alpha_workspace));
    memset(beta_e, 0, sizeof(g_sdith_ref_f4_beta_workspace));
    for (uint64_t i_d = 0; i_d < PARAM_d; ++i_d) {
      for (uint64_t i_t = 0; i_t < PARAM_t; ++i_t) {
        memcpy(&alpha_e[i_d][i_t], signature->compressed_alpha[e][i_d][i_t], PARAM_fpoint_size);
        memcpy(&beta_e[i_d][i_t], signature->compressed_beta[e][i_d][i_t], PARAM_fpoint_size);
      }
    }

    sdith_hash_digest_update(msg_commit_ctx, alpha_e, sizeof(g_sdith_ref_f4_alpha_workspace));
    sdith_hash_digest_update(msg_commit_ctx, beta_e, sizeof(g_sdith_ref_f4_beta_workspace));

    for (uint64_t i = 0; i < PARAM_D; i++) {
      fpoints_t (*sh_alpha)[PARAM_d][PARAM_t] = g_sdith_ref_f4_sh_alpha_workspace;
      fpoints_t (*sh_beta)[PARAM_d][PARAM_t] = g_sdith_ref_f4_sh_beta_workspace;
      fpoints_t (*sh_v)[PARAM_t] = g_sdith_ref_f4_sh_v_workspace;
      memset(sh_alpha, 0, sizeof(g_sdith_ref_f4_sh_alpha_workspace));
      memset(sh_beta, 0, sizeof(g_sdith_ref_f4_sh_beta_workspace));
      memset(sh_v, 0, sizeof(g_sdith_ref_f4_sh_v_workspace));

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
    memset(main_party_shares, 0, sizeof(g_sdith_ref_f4_main_party_workspace));
    memset(helper, 0, sizeof(g_sdith_ref_f4_helper_workspace));
    memset(alpha_e, 0, sizeof(g_sdith_ref_f4_alpha_workspace));
    memset(beta_e, 0, sizeof(g_sdith_ref_f4_beta_workspace));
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

#include <string.h>

#include "assertions.h"
#include "param.h"
#if defined(STM32F4)
#define SDITH_F4_CCM __attribute__((section(".ccmram"), aligned(32)))
#else
#define SDITH_F4_CCM
#endif
#include "rng.h"
#include "types.h"

typedef struct treeprg_sha3_context_struct {
  salt_t salt;
  uint8_t in_use;
} treeprg_sha3_context_t;

typedef struct seed_expand_vec {
  salt_t salt;
  uint16_t iteration;
  uint16_t node_idx;
  seed_t parent_seed;
} seed_expand_vec_t;

#define SDITH_TREE_CTX_POOL_SIZE 4
static treeprg_sha3_context_t tree_ctx_pool[SDITH_TREE_CTX_POOL_SIZE] SDITH_F4_CCM;
static uint8_t tree_ctx_pool_initialized = 0;

static void ensure_tree_ctx_pool_initialized(void) {
  if (!tree_ctx_pool_initialized) {
    memset(tree_ctx_pool, 0, sizeof(tree_ctx_pool));
    tree_ctx_pool_initialized = 1;
  }
}

static treeprg_sha3_context_t *alloc_tree_ctx(void) {
  ensure_tree_ctx_pool_initialized();
  for (size_t i = 0; i < SDITH_TREE_CTX_POOL_SIZE; ++i) {
    if (!tree_ctx_pool[i].in_use) {
      tree_ctx_pool[i].in_use = 1;
      memset(tree_ctx_pool[i].salt, 0, sizeof(tree_ctx_pool[i].salt));
      return &tree_ctx_pool[i];
    }
  }
  ASSERT_DRAMATICALLY(0, "TREE_PRG_CTX pool exhausted");
  return NULL;
}



EXPORT void sdith_tree_prg_seed_expand(TREE_PRG_CTX *key, void *out,
                                       const void *in,
                                       const uint16_t first_tweak,
                                       const uint16_t iteration,
                                       uint64_t n) {
  ASSERT_DRAMATICALLY(n % 2 == 0, "n must be even for this function");
  treeprg_sha3_context_t *context = (treeprg_sha3_context_t *)key;
  const seed_t *in_seeds = (const seed_t *)in;
  seed_t(*out_seeds)[2] = (seed_t(*)[2])out;

  uint32_t tweak = first_tweak;

  if (n < 8) {
    seed_expand_vec_t vec;
    memcpy(vec.salt, context->salt, PARAM_salt_size);
    vec.iteration = iteration;

    for (uint64_t i = 0; i < n / 2; ++i) {
      vec.node_idx = tweak;
      memcpy(vec.parent_seed, in_seeds + i, PARAM_seed_size);
      sdith_hash(HASH_TREE, out_seeds[i], &vec, (int)sizeof(vec));
      ++tweak;
    }
    sdith_secure_zero(&vec, sizeof(vec));
    return;
  }

  seed_expand_vec_t vec4[4];
  void *src4[4] = {&vec4[0], &vec4[1], &vec4[2], &vec4[3]};
  for (uint64_t i = 0; i < 4; ++i) {
    memcpy(vec4[i].salt, context->salt, PARAM_salt_size);
    vec4[i].iteration = iteration;
  }
  for (uint64_t i = 0; i < n / 2; i += 4) {
    vec4[0].node_idx = tweak;
    memcpy(vec4[0].parent_seed, in_seeds + i, PARAM_seed_size);
    vec4[1].node_idx = tweak + 1;
    memcpy(vec4[1].parent_seed, in_seeds + i + 1, PARAM_seed_size);
    vec4[2].node_idx = tweak + 2;
    memcpy(vec4[2].parent_seed, in_seeds + i + 2, PARAM_seed_size);
    vec4[3].node_idx = tweak + 3;
    memcpy(vec4[3].parent_seed, in_seeds + i + 3, PARAM_seed_size);
    tweak += 4;

    void *dst4[4] = {out_seeds[i], out_seeds[i + 1], out_seeds[i + 2],
                     out_seeds[i + 3]};
    sdith_hash4(HASH_TREE, dst4, src4, (int)sizeof(seed_expand_vec_t));
  }
  sdith_secure_zero(vec4, sizeof(vec4));
}


EXPORT TREE_PRG_CTX *sdith_create_tree_prg_ctx(void const *const root_salt) {
  treeprg_sha3_context_t *context = alloc_tree_ctx();
  memcpy(context->salt, root_salt, PARAM_salt_size);
  return (TREE_PRG_CTX *)context;
}


EXPORT void sdith_free_tree_prg_ctx(TREE_PRG_CTX *key) {
  if (key == NULL) {
    return;
  }
  sdith_secure_zero(key, sizeof(treeprg_sha3_context_t));
}


EXPORT void sdith_tree_prg_leaf_expand(TREE_PRG_CTX *key, seed_t in_seed,
                                       seed_t out_seed,
                                       uint8_t out_rho[PARAM_rho_size]) {
  treeprg_sha3_context_t *context = (treeprg_sha3_context_t *)key;
  uint8_t in[PARAM_seed_size + PARAM_salt_size];
  uint8_t out[PARAM_seed_size + PARAM_rho_size];

  memcpy(in, in_seed, PARAM_seed_size);
  memcpy(&in[PARAM_seed_size], context->salt, PARAM_salt_size);

  sdith_hash(HASH_TREE, out, in, (int)sizeof(in));
  memcpy(out_seed, out, PARAM_seed_size);
  memcpy(out_rho, &out[PARAM_seed_size], PARAM_rho_size);
  sdith_secure_zero(in, sizeof(in));
  sdith_secure_zero(out, sizeof(out));
}


EXPORT void sdith_tree_prg_leaf_expand4(TREE_PRG_CTX *key, seed_t *in_seed,
                                        seed_t *out_seed, uint8_t **out_rho) {
  treeprg_sha3_context_t *context = (treeprg_sha3_context_t *)key;
  uint8_t in4[4][PARAM_seed_size + PARAM_salt_size];
  uint8_t out4[4][PARAM_seed_size + PARAM_rho_size];
  void *inVec[4] = {&in4[0], &in4[1], &in4[2], &in4[3]};
  void *outVec[4] = {&out4[0], &out4[1], &out4[2], &out4[3]};

  for (uint64_t i = 0; i < 4; ++i) {
    memcpy(in4[i], in_seed[i], PARAM_seed_size);
    memcpy(&in4[i][PARAM_seed_size], context->salt, PARAM_salt_size);
  }

  sdith_hash4(HASH_TREE, outVec, inVec, (int)sizeof(in4[0]));

  for (uint64_t i = 0; i < 4; ++i) {
    memcpy(out_seed[i], out4[i], PARAM_seed_size);
    memcpy(out_rho[i], &out4[i][PARAM_seed_size], PARAM_rho_size);
  }
  sdith_secure_zero(in4, sizeof(in4));
  sdith_secure_zero(out4, sizeof(out4));
}

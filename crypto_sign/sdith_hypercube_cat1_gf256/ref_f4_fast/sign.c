#include "api.h"

#include "sdith.h"

#include <string.h>
#include <stdlib.h>
#include "assertions.h"


#ifdef SUPERCOP
#define crypto_sign_keypair CRYPTO_NAMESPACE(keypair)
#define crypto_sign_open CRYPTO_NAMESPACE(open)
#define crypto_sign CRYPTO_NAMESPACETOP
#endif

#if defined(STM32F4)



static sdith_full_pubkey_t g_sdith_pk_workspace
    __attribute__((section(".ram2"), aligned(32)));
static int g_sdith_pk_workspace_in_use = 0;
static sdith_full_pubkey_t *sdith_alloc_pk_workspace(void) {
  if (g_sdith_pk_workspace_in_use) return NULL;
  g_sdith_pk_workspace_in_use = 1;
  memset(&g_sdith_pk_workspace, 0, sizeof(g_sdith_pk_workspace));
  return &g_sdith_pk_workspace;
}
static void sdith_free_pk_workspace(sdith_full_pubkey_t *p) {
  if (p) sdith_secure_zero(p, sizeof(*p));
  g_sdith_pk_workspace_in_use = 0;
}
#else
static sdith_full_pubkey_t *sdith_alloc_pk_workspace(void) {
  sdith_full_pubkey_t *p = (sdith_full_pubkey_t *)malloc(sizeof(*p));
  if (p) memset(p, 0, sizeof(*p));
  return p;
}
static void sdith_free_pk_workspace(sdith_full_pubkey_t *p) {
  if (!p) return;
  sdith_secure_zero(p, sizeof(*p));
  free(p);
}
#endif

int crypto_sign_keypair(unsigned char *pk, unsigned char *sk) {
  field_init();

  sdith_compressed_pubkey_t c_pk;
  sdith_compressed_key_t c_sk;
  keygen(&c_pk, &c_sk);

  sdith_full_key_t u_sk;
  memset(&u_sk, 0, sizeof(sdith_full_key_t));


  uncompress_key(&c_pk, &c_sk, NULL, &u_sk);

  memcpy(pk, &c_pk, sizeof(sdith_compressed_pubkey_t));
  memcpy(sk, &u_sk, sizeof(sdith_full_key_t));
  sdith_secure_zero(&u_sk, sizeof(u_sk));

  return 0;
}

int crypto_sign(unsigned char *sm, size_t *smlen,
                const unsigned char *m, size_t mlen,
                const unsigned char *sk) {
  if (!sm || !smlen || !sk || (!m && mlen > 0)) return -1;
  field_init();
  int sigBytes;

  sdith_full_key_t *u_sk = (sdith_full_key_t*)sk;
  sdith_full_pubkey_t *u_pk = sdith_alloc_pk_workspace();
  if (!u_pk) return -1;
  uncompress_pubkey(&u_sk->compressed_pubkey, u_pk);




  const unsigned char *msg_for_sign = m;
  if (sm == m) {
    memmove(sm + CRYPTO_BYTES, m, mlen);
    msg_for_sign = sm + CRYPTO_BYTES;
  }

  sign(u_pk, u_sk, msg_for_sign, mlen, sm, &sigBytes);

  if (sm != m) {
    memmove(sm + sigBytes, m, mlen);
  } else if (sigBytes != CRYPTO_BYTES) {
    memmove(sm + sigBytes, sm + CRYPTO_BYTES, mlen);
  }
  *smlen = sigBytes + mlen;
  sdith_free_pk_workspace(u_pk);

  return 0;
}

int crypto_sign_open(unsigned char *m, size_t *mlen,
                     const unsigned char *sm, size_t smlen,
                     const unsigned char *pk) {
  if (!m || !mlen || !sm || !pk || smlen < (size_t)sig_size()) return -1;
  field_init();
  sdith_full_pubkey_t *u_pk = sdith_alloc_pk_workspace();
  if (!u_pk) return -1;
  uncompress_pubkey((sdith_compressed_pubkey_t*) pk, u_pk);

  int ret = verify(u_pk, sm + sig_size(), smlen - sig_size(), sm);
  if (ret) {
    sdith_free_pk_workspace(u_pk);
    return -1;
  }

  *mlen = smlen - sig_size();

  memmove(m, sm + sig_size(), *mlen);
  sdith_free_pk_workspace(u_pk);

  return 0;
}

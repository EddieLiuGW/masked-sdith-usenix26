#ifndef ASSERTIONS_H_
#define ASSERTIONS_H_

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stddef.h>

/* Compiler-resistant secure zeroization for sensitive buffers. */
static inline void sdith_secure_zero(void *ptr, size_t len) {
  volatile uint8_t *p = (volatile uint8_t *)ptr;
  while (len--) {
    *p++ = 0;
  }
  __asm__ volatile("" : : "r"(ptr) : "memory");
}

/* Compiler optimization barrier to preserve masked share evaluation order. */
static inline uint32_t sdith_sec_barrier_u32(uint32_t v) {
  __asm__ volatile("" : "+r"(v));
  return v;
}




#define REQUIRE_DRAMATICALLY(condition, ...)                                   \
  {                                                                            \
    if (!(condition)) {                                                        \
      fprintf(stderr, "Requirement failed: " __VA_ARGS__);                     \
      fprintf(stderr, "\n");                                                   \
      abort();                                                                 \
    }                                                                          \
  }

#define REQUIRE_ALIGNMENT(variabl, alignmt)                                    \
  {                                                                            \
    if ((uint64_t)(variabl) & ((alignmt)-1)) {                                 \
      fprintf(stderr, "Requirement failed: variable should be aligned\n");     \
      fprintf(stderr, "\n");                                                   \
      abort();                                                                 \
    }                                                                          \
  }

#ifdef SDITH_DEBUG




#define ASSERT_DRAMATICALLY(condition, ...)                                    \
  {                                                                            \
    if (!(condition)) {                                                        \
      fprintf(stderr, "Assertion failed: " __VA_ARGS__);                       \
      fprintf(stderr, "\n");                                                   \
      abort();                                                                 \
    }                                                                          \
  }




#define ASSERT_ALIGNMENT REQUIRE_ALIGNMENT
#else




#define ASSERT_DRAMATICALLY(condition, ...)                                    \
  {}
#define ASSERT_ALIGNMENT(variabl, alignmt)                                     \
  {}
#endif

#endif

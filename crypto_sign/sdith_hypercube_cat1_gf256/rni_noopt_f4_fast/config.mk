# RNI/Common Shares + no Sec/Pub opt + selective SNI masked Keccak, F4 low-RAM
# Target: stm32f4discovery. Large signing workspaces are placed in CCM/RAM2.
# Default Keccak backend: selective SNI masked Keccak, all-ARM Cortex-M4 backend.
# Override with SDITH_KECCAK_BACKEND=ind|dom|sni for comparison builds.
SDITH_KECCAK_BACKEND ?= sni
ifeq ($(SDITH_KECCAK_BACKEND),ind)
SDITH_KECCAK_BACKEND_DEF = -DSDITH_KECCAK_IND_SECURE
else ifeq ($(SDITH_KECCAK_BACKEND),dom)
SDITH_KECCAK_BACKEND_DEF = -DSDITH_KECCAK_DOM_SECURE
else ifeq ($(SDITH_KECCAK_BACKEND),sni)
SDITH_KECCAK_BACKEND_DEF = -DSDITH_KECCAK_SNI_SECURE
else
$(error SDITH_KECCAK_BACKEND must be one of ind, dom, sni)
endif

RNI_NOOPT_F4_DEFS = -DSDITH_PROFILE=8 -DSDITH_USE_MASKED_SK -DSDITH_USE_COMMONSHARES -DSDITH_TREAT_SXP_AS_SXS -DSDITH_KECCAK_SELECTIVE $(SDITH_KECCAK_BACKEND_DEF) -DMASKING_T=2 -DSDITH_CS_USE_ARMV7M_GF2P32 -DSDITH_CS_NOOPT_WINDOW_ENTRIES=64
CFLAGS += $(RNI_NOOPT_F4_DEFS) -DNDEBUG
HOST_CFLAGS += $(RNI_NOOPT_F4_DEFS) -DNDEBUG
CPPFLAGS += -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_noopt_f4_fast/commonshares_component -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_noopt_f4_fast/commonshares_component/include -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_noopt_f4_fast/sha3_mpc -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_noopt_f4_fast/sha3
HOST_CPPFLAGS += -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_noopt_f4_fast/commonshares_component -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_noopt_f4_fast/commonshares_component/include -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_noopt_f4_fast/sha3_mpc -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_noopt_f4_fast/sha3

bin/crypto_sign_sdith_hypercube_cat1_gf256_rni_noopt_f4_fast_%.bin: elf/crypto_sign_sdith_hypercube_cat1_gf256_rni_noopt_f4_fast_%.elf
	@echo "  OBJCOPY $@"
	$(Q)[ -d $(@D) ] || mkdir -p $(@D)
	$(Q)$(OBJCOPY) -Obinary -R .ram2 -R .ccm $< $@




















#include "main.h"
#include "usart.h"
#include "gpio.h"

#ifndef ORDER
#define ORDER Order
#endif



#define Order 1
#define LenT 4
#define LOOP_16(X) X X X X X X X X X X X X X X X X
#if Order == 4
#define LOOP_Order(X) X X X X
#endif
#if Order == 1
#define LOOP_Order(X) X
#endif
#if Order == 8
#define LOOP_Order(X) X X X X X X X X
#endif
#if Order == 16
#define LOOP_Order(X) X X X X X X X X X X X X X X X X
#endif







extern char gfmul(char a,char b);
extern char innerproduct(char *a,char *b);
extern void tensorproduct(char *a,char *b,char *mat);
extern void matproduct(char *mat,char *alpha,char *ress);
extern void matproduct_inv(char *mat,char *alpha, char *ress);
extern void matproduct_oxrsum(char *mat,char *alpha, char *xor,char *res);
extern void summat(char *mat,char *ress);
extern void summat_inv(char *mat,char *ress);
extern void dotproduct(char *inputoutput,char *alpha);
extern void dotproduct2(char *input,char *alpha,char *res);
extern void spproduct(char *value,char *input,char *ressoxr);
extern char sspproduct();
extern char sboxac();
extern char matproductalpha(char *,char *,char *);
extern char matproduct_invalpha(char *,char *,char *);


extern uint8_t gf256_mul_ft(uint8_t a, uint8_t b);


extern void gf256_mul_d1_online_s_shares(uint8_t x0, uint8_t y0, const void *ctx,
                                   uint8_t *c0p, uint8_t *c1p);
extern void gf256_mul_t3(uint8_t Ahat, uint8_t Bhat,
        const uint8_t *tptr,
        const uint8_t *alpha,
        const uint8_t *zs,
        uint8_t *c_masked);

extern char power2table[256];
extern char power4table[256];
extern char power16table[256];
extern char afftable[256];
extern char time2table[256];
extern char time3table[256];





char hzd1[Order],hzd2[Order],hzd3[Order],hzd4[Order];
char addhzd1[Order],addhzd2[Order],addhzd3[Order],addhzd4[Order];
char Smat[Order][Order];
char SRmat[Order][Order];

char onlinepl[16]={0};
char onlinekey[16]={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16};
char onlinesin[16]={0};
char onlinesout[16]={0};
char onlinemixout[16]={0};

char out[16]={0};


char alpha_add[16*Order]={0};
char alpha_sbox[(16*4)*Order]={0};
char mixalpha[4*3*4*Order]={0};

char addt1t2rt4[16*3]={0};
char t1t2rt4[16*4*LenT]={0};
char mixt1t2rt4[4*4*3*3]={0};

char zs[Order*2]={0};
extern char *sbox_in,*sbox_out,*sbox_t1t2r3t4,*sbox_alpha,*sbox_zs;
char *sbox_in,*sbox_out,*sbox_t1t2r3t4,*sbox_alpha,*sbox_zs;

char vsin[16][Order];
char vsout[16][Order];

char vkey[16][Order];
char vpl[Order]={0};

#if Order==4
char RandR1[Order][Order] = {
{1,33,3,22},
{7,8,2,4},
{52,69,41,54},
{123,45,88,66}
};
char RandR2[Order][Order] = {
{44,53,6,22},
{22,33,34,4},
{52,132,56,135},
{123,232,210,231}
};
char RandR3[Order][Order] = {
{144,153,3,2},
{123,23,13,2},
{23,32,67,78},
{34,121,111,222}
};
char RandR4[Order][Order]= {
{21,32,22,33},
{11,43,221,2},
{23,23,54,78},
{22,121,33,21}
};

char RandRAdd1[Order][Order] = {
{1,33,3,22},
{7,8,2,4},
{52,69,41,54},
{123,45,88,66}
};
char RandRAdd2[Order][Order] = {
{44,53,6,22},
{22,33,34,4},
{52,132,56,135},
{123,232,210,231}
};
char RandRAdd3[Order][Order] = {
{144,153,3,2},
{123,23,13,2},
{23,32,67,78},
{34,121,111,222}
};
char RandRAdd4[Order][Order]= {
{21,32,22,33},
{11,43,221,2},
{23,23,54,78},
{22,121,33,21}
};
#endif
#if Order==1



char RandR1[Order][Order];



char RandR2[Order][Order];



char RandR3[Order][Order];



char RandR4[Order][Order];



char RandRAdd1[Order][Order];



char RandRAdd2[Order][Order];



char RandRAdd3[Order][Order];



char RandRAdd4[Order][Order];
#endif
#if Order==8
char RandR1[Order][Order];
char RandR2[Order][Order];
char RandR3[Order][Order];
char RandR4[Order][Order];
char RandRAdd1[Order][Order];
char RandRAdd2[Order][Order];
char RandRAdd3[Order][Order];
char RandRAdd4[Order][Order];
#endif
#if Order==16
char RandR1[Order][Order];
char RandR2[Order][Order];
char RandR3[Order][Order];
char RandR4[Order][Order];
char RandRAdd1[Order][Order];
char RandRAdd2[Order][Order];
char RandRAdd3[Order][Order];
char RandRAdd4[Order][Order];
#endif


char hzd1_t[Order];
char hzd2_t[Order];
char hzd3_t[Order];
char hzd4_t[Order];
char *alpha_t=mixalpha;
char *mixt1t2rt4_t=mixt1t2rt4;
char *t1t2rt4_t;






uint8_t recv_byte(void) {
    uint8_t b = 0;
    HAL_UART_Receive(&huart2, &b, 1, HAL_MAX_DELAY);
    return b;
}

void trigger_high(void) {
	HAL_GPIO_WritePin(GPIOD, GPIO_PIN_2, GPIO_PIN_SET);
}
void trigger_low(void) {
	HAL_GPIO_WritePin(GPIOD, GPIO_PIN_2, GPIO_PIN_RESET);
}

int preprecomput()
{
	summat_inv(&(RandR1[0][0]),zs);
	summat_inv(&(RandR2[0][0]),zs+Order);
	summat_inv(&(RandR4[0][0]),hzd4);

	summat_inv(&(RandRAdd3[0][0]),addhzd3);

	summat_inv(&(RandRAdd1[0][0]),addhzd1);
	summat_inv(&(RandRAdd2[0][0]),addhzd2);
	summat_inv(&(RandRAdd4[0][0]),addhzd4);

	tensorproduct(zs,zs+Order,&(Smat[0][0]));
	int i=0;
	int j=0;
	LOOP_Order(i=0;LOOP_Order(SRmat[i][j]=Smat[i][j]^RandR3[i][j];j++;)i++;)
	i=0;LOOP_16(dotproduct2(addhzd3,alpha_add+Order*i,vkey[i]);i++;)
	return 1;
}

int precomput_add()
{
	alpha_t=alpha_add;
	t1t2rt4_t = addt1t2rt4;
	int j,i;
	for (j=0;j<16;j++)
	{
		matproduct_oxrsum(&(RandRAdd1[0][0]),alpha_t,vkey[j],t1t2rt4_t+0);
		matproduct_oxrsum(&(RandRAdd2[0][0]),alpha_t,vpl,t1t2rt4_t+1);
		dotproduct2(addhzd1,alpha_t,hzd1_t);
		dotproduct2(addhzd2,alpha_t,hzd2_t);
		i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
		matproduct_oxrsum(&(RandRAdd4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
		dotproduct2(addhzd4,alpha_t,vsin[j]);
		t1t2rt4_t = t1t2rt4_t+3;
		alpha_t = alpha_t+Order;
	}
	return 1;
}

int online_add()
{
	int j;
	t1t2rt4_t = addt1t2rt4;
	for (j=0;j<16;j++)
	{
		onlinesin[j] = (onlinepl[j]^(*t1t2rt4_t))^(onlinekey[j]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
		t1t2rt4_t = t1t2rt4_t+3;
	}
	return 1;
}


int precomput_sbox(int index)
{
	char *vm1in1;
	char vm1in2[Order];
	char vm1out[Order];
	char *vm2in1;
	char vm2in2[Order];
	char vm2out[Order];
	char *vm3in1;
	char *vm3in2;
	char vm3out[Order];
	char *vm4in1;
	char *vm4in2;
	char vm4out[Order];

	int i=0;

	alpha_t = alpha_sbox+index*Order*4;
	t1t2rt4_t = t1t2rt4+index*LenT*4;

	vm1in1 = vsin[index];
	i=0;LOOP_Order(vm1in2[i]=power2table[(unsigned char)vm1in1[i]];i++;)

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,vm1in1,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vm1in2,t1t2rt4_t+1);
	matproduct_invalpha(&(RandR3[0][0]),alpha_t,hzd3);
	matproduct(SRmat[0],alpha_t,t1t2rt4_t+2);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3,t1t2rt4_t+Order+2);
	dotproduct2(hzd4,alpha_t,vm1out);
	alpha_t = alpha_t+Order;
	t1t2rt4_t = t1t2rt4_t+LenT;

	vm2in1=vm1out;
	i=0;LOOP_Order(vm2in2[i]=power4table[(unsigned char)vm2in1[i]];i++;);

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,vm2in1,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vm2in2,t1t2rt4_t+1);
	matproduct_invalpha(&(RandR3[0][0]),alpha_t,hzd3);
	matproduct(SRmat[0],alpha_t,t1t2rt4_t+2);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3,t1t2rt4_t+Order+2);
	dotproduct2(hzd4,alpha_t,vm2out);
	alpha_t = alpha_t+Order;
	t1t2rt4_t = t1t2rt4_t+LenT;

	vm3in1=vm2out;
	i=0;LOOP_Order(vm3in1[i]=power16table[(unsigned char)vm3in1[i]];i++;);
	vm3in2=vm2in2;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,vm3in1,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vm3in2,t1t2rt4_t+1);
	matproduct_invalpha(&(RandR3[0][0]),alpha_t,hzd3);
	matproduct(SRmat[0],alpha_t,t1t2rt4_t+2);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3,t1t2rt4_t+2+Order);
	dotproduct2(hzd4,alpha_t,vm3out);
	alpha_t = alpha_t+Order;
	t1t2rt4_t = t1t2rt4_t+LenT;

	vm4in1=vm3out;
	vm4in2=vm1in2;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,vm4in1,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vm4in2,t1t2rt4_t+1);
	matproduct_invalpha(&(RandR3[0][0]),alpha_t,hzd3);
	matproduct(SRmat[0],alpha_t,t1t2rt4_t+2);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3,t1t2rt4_t+2+Order);
	dotproduct2(hzd4,alpha_t,vm4out);
	alpha_t = alpha_t+Order;
	t1t2rt4_t = t1t2rt4_t+LenT;
	i=0;LOOP_Order(vsout[index][i]=afftable[(unsigned char)vm4out[i]];i++;);
	return 1;
}

char vmixin1[4][Order];
char vmixin2[4][Order];
char vmixin3[4][Order];
char vmixin4[4][Order];

int precomput_mix(int index)
{
	int i;
	t1t2rt4_t = mixt1t2rt4+4*3*3*index;
	alpha_t=mixalpha+3*4*Order*index;

	i=0;LOOP_Order(vmixin1[0][i]=time2table[(unsigned char)vsout[0+index*4][i]];i++;);
	i=0;LOOP_Order(vmixin1[1][i]=time3table[(unsigned char)vsout[1+index*4][i]];i++;);
	i=0;LOOP_Order(vmixin1[2][i]=vsout[2+index*4][i];i++;);
	i=0;LOOP_Order(vmixin1[3][i]=vsout[3+index*4][i];i++;);

	i=0;LOOP_Order(vmixin2[0][i]=vsout[0+index*4][i];i++;);
	i=0;LOOP_Order(vmixin2[1][i]=time2table[(unsigned char)vsout[1+index*4][i]];i++;);
	i=0;LOOP_Order(vmixin2[2][i]=time3table[(unsigned char)vsout[2+index*4][i]];i++;);
	i=0;LOOP_Order(vmixin2[3][i]=vsout[3+index*4][i];i++;);

	i=0;LOOP_Order(vmixin3[0][i]=vsout[0+index*4][i];i++;);
	i=0;LOOP_Order(vmixin3[1][i]=vsout[1+index*4][i];i++;);
	i=0;LOOP_Order(vmixin3[2][i]=time2table[(unsigned char)vsout[2+index*4][i]];i++;);
	i=0;LOOP_Order(vmixin3[3][i]=time3table[(unsigned char)vsout[3+index*4][i]];i++;);

	i=0;LOOP_Order(vmixin4[0][i]=time3table[(unsigned char)vsout[0+index*4][i]];i++;);
	i=0;LOOP_Order(vmixin4[1][i]=vsout[1+index*4][i];i++;);
	i=0;LOOP_Order(vmixin4[2][i]=vsout[2+index*4][i];i++;);
	i=0;LOOP_Order(vmixin4[3][i]=time2table[(unsigned char)vsout[3+index*4][i]];i++;);

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,vmixin1[0],t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin1[1],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,hzd4_t,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin1[2],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,hzd4_t,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin1[3],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,vmixin2[0],t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin2[1],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,hzd4_t,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin2[2],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,hzd4_t,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin2[3],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,vmixin3[0],t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin3[1],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,hzd4_t,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin3[2],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,hzd4_t,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin3[3],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,vmixin4[0],t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin4[1],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,hzd4_t,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin4[2],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	matproduct_oxrsum(&(RandR1[0][0]),alpha_t,hzd4_t,t1t2rt4_t+0);
	matproduct_oxrsum(&(RandR2[0][0]),alpha_t,vmixin4[3],t1t2rt4_t+1);
	dotproduct2(zs,alpha_t,hzd1_t);
	dotproduct2(zs+Order,alpha_t,hzd2_t);
	i=0;LOOP_Order(hzd3_t[i]=hzd1_t[i]^hzd2_t[i];i++;);
	matproduct_oxrsum(&(RandR4[0][0]),alpha_t,hzd3_t,t1t2rt4_t+2);
	dotproduct2(hzd4,alpha_t,hzd4_t);
	t1t2rt4_t = t1t2rt4_t+3;
	alpha_t = alpha_t+Order;

	return 1;
}


void onlinecomput_sbox(int index)
{
	sbox_in=onlinesin+4*index;
	sbox_out=onlinesout+4*index;
	sbox_t1t2r3t4=t1t2rt4+4*4*index*LenT;
	sbox_alpha=alpha_sbox+4*4*Order*index;
	sbox_zs=zs;

	sboxac();
}



int onine_mix(int index)
{
	char mixin[4][4];
	char temp;



	t1t2rt4_t=mixt1t2rt4+index*36;

	mixin[0][0]=time2table[(unsigned char)onlinesout[0+index*4]];
	mixin[0][1]=time3table[(unsigned char)onlinesout[1+index*4]];
	mixin[0][2]=onlinesout[2+index*4];
	mixin[0][3]=onlinesout[3+index*4];

	mixin[1][0]=onlinesout[0+index*4];
	mixin[1][1]=time2table[(unsigned char)onlinesout[1+index*4]];
	mixin[1][2]=time3table[(unsigned char)onlinesout[2+index*4]];
	mixin[1][3]=onlinesout[3+index*4];

	mixin[2][0]=onlinesout[0+index*4];
	mixin[2][1]=onlinesout[1+index*4];
	mixin[2][2]=time2table[(unsigned char)onlinesout[2+index*4]];
	mixin[2][3]=time3table[(unsigned char)onlinesout[3+index*4]];

	mixin[3][0]=time3table[(unsigned char)onlinesout[0+index*4]];
	mixin[3][1]=onlinesout[1+index*4];
	mixin[3][2]=onlinesout[2+index*4];
	mixin[3][3]=time2table[(unsigned char)onlinesout[3+index*4]];


	temp = (mixin[0][0]^(*(t1t2rt4_t)))^(mixin[0][1]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t=t1t2rt4_t+3;
	temp = (temp^(*(t1t2rt4_t)))^(mixin[0][2]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t=t1t2rt4_t+3;
	onlinemixout[0+index*4] = (temp^(*(t1t2rt4_t)))^(mixin[0][3]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t=t1t2rt4_t+3;

	temp = (mixin[1][0]^(*(t1t2rt4_t)))^(mixin[1][1]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t+=3;
	temp = (temp^(*(t1t2rt4_t)))^(mixin[1][2]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t+=3;
	onlinemixout[1+index*4] = (temp^(*(t1t2rt4_t)))^(mixin[1][3]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t+=3;

	temp = (mixin[2][0]^(*(t1t2rt4_t)))^(mixin[2][1]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t+=3;
	temp = (temp^(*(t1t2rt4_t)))^(mixin[2][2]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t+=3;
	onlinemixout[2+index*4] = (temp^(*(t1t2rt4_t)))^(mixin[2][3]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t+=3;

	temp = (mixin[3][0]^(*(t1t2rt4_t)))^(mixin[3][1]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t+=3;
	temp = (temp^(*(t1t2rt4_t)))^(mixin[3][2]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t+=3;
	onlinemixout[3+index*4] = (temp^(*(t1t2rt4_t)))^(mixin[3][3]^(*(t1t2rt4_t+1)))^(*(t1t2rt4_t+2));
	t1t2rt4_t+=3;

	return 1;
}

int prealpha()
{
	int i,j;
	for (i=0;i<16*Order;i++)
		alpha_add[i] = i%255+1;
#if Order==1
	alpha_add[0]=7;alpha_add[1]=8;alpha_add[2]=234;alpha_add[3]=45;
	alpha_add[4]=135;alpha_add[5]=111;alpha_add[6]=222;alpha_add[7]=56;
	alpha_add[8]=77;alpha_add[9]=89;alpha_add[10]=95;alpha_add[11]=178;
	alpha_add[12]=134;alpha_add[13]=177;alpha_add[14]=168;alpha_add[15]=198;




#endif
	for (i=0;i<(16*4)*Order;i++)
		alpha_sbox[i] = i%255+1;
	j=0;
	for (i=4*3*4*Order-1;i>=0;i--)
	{
		mixalpha[j]=i%255+1;
		j++;
	}
	return 1;
}

uint8_t test(uint8_t* data, uint8_t dlen)
{
	memcpy(RandR1, data, sizeof(RandR1));
	memcpy(RandR2, data+ 1* sizeof(RandR1), sizeof(RandR1));
	memcpy(RandR3, data+ 2* sizeof(RandR1), sizeof(RandR1));
	memcpy(RandR4, data+ 3* sizeof(RandR1), sizeof(RandR1));

	memcpy(RandRAdd1, data+ 4* sizeof(RandR1), sizeof(RandR1));
	memcpy(RandRAdd2, data+ 5* sizeof(RandR1), sizeof(RandR1));
	memcpy(RandRAdd3, data+ 6* sizeof(RandR1), sizeof(RandR1));
	memcpy(RandRAdd4, data+ 7* sizeof(RandR1), sizeof(RandR1));

	memcpy(onlinekey, data+ 8* sizeof(RandR1), sizeof(onlinekey));




	prealpha();

	preprecomput();

	precomput_add();

	precomput_sbox(0);
	precomput_sbox(1);
	precomput_sbox(2);
	precomput_sbox(3);
	precomput_sbox(4);
	precomput_sbox(5);
	precomput_sbox(6);
	precomput_sbox(7);
	precomput_sbox(8);
	precomput_sbox(9);
	precomput_sbox(10);
	precomput_sbox(11);
	precomput_sbox(12);
	precomput_sbox(13);
	precomput_sbox(14);
	precomput_sbox(15);

	precomput_mix(0);
	precomput_mix(1);
	precomput_mix(2);
	precomput_mix(3);


	trigger_high();






	online_add();
	trigger_low();

	onlinecomput_sbox(0);
	onlinecomput_sbox(1);
	onlinecomput_sbox(2);
	onlinecomput_sbox(3);

	onine_mix(0);
	onine_mix(1);
	onine_mix(2);
	onine_mix(3);


	trigger_low();

	return 0x00;
}



#define N_CTX  32

typedef struct {
    uint8_t x1, y1;
    uint8_t r;
    uint8_t s;
    uint8_t c0_off;
    uint8_t ready;
} mulctx_t;









static void recv_exact(uint8_t *buf, uint32_t n){
    HAL_UART_Receive(&huart2, buf, n, HAL_MAX_DELAY);
}


static void send_exact(const uint8_t *buf, uint32_t n){
    HAL_UART_Transmit(&huart2, (uint8_t*)buf, n, HAL_MAX_DELAY);
}

























































































#define N_CTX3  2

typedef struct {

    uint8_t t1;
    uint8_t t2;
    uint8_t tau0[ORDER];
    uint8_t t4;

    uint8_t alpha[ORDER];
    uint8_t zs[2*ORDER];
    uint8_t ready;
} t3ctx_t;

static t3ctx_t t3ctx[N_CTX3];























static uint8_t test3_offline_load(uint8_t K, const uint8_t *blob){
    const uint8_t PER = (uint8_t)(3 + 4*ORDER);
    for(uint8_t i=0;i<K;i++){
        const uint8_t *p = blob + i*PER;

        t3ctx[i].t1 = *p++;
        t3ctx[i].t2 = *p++;
        for(int j=0;j<ORDER;j++) t3ctx[i].tau0[j] = *p++;
        t3ctx[i].t4 = *p++;
        for(int j=0;j<ORDER;j++) t3ctx[i].alpha[j] = *p++;
        for(int j=0;j<ORDER;j++) t3ctx[i].zs[j]      = *p++;
        for(int j=0;j<ORDER;j++) t3ctx[i].zs[ORDER+j]= *p++;

        t3ctx[i].ready = 1;
    }
    return 0x00;
}





























static uint8_t test3(uint8_t *data, uint16_t dlen, uint8_t *resp  ){
    if (dlen < 1) return 0xFF;
    uint8_t K = data[0];
    if (K==0 || K > N_CTX3) return 0xFE;

    const uint16_t per  = (uint16_t)(3 + 4*ORDER);
    const uint16_t need = (uint16_t)(1 + K*per + 5);
    if (dlen < need) return 0xFD;

    const uint8_t *blob = &data[1];
    uint8_t rc = test3_offline_load(K, blob);
    if (rc) return rc;

    const uint8_t *tail = blob + K*per;
    uint8_t idx = tail[0];
    uint8_t Ahat= tail[1];
    uint8_t Bhat= tail[2];
    uint8_t mA  = tail[3];
    uint8_t mB  = tail[4];
    if (idx >= K || !t3ctx[idx].ready) return 0xFC;


    uint8_t A = (uint8_t)(Ahat ^ mA);
    uint8_t B = (uint8_t)(Bhat ^ mB);
    uint8_t u = gf256_mul_ft(A, B);



    uint8_t c_masked = 0;
    trigger_high();


    gf256_mul_t3(Ahat, Bhat,
                 &t3ctx[idx].t1,
                 &t3ctx[idx].alpha[0],
                 &t3ctx[idx].zs[0],
                 &c_masked);


    trigger_low();





    resp[0] = A;
    resp[1] = B;
    resp[2] = u;
    resp[3] = c_masked;


    return 0x00;
}
















void SystemClock_Config(void);













int main(void)
{








  HAL_Init();






  SystemClock_Config();






  MX_GPIO_Init();
  MX_USART2_UART_Init();






  while (1)
  {
      uint8_t cmd = recv_byte();

      if (cmd == 0x01){

          static uint8_t rxbuf[24];
          recv_exact(rxbuf, sizeof(rxbuf));
          (void)test(rxbuf, (uint8_t)sizeof(rxbuf));

          send_exact(rxbuf + 8*sizeof(RandR1), 16);
          continue;
      }



















      else if (cmd == 0x03){





          uint8_t K = recv_byte();
          if (K==0 || K > N_CTX3){ uint8_t err=0xEE; send_exact(&err,1); continue; }

          uint16_t per  = (uint16_t)(3 + 4*ORDER);
          uint16_t need = (uint16_t)(1 + K*per + 5);
          static uint8_t buf[1 + (3 + 4*ORDER)*N_CTX3 + 5];
          buf[0] = K;


          recv_exact(buf+1, (uint32_t)(K*per + 5));

          uint8_t resp2[4];
          uint8_t rc = test3(buf, need, resp2);
          if (rc != 0x00){ send_exact(&rc, 1); }
          else{ send_exact(resp2, 4); }
          continue;
      }
      else{
          uint8_t ff = 0xFF;
          send_exact(&ff, 1);
      }

















  }

}






void SystemClock_Config(void)
{
  RCC_OscInitTypeDef RCC_OscInitStruct = {0};
  RCC_ClkInitTypeDef RCC_ClkInitStruct = {0};



  __HAL_RCC_PWR_CLK_ENABLE();
  __HAL_PWR_VOLTAGESCALING_CONFIG(PWR_REGULATOR_VOLTAGE_SCALE1);




  RCC_OscInitStruct.OscillatorType = RCC_OSCILLATORTYPE_HSE;
  RCC_OscInitStruct.HSEState = RCC_HSE_ON;
  RCC_OscInitStruct.PLL.PLLState = RCC_PLL_ON;
  RCC_OscInitStruct.PLL.PLLSource = RCC_PLLSOURCE_HSE;
  RCC_OscInitStruct.PLL.PLLM = 8;
  RCC_OscInitStruct.PLL.PLLN = 336;
  RCC_OscInitStruct.PLL.PLLP = RCC_PLLP_DIV2;
  RCC_OscInitStruct.PLL.PLLQ = 7;
  if (HAL_RCC_OscConfig(&RCC_OscInitStruct) != HAL_OK)
  {
    Error_Handler();
  }



  RCC_ClkInitStruct.ClockType = RCC_CLOCKTYPE_HCLK|RCC_CLOCKTYPE_SYSCLK
                              |RCC_CLOCKTYPE_PCLK1|RCC_CLOCKTYPE_PCLK2;
  RCC_ClkInitStruct.SYSCLKSource = RCC_SYSCLKSOURCE_PLLCLK;
  RCC_ClkInitStruct.AHBCLKDivider = RCC_SYSCLK_DIV1;
  RCC_ClkInitStruct.APB1CLKDivider = RCC_HCLK_DIV4;
  RCC_ClkInitStruct.APB2CLKDivider = RCC_HCLK_DIV2;

  if (HAL_RCC_ClockConfig(&RCC_ClkInitStruct, FLASH_LATENCY_5) != HAL_OK)
  {
    Error_Handler();
  }
}









void Error_Handler(void)
{


  __disable_irq();
  while (1)
  {
  }

}

#ifdef  USE_FULL_ASSERT







void assert_failed(uint8_t *file, uint32_t line)
{




}
#endif

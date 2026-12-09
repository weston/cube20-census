/*1:*/
#line 17 "hcoset3.w"

const char*BANNER= 
"This is hcoset3 1.0, (C) 2010 Tomas Rokicki.  All Rights Reserved.";
#include "phase1prune2.h"
#include <cstdio> 
#include <iostream> 
#include <map> 
#include <set> 
#ifdef _WIN32
#include <xmmintrin.h> 
inline void prefetch(void*p){_mm_prefetch((const char*)p,_MM_HINT_T1);}
#else
#line 29 "hcoset3.w"
 inline void prefetch(void*p){__builtin_prefetch(p);}
#endif
#line 31 "hcoset3.w"
 using namespace std;
/*2:*/
#line 54 "hcoset3.w"

int verbose= 1;
int numthreads= 1;

/*:2*//*4:*/
#line 90 "hcoset3.w"

int skipwrite= 0;

/*:4*//*6:*/
#line 108 "hcoset3.w"

moveseq repseq;
set<permcube> world;
kocsymm repkc;
permcube reppc;
cubepos repcp;
#ifdef QUARTER
int qparity;
#endif
#line 117 "hcoset3.w"

/*:6*//*10:*/
#line 168 "hcoset3.w"

int slow= 2;
int maxsearchdepth= 35;
int maxdepth= 35;
int global_depth;

/*:10*//*15:*/
#line 292 "hcoset3.w"

const int FACT8= 40320;
const int PAGESIZE= (FACT8*FACT4/2/8);
const int PAGEGAP= ((PAGESIZE+4095)&~0xfff);
unsigned char*bitp1,*bitp2;
#define BITINDEX(a,b) (a+PAGEGAP*(long long)(b))

/*:15*//*17:*/
#line 317 "hcoset3.w"

long long uniq= 0;
#ifdef QUARTER
long long puniq[2];
#endif
#line 322 "hcoset3.w"
 long long probes= 0;
const long long TARGET= FACT8*(long long)FACT8*(long long)FACT4/2;
#ifdef LEVELCOUNTS
long long uniq_ulev= 0;
long long sum_ulev[40];
#ifdef QUARTER
long long puniq_ulev[2];
#endif
#line 330 "hcoset3.w"
#endif
#line 331 "hcoset3.w"
#ifdef FASTCLEAN
unsigned char touched[FACT8];
int did_a_prepass;
#endif
#line 335 "hcoset3.w"

/*:17*//*19:*/
#line 362 "hcoset3.w"

unsigned char permtobit[FACT4];
unsigned char bittoperm[FACT4];

/*:19*//*21:*/
#line 382 "hcoset3.w"

unsigned char saveb;
unsigned char*savep;

/*:21*//*27:*/
#line 551 "hcoset3.w"

int disable_prepass= 0;

/*:27*//*31:*/
#line 619 "hcoset3.w"

#ifdef SLICE
const int SQMOVES= 5;
#else
#line 623 "hcoset3.w"
 const int SQMOVES= 3;
#endif
#line 625 "hcoset3.w"
 short rearrange[2][SQMOVES][1<<12];

/*:31*//*34:*/
#line 683 "hcoset3.w"

#ifdef SLICE
const int PREPASS_MOVES= 15;
#endif
#line 687 "hcoset3.w"
#ifdef HALF
const int PREPASS_MOVES= 10;
#endif
#line 690 "hcoset3.w"
#ifdef QUARTER
const int PREPASS_MOVES= 8;
#endif
#line 693 "hcoset3.w"
 unsigned short eperm_map[FACT8/2][PREPASS_MOVES];

/*:34*//*35:*/
#line 702 "hcoset3.w"

#ifdef QUARTER
const int ILU1= 0;
const int ILU3= 1;
const int ILF2= 4;
const int ILR2= 5;
const int ILD1= 2;
const int ILD3= 3;
const int ILB2= 6;
const int ILL2= 7;
#else
#line 713 "hcoset3.w"
 const int ILU1= 0;
const int ILU2= 1;
const int ILU3= 2;
const int ILF2= 3;
const int ILR2= 4;
const int ILD1= 5;
const int ILD2= 6;
const int ILD3= 7;
const int ILB2= 8;
const int ILL2= 9;
#ifdef SLICE
const int ILI1= 10;
const int ILI2= 11;
const int ILI3= 12;
const int ILJ2= 13;
const int ILK2= 14;
#endif
#line 730 "hcoset3.w"
#endif
#line 731 "hcoset3.w"

/*:35*//*39:*/
#line 886 "hcoset3.w"

#ifdef LEVELCOUNTS
unsigned char bc[1<<12];
#endif
#line 890 "hcoset3.w"

/*:39*//*43:*/
#line 952 "hcoset3.w"

const int STRIDE= 16;

/*:43*//*44:*/
#line 963 "hcoset3.w"

#include "corner_order.h"

/*:44*//*53:*/
#line 1175 "hcoset3.w"

int work_done;

/*:53*//*58:*/
#line 1295 "hcoset3.w"

int this_level_did_prepass= 0;

/*:58*//*63:*/
#line 1407 "hcoset3.w"

int search_terminated_early= 0;
int dont_count_after_max_search= 0;
int need_count_bits= 0;
long long enoughbits= TARGET;
int fast20;

/*:63*//*72:*/
#line 1789 "hcoset3.w"

#include "bestsol.h"

/*:72*//*73:*/
#line 1802 "hcoset3.w"

int first_coset;
const int TOTALCOSETS= 55882296;
int coset_count;

/*:73*//*76:*/
#line 1858 "hcoset3.w"

map<int,int> symcount;

/*:76*//*79:*/
#line 1997 "hcoset3.w"

#ifdef LEVELCOUNTS
long long levprev,levuniq,levsum;
char levmul[FACT8];
int k3map[FACT8];
#endif
#line 2003 "hcoset3.w"

/*:79*/
#line 32 "hcoset3.w"

/*13:*/
#line 219 "hcoset3.w"

void slowsearch1(const kocsymm&kc,const permcube&pc,int togo,
int movemask,int canon){
if(togo==0){
if(kc==identity_kc){
probes++;
world.insert(pc);
}
return;
}
togo--;
kocsymm kc2;
permcube pc2;
int newmovemask;
while(movemask){
int mv= ffs1(movemask);
movemask&= movemask-1;
kc2= kc;
kc2.move(mv);
int nd= phase1prune2::lookup(kc2,togo,newmovemask);
if(nd<=togo){
pc2= pc;
pc2.move(mv);
int new_canon= cubepos::next_cs(canon,mv);
slowsearch1(kc2,pc2,togo,
newmovemask&cubepos::cs_mask(new_canon),
new_canon);
}
}
}

/*:13*//*14:*/
#line 254 "hcoset3.w"

void slowsearch1(const kocsymm&kc,const permcube&pc){
duration();
for(int d= phase1prune2::lookup(repkc);d<maxsearchdepth;d++){
probes= 0;
long long prevlev= uniq;
slowsearch1(kc,pc,d,ALLMOVEMASK,CANONSEQSTART);
uniq= world.size();
long long thislev= uniq-prevlev;
if(verbose)
cout<<"Tests at "<<d<<" "<<probes<<" in "<<duration()
<<" uniq "<<uniq<<" lev "<<thislev<<endl;
}
}

/*:14*//*22:*/
#line 394 "hcoset3.w"

void flushbit(){
if(savep!=0){
if(0==(*savep&saveb)){
*savep|= saveb;
uniq++;
}
savep= 0;
}
}
void setonebit(const permcube&pc){

int cindex= (pc.c8_4*FACT4+pc.ctp)*FACT4+pc.cbp;
unsigned int eindex= (((permcube::c12_8[pc.et]*FACT4)+pc.etp)*FACT4/2+
(pc.ebp>>1))*FACT4+permtobit[pc.emp];






#ifdef FASTCLEAN
touched[cindex]= 1;
#endif
#line 418 "hcoset3.w"
 probes++;
flushbit();
savep= BITINDEX(bitp1,cindex)+(eindex>>3);
prefetch(savep);




saveb= 1<<(eindex&7);
}

/*:22*//*23:*/
#line 437 "hcoset3.w"

void slowsearch2(const kocsymm&kc,const permcube&pc,int togo,
int movemask,int canon){
if(togo==0){
if(kc==identity_kc)
setonebit(pc);
return;
}
togo--;
kocsymm kc2;
permcube pc2;
int newmovemask;
while(movemask){
int mv= ffs1(movemask);
movemask&= movemask-1;
kc2= kc;
kc2.move(mv);
int nd= phase1prune2::lookup(kc2,togo,newmovemask);
if(nd<=togo){
pc2= pc;
pc2.move(mv);
int new_canon= cubepos::next_cs(canon,mv);
int movemask3= newmovemask&cubepos::cs_mask(new_canon);
if(togo==1){
permcube pc3;
while(movemask3){
int mv2= ffs1(movemask3);
movemask3&= movemask3-1;
pc3= pc2;
pc3.move(mv2);
setonebit(pc3);
}
}else{
slowsearch2(kc2,pc2,togo,movemask3,new_canon);
}
}
}
}

/*:23*//*25:*/
#line 484 "hcoset3.w"

void slowsearch2(const kocsymm&kc,const permcube&pc){
duration();
for(int d= phase1prune2::lookup(repkc);d<maxsearchdepth;d++){
probes= 0;
long long prevlev= uniq;
slowsearch2(kc,pc,d,ALLMOVEMASK,CANONSEQSTART);
flushbit();
long long thislev= uniq-prevlev;
if(verbose)
cout<<"Tests at "<<d<<" "<<probes<<" in "<<duration()
<<" uniq "<<uniq<<" lev "<<thislev<<endl;
}
}

/*:25*//*26:*/
#line 502 "hcoset3.w"

void unpack_edgecoord(permcube&pc,int e8_4,int epp1,int epp2){
pc.et= permcube::c8_12[e8_4];
pc.etp= epp1;
pc.ebp= epp2;
pc.eb= kocsymm::epsymm_compress[0xf0f-kocsymm::epsymm_expand[pc.et]];
pc.em= 0;
}
void unpack_edgecoord(permcube&pc,int coord){
unpack_edgecoord(pc,coord/(FACT4*FACT4),coord/FACT4%FACT4,coord%FACT4);
}

/*:26*//*29:*/
#line 562 "hcoset3.w"

const int U1= 0;
#ifndef QUARTER
const int U2= 1;
#endif
#line 567 "hcoset3.w"
 const int U3= TWISTS-1;
const int F1= TWISTS;
const int R1= 2*TWISTS;
const int D1= 3*TWISTS;
const int D3= 4*TWISTS-1;
const int B1= 4*TWISTS;
const int L1= 5*TWISTS;
#ifdef SLICE
const int J1= 7*TWISTS;
const int K1= 8*TWISTS;
#endif
#line 578 "hcoset3.w"

/*:29*//*37:*/
#line 797 "hcoset3.w"

void innerloop3(unsigned char*dst,unsigned char**srcs,int base){
dst+= 3*base;
unsigned char*end= dst+12*24*3;
unsigned char tval= *end;
unsigned short*cpp= eperm_map[base];
for(;dst<end;dst+= 3,cpp+= PREPASS_MOVES){
int wf2= *(int*)(srcs[ILF2]+cpp[ILF2]);
int wr2= *(int*)(srcs[ILR2]+cpp[ILR2]);
int wb2= *(int*)(srcs[ILB2]+cpp[ILB2]);
int wl2= *(int*)(srcs[ILL2]+cpp[ILL2]);
#ifdef SLICE
int wj2= *(int*)(srcs[ILJ2]+cpp[ILJ2]);
int wk2= *(int*)(srcs[ILK2]+cpp[ILK2]);
#endif
#line 812 "hcoset3.w"
*(int*)dst= 
(((wf2&0xfff)|
rearrange[0][0][wr2&0xfff]|
rearrange[0][1][wb2&0xfff]|
#ifdef SLICE
rearrange[0][3][(wj2>>12)&0xfff]|
rearrange[1][4][(wk2>>12)&0xfff]|
#endif
#line 820 "hcoset3.w"
 rearrange[0][2][wl2&0xfff])<<12)|
((wf2>>12)&0xfff)|
rearrange[1][0][(wr2>>12)&0xfff]|
rearrange[0][1][(wb2>>12)&0xfff]|
#ifdef SLICE
rearrange[0][3][wj2&0xfff]|
rearrange[0][4][wk2&0xfff]|
#endif
#line 828 "hcoset3.w"
 rearrange[1][2][(wl2>>12)&0xfff]|
#ifdef SLICE
*(int*)(srcs[ILI1]+cpp[ILI1])|
*(int*)(srcs[ILI2]+cpp[ILI2])|
*(int*)(srcs[ILI3]+cpp[ILI3])|
#endif
#line 834 "hcoset3.w"
*(int*)(srcs[ILU1]+cpp[ILU1])|
#ifndef QUARTER
*(int*)(srcs[ILU2]+cpp[ILU2])|
#endif
#line 838 "hcoset3.w"
*(int*)(srcs[ILU3]+cpp[ILU3])|
*(int*)(srcs[ILD1]+cpp[ILD1])|
#ifndef QUARTER
*(int*)(srcs[ILD2]+cpp[ILD2])|
#endif
#line 843 "hcoset3.w"
*(int*)(srcs[ILD3]+cpp[ILD3]);
}
*end= tval;
}

/*:37*//*38:*/
#line 852 "hcoset3.w"

int countbits(unsigned int*a){
int r= 0;
const unsigned int mask1= 0x55555555;
const unsigned int mask2= 0x33333333;
const unsigned int mask3= 0x0f0f0f0f;
for(int i= 0;i<PAGESIZE;i+= 24){
unsigned int w1= *a++;
unsigned int w2= *a++;
unsigned int w3= *a++;
w1= (w1&mask1)+((w1>>1)&mask1)+(w2&mask1);
w2= ((w2>>1)&mask1)+(w3&mask1)+((w3>>1)&mask1);
unsigned int s1= (w1&mask2)+((w1>>2)&mask2)+
(w2&mask2)+((w2>>2)&mask2);
s1= (s1&mask3)+((s1>>4)&mask3);
w1= *a++;
w2= *a++;
w3= *a++;
w1= (w1&mask1)+((w1>>1)&mask1)+(w2&mask1);
w2= ((w2>>1)&mask1)+(w3&mask1)+((w3>>1)&mask1);
unsigned int s2= (w1&mask2)+((w1>>2)&mask2)+
(w2&mask2)+((w2>>2)&mask2);
s1+= (s2&mask3)+((s2>>4)&mask3);
r+= 255&((s1>>24)+(s1>>16)+(s1>>8)+s1);
}
return r;
}

/*:38*//*41:*/
#line 903 "hcoset3.w"

int parity(int coord){
return(permcube::c8_4_parity[coord/(FACT4*FACT4)]^(coord/24)^coord)&1;
}
#ifdef QUARTER
int thispagestatic(int coperm){
return(parity(coperm)^global_depth^qparity)&1;
}
#endif
#line 912 "hcoset3.w"
#ifdef LEVELCOUNTS
int countbits2(int cperm,int*a,int&rv2){
int coparity= parity(cperm);
int r= 0,r2= 0;
int ind= 0;
for(int e8_4= 0;e8_4<C8_4;e8_4++){
int p2= coparity^permcube::c8_4_parity[e8_4];
for(int epp1= 0;epp1<FACT4;epp1++){
int off1= (p2^epp1)&1;
int off2= 1-off1;
for(int epp2= 0;epp2<FACT4;epp2+= 2,ind+= 2){
int w= *a;
int v1= bc[(w&0xfff)];
int v2= bc[((w>>12)&0xfff)];
r+= v1+v2;
r2+= v1*levmul[ind+off1]+v2*levmul[ind+off2];
a= (int*)(((char*)a)+3);
}
}
}
rv2= r2;
return r;
}
#endif
#line 936 "hcoset3.w"

/*:41*//*42:*/
#line 943 "hcoset3.w"

struct elemdata{
unsigned char*dst;
unsigned char*from[PREPASS_MOVES];
unsigned char e84map[70];
};

/*:42*//*45:*/
#line 968 "hcoset3.w"

void calcneighbors(int cperm,int*a){
permcube pc,pc2;
pc.c8_4= cperm/(FACT4*FACT4);
pc.ctp= cperm/FACT4%FACT4;
pc.cbp= cperm%FACT4;
for(int mv= 0;mv<NMOVES_EXT;mv++){
if(!kocsymm::in_Kociemba_group(mv))
continue;
pc2= pc;
pc2.move(mv);
*a++= (pc2.c8_4*FACT4+pc2.ctp)*FACT4+pc2.cbp;
}
}

/*:45*//*46:*/
#line 988 "hcoset3.w"

int moveseq16[]= {U3,D1,U1,D1,U3,D1,U1,U1,
U1,D3,U3,D3,U1,D3,U3,U1};
unsigned char initorder[70];
void doouter(int r){
elemdata edata[16];
int neighbors[PREPASS_MOVES];
int tcperm= cornerorder[r];
permcube pc,pc2;
#ifdef QUARTER
int startparity= thispagestatic(cornerorder[r]);
#endif
#line 1000 "hcoset3.w"
 for(int i= 0;i<STRIDE;i++){
elemdata*e= edata+i;
int cperm= cornerorder[r+i];
if(cperm!=tcperm)
error("! inconsistent corner order");
calcneighbors(cperm,neighbors);
int dp= 0;
for(int mv= 0;mv<NMOVES_EXT;mv++){
if(!kocsymm::in_Kociemba_group(mv))
continue;
e->from[dp]= BITINDEX(bitp2,neighbors[dp]);
if(mv==moveseq16[i])
tcperm= neighbors[dp];
dp++;
}
if(i==0){
for(int j= 0;j<70;j++)
e->e84map[j]= initorder[j];
}else{
pc= identity_pc;
for(int j= 0;j<70;j++){
pc.c8_4= (e-1)->e84map[j];
pc.move(moveseq16[i-1]);
e->e84map[j]= pc.c8_4;
}
}
e->dst= BITINDEX(bitp1,cperm);
}
for(int i= 0;i<70;i++)
for(int j= 0;j<STRIDE;j++){
elemdata*e= edata+j;
#ifdef QUARTER
if(((startparity^j)&1)==0)
innerloop3(e->dst,e->from,e->e84map[i]*12*24);
#else
#line 1035 "hcoset3.w"
 innerloop3(e->dst,e->from,e->e84map[i]*12*24);
#endif
#line 1037 "hcoset3.w"
}
}

/*:46*//*49:*/
#line 1087 "hcoset3.w"

FILE*singfile;
int singcount;
int singlevel= 99;
void showsing(const permcube&pc){
cubepos cp,cp2;
pc.set_perm(cp);
cubepos::mul(cp,repcp,cp2);
if(singfile)
fprintf(singfile,"SING %s\n",cp2.Singmaster_string());
else
cout<<"SING "<<cp2.Singmaster_string()<<endl;
singcount++;
}

/*:49*//*52:*/
#line 1135 "hcoset3.w"

void showunset(int cperm){
int*pbits= (int*)BITINDEX(bitp1,cperm);
permcube pc;
pc.c8_4= cperm/(FACT4*FACT4);
pc.ctp= cperm/FACT4%FACT4;
pc.cbp= cperm%FACT4;
int coparity= (permcube::c8_4_parity[pc.c8_4]^pc.ctp^pc.cbp)&1;
for(int i= 0;i<FACT8/8*3;i++){
if(pbits[i]!=-1){
int t= ~pbits[i];
while(t){
int j= ffs1(t);
t&= t-1;
int k= (i<<5)+j;
int ep8_4= k/(24*24*12);
int epp1= k/(24*12)%24;
int epp2= k/24%12*2;
int emperm= bittoperm[k%24];
int par0= (permcube::c8_4_parity[ep8_4]^epp1^
emperm^coparity)&1;
unpack_edgecoord(pc,ep8_4,epp1,epp2+par0);
pc.emp= emperm;
get_global_lock();
showsing(pc);
release_global_lock();
}
}
}
}

/*:52*//*54:*/
#line 1185 "hcoset3.w"

int get_prepass_work(){
get_global_lock();
int r= work_done;
if(r<FACT8){
work_done+= STRIDE;
}
release_global_lock();
if(r>=FACT8)
return-1;
return r;
}

/*:54*//*55:*/
#line 1202 "hcoset3.w"

void finish_prepass_work(int cperm){
int thisblock= 0;
#ifdef LEVELCOUNTS
int this_ulev= 0;
#endif
#line 1208 "hcoset3.w"
#ifdef QUARTER
if(need_count_bits&&!thispagestatic(cperm))
#else
#line 1211 "hcoset3.w"
 if(need_count_bits)
#endif
#line 1213 "hcoset3.w"
{
#ifdef LEVELCOUNTS
if(need_count_bits> 1)
thisblock= countbits2(cperm,(int*)BITINDEX(bitp1,cperm),this_ulev);
else
#endif
#line 1219 "hcoset3.w"
 thisblock= countbits((unsigned int*)BITINDEX(bitp1,cperm));
}
if(global_depth+1>=singlevel&&maxsearchdepth<global_depth)
showunset(cperm);
int neighbors[PREPASS_MOVES];
calcneighbors(cperm,neighbors);
get_global_lock();
uniq+= thisblock;
#ifdef LEVELCOUNTS
uniq_ulev+= this_ulev;
#endif
#line 1230 "hcoset3.w"
 release_global_lock();
}

/*:55*//*56:*/
#line 1236 "hcoset3.w"

THREAD_RETURN_TYPE THREAD_DECLARATOR do_prepass_work(void*){
while(1){
int r= get_prepass_work();
if(r<0)
break;
doouter(r);
for(int i= 0;i<STRIDE;i++)
finish_prepass_work(cornerorder[r+i]);
}
return 0;
}

/*:56*//*57:*/
#line 1254 "hcoset3.w"

void doprepass(){
uniq= 0;
#ifdef FASTCLEAN
did_a_prepass= 1;
#endif
#line 1260 "hcoset3.w"
#ifdef LEVELCOUNTS
uniq_ulev= 0;
#endif
#line 1263 "hcoset3.w"
 swap(bitp1,bitp2);
work_done= 0;
#ifdef THREADS
for(int ti= 1;ti<numthreads;ti++)
spawn_thread(ti,do_prepass_work,0);
#endif
#line 1269 "hcoset3.w"
 do_prepass_work(0);
#ifdef THREADS
for(int ti= 1;ti<numthreads;ti++)
join_thread(ti);
#endif
#line 1274 "hcoset3.w"
#ifdef QUARTER
if(need_count_bits){
uniq+= puniq[1&~global_depth];
#ifdef LEVELCOUNTS
uniq_ulev+= puniq_ulev[1&-global_depth];
#endif
#line 1280 "hcoset3.w"
}
#endif
#line 1282 "hcoset3.w"
 if(need_count_bits==0)
cout<<"Prepass at "<<global_depth<<" done in "<<duration()
<<"; unique ?"<<endl<<flush;
else
cout<<"Prepass at "<<global_depth<<" done in "<<duration()
<<"; unique "<<uniq<<endl<<flush;
}

/*:57*//*59:*/
#line 1305 "hcoset3.w"

const int CHECKABITSIZE= 8192;
struct checkabit{
unsigned char*p;
#ifdef LEVELCOUNTS
unsigned char weight;
#endif
#line 1312 "hcoset3.w"
 unsigned char b;
};

/*:59*//*66:*/
#line 1569 "hcoset3.w"

int search_work_seq;
int get_search_work(){
get_global_lock();
int r= -1;
while(1){
r= search_work_seq++;
if(r>=NMOVES*NMOVES*NMOVES){
r= -1;
break;
}
int mv1= r/NMOVES/NMOVES;
int mv2= r/NMOVES%NMOVES;
int mv3= r%NMOVES;
int s= cubepos::next_cs(CANONSEQSTART,mv1);
int mask= cubepos::cs_mask(s);
if(0==((mask>>mv2)&1))
continue;
s= cubepos::next_cs(s,mv2);
mask= cubepos::cs_mask(s);
if((mask>>mv3)&1)
break;
}
release_global_lock();
return r;
}

/*:66*//*75:*/
#line 1832 "hcoset3.w"

void docoset(int seq,const char*movestring);
void docoverelement(int seq,const kocsymm&kc){
int d= phase1prune2::lookup(kc);
if(d> maxdepth)
return;
moveseq moves= phase1prune2::solve(kc);
moves= cubepos::invert_sequence(moves);
if(moves.size()==0){
#ifdef QUARTER
moves.push_back(U1);
moves.push_back(U3);
#else
#line 1845 "hcoset3.w"
 moves.push_back(U2);
moves.push_back(U2);
#endif
#line 1848 "hcoset3.w"
}
char buf[160];
strcpy(buf,cubepos::moveseq_string(moves));
docoset(seq,buf);
}

/*:75*//*77:*/
#line 1864 "hcoset3.w"

int bestsollookup[EDGEOSYMM*EDGEPERM];
unsigned int orderkc(const kocsymm&kc){
return(kc.epsymm<<11)+kc.eosymm;
}
int lookupkc(const kocsymm&kc){
return bestsollookup[(kc.epsymm<<11)+kc.eosymm];
}
void genseqs(int lo,int hi){
phase1prune2::init();
cubepos cp,cp2;
int tot= 0;
int c= 0;
for(int eo= 0;eo<EDGEOSYMM;eo++)
for(int ep= 0;ep<EDGEPERM;ep++){
kocsymm kc(0,eo,ep);
kocsymm kc2;
kc.canon_into(kc2);
if(kc==kc2)
bestsollookup[orderkc(kc)]= bestsol[c++];
else
bestsollookup[orderkc(kc)]= bestsollookup[orderkc(kc2)];
}
for(int match= 2;match> 0;match--){
int c= 0;
for(int eo= 0;eo<EDGEOSYMM;eo++){
for(int ep= 0;ep<EDGEPERM;ep++){
kocsymm kc(0,eo,ep);
kocsymm kc2;
kc.canon_into(kc2);
if(!(kc==kc2))
continue;
if(bestsol[c]!=match){
c++;
continue;
}
int cnt= 1;
kc.set_coset(cp);
for(int m= 1;m<16;m++){
cp.remap_into(m,cp2);
kocsymm kc2(cp2);
if(kc2==kc)
cnt|= 1<<m;
}
if(tot+CORNERSYMM<lo||tot>=hi){
if(cnt==1){
tot+= CORNERSYMM;
c++;
continue;
}else if(symcount.find(cnt)!=symcount.end()){
tot+= symcount[cnt];
c++;
continue;
}
}
int tcnt= 0;
for(int co= 0;co<CORNERSYMM;co++){
kc.csymm= co;
int okay= 1;
kc.set_coset(cp);
for(int m= 1;okay&&m<16;m++){
if(0==((cnt>>m)&1))
continue;
cp.remap_into(m,cp2);
kocsymm kc2(cp2);
if(kc2<kc)
okay= 0;
}
if(okay){
if(tot>=lo&&tot<hi)
docoverelement(tot,kc);
tcnt++;
tot++;
}
}
symcount[cnt]= tcnt;
c++;
}
}
}
if(tot!=TOTALCOSETS)
error("! mistake in computation of total cosets");
}

/*:77*//*80:*/
#line 2006 "hcoset3.w"

#ifdef LEVELCOUNTS
void setupk3map(){
int lookaside[1<<12];
memset(lookaside,-1,sizeof(lookaside));
int ind= 0;
cubepos cp;
permcube pc;
for(int e8_4= 0;e8_4<C8_4;e8_4++){
for(int epp1= 0;epp1<FACT4;epp1++){
for(int epp2= 0;epp2<FACT4;epp2++,ind++){
unpack_edgecoord(pc,e8_4,epp1,epp2);
pc.set_perm(cp);
int key= (1<<(cp.e[0]/2))|(1<<(cp.e[3]/2))|
(1<<(cp.e[8]/2))|(1<<(cp.e[11]/2));
if(lookaside[key]<0)
lookaside[key]= ind;
k3map[ind]= lookaside[key];
}
}
}
}
#endif
#line 2029 "hcoset3.w"

/*:80*//*82:*/
#line 2040 "hcoset3.w"

#ifdef LEVELCOUNTS
void setup_levmul(const kocsymm&kc,const moveseq&moves){
int x= kc.calc_symm();
memset(levmul,48/x,sizeof(levmul));
int ind= 0;
for(int e8_4= 0;e8_4<70;e8_4++)
for(int epp1= 0;epp1<FACT4;epp1++)
for(int epp2= 0;epp2<FACT4;epp2++,ind++){
permcube pc;
if(k3map[ind]!=ind){
levmul[ind]= levmul[k3map[ind]];
}else{
cubepos cpt,cp2,cp3;
unpack_edgecoord(pc,e8_4,epp1,epp2);
pc.set_perm(cp2);
for(unsigned int i= 0;i<moves.size();i++)
cp2.move(moves[i]);
for(int i= 0;i<8;i++)
cp2.c[i]= cubepos::corner_val(i,0);
cp2.invert_into(cpt);
cpt.remap_into(16,cp2);
kocsymm kc3(cp2);
kocsymm kc1;
kocsymm kc2(cpt);
kc2.canon_into(kc1);
kc3.canon_into(kc2);
cpt.remap_into(32,cp2);
kocsymm kct(cp2);
kct.canon_into(kc3);
if((orderkc(kc2)<orderkc(kc1)&&lookupkc(kc2))||
(orderkc(kc3)<orderkc(kc1)&&lookupkc(kc3))){
levmul[ind]= 0;
}else{
int d= 1;
if(kc1==kc2)
d++;
if(kc1==kc3)
d++;
levmul[ind]= 48/(x*d);
}
}
}
}
#endif
#line 2085 "hcoset3.w"

/*:82*/
#line 33 "hcoset3.w"

/*48:*/
#line 1076 "hcoset3.w"


/* ---- leaf filter for the final search level (added; see tools/patch_filter.py) ---- */
int leaffilter = 0;
volatile int lf_active = 0;
unsigned long long *lfbits = 0, lfmask = 0;
long long lfcand = 0;
static inline unsigned long long lfhash(int cindex, int eindex) {
   unsigned long long x = ((unsigned long long)(unsigned)cindex << 32) | (unsigned)eindex;
   x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33;
   return x;
}
static inline int lftest(int cindex, int eindex) {
   unsigned long long h = lfhash(cindex, eindex) & lfmask;
   return (int)((lfbits[h >> 6] >> (h & 63)) & 1);
}
void build_leaffilter() {
   double t0 = walltime();
   long long ncand = TARGET - uniq;
   unsigned long long bits = 1ULL << 20;
   while (bits < (unsigned long long)ncand * 64ULL && bits < (1ULL << 34)) bits <<= 1;
   lfbits = (unsigned long long *)calloc(bits / 64, 8);
   if (lfbits == 0) error("! no memory for leaf filter");
   lfmask = bits - 1;
   lfcand = 0;
   for (int cperm = 0; cperm < FACT8; cperm++) {
      int *pbits = (int *)BITINDEX(bitp1, cperm);
      for (int i = 0; i < FACT8 / 8 * 3; i++) {
         if (pbits[i] == -1) continue;
         unsigned int t = ~(unsigned int)pbits[i];
         while (t) {
            int j = ffs1(t);
            t &= t - 1;
            unsigned long long h = lfhash(cperm, (i << 5) + j) & lfmask;
            lfbits[h >> 6] |= 1ULL << (h & 63);
            lfcand++;
         }
      }
   }
   cout << "Leaf filter built: candidates " << lfcand << " (expected " << ncand << "), filter bits " << bits
        << ", in " << (walltime() - t0) << endl << flush;
   if (lfcand != ncand) error("! candidate count mismatch building leaf filter");
   lf_active = 1;
}
void free_leaffilter() {
   lf_active = 0;
   free(lfbits); lfbits = 0;
}
/* ---- end leaf filter ---- */

/* ---- pre-image filter (added; see tools/patch_preimage.py) ---- */
int pf_k = -1;
volatile int pf_active = 0;
unsigned long long *pfbits = 0, pfmask = 0;
long long pf_entries = 0;
static inline unsigned long long pfkey(const permcube &pc) {
   unsigned long long a = ((unsigned long long)pc.et << 48) ^ ((unsigned long long)pc.eb << 32) ^
                          ((unsigned long long)pc.em << 16) ^ ((unsigned long long)pc.etp << 10) ^
                          ((unsigned long long)pc.emp << 5) ^ (unsigned long long)pc.ebp;
   unsigned long long b = ((unsigned long long)pc.c8_4 << 10) ^ ((unsigned long long)pc.ctp << 5) ^ pc.cbp;
   unsigned long long x = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL;
   x ^= x >> 31; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 29;
   return x;
}
static inline int pftest(const permcube &pc) {
   unsigned long long h = pfkey(pc) & pfmask;
   return (int)((pfbits[h >> 6] >> (h & 63)) & 1);
}
static inline void pfset(const permcube &pc) {
   unsigned long long h = pfkey(pc) & pfmask;
   pfbits[h >> 6] |= 1ULL << (h & 63);
}
static void pf_expand(const permcube &pc, int k) {
   if (k == 0) { pfset(pc); pf_entries++; return; }
   for (int mv = 0; mv < NMOVES; mv++) {
      permcube pc2 = pc;
      pc2.move(mv);
      pf_expand(pc2, k - 1);
   }
}
long long pf_skips_total = 0;
void build_pfilter() {
   double t0 = walltime();
   long long ncand = TARGET - uniq;
   double per = 1; for (int i = 0; i < pf_k; i++) per *= NMOVES;
   double n = ncand * per;
   unsigned long long bits = 1ULL << 20;
   while (bits < n * 12 && bits < (1ULL << 35)) bits <<= 1;
   pfbits = (unsigned long long *)calloc(bits / 64, 8);
   if (pfbits == 0) error("! no memory for pre-image filter");
   pfmask = bits - 1;
   pf_entries = 0;
   long long nt = 0;
   for (int cperm = 0; cperm < FACT8; cperm++) {
      int *pbits = (int *)BITINDEX(bitp1, cperm);
      permcube pc;
      pc.c8_4 = cperm / (FACT4 * FACT4);
      pc.ctp = cperm / FACT4 % FACT4;
      pc.cbp = cperm % FACT4;
      int coparity = (permcube::c8_4_parity[pc.c8_4] ^ pc.ctp ^ pc.cbp) & 1;
      for (int i = 0; i < FACT8 / 8 * 3; i++) {
         if (pbits[i] == -1) continue;
         int t = ~pbits[i];
         while (t) {
            int j = ffs1(t);
            t &= t - 1;
            int kk = (i << 5) + j;
            int ep8_4 = kk / (24 * 24 * 12);
            int epp1 = kk / (24 * 12) % 24;
            int epp2 = kk / 24 % 12 * 2;
            int emperm = bittoperm[kk % 24];
            int par0 = (permcube::c8_4_parity[ep8_4] ^ epp1 ^ emperm ^ coparity) & 1;
            unpack_edgecoord(pc, ep8_4, epp1, epp2 + par0);
            pc.emp = emperm;
            /* the unpacked target must index to exactly this bit, or keys would not match search leaves */
            int cindex = (pc.c8_4 * FACT4 + pc.ctp) * FACT4 + pc.cbp;
            int epindex = ((permcube::c12_8[pc.et] * FACT4) + pc.etp) * FACT4 + pc.ebp;
            int eindex = (epindex >> 1) * FACT4 + permtobit[pc.emp];
            if (cindex != cperm || eindex != kk) error("! pre-image filter: target unpack mismatch");
            if (nt < 1000) { /* the unpacked fields must be the canonical permcube of that position */
               cubepos cp; pc.set_perm(cp); permcube pc2(cp);
               if (pc2 != pc) error("! pre-image filter: unpacked target is not canonical");
            }
            pf_expand(pc, pf_k);
            nt++;
         }
      }
   }
   cout << "Pre-image filter built: k " << pf_k << " targets " << nt << " (expected " << ncand << ") entries "
        << pf_entries << " bits " << bits << " in " << (walltime() - t0) << endl << flush;
   if (nt != ncand) error("! target count mismatch building pre-image filter");
   pf_active = 1;
}
void free_pfilter() {
   pf_active = 0;
   free(pfbits); pfbits = 0;
}
/* ---- end pre-image filter ---- */

/* ---- pruning-table prefetch (added; see tools/patch_prefetch.py) ---- */
static inline void p1_prefetch(const kocsymm&kc){
corner_mapinfo&cm= kocsymm::cornersymm[kc.csymm];
int m= cm.minmap;
long off= BYTES_PER_ENTRY*(((long)(cm.csymm*EDGEOSYMM)+
kocsymm::edgeomap[kocsymm::edgepxor[kc.epsymm][m>>3]^kc.eosymm][m])*495+
kocsymm::edgepmap[kc.epsymm][m]);
__builtin_prefetch(phase1prune2::mem+off);
}
struct worker_thread{
/*60:*/
#line 1317 "hcoset3.w"

long long local_probes;
long long local_pfskips;
#ifdef LEVELCOUNTS
long long local_ulev;
#endif
#line 1322 "hcoset3.w"
 int bitcount;
checkabit q[CHECKABITSIZE];
void local_bitflush(){
get_global_lock();
int this_uniq= 0;
#ifdef LEVELCOUNTS
int this_ulev= 0;
#endif
#line 1330 "hcoset3.w"
 for(int i= 0;i<bitcount;i++){
checkabit&c= q[i];
if(0==(*c.p&c.b)){
*c.p|= c.b;
#ifdef LEVELCOUNTS
this_ulev+= c.weight;
#endif
#line 1337 "hcoset3.w"
 this_uniq++;
}
}
uniq+= this_uniq;
if(uniq> enoughbits&&global_depth==maxsearchdepth)
search_terminated_early= 1;
#ifdef LEVELCOUNTS
local_ulev+= this_ulev;
#endif
#line 1346 "hcoset3.w"
 release_global_lock();
local_probes+= bitcount;
bitcount= 0;
}
void local_initialize(){
local_probes= 0; local_pfskips= 0;
#ifdef LEVELCOUNTS
local_ulev= 0;
#endif
#line 1355 "hcoset3.w"
 bitcount= 0;
/*62:*/
#line 1394 "hcoset3.w"

#ifdef FASTCLEAN
memset(local_touched,0,sizeof(local_touched));
#endif
#line 1398 "hcoset3.w"

/*:62*/
#line 1356 "hcoset3.w"
;
}

/*:60*//*61:*/
#line 1361 "hcoset3.w"

unsigned char local_touched[FACT8];
void local_setonebit(const permcube&pc){




int cindex= (pc.c8_4*FACT4+pc.ctp)*FACT4+pc.cbp;
int epindex= ((permcube::c12_8[pc.et]*FACT4)+pc.etp)*FACT4+pc.ebp;
int eindex= (epindex>>1)*FACT4+permtobit[pc.emp];
if(lf_active&&!lftest(cindex,eindex)){local_probes++;return;}







#ifdef FASTCLEAN
local_touched[cindex]= 1;
#endif
#line 1380 "hcoset3.w"
 if(bitcount>=CHECKABITSIZE)
local_bitflush();
checkabit&c= q[bitcount];
c.p= BITINDEX(bitp1,cindex)+(eindex>>3);
prefetch(c.p);
#ifdef LEVELCOUNTS
c.weight= levmul[epindex];
#endif
#line 1388 "hcoset3.w"
 c.b= 1<<(eindex&7);
bitcount++;
}

/*:61*//*65:*/
#line 1448 "hcoset3.w"

#ifdef HALF
#define SMALLLOOP (5)
#endif
#line 1452 "hcoset3.w"
#ifdef QUARTER
#define SMALLLOOP (6)
#endif
#line 1455 "hcoset3.w"
#ifdef SLICE
#define SMALLLOOP (3)
#endif
#line 1458 "hcoset3.w"
 void search(const kocsymm&kc,const permcube&pc,int togo,
int movemask,int canon){




if(pf_active&&togo==pf_k&&!pftest(pc)){local_pfskips++;return;}
if(togo==0){
if(kc==identity_kc)
local_setonebit(pc);
return;
}
togo--;
kocsymm kc2,kc3;
permcube pc2;
int newmovemask;
if(search_terminated_early)
return;
forceinfo fi;
kocsymm kcs_pf[NMOVES];
{int mm= movemask;
while(mm){int m2= ffs1(mm);mm&= mm-1;kcs_pf[m2]= kc;kcs_pf[m2].move(m2);p1_prefetch(kcs_pf[m2]);}}
while(movemask){
int mv= ffs1(movemask);
movemask&= movemask-1;
kc2= kcs_pf[mv];
int nd= phase1prune2::lookup(kc2,togo,newmovemask,fi);
if(nd==togo&&fi.initstate>=0){
int new_canon= cubepos::next_cs(canon,mv);
int movemask3= newmovemask&cubepos::cs_mask(new_canon);
if(movemask3!=0){
pc2= pc;
pc2.move(mv);
if(pf_active&&togo==pf_k&&!pftest(pc2)){local_pfskips++;continue;}
int s= fi.initstate;
unsigned int enc= fi.enc;
int ok= 1;
int ntogo= togo;
if(ntogo> 2&&(enc>>((ntogo-3)*4))!=0){
while(1){
s= phase1prune2::extract_moves[s][enc&15];
int mv= s&31;
if(((cubepos::cs_mask(new_canon)>>mv)&1)==0){
ok= 0;
break;
}
pc2.move(mv);
ntogo--;
if(pf_active&&ntogo==pf_k&&!pftest(pc2)){local_pfskips++;ok= 0;break;}
new_canon= cubepos::next_cs(new_canon,mv);
s>>= 5;
if(enc==0)
break;
enc>>= 4;
}
}else{
kc3= kc2;
while(1){
s= phase1prune2::extract_moves[s][enc&15];
int mv= s&31;
if(((cubepos::cs_mask(new_canon)>>mv)&1)==0){
ok= 0;
break;
}
pc2.move(mv);
kc3.move(mv);
ntogo--;
if(pf_active&&ntogo==pf_k&&!pftest(pc2)){local_pfskips++;ok= 0;break;}
new_canon= cubepos::next_cs(new_canon,mv);
s>>= 5;
if(enc==0)
break;
enc>>= 4;
}
}
if(ok){
if(ntogo==1){
int onemove= phase1prune2::forced_single[pc2.em];
pc2.move(onemove);
local_setonebit(pc2);
pc2.move(onemove);
pc2.move(onemove);
local_setonebit(pc2);
}else{
phase1prune2::lookup(kc3,ntogo,movemask3);
search(kc3,pc2,ntogo,
movemask3&cubepos::cs_mask(new_canon),new_canon);
}
}
}
}else if(nd<=togo&&(
togo==nd||togo+nd>=SMALLLOOP||
!this_level_did_prepass)){
pc2= pc;
pc2.move(mv);
int new_canon= cubepos::next_cs(canon,mv);
int movemask3= newmovemask&cubepos::cs_mask(new_canon);
if(togo==1){
if(pf_active&&pf_k==1&&!pftest(pc2)){local_pfskips++;continue;}
permcube pc3;
while(movemask3){
int mv2= ffs1(movemask3);
movemask3&= movemask3-1;
pc3= pc2;
pc3.move(mv2);
local_setonebit(pc3);
}
}else{
search(kc2,pc2,togo,movemask3,new_canon);
}
}
}
}

/*:65*//*67:*/
#line 1598 "hcoset3.w"

void dowork(){
local_initialize();
if(global_depth<=4){
search(repkc,reppc,global_depth,ALLMOVEMASK,CANONSEQSTART);
}else{
while(1){
int movetrip= get_search_work();
if(movetrip<0)
break;
int mv1= movetrip/NMOVES/NMOVES;
int mv2= movetrip/NMOVES%NMOVES;
int mv3= movetrip%NMOVES;
kocsymm kc(repkc);
permcube pc(reppc);
kc.move(mv1);
pc.move(mv1);
kc.move(mv2);
pc.move(mv2);
kc.move(mv3);
pc.move(mv3);
int s= cubepos::next_cs(CANONSEQSTART,mv1);
s= cubepos::next_cs(s,mv2);
s= cubepos::next_cs(s,mv3);
int mask;
phase1prune2::lookup(kc,global_depth-3,mask);
search(kc,pc,global_depth-3,mask&cubepos::cs_mask(s),s);
}
}
local_bitflush();
get_global_lock();
probes+= local_probes;
pf_skips_total+= local_pfskips;
#ifdef LEVELCOUNTS
uniq_ulev+= local_ulev;
#endif
#line 1633 "hcoset3.w"
#ifdef FASTCLEAN
for(int i= 0;i<FACT8;i++)
touched[i]|= local_touched[i];
#endif
#line 1637 "hcoset3.w"
 release_global_lock();
}

/*:67*/
#line 1078 "hcoset3.w"
;
char pad[128];
}workers[MAX_THREADS];

/*:48*//*69:*/
#line 1649 "hcoset3.w"

THREAD_RETURN_TYPE THREAD_DECLARATOR do_search_work(void*s){
worker_thread*w= (worker_thread*)s;
w->dowork();
return 0;
}

/*:69*//*70:*/
#line 1662 "hcoset3.w"

void search(){
duration();
for(int d= phase1prune2::lookup(repkc);d<=maxdepth;d++){
global_depth= d;
probes= 0;
long long prevlev= uniq;
#ifdef LEVELCOUNTS
long long prev_ulev= uniq_ulev;
#endif
#line 1672 "hcoset3.w"
 this_level_did_prepass= !disable_prepass&&d> 1&&
(uniq> 6000000||d> maxsearchdepth);
if(this_level_did_prepass){
need_count_bits= 
(d<=maxsearchdepth||!dont_count_after_max_search);
#ifdef LEVELCOUNTS
if(d<=maxsearchdepth)
need_count_bits++;
#endif
#line 1681 "hcoset3.w"
 doprepass();
}else{
need_count_bits= 1;
}
if(uniq==TARGET)
break;
search_work_seq= 0;
search_terminated_early= 0;
int did_full_search= 0;
if(fast20&&d==16)
enoughbits= 167000000+uniq/3;
if(leaffilter&&d==maxsearchdepth)
build_leaffilter();
pf_skips_total= 0;
if(pf_k>=0&&d==maxsearchdepth)
build_pfilter();
if(d<=maxsearchdepth){
did_full_search= 1;
if(d<=4){
workers[0].dowork();
}else{
#ifdef THREADS
for(int ti= 1;ti<numthreads;ti++)
spawn_thread(ti,do_search_work,&workers[ti]);
#endif
#line 1701 "hcoset3.w"
 workers[0].dowork();
#ifdef THREADS
for(int ti= 1;ti<numthreads;ti++)
join_thread(ti);
#endif
#line 1706 "hcoset3.w"
}
}
if(pf_active){free_pfilter();
cout<<"Pre-image filter skipped "<<pf_skips_total<<" nodes"<<endl;}
if(lf_active)free_leaffilter();
if(search_terminated_early){
cout<<"Terminated search at level "<<d
<<" early due to enoughbits"<<endl;
if(dont_count_after_max_search)
need_count_bits= 0;
did_full_search= 0;
}
long long thislev= uniq-prevlev;
#ifdef LEVELCOUNTS
long long thisulev= uniq_ulev-prev_ulev;
#endif
#line 1719 "hcoset3.w"
 if(global_depth+1>=singlevel&&maxsearchdepth>=global_depth)
for(int cperm= 0;cperm<FACT8;cperm++)
showunset(cperm);
if(verbose){
#ifdef LEVELCOUNTS
if(need_count_bits==0)
cout<<"Tests at "<<d<<" "<<probes<<" in "<<duration()
<<" uniq ? lev ?"<<endl;
else if(did_full_search)
cout<<"Tests at "<<d<<" "<<probes<<" in "<<duration()
<<" uniq "<<uniq<<" lev "<<thislev<<" utot "
<<uniq_ulev<<" thisulev "<<thisulev<<endl;
else
cout<<"Tests at "<<d<<" "<<probes<<" in "<<duration()
<<" uniq "<<uniq<<" lev "<<thislev<<endl;
#else
#line 1735 "hcoset3.w"
 if(did_full_search)
cout<<"Tests at "<<d<<" "<<probes<<" in "<<duration()
<<" uniq "<<uniq<<" lev "<<thislev<<endl;
else
cout<<"Tests at "<<d<<" "<<probes<<" in "<<duration()
<<" uniq ?"<<endl;
#endif
#line 1742 "hcoset3.w"
}
#ifdef QUARTER
puniq[d&1]+= thislev;
#endif
#line 1746 "hcoset3.w"
#ifdef LEVELCOUNTS
#ifdef QUARTER
puniq_ulev[d&1]+= thisulev;
#endif
#line 1750 "hcoset3.w"
 if(did_full_search)
sum_ulev[d]+= thisulev;
#endif
#line 1753 "hcoset3.w"
}
}

/*:70*/
#line 34 "hcoset3.w"

void docoset(int seq,const char*movestring){
/*8:*/
#line 131 "hcoset3.w"

int oldsingcount= singcount;
const char*tmp= movestring;
repseq= cubepos::parse_moveseq(tmp);
#ifdef QUARTER
qparity= repseq.size()&1;
#endif
#line 138 "hcoset3.w"
 if(*tmp)
error("! extra stuff at end of input moveseq");
cout<<"Coset representative "<<seq<<" "<<movestring<<endl;
phase1prune2::init(skipwrite);
double cosetstart= walltime();

/*:8*//*9:*/
#line 146 "hcoset3.w"

repkc= identity_kc;
reppc= identity_pc;
repcp= identity_cube;
for(unsigned int i= 0;i<repseq.size();i++){
repkc.move(repseq[i]);
reppc.move(repseq[i]);
repcp.move(repseq[i]);
}
#ifdef LEVELCOUNTS
setup_levmul(repkc,repseq);
#endif
#line 158 "hcoset3.w"

/*:9*//*12:*/
#line 212 "hcoset3.w"

if(slow==0)
slowsearch1(repkc,reppc);

/*:12*//*16:*/
#line 301 "hcoset3.w"

if(bitp1==0||bitp2==0){
bitp1= (unsigned char*)calloc(FACT8,PAGEGAP);
bitp2= (unsigned char*)calloc(FACT8,PAGEGAP);
if(bitp1==0||bitp2==0)
error("! no memory");
}else{
memset(bitp1,0,FACT8*(size_t)PAGEGAP);
memset(bitp2,0,FACT8*(size_t)PAGEGAP);
}

/*:16*//*18:*/
#line 340 "hcoset3.w"

uniq= 0;
#ifdef QUARTER
puniq[0]= 0;
puniq[1]= 0;
#endif
#line 346 "hcoset3.w"
#ifdef FASTCLEAN
memset(touched,0,sizeof(touched));
did_a_prepass= 0;
#endif
#line 350 "hcoset3.w"
#ifdef LEVELCOUNTS
uniq_ulev= 0;
#ifdef QUARTER
puniq_ulev[0]= 0;
puniq_ulev[1]= 0;
#endif
#line 356 "hcoset3.w"
#endif
#line 357 "hcoset3.w"

/*:18*//*24:*/
#line 478 "hcoset3.w"

if(slow==1)
slowsearch2(repkc,reppc);

/*:24*//*68:*/
#line 1643 "hcoset3.w"

if(slow> 1)
search();

/*:68*//*71:*/
#line 1760 "hcoset3.w"

int delta= singcount-oldsingcount;
if(singfile)
cout<<"Wrote "<<delta<<" sing positions."<<endl;
cout<<"Finished in "<<(walltime()-cosetstart)<<endl;

/*:71*/
#line 36 "hcoset3.w"

}
int main(int argc,char*argv[]){
double progstart= walltime();
duration();
/*3:*/
#line 60 "hcoset3.w"

int oargc= argc;
char**oargv= argv;
while(argc> 1&&argv[1][0]=='-'){
argc--;
argv++;
switch(argv[0][1]){
case'v':verbose++;break;
case'K':leaffilter=1;break;
case'G':
if(argc<2)
error("! not enough arguments to -G");
if(sscanf(argv[1],"%d",&pf_k)!=1||pf_k<0||pf_k>4)
error("! bad value for -G");
argc--;
argv++;
break;
case'q':verbose= 0;break;
case't':
if(argc<2)
error("! not enough arguments to -t");
if(sscanf(argv[1],"%d",&numthreads)!=1)
error("! bad thread count argument");
if(numthreads<1||numthreads> MAX_THREADS)
error("! bad value for thread count");
argc--;
argv++;
break;
/*5:*/
#line 95 "hcoset3.w"

case'W':skipwrite++;break;

/*:5*//*11:*/
#line 176 "hcoset3.w"

case's':
if(argc<2)
error("! not enough arguments to -s");
if(sscanf(argv[1],"%d",&slow)!=1)
error("! bad -s argument");
if(slow<0||slow> 2)
error("! bad value for -s");
argc--;
argv++;
break;
case'd':
if(argc<2)
error("! not enough arguments to -d");
if(sscanf(argv[1],"%d",&maxdepth)!=1)
error("! bad -d argument");
if(maxdepth<0)
error("! bad value for -d");
if(maxdepth<maxsearchdepth)
maxsearchdepth= maxdepth;
argc--;
argv++;
break;
case'S':
if(argc<2)
error("! not enough arguments to -S");
if(sscanf(argv[1],"%d",&maxsearchdepth)!=1)
error("! bad -S argument");
if(maxsearchdepth<0)
error("! bad value for -S");
argc--;
argv++;
break;

/*:11*//*28:*/
#line 556 "hcoset3.w"

case'U':disable_prepass++;break;

/*:28*//*50:*/
#line 1104 "hcoset3.w"

case'f':
if(argc<2)
error("! not enough arguments to -f");
singfile= fopen(argv[1],"w");
if(singfile==0)
error("! can't open singfile");
argc--;
argv++;
break;
case'L':
if(argc<2)
error("! not enough arguments to -L");
if(sscanf(argv[1],"%d",&singlevel)!=1)
error("! non-numeric argument to -L");
argc--;
argv++;
break;

/*:50*//*64:*/
#line 1416 "hcoset3.w"

case'e':
if(argc<2)
error("! not enough arguments to -e");
if(sscanf(argv[1],"%lld",&enoughbits)!=1)
error("! bad arguments to -e");
argc--;
argv++;
break;
case'a':
dont_count_after_max_search++;
break;
case'F':
fast20++;
dont_count_after_max_search++;
maxsearchdepth= 16;
maxdepth= 20;
break;

/*:64*//*74:*/
#line 1809 "hcoset3.w"

case'r':
if(argc<3)
error("! not enough arguments to -r");
if(sscanf(argv[1],"%d",&first_coset)!=1||
sscanf(argv[2],"%d",&coset_count)!=1)
error("! bad arguments to -r");
argc-= 2;
argv+= 2;
if(first_coset<0||first_coset>=TOTALCOSETS)
error("! bad first value to -r");
if(coset_count<=0)
error("! bad coset count specified to -r");
if(coset_count+first_coset> TOTALCOSETS)
coset_count= TOTALCOSETS-first_coset;
break;

/*:74*/
#line 79 "hcoset3.w"

default:
error("! bad argument");
}
}

/*:3*/
#line 41 "hcoset3.w"

/*7:*/
#line 120 "hcoset3.w"

if(verbose)
cout<<BANNER<<endl<<flush;
for(int i= 0;i<oargc;i++)
cout<<" "<<oargv[i];
cout<<endl;

/*:7*//*20:*/
#line 368 "hcoset3.w"

for(int i= 0;i<FACT4;i++){
permtobit[i]= i;
bittoperm[i]= i;
}

/*:20*//*30:*/
#line 604 "hcoset3.w"

permcube pc;
for(int i= 0;i<FACT4/2;i++){
permtobit[2*i]= i;
pc.emp= 2*i;
pc.move(F1);
pc.move(F1);
permtobit[pc.emp]= 12+i;
}
for(int i= 0;i<FACT4;i++)
bittoperm[permtobit[i]]= i;

/*:30*//*32:*/
#line 630 "hcoset3.w"

#ifdef SLICE
const int mvs[]= {R1,B1,L1,J1,K1};
#else
#line 634 "hcoset3.w"
 const int mvs[]= {R1,B1,L1};
#endif
#line 636 "hcoset3.w"
 for(int mvi= 0;mvi<SQMOVES;mvi++)
for(int p= 0;p<FACT4;p++){
pc.emp= p;
pc.move(mvs[mvi]);
pc.move(mvs[mvi]);
rearrange[p&1][mvi][1<<(permtobit[p]%12)]= 
1<<(permtobit[pc.emp]%12);
}
for(int p= 0;p<2;p++)
for(int mvi= 0;mvi<SQMOVES;mvi++)
for(int i= 1;i<(1<<12);i++){
int lowb= i&-i;
rearrange[p][mvi][i]= 
rearrange[p][mvi][lowb]|rearrange[p][mvi][i-lowb];
}

/*:32*//*33:*/
#line 658 "hcoset3.w"

for(int i= 0;i<(1<<12);i++)
if(rearrange[0][1][i]!=rearrange[1][1][i])
error("! mismatch in rearrange");
#ifdef SLICE
for(int i= 0;i<(1<<12);i++)
if(rearrange[0][3][i]!=rearrange[1][3][i])
error("! mismatch in rearrange");
#endif
#line 667 "hcoset3.w"

/*:33*//*36:*/
#line 734 "hcoset3.w"

int ind= 0;
for(int e8_4= 0;e8_4<C8_4;e8_4++)
for(int epp1= 0;epp1<FACT4;epp1++)
for(int epp2= 0;epp2<FACT4;epp2+= 2,ind++){
int mvi= 0;
for(int mv= 0;mv<NMOVES_EXT;mv++){
if(!kocsymm::in_Kociemba_group(mv))
continue;
unpack_edgecoord(pc,e8_4,epp1,epp2);
pc.move(mv);
eperm_map[ind][mvi]= 
((permcube::c12_8[pc.et]*FACT4+pc.etp)*FACT4+pc.ebp)/2*3;
mvi++;
}
}

/*:36*//*40:*/
#line 893 "hcoset3.w"

#ifdef LEVELCOUNTS
for(int i= 1;i<(1<<12);i++)
bc[i]= 1+bc[i&(i-1)];
#endif
#line 898 "hcoset3.w"

/*:40*//*47:*/
#line 1042 "hcoset3.w"

unsigned char used[70];
memset(initorder,255,sizeof(initorder));
memset(used,255,sizeof(used));
int at= 0;
for(int i= 0;i<70;i++)
if(used[i]==255){
permcube pc2;
used[i]= 0;
initorder[at++]= i;
unpack_edgecoord(pc,i,0,0);
for(int j= 0;j<15;j++){
pc2= pc;
pc2.move(moveseq16[j]);
int e84= permcube::c12_8[pc.et];
if(used[e84]==255){
used[e84]= 0;
initorder[at++]= e84;
}
}
}
if(at!=70)
error("! bad setup in setorder()");

/*:47*//*81:*/
#line 2032 "hcoset3.w"

#ifdef LEVELCOUNTS
setupk3map();
#endif
#line 2036 "hcoset3.w"

/*:81*/
#line 42 "hcoset3.w"

/*78:*/
#line 1952 "hcoset3.w"

if(argc> 1){
docoset(0,argv[1]);
}else{
if(coset_count==0)
coset_count= TOTALCOSETS;
genseqs(first_coset,first_coset+coset_count);
}

/*:78*/
#line 43 "hcoset3.w"

/*51:*/
#line 1126 "hcoset3.w"

if(singfile){
cout<<"Wrote "<<singcount<<" total positions to singfile"<<endl;
fclose(singfile);
}

/*:51*//*83:*/
#line 2088 "hcoset3.w"

#ifdef LEVELCOUNTS
for(unsigned int i= 0;i<sizeof(sum_ulev)/sizeof(sum_ulev[0]);i++)
if(sum_ulev[i])
cout<<"Level "<<i<<" count "<<sum_ulev[i]<<endl;
#endif/*:83*/
#line 44 "hcoset3.w"

phase1prune2::check_integrity();
cout<<"Completed in "<<(walltime()-progstart)<<endl;
}

/*:1*/

/*2:*/
#line 86 "phase1prune2.w"

#include "phase1prune2.h"
#include <iostream> 
#include <cstdio> 
using namespace std;
/*4:*/
#line 120 "phase1prune2.w"

unsigned int phase1prune2::memsize;
unsigned char*phase1prune2::mem;
int phase1prune2::file_checksum;
#ifdef HALF
const char*const phase1prune2::filename= "p1p3h.dat";
#endif
#line 127 "phase1prune2.w"
#ifdef QUARTER
#error "No support for quarter yet"
const char*const phase1prune2::filename= "p1p3q.dat";
#endif
#line 131 "phase1prune2.w"
#ifdef SLICE
#error "No support for slice yet"
const char*const phase1prune2::filename= "p1p3s.dat";
#endif
#line 135 "phase1prune2.w"

/*:4*//*18:*/
#line 435 "phase1prune2.w"

#ifdef SLICE
static unsigned char map_phase1_offsets[KOCSYMM][6];
#else
#line 439 "phase1prune2.w"
 static unsigned char map_phase1_offsets[KOCSYMM][3];
#endif
#line 441 "phase1prune2.w"
 static int map_phase1[2][12][256];

/*:18*//*26:*/
#line 695 "phase1prune2.w"

short phase1prune2::extract_moves[KOCSYMM*NMOVES][16];
char phase1prune2::forced_movemove[NMOVES][NMOVES];
char phase1prune2::forced_single[EDGEPERM];

/*:26*/
#line 91 "phase1prune2.w"

/*5:*/
#line 144 "phase1prune2.w"

static int datahash(unsigned int*dat,int sz,int seed){
while(sz> 0){
sz-= 4;
seed= 37*seed+*dat++;
}
return seed;
}

/*:5*/
#line 92 "phase1prune2.w"

/*9:*/
#line 191 "phase1prune2.w"

void phase1prune2::gen_table(){
memset(mem,-1,memsize);
mem[0]= 0;
int seen= 1;
cout<<"Gen phase1"<<flush;
for(int d= 1;;d++){
int lastiter= (seen==CORNERRSYMM*EDGEOSYMM*EDGEPERM);
int seek= d-1;
int at= 0;
for(int cs= 0;cs<CORNERRSYMM;cs++){
int csymm= kocsymm::cornersymm_expand[cs];
for(int eosymm= 0;eosymm<EDGEOSYMM;eosymm++)
for(int epsymm= 0;epsymm<EDGEPERM;epsymm++,at+= BYTES_PER_ENTRY)
#ifdef SLICE
if((mem[at]>>4)==seek)
#else
#line 208 "phase1prune2.w"
 if(mem[at]==seek)
#endif
#line 210 "phase1prune2.w"
{
/*10:*/
#line 226 "phase1prune2.w"

int deltadist[NMOVES];
for(int mv= 0;mv<NMOVES;mv++){
int rd= 0;
kocsymm kc(csymm,eosymm,epsymm);
kc.move(mv);
corner_mapinfo&cm= kocsymm::cornersymm[kc.csymm];
for(int m= cm.minmap;cm.minbits>>m;m++)
if((cm.minbits>>m)&1){
int deosymm= 
kocsymm::edgeomap[kocsymm::edgepxor[kc.epsymm][m>>3]^kc.eosymm][m];
int depsymm= kocsymm::edgepmap[kc.epsymm][m];
int dat= ((cm.csymm*EDGEOSYMM+deosymm)
*EDGEPERM+depsymm)*BYTES_PER_ENTRY;
rd= mem[dat];
if(rd==255){
rd= d;
#ifdef SLICE
mem[dat]= rd<<4;
#else
#line 246 "phase1prune2.w"
 mem[dat]= rd;
#endif
#line 248 "phase1prune2.w"
 seen++;
#ifdef SLICE
}else{
rd>>= 4;
#endif
#line 253 "phase1prune2.w"
}
}
deltadist[mv]= rd-seek;
}
/*11:*/
#line 272 "phase1prune2.w"

#ifdef SLICE
mem[at]= mem[at]&0xf0;
mem[at+1]= 0;
#endif
#line 277 "phase1prune2.w"
 for(int b= 0;b<3;b++){
int v= 0;
#ifdef SLICE
int clim= 2;
#else
#line 282 "phase1prune2.w"
 int clim= 1;
#endif
#line 284 "phase1prune2.w"
 for(int c= clim;c>=0;c--){
int vv= 0;
#ifdef QUARTER
for(int t= 1;t>=0;t--)
vv= 3*vv+deltadist[2*b+6*c+t]+1;
v= 9*v+vv;
#else
#line 291 "phase1prune2.w"
 int cnts[3];
cnts[0]= cnts[1]= cnts[2]= 0;
for(int t= 2;t>=0;t--){
vv= 2*vv+deltadist[3*b+9*c+t];
cnts[1+deltadist[3*b+9*c+t]]++;
}
if(cnts[0]> 0&&cnts[2]> 0){
cout<<"counts are "<<cnts[0]<<" "<<cnts[1]<<" "<<cnts[2]<<endl;
error("! bad delta distance values within one face turn set");
}
if(cnts[0])
vv+= 7;
else
vv+= 8;
v= 16*v+vv;
#endif
#line 307 "phase1prune2.w"
}
#ifdef SLICE
mem[at+b+2]= v;
mem[at+(b+1)/2]|= (v>>8)<<(4*(b&1));
#else
#line 312 "phase1prune2.w"
 mem[at+b+1]= v;
#endif
#line 314 "phase1prune2.w"
}

/*:11*/
#line 257 "phase1prune2.w"


/*:10*/
#line 211 "phase1prune2.w"

}
}
cout<<" "<<d<<flush;
if(lastiter)
break;
}
cout<<" done."<<endl<<flush;
}

/*:9*//*12:*/
#line 323 "phase1prune2.w"

const int CHUNKSIZE= 65536;
int phase1prune2::read_table(){
FILE*f= fopen(filename,"rb");
if(f==0)
return 0;
int togo= memsize;
unsigned char*p= mem;
int seed= 0;
while(togo> 0){
unsigned int siz= (togo> CHUNKSIZE?CHUNKSIZE:togo);
if(fread(p,1,siz,f)!=siz){
cerr<<"Out of data in "<<filename<<endl;
fclose(f);
return 0;
}
seed= datahash((unsigned int*)p,siz,seed);
togo-= siz;
p+= siz;
}
if(fread(&file_checksum,sizeof(int),1,f)!=1){
cerr<<"Out of data in "<<filename<<endl;
fclose(f);
return 0;
}
fclose(f);
if(file_checksum!=seed){
cerr<<"Bad checksum in "<<filename<<"; expected "
<<file_checksum<<" but saw "<<seed<<endl;
return 0;
}
return 1;
}

/*:12*//*13:*/
#line 361 "phase1prune2.w"

void phase1prune2::write_table(){
FILE*f= fopen(filename,"wb");
if(f==0)
error("! cannot write pruning file to current directory");
if(fwrite(mem,1,memsize,f)!=memsize)
error("! error writing pruning table");
if(fwrite(&file_checksum,sizeof(int),1,f)!=1)
error("! error writing pruning table");
fclose(f);
}

/*:13*//*14:*/
#line 376 "phase1prune2.w"

void phase1prune2::check_integrity(){
if(file_checksum!=datahash((unsigned int*)mem,memsize,0))
error("! integrity of pruning table compromised");
cout<<"Verified integrity of phase one pruning data: "
<<file_checksum<<endl;
}

/*:14*//*17:*/
#line 407 "phase1prune2.w"

int phase1prune2::lookup(const kocsymm&kc){
corner_mapinfo&cm= kocsymm::cornersymm[kc.csymm];
int m= cm.minmap;
int r= mem[BYTES_PER_ENTRY*(((cm.csymm*EDGEOSYMM)+
kocsymm::edgeomap[kocsymm::edgepxor[kc.epsymm][m>>3]^kc.eosymm][m])*495+
kocsymm::edgepmap[kc.epsymm][m])];
#ifdef SLICE
return r>>4;
#else
#line 417 "phase1prune2.w"
 return r;
#endif
#line 419 "phase1prune2.w"
}

/*:17*//*19:*/
#line 446 "phase1prune2.w"

int phase1prune2::lookup(const kocsymm&kc,int togo,int&nextmovemask){
corner_mapinfo&cm= kocsymm::cornersymm[kc.csymm];
int m= cm.minmap;
int off= 
BYTES_PER_ENTRY*(((cm.csymm*EDGEOSYMM)+
kocsymm::edgeomap[kocsymm::edgepxor[kc.epsymm][m>>3]^kc.eosymm][m])*495+
kocsymm::edgepmap[kc.epsymm][m]);
int r= mem[off];
#ifdef SLICE
r>>= 4;
#endif
#line 458 "phase1prune2.w"
 if(togo<r){
nextmovemask= 0;
}else if(togo> r+1){
nextmovemask= ALLMOVEMASK;
}else{
int(*p)[256]= map_phase1[togo-r];
unsigned char*o= map_phase1_offsets[m];
#ifdef SLICE
nextmovemask= p[o[0]][mem[off+2]]+p[o[1]][mem[off+3]]+
p[o[2]][mem[off+4]]+
(((p[o[3]][mem[off]&15]+p[o[4]][mem[off+1]>>4]+
p[o[5]][mem[off+1]&15])&0777)<<18);
#else
#line 471 "phase1prune2.w"
 nextmovemask= p[o[0]][mem[off+1]]+p[o[1]][mem[off+2]]+
p[o[2]][mem[off+3]];
#endif
#line 474 "phase1prune2.w"
}
return r;
}

/*:19*//*20:*/
#line 481 "phase1prune2.w"

int phase1prune2::lookup(const kocsymm&kc,int togo,int&nextmovemask,
forceinfo&fi){
corner_mapinfo&cm= kocsymm::cornersymm[kc.csymm];
fi.initstate= -1;
int m= cm.minmap;
int off= 
BYTES_PER_ENTRY*(((cm.csymm*EDGEOSYMM)+
kocsymm::edgeomap[kocsymm::edgepxor[kc.epsymm][m>>3]^kc.eosymm][m])*495+
kocsymm::edgepmap[kc.epsymm][m]);
int r= mem[off];
#ifdef SLICE
r>>= 4;
#endif
#line 495 "phase1prune2.w"
 if(togo<r){
nextmovemask= 0;
}else if(togo> r+1){
nextmovemask= ALLMOVEMASK;
}else{
int(*p)[256]= map_phase1[togo-r];
unsigned char*o= map_phase1_offsets[m];
#ifdef SLICE
nextmovemask= p[o[0]][mem[off+2]]+p[o[1]][mem[off+3]]+
p[o[2]][mem[off+4]]+
(((p[o[3]][mem[off]&15]+p[o[4]][mem[off+1]>>4]+
p[o[5]][mem[off+1]&15])&0777)<<18);
#else
#line 508 "phase1prune2.w"
 nextmovemask= p[o[0]][mem[off+1]]+p[o[1]][mem[off+2]]+
p[o[2]][mem[off+3]];
#endif
#line 511 "phase1prune2.w"
 unsigned int*pi= ((unsigned int*)(mem+off+4));
if(togo==r&&*pi){
int m1= ffs1(nextmovemask);
int mm2= nextmovemask&(nextmovemask-1);
if(mm2){
int m2= ffs1(mm2);
m1= cubepos::move_map[m][m1];
m2= cubepos::move_map[m][m2];
if(m2<m1)
m1= m2;
}else{
m1= cubepos::move_map[m][m1];
}
fi.initstate= cubepos::invm[m]*NMOVES+m1;
fi.enc= *pi;
}
}
return r;
}

/*:20*//*31:*/
#line 777 "phase1prune2.w"

int test(kocsymm kc,forceinfo fi){
kocsymm kc2= kc;
int d= phase1prune2::lookup(kc2);
int s= fi.initstate;
unsigned int enc= fi.enc;
int cnt= 0;
while(1){
s= phase1prune2::extract_moves[s][enc&15];
int mv= s&31;
s>>= 5;
kc2.move(mv);
d--;
if(phase1prune2::lookup(kc2)!=d)
error("! TEST missed inner");
if(enc==0)
break;
enc>>= 4;
cnt++;
}
return cnt;
}
int phase1prune2::calculate_forced(kocsymm kc,forceinfo&fi){
int movemask;
corner_mapinfo&cm= kocsymm::cornersymm[kc.csymm];
int m= cm.minmap;
kocsymm kc2;
kc2.csymm= kocsymm::cornersymm_expand[cm.csymm];
kc2.eosymm= 
kocsymm::edgeomap[kocsymm::edgepxor[kc.epsymm][m>>3]^kc.eosymm][m];
kc2.epsymm= kocsymm::edgepmap[kc.epsymm][m];
unsigned char*p= mem+BYTES_PER_ENTRY*((cm.csymm*EDGEOSYMM+
kc2.eosymm)*495+kc2.epsymm);
int*pi= 1+((int*)p);
if(p[0]<2){
*pi= 0;
return 0;
}
int d= lookup(kc,p[0],movemask);
int m1= ffs1(movemask);
movemask&= movemask-1;
int m2= -1;
if(movemask> 0){
m2= ffs1(movemask);
if(m2/TWISTS==3+m1/TWISTS&&movemask==(1<<m2)){
kocsymm kc3;
int movemask2;
int okay= 1;
for(int i= 0;okay&&i<2;i++){
kc3= kc;
kc3.move(m1);
lookup(kc3,d-1,movemask2);
if(movemask2!=(1<<m2))
okay= 0;
swap(m1,m2);
}
if(okay){
movemask= 0;
if(cubepos::move_map[m][m1]> cubepos::move_map[m][m2])
swap(m1,m2);
}
}
}
if(d>=11||movemask!=0){
*pi= 0;
return 0;
}
if(*pi!=-1){
fi.initstate= cubepos::invm[m]*NMOVES+cubepos::move_map[m][m1];
fi.enc= *pi;
return 1;
}
int pm= cubepos::move_map[m][m1];
kc2.move(pm);
int r= calculate_forced(kc2,fi);
unsigned int enc= 0;
if(r){
int sh= 0;
int s= fi.initstate;
unsigned int enc2= fi.enc;
for(int sh= 0;sh<32;sh+= 4){
s= extract_moves[s][enc2&15];
int xnm= s&31;
enc+= forced_movemove[pm][xnm]<<sh;
if(enc2==0)
break;
enc2>>= 4;
pm= xnm;
s>>= 5;
}
}
*pi= enc;
fi.initstate= cubepos::invm[m]*NMOVES+cubepos::move_map[m][m1];
fi.enc= enc;
return 1;
}

/*:31*/
#line 93 "phase1prune2.w"

void phase1prune2::init(int suppress_writing){
static int initialized= 0;
if(initialized)
return;
initialized= 1;
int need_write= 0;
/*7:*/
#line 173 "phase1prune2.w"

memsize= BYTES_PER_ENTRY*CORNERRSYMM*EDGEOSYMM*EDGEPERM;
mem= (unsigned char*)malloc(memsize);
if(mem==0)
error("! no memory");

/*:7*//*15:*/
#line 387 "phase1prune2.w"

/*27:*/
#line 705 "phase1prune2.w"

char forced_unmoves[NMOVES][16];
for(int i= 0;i<NMOVES;i++){
int at= 1;
for(int j= 0;j<NMOVES;j++)
if(j/TWISTS%3!=i/TWISTS%3){
forced_movemove[i][j]= at;
forced_unmoves[i][at]= j;
at++;
}
for(int j= 0;j<NMOVES;j++)
if(j/TWISTS%3==i/TWISTS%3&&
j/TWISTS!=i/TWISTS){
forced_movemove[i][j]= at;
forced_unmoves[i][at]= j;
at++;
}
if(at!=16)
error("! oops");
}

/*:27*//*28:*/
#line 735 "phase1prune2.w"

for(int mv= 0;mv<NMOVES;mv+= TWISTS){
kocsymm kc;
kc.move(mv);
if(kc.epsymm!=0)
forced_single[kc.epsymm]= mv;
}
for(int m= 0;m<KOCSYMM;m++){
int im= m;
for(int prevm= 0;prevm<NMOVES;prevm++){
int mv1= cubepos::move_map[im][prevm];
extract_moves[NMOVES*m+prevm][0]= mv1;
for(int enc= 1;enc<16;enc++){
int nextm= forced_unmoves[prevm][enc];
int mv2= cubepos::move_map[im][nextm];
if(mv1/TWISTS%3==mv2/TWISTS%3&&
mv2<mv1){
extract_moves[NMOVES*m+prevm][enc]= 32*(NMOVES*m+prevm)+mv2;
}else{
extract_moves[NMOVES*m+prevm][enc]= 32*(NMOVES*m+nextm)+mv1;
}
}
}
}

/*:28*/
#line 388 "phase1prune2.w"
;
if(read_table()==0){
need_write= 1;
gen_table();
}

/*:15*//*21:*/
#line 537 "phase1prune2.w"

for(int m= 0;m<KOCSYMM;m++){
for(int f= 0;f<3;f++){
int mv= f*TWISTS;
int mv2= cubepos::move_map[m][mv];
int f2= mv2/TWISTS;
int key= 0;
if(mv2%TWISTS==TWISTS-1)
key++;
if(f2>=3)
key+= 2;
key+= 4*(f2%3);
map_phase1_offsets[cubepos::invm[m]][f]= key;
#ifdef SLICE
map_phase1_offsets[cubepos::invm[m]][f+3]= 
(key&0xd)^((key&2)>>1);
#endif
#line 554 "phase1prune2.w"
}
}

/*:21*//*22:*/
#line 561 "phase1prune2.w"

for(int slack= 0;slack<2;slack++){
for(int key= 0;key<12;key++){
#ifdef QUARTER
int nv[9];
for(int nyb= 0;nyb<9;nyb++){
int bits= 0;
if(nyb%3<=slack)
bits|= 1;
if(nyb/3<=slack)
bits|= 2;
if(key&1)
bits= ((bits+4*bits)>>1)&3;
if(key&2)
bits<<= 3*TWISTS;
bits<<= TWISTS*(key>>2);
nv[nyb]= bits;
}
int*a= map_phase1[slack][key];
for(int byte= 0;byte<81;byte++)
a[byte]= nv[byte%9]|(((nv[byte/9]<<(3*TWISTS))|
(nv[byte/9]>>(3*TWISTS)))&ALLMOVEMASK);
#else
#line 584 "phase1prune2.w"
 int nv[16];
for(int nyb= 0;nyb<16;nyb++){
int bits= 0;
if(slack&&nyb<=7){
bits= 7;
}else if(slack==0&&nyb>=7){
bits= 0;
}else{
bits= 7-(nyb&7);
}
if(key&1)
bits= ((bits&1)<<2)+(bits&2)+(bits>>2);
if(key&2)
bits<<= 3*TWISTS;
bits<<= TWISTS*(key>>2);
nv[nyb]= bits;
}
int*a= map_phase1[slack][key];
for(int byte= 0;byte<256;byte++)
a[byte]= nv[byte&15]|(((nv[byte>>4]<<(3*TWISTS))|
(nv[byte>>4]>>(3*TWISTS)))&0777777);
#endif
#line 606 "phase1prune2.w"
}
}

/*:22*//*25:*/
#line 688 "phase1prune2.w"

if(need_write){
/*32:*/
#line 876 "phase1prune2.w"

cout<<"Generating forced moves . . ."<<flush;
forceinfo fi;
kocsymm kc;
for(int csymm= 0;csymm<CORNERSYMM;csymm++){
if(kocsymm::cornersymm[csymm].minmap==0)
for(int eosymm= 0;eosymm<EDGEOSYMM;eosymm++)
for(int epsymm= 0;epsymm<EDGEPERM;epsymm++){
kc.csymm= csymm;
kc.epsymm= epsymm;
kc.eosymm= eosymm;
calculate_forced(kc,fi);
}
}
cout<<endl;

/*:32*/
#line 690 "phase1prune2.w"
;
}

/*:25*/
#line 100 "phase1prune2.w"

if(need_write&&!suppress_writing){
file_checksum= datahash((unsigned int*)mem,memsize,0);
write_table();
}
}

/*:2*//*23:*/
#line 612 "phase1prune2.w"

moveseq phase1prune2::solve(kocsymm kc){
moveseq r;
int d= phase1prune2::lookup(kc);
while(d> 0){
int nmm= 0;
int t= phase1prune2::lookup(kc,d,nmm);
if(t==0)
break;
if(t!=d)
error("! did not make progress");
if(nmm==0)
error("! no solution?");
int mv= ffs1(nmm);
r.push_back(mv);
kc.move(mv);
d--;
}
return r;
}
void phase1prune2::solve2(kocsymm kc){
int d= phase1prune2::lookup(kc);
forceinfo fi;
while(d> 0){
int nmm= 0;
cout<<" L"<<d;
int t= phase1prune2::lookup(kc,d,nmm,fi);
if(t==0)
break;
if(t!=d)
error("! did not make progress");
if(nmm==0)
error("! no solution?");
if(fi.initstate>=0){
int s= fi.initstate;
unsigned int enc= fi.enc;
while(1){
s= phase1prune2::extract_moves[s][enc&15];
int mv= s&31;

cout<<" m1";
kc.move(mv);
s>>= 5;
d--;
if(enc==0)
break;
enc>>= 4;
}
if(d==1){
int mv= forced_single[kc.epsymm];

cout<<" m2";
kc.move(mv);
d--;
}
}else{
int mv= ffs1(nmm);

cout<<" m3";
kc.move(mv);
d--;
}
}
cout<<endl;
}


/*:23*/
